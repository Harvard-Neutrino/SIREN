"""DarkNews models for SIREN_Controller.

The cross-section and decay classes are the ones in
resources/processes/DarkNewsTables, which
siren.resources.load_processes("DarkNewsTables", ...) also builds, so both
entry points share one implementation. This module only keeps the controller's
table directory: one sub-directory per upscattering and decay case, holding the
interpolation tables and a pickle of the object.
"""
# Standard python libraries
import numpy as np
import os
import datetime
import json
import ntpath
import pickle

# SIREN methods
from siren import _util
from siren.dataclasses import ParticleType
from siren.DNModelContainer import ModelContainer

# DarkNews methods
from DarkNews.nuclear_tools import NuclearTarget

# The shared DarkNews classes. The names stay importable from here, which also
# lets pickles written by earlier versions of this module load.
_darknews_tables = _util.import_resource("processes", "DarkNewsTables")
PyDarkNewsCrossSection = _darknews_tables.PyDarkNewsCrossSection
PyDarkNewsDecay = _darknews_tables.PyDarkNewsDecay
assign_helicity_cases = _darknews_tables.DarkNewsDecay.assign_helicity_cases

resources_dir = _util.resource_package_dir()

# Keyword arguments that go to every PyDarkNewsCrossSection; the others are
# DarkNews model arguments.
cross_section_kwarg_keys = ["tolerance",
                            "interp_tolerance",
                            "always_interpolate"]

# Default of projectile_type: the heavy neutrinos that decay are the ones the
# model's own nu_flavors make.
MODEL_BEAMS = "nu_flavors"

# Every upscattering and decay case of a DarkNews model, as SIREN cross
# sections (PyDarkNewsCrossSection) and decays (PyDarkNewsDecay)
class PyDarkNewsInteractionCollection:
    def __init__(
        self,
        table_dir=None,
        param_file=None,
        use_pickles=True,
        projectile_type=MODEL_BEAMS,
        signed_hnl=True,
        **kwargs,
    ):
        """
        :param str table_dir: directory of the tables and pickles; by default a
            new directory under resources named after the current time. A
            directory written for another model is refused.
        :param str param_file: DarkNews parameter file of the model, copied
            into a new table_dir
        :param bool use_pickles: reuse the objects pickled in table_dir
        :param projectile_type: the neutrino whose upscattering makes the heavy
            neutrinos that decay. It fixes their helicity and, for a Dirac
            model, whether they are particles or antiparticles
            (assign_helicity_cases).
              MODEL_BEAMS (default): every projectile in the model's nu_flavors
              a ParticleType: that beam only
              None: no beam, for parents of unknown origin (unpolarized)
        :param bool signed_hnl: a Dirac heavy neutrino made by an antineutrino
            has the antiparticle type (N4Bar, ...)
        :param kwargs: cross-section settings (cross_section_kwarg_keys) and
            DarkNews model arguments
        """
        model_kwargs, xs_kwargs = {}, {}
        for kw,dat in kwargs.items():
            if kw in cross_section_kwarg_keys:
                xs_kwargs[kw] = dat
            else:
                model_kwargs[kw] = dat

        # Get our model container with all ups_case and dec_case DarkNews objects
        self.models = ModelContainer(param_file, **model_kwargs)
        self.table_dir = table_dir

        # Default table_dir settings
        if self.table_dir is None:
            self.table_dir = os.path.join(
                resources_dir,
                "Processes",
                "DarkNewsTables",
                datetime.datetime.now().strftime("%Y_%m_%d__%H:%M"),
            )

        table_dir_exists = os.path.exists(self.table_dir)
        if not table_dir_exists:
            try:
                os.makedirs(self.table_dir, exist_ok=False)
            except OSError:
                print("Directory '%s' cannot be created" % self.table_dir)
                exit(0)

        # The model arguments as model_parameters.json holds them: that file
        # says which model the tables of a directory belong to. JSON has no
        # complex numbers, so a complex argument (a transition coupling with a
        # phase) is written as {"real": ..., "imag": ...}, and as a plain
        # number when its imaginary part is zero, which is what directories
        # written for a real coupling hold.
        manifest = {}
        for key, value in self.models.model_args_dict.items():
            if isinstance(value, (complex, np.complexfloating)):
                if value.imag == 0:
                    value = float(value.real)
                else:
                    value = {"real": float(value.real), "imag": float(value.imag)}
            manifest[key] = value

        if table_dir_exists:
            # The directory must belong to the requested model
            if param_file is not None:
                param_filename = ntpath.basename(param_file)  # should be OS-independent
                assert os.path.isfile(os.path.join(self.table_dir, param_filename))
            with open(
                os.path.join(self.table_dir, "model_parameters.json"),
            ) as f:
                _model_args_dict = json.load(f)
                if manifest != _model_args_dict:
                    raise ValueError("The DarkNews table directory belongs to a different model")
        else:
            # Record the model in the new directory
            if param_file is not None:
                command = "scp " + param_file + " " + self.table_dir
                os.system(command)
            with open(os.path.join(self.table_dir, "model_parameters.json"), "w") as f:
                json.dump(manifest, f)

        # One cross section per upscattering case. Its tables, and a pickle of
        # the whole object, live in a sub-directory named after the case.
        self.cross_sections = []
        for ups_key, ups_case in self.models.ups_cases.items():
            case_dir = os.path.join(self.table_dir, "CrossSection_" + "".join(
                "%s_" % (x.name if type(x) == NuclearTarget else str(x)) for x in ups_key))
            pickle_file = os.path.join(case_dir, "xs_object.pkl")
            if use_pickles and os.path.isfile(pickle_file):
                with open(pickle_file, "rb") as f:
                    cross_section = pickle.load(f)
                cross_section.configure(**xs_kwargs)
            else:
                cross_section = PyDarkNewsCrossSection(ups_case, **xs_kwargs)
                cross_section.load_from_table(case_dir)
            cross_section.signed_hnl = signed_hnl
            cross_section.table_dir = case_dir
            self.cross_sections.append(cross_section)

        # The projectile of each set of decays: a ParticleType, or None for
        # parents of unknown origin, which are treated as unpolarized
        if projectile_type != MODEL_BEAMS:
            beams = [projectile_type]
        else:
            # A neutrino beam and an antineutrino beam, each if the model's
            # nu_flavors has it. The flavor does not matter to the decays.
            beams = []
            for sign in (+1, -1):
                of_sign = [p for p in self.models.projectiles if np.sign(int(p.pdgid)) == sign]
                if of_sign:
                    beams.append(ParticleType(int(of_sign[0].pdgid)))
            dirac = self.models.bsm_model.HNLtype.lower() == "dirac"
            if len(beams) == 2 and not dirac:
                # A Majorana parent is its own antiparticle: its decay follows
                # from its helicity alone, whichever beam made it. One set of
                # decays, read as for the neutrino beam, serves both beams; a
                # second set would double its width.
                beams = beams[:1]
            elif len(beams) == 2 and not signed_hnl:
                # An unsigned Dirac parent has the same type from both beams,
                # and its record does not say which beam made it. One set of
                # decays serves both, with the parent treated as unpolarized.
                beams = [None]

        # One decay per decay case and beam. The decays of a case share its
        # sub-directory and pickle, which hold nothing that depends on the beam.
        self.decays = []
        for beam in beams:
            decays = []
            for dec_key, dec_case in self.models.dec_cases.items():
                case_dir = os.path.join(self.table_dir, "Decay_" + "".join("%s_" % str(x) for x in dec_key))
                pickle_file = os.path.join(case_dir, "dec_object.pkl")
                if use_pickles and os.path.isfile(pickle_file):
                    with open(pickle_file, "rb") as f:
                        decay = pickle.load(f)
                else:
                    os.makedirs(case_dir, exist_ok=True)
                    decay = PyDarkNewsDecay(dec_case)
                decay.table_dir = case_dir
                decays.append(decay)
            # A parent decays through the decay case of its own helicity, and
            # with signed_hnl a Dirac parent made by an antineutrino is the
            # antiparticle
            assign_helicity_cases(decays, beam, signed_hnl=signed_hnl)
            self.decays.extend(decays)

    # Saves the tables of every cross section, filled first up to the highest
    # energy they hold unless fill_tables_at_exit is False, and pickles every
    # cross section and decay into its sub-directory
    def SaveCrossSectionTables(self, fill_tables_at_exit=True):
        if not fill_tables_at_exit:
            print(
                "WARNING: Saving tables without filling PyDarkNewsCrossSection interpolation tables. Future updates to DarkNews can lead to inconsistent behavior if new entries are ever added to this table"
            )
        for cross_section in self.cross_sections:
            if fill_tables_at_exit:
                print("Filling cross section table at %s" % cross_section.table_dir)
                num = cross_section.FillInterpolationTables()
                print("Added %d points" % num)
            cross_section.save_to_table(cross_section.table_dir)
            with open(os.path.join(cross_section.table_dir, "xs_object.pkl"),"wb") as f:
                pickle.dump(cross_section,f)
        for decay in self.decays:
            with open(os.path.join(decay.table_dir,"dec_object.pkl"),"wb") as f:
                pickle.dump(decay,f)

    # Fills every cross section table up to Emax (by default the highest
    # energy each table holds)
    def FillCrossSectionTables(self, Emax=None):
        for cross_section in self.cross_sections:
            print("Filling cross section table at %s" % cross_section.table_dir)
            num = cross_section.FillInterpolationTables(Emax=Emax)
            print("Added %d points" % num)

    # Adds a row at energy E to every cross section table that does not hold it
    def FillCrossSectionTablesAtEnergy(self, E):
        for cross_section in self.cross_sections:
            E_existing_total = np.unique(cross_section.total_cross_section_table[:, 0])
            E_existing_diff = np.unique(cross_section.differential_cross_section_table[:, 0])
            total = (E not in E_existing_total)
            diff = (E not in E_existing_diff)
            print("Filling E = %2.2f GeV for cross section table(s) at %s" %(E,cross_section.table_dir))
            num = cross_section.FillTableAtEnergy(E,total=total,diff=diff)
            print("Added %d points" % num)

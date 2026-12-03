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

cross_section_kwarg_keys = ["tolerance",
                            "interp_tolerance",
                            "always_interpolate"]

# Class containing all upscattering and decay modes available in DarkNews
class PyDarkNewsInteractionCollection:
    def __init__(
        self,
        table_dir=None,
        param_file=None,
        use_pickles=True,
        projectile_type=None,
        signed_hnl=True,
        **kwargs,
    ):
        # Defines a series of upscattering and decay objects
        # Each derive from the respective SIREN classes
        # projectile_type: the neutrino that upscatters, which fixes the
        # helicity of the heavy neutrinos that decay (assign_helicity_cases)

        # Separate kwargs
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

        # Make the table directory where will we store cross section integrators
        table_dir_exists = False
        if os.path.exists(self.table_dir):
            # print("Directory '%s' already exists"%self.table_dir)
            table_dir_exists = True
        else:
            try:
                os.makedirs(self.table_dir, exist_ok=False)
            except OSError as error:
                print("Directory '%s' cannot be created" % self.table_dir)
                exit(0)

        if table_dir_exists:
            # Ensure that the model requested matches the model file already in the dictionary
            if param_file is not None:
                # ensure the param filename already exists
                param_filename = ntpath.basename(param_file)  # should be OS-independent
                assert os.path.isfile(os.path.join(self.table_dir, param_filename))
            # Make sure the model arguments agree
            with open(
                os.path.join(self.table_dir, "model_parameters.json"),
            ) as f:
                _model_args_dict = json.load(f)
                assert self.models.model_args_dict == _model_args_dict
        else:
            # Write a file to the directory containing infomration on the parameters used to create the model
            if param_file is not None:
                # Copy the param_file to the folder
                command = "scp " + param_file + " " + self.table_dir
                os.system(command)
            # Dump the model arguments
            with open(os.path.join(self.table_dir, "model_parameters.json"), "w") as f:
                json.dump(self.models.model_args_dict, f)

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

        # One decay per decay case, pickled in its own sub-directory
        self.decays = []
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
            self.decays.append(decay)
        # A parent decays through the decay case of its own helicity
        assign_helicity_cases(self.decays, projectile_type, signed_hnl=signed_hnl)

    # Save numpy arrays for total and differential cross sections
    # also pickles cross section/decay objects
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

    # Fill every cross section table
    def FillCrossSectionTables(self, Emax=None):
        for cross_section in self.cross_sections:
            print("Filling cross section table at %s" % cross_section.table_dir)
            num = cross_section.FillInterpolationTables(Emax=Emax)
            print("Added %d points" % num)

    # Fill every cross section table
    def FillCrossSectionTablesAtEnergy(self, E):
        for cross_section in self.cross_sections:
            E_existing_total = np.unique(cross_section.total_cross_section_table[:, 0])
            E_existing_diff = np.unique(cross_section.differential_cross_section_table[:, 0])
            total = (E not in E_existing_total)
            diff = (E not in E_existing_diff)
            print("Filling E = %2.2f GeV for cross section table(s) at %s" %(E,cross_section.table_dir))
            num = cross_section.FillTableAtEnergy(E,total=total,diff=diff)
            print("Added %d points" % num)

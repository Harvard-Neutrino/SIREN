"""A record or a saved object is used only by the model that made it.

Records: the upscattered fermion's stored mass says which model made the event, and
the stored Q2 is the one the sampler drew. For keV fermions at GeV energies the
four-momenta carry neither: two masses differ by less in m^2 than the momenta round,
and Q2 near its lower limit is below the rounding of E1 E3.

Saved objects: a pickled cross section or decay, and a saved decay integral, are
reused only for a process with the same DarkNews parameters, and a pickle only if it
was saved with the installed DarkNews. A pickle that this DarkNews cannot read is not used.
"""

import math
import os
import pickle
import warnings

import numpy as np
import pytest

siren = pytest.importorskip("siren")
dn = pytest.importorskip("DarkNews", minversion=siren.DARKNEWS_REQUIRED)

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

ENERGY = 3.0  # GeV, neutrino energy of the sampled upscatterings


def _load_processes():
    """The DarkNewsTables loader (processes.py); skips if it does not load."""
    try:
        return _util.import_resource("processes", "DarkNewsTables")
    except (ImportError, OSError, RuntimeError) as exc:
        pytest.skip(f"could not load DarkNewsTables: {exc}")


def _upscattering(loader, m4):
    """Coherent nu_mu Ar40 -> N4 Ar40 through a transition magnetic moment, helicity flipping, for
    an N4 of m4 GeV. Photon exchange puts most events at small Q2."""
    model = dn.model.GenericHNLModel(m4=m4, mu_tr_mu4=1e-6, HNLtype="dirac")
    case = dn.processes.UpscatteringProcess(
        nu_projectile=dn.pdg.numu, nu_upscattered=model.neutrino4,
        nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"),
        scattering_regime="coherent", helicity="flipping", TheoryModel=model)
    return loader.PyDarkNewsCrossSection(case, always_interpolate=False)


def _sampled_upscattering(xs, seed):
    """One event of xs at ENERGY from the native sampler, as a finalized record."""
    record = siren.dataclasses.InteractionRecord()
    record.signature = xs.GetPossibleSignatures()[0]
    record.primary_momentum = [ENERGY, 0.0, 0.0, ENERGY]
    record.primary_helicity = -0.5
    record.target_mass = xs.TargetMass(record.signature.target_type)
    sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
    xs.SampleFinalState(sampled, siren.utilities.SIREN_random(seed))
    sampled.finalize(record)
    return record


# ------------------------------------------- upscattering records
def test_keV_fermion_of_another_mass_has_zero_density():
    """A 3 keV fermion made at 3 GeV has positive density in its own model and zero in the 2 keV model.
    The two mass shells differ by 5e-12 GeV^2, less than the momenta round."""
    loader = _load_processes()
    made_by, other = _upscattering(loader, 3e-6), _upscattering(loader, 2e-6)
    for seed in range(1, 9):
        record = _sampled_upscattering(made_by, seed)
        assert record.secondary_masses[0] == 3e-6
        assert made_by.DifferentialCrossSection(record) > 0
        assert made_by.FinalStateProbability(record) > 0
        assert other.DifferentialCrossSection(record) == 0
        assert other.FinalStateProbability(record) == 0


@pytest.mark.parametrize("m4", [2e-6, 2e-5, 1e-3])
def test_forward_scatters_keep_their_density(m4):
    """Every sampled event has positive density in the model that made it, also where Q2 is below the
    rounding of the momenta (Q2min = 4e-21 GeV^2 for 20 keV at 3 GeV), and after the record is pickled."""
    xs = _upscattering(_load_processes(), m4)
    for seed in range(1, 65):
        record = _sampled_upscattering(xs, seed)
        Q2 = record.interaction_parameters["Q2"]
        assert xs.Q2Min(record) <= Q2 <= xs.Q2Max(record)
        density = xs.DifferentialCrossSection(record)
        assert density > 0
        assert density == xs.DifferentialCrossSection(
            record.signature.primary_type, record.signature.target_type, ENERGY, Q2)
        assert xs.DifferentialCrossSection(pickle.loads(pickle.dumps(record))) == density


def test_stored_q2_must_be_the_q2_of_the_momenta():
    """A stored Q2 that the momenta contradict gives density zero. A record with no stored Q2 is
    evaluated from its momenta where they resolve Q2, and refused where they do not."""
    xs = _upscattering(_load_processes(), 2e-5)
    records = [_sampled_upscattering(xs, seed) for seed in range(1, 65)]

    def q2_of_momenta(record):
        p1, p3 = np.array(record.primary_momentum), np.array(record.secondary_momenta[0])
        return 2 * (p1[0] * p3[0] - p1[1:] @ p3[1:]) - (p3[0] ** 2 - p3[1:] @ p3[1:])

    hard = max(records, key=q2_of_momenta)  # well resolved by the momenta
    density = xs.DifferentialCrossSection(hard)
    parameters = dict(hard.interaction_parameters)
    hard.interaction_parameters = {**parameters, "Q2": 2 * parameters["Q2"]}
    assert xs.DifferentialCrossSection(hard) == 0
    hard.interaction_parameters = {k: v for k, v in parameters.items() if k != "Q2"}
    assert xs.DifferentialCrossSection(hard) == pytest.approx(density, rel=1e-6)

    forward = min(records, key=q2_of_momenta)  # Q2 lost in the rounding of the momenta
    forward.interaction_parameters = {}
    with pytest.raises(ValueError, match="below the rounding"):
        xs.DifferentialCrossSection(forward)


# ------------------------------------------- decay records
def test_keV_parent_of_another_mass_has_zero_density():
    """N4 -> nu gamma of a 3 keV N4 with 3 GeV: zero density in the 2 keV model, by the stored parent mass."""
    module = _load_processes().DarkNewsDecay
    decays = []
    for m4 in (3e-6, 2e-6):
        model = dn.model.GenericHNLModel(m4=m4, mu_tr_mu4=6e-7, HNLtype="dirac")
        decay = module.PyDarkNewsDecay(dn.processes.FermionSinglePhotonDecay(
            nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, h_parent=-1, TheoryModel=model))
        module.assign_helicity_cases([decay], ParticleType.NuMu)
        decays.append(decay)
    made_by, other = decays
    record = siren.dataclasses.InteractionRecord()
    record.signature = made_by.GetPossibleSignatures()[0]
    record.primary_mass = 3e-6
    record.primary_momentum = [ENERGY, 0.0, 0.0, math.sqrt(ENERGY**2 - 3e-6**2)]
    record.primary_helicity = -0.5
    sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
    made_by.SampleFinalState(sampled, siren.utilities.SIREN_random(234))
    sampled.finalize(record)
    assert made_by.FinalStateProbability(record) > 0
    assert other.DifferentialDecayWidth(record) == 0
    assert other.FinalStateProbability(record) == 0


# ------------------------------------------- saved objects
MODEL = dict(m4=0.08, mzprime=0.02, Umu4=0.001602, Umu5=0.0033912, UD4=1.0, UD5=1.0, epsilon=0.01, gD=1.0,
             HNLtype="dirac", decay_product="e+e-", nuclear_targets=["Ar40"], nu_flavors=["nu_mu"])


def test_loader_does_not_reuse_the_saved_objects_of_another_model(tmp_path):
    """Decays saved for an N5 of 130 MeV, then requested for 180 MeV: the loader returns the decays of
    180 MeV, with the widths of new ones, from the pickles and from the saved integrals alike. Requested
    for 130 MeV again, it returns the saved decays."""
    from siren.DNModelContainer import ModelContainer
    loader = _load_processes()
    primary, secondary, ups_keys, dec_keys = siren.resources.load_processes(
        "DarkNewsTables", primary_type=ParticleType.NuMu, table_name=str(tmp_path), m5=0.13, **MODEL)
    # widths by parent helicity (model containers do not share keys)
    saved_widths = {decay.dec_case.h_parent: decay.HelicityStateWidth()
                    for kind in secondary for decay in secondary[kind]}
    loader.SaveDarkNewsProcesses(str(tmp_path), {}, {}, secondary, dec_keys)

    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no "another model" warning
        same = loader.load_decays(ModelContainer(m5=0.13, **MODEL), str(tmp_path), preferences=["pickle"])
    assert {decay.dec_case.h_parent: decay.HelicityStateWidth() for decay in same.values()} == saved_widths

    requested = ModelContainer(m5=0.18, **MODEL)
    new = loader.load_decays(requested, str(tmp_path), preferences=["normal"])
    for source in ("pickle", "table"):
        with pytest.warns(UserWarning, match="another model"):
            loaded = loader.load_decays(requested, str(tmp_path), preferences=[source])
        for key, decay in loaded.items():
            assert decay.dec_case is requested.dec_cases[key]
            assert decay.HelicityStateWidth() == pytest.approx(new[key].HelicityStateWidth(), rel=1e-3)
            assert decay.HelicityStateWidth() != pytest.approx(saved_widths[decay.dec_case.h_parent], rel=0.5)


def test_loader_does_not_reuse_the_pickled_cross_section_of_another_model(tmp_path):
    """The same for a pickled cross section: a 130 MeV N5 saved, a 180 MeV N5 requested."""
    from siren.DNModelContainer import ModelContainer
    loader = _load_processes()
    # the first upscattering case of each model: coherent nu_mu Ar40 -> N5 Ar40, helicity conserving
    saved_model, requested = ModelContainer(m5=0.13, **MODEL), ModelContainer(m5=0.18, **MODEL)
    saved_key, key = next(iter(saved_model.ups_cases)), next(iter(requested.ups_cases))
    assert (saved_model.ups_cases[saved_key].m_ups, requested.ups_cases[key].m_ups) == (0.13, 0.18)
    case_dir = tmp_path / "case"
    case_dir.mkdir()
    with open(case_dir / "xs_object.pkl", "wb") as f:
        pickle.dump(loader.PyDarkNewsCrossSection(saved_model.ups_cases[saved_key]), f)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        same = loader.load_cross_section_from_pickle(saved_model, saved_key, str(case_dir))
    assert same.ups_case.m_ups == 0.13
    with pytest.warns(UserWarning, match="another model"):
        loaded = loader.load_cross_section_from_pickle(requested, key, str(case_dir))
    assert loaded.ups_case is requested.ups_cases[key]


def test_loader_does_not_read_a_pickle_of_another_darknews(tmp_path):
    """A cross section pickled with DarkNews 1.0 holds its nucleon form factors as functions that
    DarkNews 1.1 removed (nuclear_tools.nucleon_F1_NC). Such a pickle is not read; the object is
    built for the requested model."""
    from siren.DNModelContainer import ModelContainer
    loader = _load_processes()
    requested = ModelContainer(m5=0.13, **MODEL)
    key = next(iter(requested.ups_cases))
    case_dir = tmp_path / "case"
    case_dir.mkdir()
    # the pickle opcodes of a reference to that function
    (case_dir / "xs_object.pkl").write_bytes(b"cDarkNews.nuclear_tools\nnucleon_F1_NC\n.")
    with pytest.warns(UserWarning, match="cannot be read"):
        loaded = loader.load_cross_section_from_pickle(requested, key, str(case_dir))
    assert loaded.ups_case is requested.ups_cases[key]


def _pickled_objects(loader):
    """A cross section and a decay of MODEL with an N5 of 130 MeV, each with its DarkNews case."""
    from siren.DNModelContainer import ModelContainer
    model = ModelContainer(m5=0.13, **MODEL)
    ups_case, dec_case = next(iter(model.ups_cases.values())), next(iter(model.dec_cases.values()))
    return [(loader.PyDarkNewsCrossSection(ups_case), ups_case), (loader.PyDarkNewsDecay(dec_case), dec_case)]


@pytest.mark.parametrize("saved_version", ["1.0.1", None], ids=["other version", "no version"])
def test_loader_does_not_reuse_a_pickle_of_another_darknews_version(tmp_path, saved_version):
    """A pickled cross section or decay records the DarkNews version it was saved with. A pickle of
    another version, or one that records none (saved by an earlier SIREN), is not used."""
    loader = _load_processes()
    for obj, case in _pickled_objects(loader):
        if saved_version is None:
            del obj.darknews_version
        else:
            obj.darknews_version = saved_version
        pickle_file = tmp_path / "object.pkl"
        pickle_file.write_bytes(pickle.dumps(obj))
        message = ("records no DarkNews version" if saved_version is None
                   else f"saved with DarkNews {saved_version}; DarkNews {dn.__version__} is installed")
        with pytest.warns(UserWarning, match=message):
            assert loader.saved_model.load_pickled(str(pickle_file), case) is None


def test_loader_reuses_a_pickle_of_the_installed_darknews(tmp_path):
    loader = _load_processes()
    for obj, case in _pickled_objects(loader):
        pickle_file = tmp_path / "object.pkl"
        pickle_file.write_bytes(pickle.dumps(obj))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            loaded = loader.saved_model.load_pickled(str(pickle_file), case)
        assert loaded is not None and loaded.darknews_version == dn.__version__


@pytest.mark.parametrize("kept", [0.0, 0.5], ids=["empty", "half"])
def test_loader_rebuilds_a_truncated_pickle(tmp_path, kept):
    """A pickle cut short (a run stopped while writing it) is not read. Pickle raises EOFError for an
    empty file and UnpicklingError for one cut inside its data."""
    loader = _load_processes()
    for obj, case in _pickled_objects(loader):
        pickle_file = tmp_path / "object.pkl"
        saved = pickle.dumps(obj)
        pickle_file.write_bytes(saved[: int(kept * len(saved))])
        with pytest.warns(UserWarning, match="cannot be read"):
            assert loader.saved_model.load_pickled(str(pickle_file), case) is None

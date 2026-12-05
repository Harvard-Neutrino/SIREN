"""Flagship BSM closure: a DarkNews dipole-portal sample written to HepMC3, read
back, and reweighted -- the event weights must survive the HepMC3 round trip.

This exercises the reweighting-critical surfaces (interaction_parameters map,
helicities, momenta, geometry) for a real BSM model, plus the G.R.11 BSM
particle-number declaration (N4 = 5914 from a neutrino beam, N4Bar = -5914 from
an antineutrino beam).

Requires the DarkNews package and its cross-section tables, so it SKIPS cleanly
when DarkNews is unavailable or its tables/model fail to load (OSError or
RuntimeError) in this environment. Any other failure -- including during
injector/weighter construction or event generation -- is a real test failure.
It is modeled on resources/examples/example2/DipolePortal_CCM.py.
"""
import os
import tempfile

import pytest

siren = pytest.importorskip("siren")
pytest.importorskip("DarkNews")


def _load_darknews_resources(model_kwargs, primary_type, experiment="CCM"):
    """Return (detector_model, primary_processes, secondary_processes) for the
    CCM dipole model with the beam neutrino primary_type.

    This is the legitimately-optional part: it needs the DarkNews cross
    section/decay tables, which may require network access or a data cache
    this environment does not have. Only OSError/RuntimeError from table
    lookup or model construction are treated as an unavailable-dependency
    skip; anything else (e.g. a SIREN-side regression) propagates.
    """
    from siren import utilities
    from siren._util import get_processes_model_path

    detector_model = utilities.load_detector(experiment)
    table_name = f"DarkNewsTables-v{siren.utilities.darknews_version()}/"
    table_name += "Dipole_M%2.2e_mu%2.2e" % (model_kwargs["m4"], model_kwargs["mu_tr_mu4"])
    table_dir = os.path.join(get_processes_model_path("DarkNewsTables"), table_name)
    os.makedirs(table_dir, exist_ok=True)

    primary_processes, secondary_processes, _, _ = utilities.load_processes(
        "DarkNewsTables", primary_type=primary_type,
        detector_model=detector_model, table_name=table_name, **model_kwargs)

    return detector_model, primary_processes, secondary_processes


def _build_darknews_ccm(primary_type, events_to_inject=2):
    """Return (events, gen_times, weighter) for a tiny CCM dipole run with the
    given beam neutrino.

    Only DarkNews resource loading (tables/model) is skip-eligible; injector
    and weighter construction and event generation are expected to succeed and
    raise on failure like any other SIREN code path.
    """
    import numpy as np
    from siren._util import GenerateEvents

    # nu_flavors is the beam's, so that an antineutrino beam makes the N4Bar
    model_kwargs = {
        "m4": 0.0235, "mu_tr_mu4": 6e-7, "UD4": 0, "Umu4": 0, "epsilon": 0.0,
        "gD": 0.0, "decay_product": "photon", "noHC": True, "HNLtype": "dirac",
        "nu_flavors": ["nu_mu" if int(primary_type) > 0 else "nu_mu_bar"],
    }
    experiment = "CCM"

    try:
        detector_model, primary_processes, secondary_processes = (
            _load_darknews_resources(model_kwargs, primary_type, experiment))
    except (OSError, RuntimeError) as exc:
        pytest.skip(f"DarkNews tables/model unavailable: {exc}")

    mass_ddist = siren.distributions.PrimaryMass(0)
    edist = siren.distributions.Monoenergetic(0.02965)
    opening_angle = np.arctan(5 / 23.0)
    lower_target_origin = siren.math.Vector3D(0, 0, -0.241)
    detector_origin = siren.math.Vector3D(23, 0, -0.65)
    lower_dir = detector_origin - lower_target_origin
    lower_dir.normalize()
    lower_inj_ddist = siren.distributions.Cone(lower_dir, opening_angle)
    phys_ddist = siren.distributions.IsotropicDirection()
    max_dist = 25
    lower_pos_dist = siren.distributions.PointSourcePositionDistribution(
        lower_target_origin - detector_origin, max_dist)

    primary_injection_distributions = [mass_ddist, edist, lower_inj_ddist, lower_pos_dist]
    primary_physical_distributions = [edist, phys_ddist]

    fiducial_volume = siren.utilities.get_fiducial_volume(experiment)
    secondary_injection_distributions = {
        st: [siren.distributions.SecondaryBoundedVertexDistribution(fiducial_volume, max_dist)]
        for st in secondary_processes.keys()
    }

    injector = siren.injection.Injector()
    injector.number_of_events = events_to_inject
    injector.detector_model = detector_model
    injector.primary_type = primary_type
    injector.primary_interactions = primary_processes[primary_type]
    injector.primary_injection_distributions = primary_injection_distributions
    injector.secondary_interactions = secondary_processes
    injector.secondary_injection_distributions = secondary_injection_distributions
    # Decay the HNL (the only parent with an entry in secondary_processes); every
    # other secondary ends its branch of the tree
    injector.stopping_condition = (
        lambda tree, datum, i: datum.record.signature.secondary_types[i] not in secondary_processes)

    events, gen_times = GenerateEvents(injector)

    weighter = siren.injection.Weighter()
    weighter.injectors = [injector]
    weighter.detector_model = detector_model
    weighter.primary_type = primary_type
    weighter.primary_interactions = primary_processes[primary_type]
    weighter.secondary_interactions = secondary_processes
    weighter.primary_physical_distributions = primary_physical_distributions
    weighter.secondary_physical_distributions = {}
    return events, gen_times, weighter


# A Dirac HNL made by a neutrino is N4 (5914); one made by an antineutrino is the
# antiparticle N4Bar (-5914).
@pytest.mark.parametrize("beam,hnl", [("NuMu", "N4"), ("NuMuBar", "N4Bar")])
def test_darknews_hepmc3_roundtrip_reweight(beam, hnl):
    from siren import hepmc3, _util
    ParticleType = siren.dataclasses.Particle.ParticleType
    hnl_type = getattr(ParticleType, hnl)
    events, gen_times, weighter = _build_darknews_ccm(getattr(ParticleType, beam), events_to_inject=2)

    if len(events) == 0:
        pytest.skip("no DarkNews events generated")

    def hnl_decays(trees):
        """The records of the HNL's decays in a list of interaction trees."""
        return [datum.record for tree in trees for datum in tree.tree
                if datum.record.signature.primary_type == hnl_type]

    assert hnl_decays(events), f"no {hnl} decay among the generated events"

    out = os.path.join(tempfile.mkdtemp(), "dn.hepmc3")
    try:
        hepmc3.SaveInteractionTreesAsHepMC3(events, out)
    except RuntimeError as exc:
        if "without HepMC3" in str(exc):
            pytest.skip("SIREN built without HepMC3 support")
        raise

    # BSM particle-number declaration (G.R.11): the HNL of this beam must be present.
    with open(out) as f:
        text = f.read()
    assert str(int(hnl_type)) in text

    loaded = _util.LoadEventsFromHepMC3(out)
    assert len(loaded) == len(events)

    # The HNL keeps its sign (its decays are found by it), its decay products and
    # its helicity through the file
    written, read = hnl_decays(events), hnl_decays(loaded)
    assert len(read) == len(written)
    for before, after in zip(written, read):
        assert after.signature.secondary_types == before.signature.secondary_types
        assert after.primary_helicity == before.primary_helicity

    # Reweighting closure: the weight recomputed from the round-tripped tree must
    # match the weight of the original in-memory event.
    for original, roundtripped in zip(events, loaded):
        w0 = weighter(original)
        w1 = weighter(roundtripped)
        assert w0 > 0
        assert abs(w1 - w0) / w0 < 1e-6

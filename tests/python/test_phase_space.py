"""Proposals, independent normalization, and archive continuation."""
import math
import pathlib
import pickle
import runpy

import pytest

import siren
from siren import dataclasses as dc, distributions as dist, injection as inj
from siren import interactions as xs, utilities
from siren.math import Vector3D

P = dc.Particle.ParticleType


def two_body_mixture(model):
    """Proposal for each two-body signature: 30% physical decay, 70% isotropic."""
    def propose(signature):
        if len(signature.secondary_types) != 2:
            return None
        return inj.MixtureProposal([
            inj.PhysicalDecayProposal(model, signature),
            inj.Isotropic2BodyProposal(),
        ], [0.3, 0.7])
    return propose


def test_mixture_properties_are_read_only_copies_and_weights_update_atomically():
    proposals = [inj.Isotropic2BodyProposal(), inj.Isotropic2BodyProposal()]
    mixture = inj.MixtureProposal(proposals, [1.0, 3.0])

    proposals_snapshot = mixture.proposals
    proposals_snapshot.pop()
    assert len(mixture.proposals) == 2
    weights_snapshot = mixture.weights
    weights_snapshot[0] = 99.0
    assert mixture.weights == [0.25, 0.75]
    with pytest.raises(AttributeError):
        mixture.proposals = proposals_snapshot
    with pytest.raises(AttributeError):
        mixture.weights = weights_snapshot

    with pytest.raises(utilities.ConfigurationError):
        mixture.SetWeights([1.0, -1.0])
    assert mixture.weights == [0.25, 0.75]
    mixture.SetWeights([3.0, 1.0])
    restored = pickle.loads(pickle.dumps(mixture))
    assert restored.weights == [0.75, 0.25]
    assert len(restored.proposals) == 2


def test_mixture_inside_mixture_samples_and_pickles():
    inner = inj.MixtureProposal([inj.Isotropic2BodyProposal()])
    outer = inj.MixtureProposal([inner])
    record = dc.InteractionRecord()
    record.signature.primary_type = P.N4
    record.signature.secondary_types = [P.Gamma, P.NuMu]
    record.primary_mass = 1.0
    record.primary_momentum = [1.0, 0.0, 0.0, 0.0]
    record.secondary_masses = [0.0, 0.0]
    record.secondary_momenta = [[0.0] * 4 for _ in range(2)]
    random = utilities.SIREN_random(7)

    assert outer.Convention() == inner.Convention()
    assert outer.MeasureDiagnostics() == []
    outer.Sample(random, None, record)
    assert outer.Density(None, record) == inner.Density(None, record)
    assert inj.ValidateMixtureDensities(outer, random, None, record, 1) == []

    restored = pickle.loads(pickle.dumps(outer))
    assert isinstance(restored.proposals[0], inj.MixtureProposal)
    assert restored.Density(None, record) == outer.Density(None, record)


def fixed_decay_setup(model, parent, mass, n, propose=None, energy=None, direction=None,
                      physical_model=None):
    """Fixed-vertex decays, defaulting to E = 2 * mass and the +z direction.

    propose(signature) returns the proposal for a signature, or None to sample
    the physical decay. The weighter uses physical_model, by default the model
    that generates.
    """
    detector = siren.detector.DetectorModel()
    collection = xs.InteractionCollection(parent, [model])
    process = inj.PrimaryInjectionProcess()
    process.primary_type = parent
    process.interactions = collection
    process.distributions = [
        dist.PrimaryMass(mass), dist.Monoenergetic(2.0 * mass if energy is None else energy),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)) if direction is None else direction,
        dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
    ]
    if propose is not None:
        for signature in model.GetPossibleSignaturesFromParent(parent):
            proposal = propose(signature)
            if proposal is not None:
                process.SetFinalStateProposal(signature, proposal)
    generator = inj._Injector(n, detector, process, utilities.SIREN_random(6217))
    physical = inj.PhysicalProcess()
    physical.primary_type = parent
    physical.interactions = (
        collection if physical_model is None
        else xs.InteractionCollection(parent, [physical_model]))
    physical.weighting_mode = inj.VertexWeightingMode.Fixed()
    physical.distributions = process.distributions
    weighter = inj._Weighter([generator], detector, physical)
    return generator, weighter


def decay_setup(n=256, mixture=True):
    model = xs.HNLDipoleDecay(1.0, 1e-6, xs.HNLDipoleDecay.ChiralNature.Dirac)
    propose = two_body_mixture(model) if mixture else None
    return fixed_decay_setup(model, P.N4, 1.0, n, propose)


def record_state(event):
    return [(r.signature, list(r.primary_momentum), list(r.secondary_momenta),
             list(r.secondary_masses), list(r.secondary_helicities),
             list(r.interaction_vertex), r.interaction_time)
            for r in (datum.record for datum in event.tree)]


def rest_cosine(record):
    gamma_index = list(record.signature.secondary_types).index(P.Gamma)
    energy, _, _, pz = record.secondary_momenta[gamma_index]
    # Parent is (2, 0, 0, sqrt(3)); inverse boost is independent of SIREN helpers.
    energy_rest = 2.0 * energy - math.sqrt(3.0) * pz
    pz_rest = 2.0 * pz - math.sqrt(3.0) * energy
    return pz_rest / energy_rest


def test_only_injection_processes_hold_proposals():
    # The physical density always comes from the interaction models.
    for process in (inj.PrimaryInjectionProcess(), inj.SecondaryInjectionProcess()):
        assert isinstance(process, inj.InjectionProcess)
        assert len(process.GetFinalStateProposals()) == 0
    assert not hasattr(inj.PhysicalProcess(), "SetFinalStateProposal")


def test_process_returns_the_proposal_set_for_a_signature():
    model = xs.HNLDipoleDecay(1.0, 1e-6, xs.HNLDipoleDecay.ChiralNature.Dirac)
    with_proposal, *without = model.GetPossibleSignaturesFromParent(P.N4)
    process = inj.PrimaryInjectionProcess()
    process.SetFinalStateProposal(with_proposal, inj.Isotropic2BodyProposal())

    assert process.HasFinalStateProposal(with_proposal)
    assert isinstance(
        process.GetFinalStateProposal(with_proposal), inj.Isotropic2BodyProposal)
    assert without
    for signature in without:
        assert not process.HasFinalStateProposal(signature)
        assert process.GetFinalStateProposal(signature) is None


def test_setting_no_proposal_removes_it_and_weights_from_the_model():
    generator, weighter = decay_setup(n=16)
    process = generator.GetPrimaryProcess()
    signatures = list(process.GetFinalStateProposals())
    assert signatures
    for signature in signatures:
        process.SetFinalStateProposal(signature, None)
        assert not process.HasFinalStateProposal(signature)
    assert len(process.GetFinalStateProposals()) == 0

    # Final states now come from the decay model, so each weight is 1 / N.
    events = [generator.GenerateEvent() for _ in range(16)]
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(1 / 16, rel=1e-12, abs=0)


def test_density_conversion_rejects_indices_outside_the_record():
    record = dc.InteractionRecord()
    record.primary_mass = 3.0
    record.primary_momentum = [3.0, 0.0, 0.0, 0.0]
    record.secondary_masses = [0.0, 0.0, 0.0]
    record.secondary_momenta = [[1.0, 1.0, 0.0, 0.0], [1.0, -0.5, 0.5, 0.0],
                                [1.0, -0.5, -0.5, 0.0]]
    good = dc.PhaseSpaceMeasure.Recursive2Body(0, 1, 2)
    for bad in (dc.PhaseSpaceMeasure.Recursive2Body(5, 1, 2),
                dc.PhaseSpaceMeasure.Recursive2Body(1, 1, 2)):
        with pytest.raises(utilities.MeasureCompatibilityError):
            inj.ConvertPhaseSpaceDensity(
                1.0, bad, good, dc.PhaseSpaceTopology.Decay3Body, record)


def test_lab_angle_measures_differ_by_daughter_in_equality_and_hash():
    first = dc.PhaseSpaceMeasure.SolidAngleLab(daughter=0)
    second = dc.PhaseSpaceMeasure.SolidAngleLab(daughter=1)
    assert second.daughter == 1
    assert first != second
    assert len({first, second, dc.PhaseSpaceMeasure.SolidAngleLab(0)}) == 2


def test_density_breakdown_gives_the_weighted_term_of_each_proposal():
    isotropic = inj.Isotropic2BodyProposal()
    mixture = inj.MixtureProposal([isotropic, inj.Isotropic2BodyProposal()], [1.0, 3.0])
    record = dc.InteractionRecord()
    record.signature.primary_type = P.N4
    record.signature.secondary_types = [P.Gamma, P.NuMu]
    record.primary_mass = 1.0
    record.primary_momentum = [1.0, 0.0, 0.0, 0.0]
    record.secondary_masses = [0.0, 0.0]
    record.secondary_momenta = [[0.0] * 4 for _ in range(2)]
    mixture.Sample(utilities.SIREN_random(7), None, record)

    density = isotropic.Density(None, record)
    terms = mixture.DensityBreakdown(None, record)
    assert density == pytest.approx(1.0 / (4.0 * math.pi))
    assert terms == pytest.approx([0.25 * density, 0.75 * density])
    assert sum(terms) == pytest.approx(mixture.Density(None, record))


def test_signature_probability_is_the_share_of_the_total_decay_width():
    # At a fixed vertex the interaction density of a decay signature is
    # proportional to its partial width.
    generator, _ = decay_setup(n=1, mixture=False)
    record = generator.GenerateEvent().tree[0].record
    detector = generator.GetDetectorModel()
    collection = generator.GetPrimaryProcess().interactions
    model = collection.GetDecays()[0]

    total_width = model.TotalDecayWidthAllFinalStates(record)
    shares = []
    for signature in model.GetPossibleSignaturesFromParent(P.N4):
        record.signature = signature
        share = inj.SignatureProbability(detector, collection, record)
        assert share == pytest.approx(model.TotalDecayWidth(record) / total_width)
        shares.append(share)
    assert len(shares) == 3
    assert sum(shares) == pytest.approx(1.0)


def test_decay_mixture_matches_analytic_angular_density():
    generator, weighter = decay_setup(n=4096)
    events = [generator.GenerateEvent() for _ in range(4096)]
    assert all(len(event.tree) == 1 for event in events)
    assert generator.InjectionAttempts() == 4096
    weights = []
    cosines = []
    for event in events:
        record = event.tree[0].record
        cosine = rest_cosine(record)
        alpha = -math.copysign(1.0, record.primary_helicity)
        physical = (1.0 + alpha * cosine) / (4.0 * math.pi)
        proposal = 0.3 * physical + 0.7 / (4.0 * math.pi)
        weight = weighter.EventWeight(event)
        assert weight == pytest.approx(physical / proposal / 4096, rel=2e-12, abs=0)
        breakdown = weighter.EventWeightWithBreakdown(event)
        assert breakdown.total == pytest.approx(weight, rel=2e-12, abs=0)
        for component in range(4):
            assert sum(p[component] for p in record.secondary_momenta) == pytest.approx(
                record.primary_momentum[component], rel=2e-12, abs=2e-14)
        weights.append(weight)
        cosines.append(alpha * cosine)
    # Integral of f is one; its first angular moment is 1/3.
    assert sum(weights) == pytest.approx(1.0, abs=0.035)
    assert sum(w * c for w, c in zip(weights, cosines)) == pytest.approx(1 / 3, abs=0.035)


def test_breakdown_lists_terms_units_and_proposal_conventions():
    # HNLDipoleDecay declares CosThetaRest and the isotropic proposal
    # SolidAngleRest, so the vertex is weighted per solid angle.
    generator, weighter = decay_setup(n=8)
    event = generator.GenerateEvent()
    record = event.tree[0].record
    breakdown = weighter.EventWeightWithBreakdown(event)
    vertex = breakdown.vertices[0]
    assert vertex.weighting_convention.measure == dc.PhaseSpaceMeasure.SolidAngleRest()
    # A fixed vertex computes neither transport factor: they are unset, not one.
    assert vertex.interaction_prob is None and vertex.position_prob is None
    # generation and physical are the products of their evaluated terms.
    for total, terms in [(vertex.generation, vertex.generation_terms),
                         (vertex.physical, vertex.physical_terms)]:
        assert total == pytest.approx(math.prod(t.value for t in terms if t.value is not None))
    assert vertex.generation_terms[0].unit == 'per dOmega_rest [sr^-1]'

    proposals = generator.GetPrimaryProcess().GetFinalStateProposal(record.signature).proposals
    physical, isotropic = vertex.proposal_densities
    assert [physical.mixture_weight, isotropic.mixture_weight] == pytest.approx([0.3, 0.7])
    assert physical.convention.measure == dc.PhaseSpaceMeasure.CosThetaRest()
    assert physical.density == proposals[0].Density(generator.GetDetectorModel(), record)
    assert physical.density_in_weighting == pytest.approx(physical.density / (2.0 * math.pi))
    assert isotropic.density == isotropic.density_in_weighting == pytest.approx(1.0 / (4.0 * math.pi))
    assert vertex.generation == pytest.approx(sum(
        p.mixture_weight * p.density_in_weighting for p in vertex.proposal_densities))

    text = str(breakdown)
    for expected in ['per dcos(theta_rest) [1]', 'per dOmega_rest [sr^-1]', 'not evaluated']:
        assert expected in text


@pytest.mark.parametrize('make_model, parent, mass', [
    (lambda: xs.HNLDecay(1.0, 1e-3, xs.HNLDecay.ChiralNature.Majorana), P.N4, 1.0),
    (lambda: xs.HNLDipoleDecay(1.0, 1e-6, xs.HNLDipoleDecay.ChiralNature.Majorana), P.N4, 1.0),
    (lambda: xs.ElectroweakDecay({P.WPlus}), P.WPlus, 80.379),
], ids=['HNLDecay', 'HNLDipoleDecay', 'ElectroweakDecay'])
def test_declared_cos_theta_densities_match_isotropic_proposal(make_model, parent, mass):
    # These decays are isotropic. With their declared per-cos(theta) measure the
    # physical density equals the isotropic proposal, so every weight is 1/n;
    # reading the density as per solid angle would give about 2.4/n.
    model = make_model()
    n = 64
    generator, weighter = fixed_decay_setup(model, parent, mass, n, two_body_mixture(model))
    events = [generator.GenerateEvent() for _ in range(n)]
    assert all(len(event.tree) == 1 for event in events)
    assert any(len(event.tree[0].record.secondary_momenta) == 2 for event in events)
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(1 / n, rel=1e-12, abs=0)


def test_pooled_injectors_skip_volumes_that_cannot_produce_the_event():
    # Two injectors fill disjoint spheres, and the physical process has no
    # position density. Each event then weighs its own sphere's volume per
    # attempt, the other injector contributes nothing, and the pooled weights
    # add up to the combined volume.
    model = xs.HNLDipoleDecay(1.0, 1e-6, xs.HNLDipoleDecay.ChiralNature.Majorana)
    collection = xs.InteractionCollection(P.N4, [model])
    detector = siren.detector.DetectorModel()
    shared = [
        dist.PrimaryMass(1.0), dist.Monoenergetic(2.0),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
    ]
    n = 32
    generators = []
    volume = 0.0
    for center, radius, seed in [(-5.0, 1.0, 11), (5.0, 2.0, 12)]:
        sphere = siren.geometry.Sphere(
            siren.geometry.Placement(Vector3D(center, 0, 0)), radius, 0.0)
        process = inj.PrimaryInjectionProcess()
        process.primary_type = P.N4
        process.interactions = collection
        process.distributions = shared + [dist.SphereVolumePositionDistribution(sphere)]
        generators.append(inj._Injector(n, detector, process, utilities.SIREN_random(seed)))
        volume += 4.0 / 3.0 * math.pi * radius**3
    physical = inj.PhysicalProcess()
    physical.primary_type = P.N4
    physical.interactions = collection
    physical.weighting_mode = inj.VertexWeightingMode.Fixed()
    physical.distributions = shared
    weighter = inj._Weighter(generators, detector, physical)
    events = [generator.GenerateEvent() for generator in generators for _ in range(n)]
    assert all(len(event.tree) == 1 for event in events)
    total = sum(weighter.EventWeight(event) for event in events)
    assert total == pytest.approx(volume, rel=1e-12, abs=0)


def test_pooled_fixed_vertex_injector_without_candidate_adds_nothing():
    # The second injector has a decay model with zero coupling. No candidate
    # exists at any vertex, so each of its attempts fails and it cannot
    # produce an event. Pooling it must leave every weight unchanged.
    detector = siren.detector.DetectorModel()
    distributions = [
        dist.PrimaryMass(1.0), dist.Monoenergetic(2.0),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
    ]
    n = 32

    def fixed_vertex_injector(coupling, seed):
        model = xs.HNLDipoleDecay(1.0, coupling, xs.HNLDipoleDecay.ChiralNature.Dirac)
        process = inj.PrimaryInjectionProcess()
        process.primary_type = P.N4
        process.interactions = xs.InteractionCollection(P.N4, [model])
        process.distributions = distributions
        for signature in model.GetPossibleSignaturesFromParent(P.N4):
            process.SetFinalStateProposal(signature, inj.Isotropic2BodyProposal())
        return model, inj._Injector(n, detector, process, utilities.SIREN_random(seed))

    model, working = fixed_vertex_injector(1e-6, 31)
    _, without_candidate = fixed_vertex_injector(0.0, 32)
    events = [working.GenerateEvent() for _ in range(n)]
    assert all(len(event.tree) == 1 for event in events)
    assert all(len(without_candidate.GenerateEvent().tree) == 0 for _ in range(n))

    physical = inj.PhysicalProcess()
    physical.primary_type = P.N4
    physical.interactions = xs.InteractionCollection(P.N4, [model])
    physical.weighting_mode = inj.VertexWeightingMode.Fixed()
    physical.distributions = distributions
    alone = inj._Weighter([working], detector, physical)
    pooled = inj._Weighter([working, without_candidate], detector, physical)
    for event in events:
        assert pooled.EventWeight(event) == pytest.approx(
            alone.EventWeight(event), rel=1e-12, abs=0)


def test_fixed_vertex_event_without_physical_candidate_has_zero_weight():
    # The events are generated with a nonzero dipole coupling. The physical
    # model has zero coupling, so no candidate exists at the vertex and the
    # event cannot occur. Its weight must be zero, also at a fixed vertex.
    dirac = xs.HNLDipoleDecay.ChiralNature.Dirac
    n = 8
    generator, weighter = fixed_decay_setup(
        xs.HNLDipoleDecay(1.0, 1e-6, dirac), P.N4, 1.0, n,
        propose=lambda signature: inj.Isotropic2BodyProposal(),
        physical_model=xs.HNLDipoleDecay(1.0, 0.0, dirac))
    for _ in range(n):
        event = generator.GenerateEvent()
        assert len(event.tree) == 1
        assert weighter.EventWeight(event) == 0.0


def test_decay_archive_and_pickle_continue_rng_and_weights(tmp_path):
    generator, weighter = decay_setup()
    for _ in range(7):
        generator.GenerateEvent()
    archive = str(tmp_path / 'decay.injector')
    generator.SaveInjector(archive)
    restored = inj._Injector(256, archive, utilities.SIREN_random(999))
    pickled = pickle.loads(pickle.dumps(generator))
    weight_archive = str(tmp_path / 'decay')
    weighter.SaveWeighter(weight_archive)
    restored_weighter = inj._Weighter([], weight_archive)
    for _ in range(12):
        original = generator.GenerateEvent()
        loaded = restored.GenerateEvent()
        copied = pickled.GenerateEvent()
        assert record_state(original) == record_state(loaded) == record_state(copied)
    assert restored.InjectionAttempts() == generator.InjectionAttempts() == 19
    # The archived weighter owns its own injector snapshot (seven attempts).
    event = restored.GenerateEvent()
    archived_weight = restored_weighter.EventWeight(event)
    expected_snapshot_weight = weighter.EventWeight(event) * 19 / 7
    assert archived_weight == pytest.approx(expected_snapshot_weight, rel=3e-12, abs=0)


def test_archive_example_runs_and_closes(tmp_path, monkeypatch):
    # The example writes its archives to the working directory.
    example = (pathlib.Path(__file__).parents[2]
               / 'resources' / 'examples' / 'phase_space_archive.py')
    monkeypatch.chdir(tmp_path)
    result = runpy.run_path(str(example))
    n = result['N_EVENTS']
    assert all(len(event.tree) == 1 for event in result['events'])
    # The weights estimate one decay per parent. With the 0.3 / 0.7 mixture
    # the standard deviation of the sum is 0.42 / sqrt(n).
    assert sum(result['weights']) == pytest.approx(1.0, abs=4 * 0.42 / math.sqrt(n))
    assert (tmp_path / 'decay.injector').exists()
    assert (tmp_path / 'decay.siren_weighter').exists()
    assert result['restored_injector'].InjectionAttempts() == n
    assert result['restored_weight'] == result['weights'][0]


def test_failed_load_preserves_live_configuration(tmp_path):
    generator, _ = decay_setup()
    twin = pickle.loads(pickle.dumps(generator))
    broken = tmp_path / 'broken.injector'
    broken.write_bytes(b'not an archive')
    with pytest.raises(RuntimeError, match='archive'):
        generator.LoadInjector(str(broken))
    assert record_state(generator.GenerateEvent()) == record_state(twin.GenerateEvent())


def test_failed_weighter_load_keeps_live_weighter(tmp_path):
    # The saved injector gains a secondary process that the saved physical
    # processes do not cover, so the archive reads but cannot be initialized.
    source_generator, source_weighter = decay_setup()
    secondary = inj.SecondaryInjectionProcess()
    secondary.secondary_type = P.Gamma
    secondary.interactions = xs.InteractionCollection(P.Gamma, [])
    secondary.distributions = [dist.SecondaryPhysicalVertexDistribution()]
    source_generator.AddSecondaryProcess(secondary)
    archive = str(tmp_path / 'mismatched')
    source_weighter.SaveWeighter(archive)

    generator, weighter = decay_setup()
    events = [generator.GenerateEvent() for _ in range(4)]
    before = [weighter.EventWeight(event) for event in events]
    with pytest.raises(RuntimeError, match='weighter archive'):
        weighter.LoadWeighter(archive)
    assert [weighter.EventWeight(event) for event in events] == before


def test_archive_rejects_live_stopping_callback(tmp_path):
    generator, _ = decay_setup()
    generator.SetStoppingCondition(lambda *_: True)
    archive = tmp_path / 'existing.injector'
    archive.write_bytes(b'preserve me')
    with pytest.raises(RuntimeError, match='stopping-condition'):
        generator.SaveInjector(str(archive))
    assert archive.read_bytes() == b'preserve me'
    with pytest.raises(RuntimeError, match='stopping-condition'):
        pickle.dumps(generator)


def test_scattering_proposal_roundtrip_keeps_total_rate(tmp_path):
    from test_trivial_cross_section import (
        detector_model, _constant_cross_section, _make_injector, _physical_process)
    detector = detector_model.__wrapped__()
    model = _constant_cross_section()
    generator, distributions = _make_injector(detector, model, n_inject=64)
    process = generator.GetPrimaryProcess()
    for signature in model.GetPossibleSignaturesFromParents(P.NuMu, P.Nucleon):
        process.SetFinalStateProposal(signature, inj.MixtureProposal([
            inj.PhysicalCrossSectionProposal(model, signature),
            inj.PhysicalCrossSectionProposal(model, signature)], [0.2, 0.8]))
    weighter = inj._Weighter([generator], detector, _physical_process(model, distributions))
    archive = str(tmp_path / 'scatter.injector')
    generator.SaveInjector(archive)
    loaded = inj._Injector(64, archive, utilities.SIREN_random(0))
    events = [generator.GenerateEvent() for _ in range(64)]
    for event in events:
        assert record_state(event) == record_state(loaded.GenerateEvent())
    position = siren.detector.DetectorPosition(Vector3D(*events[0].tree[0].record.interaction_vertex))
    density = detector.GetParticleDensity(position, P.Nucleon)
    # A 25 m uniform thin target: convert path length to cm explicitly.
    probability = -math.expm1(-density * 25.0 * 100.0 * 1e-38)
    assert sum(weighter.EventWeight(event) for event in events) == pytest.approx(
        probability, rel=2e-10, abs=0)


def test_isotropic_proposal_rejects_nonphysical_parent_and_preserves_record():
    record = dc.InteractionRecord()
    record.signature.secondary_types = [P.Gamma, P.NuMu]
    record.primary_mass = 1.0
    record.primary_momentum = [0.5, 0, 0, 0]
    record.secondary_masses = [0.0, 0.0]
    record.secondary_momenta = [[11, 12, 13, 14], [21, 22, 23, 24]]
    before = list(record.secondary_momenta)
    proposal = inj.Isotropic2BodyProposal()
    assert proposal.Density(None, record) == 0
    with pytest.raises(RuntimeError):
        proposal.Sample(utilities.SIREN_random(0), None, record)
    assert list(record.secondary_momenta) == before


@pytest.mark.parametrize("direction, moving_density", [
    (dist.FixedDirection(Vector3D(0, 0, 1)), 1.0),
    (dist.Cone(Vector3D(0, 0, 1), 0.2), 1 / (2 * math.pi * (1 - math.cos(0.2)))),
    (dist.IsotropicDirection(), 1 / (4 * math.pi)),
], ids=["fixed", "cone", "isotropic"])
def test_stationary_direction_is_marginalized(direction, moving_density):
    record = dc.InteractionRecord()
    record.primary_mass = 1.0
    record.primary_momentum = [1.0, 0.0, 0.0, 0.0]
    assert direction.GenerationProbability(None, None, record) == 1.0
    for energy in (0.0, 2.0, math.inf, math.nan):
        record.primary_momentum = [energy, 0.0, 0.0, 0.0]
        assert direction.GenerationProbability(None, None, record) == 0.0
    record.primary_momentum = [2.0, 0.0, 0.0, math.sqrt(3)]
    assert direction.GenerationProbability(None, None, record) == pytest.approx(moving_density)
    model = xs.HNLDecay(1.0, 1e-3, xs.HNLDecay.ChiralNature.Majorana)
    generator, weighter = fixed_decay_setup(
        model, P.N4, 1.0, 32, energy=1.0, direction=direction)
    events = [generator.GenerateEvent() for _ in range(32)]
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(1 / 32, rel=1e-12, abs=0)
        assert weighter.EventWeightWithBreakdown(event).total == weighter.EventWeight(event)
    for physical_direction in (dist.IsotropicDirection(), None):
        physical = weighter.GetPrimaryPhysicalProcess()
        distributions = list(generator.GetPrimaryProcess().distributions)
        if physical_direction is None:
            del distributions[3]
        else:
            distributions[3] = physical_direction
        physical.distributions = distributions
        reweighter = inj._Weighter([generator], generator.GetDetectorModel(), physical)
        for event in events:
            assert reweighter.EventWeight(event) == pytest.approx(1 / 32, rel=1e-12, abs=0)


def test_cross_section_probability_is_a_deprecated_alias():
    model = xs.HNLDipoleDecay(1.0, 1e-6, xs.HNLDipoleDecay.ChiralNature.Majorana)
    generator, _ = fixed_decay_setup(model, P.N4, 1.0, 1)
    record = generator.GenerateEvent().tree[0].record
    detector = siren.detector.DetectorModel()
    collection = xs.InteractionCollection(P.N4, [model])
    new = inj.SignatureAndFinalStateProbability(detector, collection, record)
    with pytest.warns(DeprecationWarning, match='SignatureAndFinalStateProbability'):
        old = inj.CrossSectionProbability(detector, collection, record)
    assert old == new > 0

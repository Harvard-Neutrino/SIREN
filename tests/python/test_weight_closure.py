"""Sums of event weights compared with closed-form interaction probabilities.

Each test injects from a point source in a uniform argon sphere, weights the
events and compares the sum of the weights with a probability calculated here
from the cross section, the density and the path length alone. The sum runs
over the events of a run and is normalized by its attempts, so it estimates
the probability that one source particle produces the event.
"""
import math

import pytest

siren = pytest.importorskip("siren")

from siren import dataclasses as dc, distributions as dist, injection as inj
from siren import interactions as xs, utilities
from siren.math import Vector3D

NuMu = dc.Particle.ParticleType.NuMu
N4 = dc.Particle.ParticleType.N4
Nucleon = dc.Particle.ParticleType.Nucleon

ARGON_DENSITY = 1.4               # g / cm^3
AVOGADRO = 6.02214076e23          # 1 / mol
ARGON40_MOLAR_MASS = 39.9623831   # g / mol
# Nucleons per cm^3 in the argon sphere.
NUCLEON_DENSITY = ARGON_DENSITY * AVOGADRO * 40 / ARGON40_MOLAR_MASS
HBARC = 1.973269804e-16           # GeV m

ORIGIN = Vector3D(0, 0, 0)


def cross_section_for_unit_depth(length):
    """Cross section per nucleon (cm^2) with interaction depth 1 over length (m)."""
    return 1.0 / (NUCLEON_DENSITY * length * 100.0)


@pytest.fixture(scope="module")
def detector():
    # Uniform argon sphere of radius 100 m, centred on the source.
    model = siren.detector.DetectorModel()
    materials = model.Materials
    materials.AddMaterial("ARGON", {1000180400: 1.0})
    model.Materials = materials
    sector = siren.detector.DetectorSector()
    sector.name = "argon"
    sector.level = 0
    sector.material_id = materials.GetMaterialId("ARGON")
    sector.geo = siren.geometry.Sphere(siren.geometry.Placement(ORIGIN), 100.0, 0.0)
    sector.density = siren.detector.ConstantDensityDistribution(ARGON_DENSITY)
    model.AddSector(sector)
    return model


def neutrino_source(injection_sigma, path_length):
    """Injection process: 1 GeV muon neutrinos, isotropic, from the origin.

    The vertex is placed within path_length (m) of the origin.
    """
    process = inj.PrimaryInjectionProcess()
    process.primary_type = NuMu
    process.interactions = xs.InteractionCollection(
        NuMu, [xs.TrivialCrossSection(injection_sigma, [NuMu], [Nucleon])])
    process.distributions = [
        dist.PrimaryMass(0),
        dist.Monoenergetic(1.0),  # GeV
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.IsotropicDirection(),
        dist.PointSourcePositionDistribution(ORIGIN, path_length),
    ]
    return process


def physical_neutrino_process(source, physical_sigma):
    """Physical process that shares every distribution of source except the vertex."""
    physical = inj.PhysicalProcess()
    physical.primary_type = NuMu
    physical.interactions = xs.InteractionCollection(
        NuMu, [xs.TrivialCrossSection(physical_sigma, [NuMu], [Nucleon])])
    physical.distributions = [
        d for d in source.distributions
        if not isinstance(d, dist.VertexPositionDistribution)]
    return physical


def assert_sum_matches(weights, attempts, expected, systematic=2e-3):
    """Compare a weight sum with its expectation.

    The allowance is five standard deviations of the sum, estimated from the
    weights themselves, plus a relative term for the constants used here.
    Failed attempts enter the variance as weights of zero.
    """
    total = sum(weights)
    mean = total / attempts
    variance = sum(w * w for w in weights) / attempts - mean * mean
    statistical = 5.0 * math.sqrt(max(variance, 0.0) * attempts)
    assert abs(total - expected) <= statistical + systematic * expected


def test_single_scatter_matches_interaction_probability(detector):
    # Interaction depth 1 over 25 m. Injection and physical cross sections are
    # equal, so every event has the same weight P / attempts.
    attempts, path_length = 200, 25.0
    sigma = cross_section_for_unit_depth(path_length)
    source = neutrino_source(sigma, path_length)
    injector = inj._Injector(attempts, detector, source, utilities.SIREN_random(1))
    weighter = inj._Weighter([injector], detector, physical_neutrino_process(source, sigma))

    events = [injector.GenerateEvent() for _ in range(attempts)]
    assert all(len(event.tree) == 1 for event in events)
    weights = [weighter.EventWeight(event) for event in events]

    expected = 1.0 - math.exp(-1.0)
    assert max(weights) == pytest.approx(min(weights), rel=1e-9)
    assert sum(weights) == pytest.approx(expected, rel=2e-3)


def test_single_scatter_with_larger_physical_cross_section(detector):
    # The physical cross section is twice the injected one. The weights then
    # vary with the vertex position, and their sum estimates 1 - exp(-2).
    attempts, path_length = 4000, 25.0
    sigma = cross_section_for_unit_depth(path_length)
    source = neutrino_source(sigma, path_length)
    injector = inj._Injector(attempts, detector, source, utilities.SIREN_random(2))
    weighter = inj._Weighter(
        [injector], detector, physical_neutrino_process(source, 2.0 * sigma))

    events = [injector.GenerateEvent() for _ in range(attempts)]
    weights = [weighter.EventWeight(event) for event in events]

    assert max(weights) > 1.5 * min(weights)
    assert_sum_matches(weights, attempts, 1.0 - math.exp(-2.0))


def test_decay_in_flight_matches_decay_probability(detector):
    # A 1 GeV heavy neutral lepton with 2 GeV energy decays within 25 m of the
    # source. The decay length is beta * gamma * hbar c / width.
    attempts, path_length, mass, energy = 200, 25.0, 1.0, 2.0
    decay = xs.HNLDipoleDecay(mass, 1.3e-8, xs.HNLDipoleDecay.ChiralNature.Majorana)
    interactions = xs.InteractionCollection(N4, [decay])

    source = inj.PrimaryInjectionProcess()
    source.primary_type = N4
    source.interactions = interactions
    source.distributions = [
        dist.PrimaryMass(mass),
        dist.Monoenergetic(energy),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.PointSourcePositionDistribution(ORIGIN, path_length),
    ]
    physical = inj.PhysicalProcess()
    physical.primary_type = N4
    physical.interactions = interactions
    physical.distributions = source.distributions[:-1]

    injector = inj._Injector(attempts, detector, source, utilities.SIREN_random(3))
    weighter = inj._Weighter([injector], detector, physical)
    events = [injector.GenerateEvent() for _ in range(attempts)]
    assert all(len(event.tree) == 1 for event in events)
    weights = [weighter.EventWeight(event) for event in events]

    momentum = math.sqrt(energy**2 - mass**2)
    decay_length = momentum / mass * HBARC / decay.TotalDecayWidth(N4)  # m
    expected = 1.0 - math.exp(-path_length / decay_length)
    assert 0.1 < expected < 0.9
    # SIREN rounds hbar c to 197.3 MeV fm, which shifts the result by 1e-4.
    assert sum(weights) == pytest.approx(expected, rel=3e-4)


# Two scatters in sequence. The second must lie in a sphere that most rays
# miss, so most attempts fail and return an empty tree.
FIRST_PATH = 8.0          # m, first vertex within this distance of the source
FIDUCIAL_DISTANCE = 30.0  # m, centre of the fiducial sphere from the source
FIDUCIAL_RADIUS = 20.0    # m


@pytest.fixture(scope="module")
def double_scatter(detector):
    """Injector, weighter and one tree per attempt for the two-scatter chain."""
    attempts = 20000
    first_sigma = cross_section_for_unit_depth(FIRST_PATH)
    second_sigma = cross_section_for_unit_depth(2.0 * FIDUCIAL_RADIUS)
    fiducial = siren.geometry.Sphere(
        siren.geometry.Placement(Vector3D(FIDUCIAL_DISTANCE, 0, 0)), FIDUCIAL_RADIUS, 0.0)

    source = neutrino_source(first_sigma, FIRST_PATH)
    second_interactions = xs.InteractionCollection(
        NuMu, [xs.TrivialCrossSection(second_sigma, [NuMu], [Nucleon])])
    second_vertex = dist.SecondaryBoundedVertexDistribution(fiducial)
    second_injection = inj.SecondaryInjectionProcess()
    second_injection.primary_type = NuMu
    second_injection.interactions = second_interactions
    second_injection.distributions = [second_vertex]
    second_physical = inj.PhysicalProcess()
    second_physical.primary_type = NuMu
    second_physical.interactions = second_interactions
    second_physical.distributions = []

    injector = inj._Injector(
        attempts, detector, source, [second_injection], utilities.SIREN_random(4))
    # The outgoing neutrino of the second scatter is not followed.
    injector.SetStoppingCondition(lambda tree, datum, i: datum.depth(tree) >= 1)
    weighter = inj._Weighter(
        [injector], detector, physical_neutrino_process(source, first_sigma),
        [second_physical])
    trees = [injector.GenerateEvent() for _ in range(attempts)]
    return injector, weighter, trees, second_sigma


def test_double_scatter_with_failed_attempts(double_scatter):
    injector, weighter, trees, second_sigma = double_scatter
    attempts = len(trees)
    events = [tree for tree in trees if len(tree.tree) > 0]
    assert 0 < len(events) < attempts
    assert all(len(event.tree) == 2 for event in events)
    assert injector.InjectionAttempts() == attempts
    weights = [weighter.EventWeight(event) for event in events]

    # A ray at angle theta to the axis crosses the fiducial sphere along a
    # chord of length 2 sqrt(r^2 - d^2 sin^2 theta), or misses it. The second
    # scatter keeps the neutrino direction.
    # With the default weighting mode, the weight of the secondary includes
    # the attenuation exp(-k2 (s_in - x)) from its creation point x to the
    # sphere entry at s_in. Here k2 is the interaction density of the
    # secondary in 1/m. The first vertex has the density k1 exp(-k1 x) on
    # [0, L], with k1 = 1 / L. This density is not normalized on [0, L]: it
    # includes the probability 1 - exp(-1) that the primary interacts.
    # Integrated over x, the attenuation gives
    # exp(-k2 s_in) k1 (1 - exp(-(k1 - k2) L)) / (k1 - k2), for k1 != k2.
    k1 = 1.0 / FIRST_PATH                     # 1 / m
    k2 = NUCLEON_DENSITY * second_sigma * 100.0  # 1 / m
    first_vertex_factor = k1 * (1.0 - math.exp(-(k1 - k2) * FIRST_PATH)) / (k1 - k2)
    steps = 20000
    cos_min = math.sqrt(1.0 - (FIDUCIAL_RADIUS / FIDUCIAL_DISTANCE) ** 2)
    expected = 0.0  # averaged over all directions
    for i in range(steps):
        cos_theta = cos_min + (i + 0.5) * (1.0 - cos_min) / steps
        half_chord = math.sqrt(
            FIDUCIAL_RADIUS**2 - FIDUCIAL_DISTANCE**2 * (1.0 - cos_theta**2))  # m
        entry = FIDUCIAL_DISTANCE * cos_theta - half_chord  # m
        expected += (math.exp(-k2 * entry) * (1.0 - math.exp(-k2 * 2.0 * half_chord))
                     * (1.0 - cos_min) / steps / 2.0)
    expected *= first_vertex_factor

    assert_sum_matches(weights, attempts, expected)


def test_empty_tree_has_no_weight(double_scatter):
    injector, weighter, trees, _ = double_scatter
    failed = next(tree for tree in trees if len(tree.tree) == 0)
    with pytest.raises(utilities.WeightCalculationError, match="empty or failed event"):
        weighter.EventWeight(failed)


def test_failure_ledger_counts_each_failed_attempt(double_scatter):
    # Every failure here is a second scatter whose ray misses the fiducial
    # sphere, so the ledger has one entry, at depth 1 below a muon neutrino.
    injector, _, trees, _ = double_scatter
    failed = sum(1 for tree in trees if len(tree.tree) == 0)
    assert injector.FailedEvents() == failed
    entries = injector.GetFailureLedger().entries()
    assert list(entries) == [(1, int(NuMu), utilities.FailureReason.NoPathThroughVolume)]
    count, first_message = entries[(1, int(NuMu), utilities.FailureReason.NoPathThroughVolume)]
    assert count == failed
    assert "fiducial volume" in first_message
    # The last failed attempt keeps its first vertex.
    assert len(injector.GetLastFailedTree().tree) == 1


def test_save_events_skips_empty_trees(double_scatter, tmp_path):
    injector, weighter, trees, _ = double_scatter
    subset = trees[:200]
    kept = [tree for tree in subset if len(tree.tree) > 0]
    assert 0 < len(kept) < len(subset)

    output = str(tmp_path / "events")
    siren._util.SaveEvents(
        subset, weighter, save_hdf5=False, save_parquet=False,
        save_siren_events=True, injector=injector, output_filename=output)

    assert len(dc.LoadInteractionTrees(output)) == len(kept)


def test_weight_divides_by_the_planned_attempts(detector):
    # The normalization is the planned attempt count of the run, known before
    # the first attempt. A run of zero attempts gives no normalization.
    sigma = cross_section_for_unit_depth(25.0)
    source = neutrino_source(sigma, 25.0)
    injector = inj._Injector(4, detector, source, utilities.SIREN_random(5))
    event = injector.GenerateEvent()
    physical = physical_neutrino_process(source, sigma)
    weight = inj._Weighter([injector], detector, physical).EventWeight(event)

    fresh = inj._Injector(4, detector, source, utilities.SIREN_random(5))
    assert inj._Weighter([fresh], detector, physical).EventWeight(event) == weight

    empty = inj._Injector(0, detector, source, utilities.SIREN_random(5))
    with pytest.raises(utilities.WeightCalculationError, match="has no attempts"):
        inj._Weighter([empty], detector, physical).EventWeight(event)

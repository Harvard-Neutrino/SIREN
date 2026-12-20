"""Events generated and weighted with SecondaryDecayRangePositionDistribution.

A muon neutrino scatters twice along the z axis in a uniform argon sphere. The
first vertex lies within FIRST_PATH of the source. The second vertex is placed
by SecondaryDecayRangePositionDistribution, which favours positions from which
a proxy heavy neutral lepton would decay inside a fiducial sphere. The proxy
only shapes the generation density; the physics is the second scatter alone.
"""
import math
import pickle

import pytest

siren = pytest.importorskip("siren")

from siren import dataclasses as dc, distributions as dist, injection as inj
from siren import interactions as xs, utilities
from siren.math import Vector3D

P = dc.Particle.ParticleType
HBARC = utilities.Constants.hbarc  # GeV m

ARGON_DENSITY = 1.4               # g / cm^3
AVOGADRO = 6.02214076e23          # 1 / mol
ARGON40_MOLAR_MASS = 39.9623831   # g / mol
NUCLEON_DENSITY = ARGON_DENSITY * AVOGADRO * 40 / ARGON40_MOLAR_MASS  # 1 / cm^3

FIRST_PATH = 8.0          # m, the first vertex lies in [0, FIRST_PATH] on the z axis
SECOND_LENGTH = 40.0      # m, interaction length of the second scatter
FIDUCIAL_CENTRE = 30.0    # m, on the z axis
FIDUCIAL_RADIUS = 10.0    # m, so the ray leaves the fiducial sphere at z = 40 m
PROXY_MASS = 0.1          # GeV
PROXY_MOMENTUM_FRACTION = 0.9
PROXY_DECAY_LENGTH = 20.0  # m, at the proxy momentum
ATTEMPTS = 2000


def cross_section_for_length(length):
    """Cross section per nucleon (cm^2) with interaction length `length` (m) in argon."""
    return 1.0 / (NUCLEON_DENSITY * length * 100.0)


def make_injector_and_weighter(fiducial_centre, seed):
    """Injector and weighter of the two-scatter chain, fiducial sphere at (0, 0, fiducial_centre)."""
    detector = siren.detector.DetectorModel()
    materials = detector.Materials
    materials.AddMaterial("ARGON", {1000180400: 1.0})
    detector.Materials = materials
    sector = siren.detector.DetectorSector()
    sector.name = "argon"
    sector.level = 0
    sector.material_id = materials.GetMaterialId("ARGON")
    sector.geo = siren.geometry.Sphere(siren.geometry.Placement(Vector3D(0, 0, 0)), 100.0, 0.0)
    sector.density = siren.detector.ConstantDensityDistribution(ARGON_DENSITY)
    detector.AddSector(sector)

    first = xs.InteractionCollection(P.NuMu, [xs.TrivialCrossSection(
        cross_section_for_length(FIRST_PATH), [P.NuMu], [P.Nucleon])])
    second = xs.InteractionCollection(P.NuMu, [xs.TrivialCrossSection(
        cross_section_for_length(SECOND_LENGTH), [P.NuMu], [P.Nucleon])])

    # The proxy decays isotropically into two bodies; only its decay length matters.
    signature = dc.InteractionSignature()
    signature.primary_type = P.N4
    signature.target_type = P.Decay
    signature.secondary_types = [P.NuMu, P.Gamma]
    momentum = PROXY_MOMENTUM_FRACTION * math.sqrt(1.0 - PROXY_MASS**2)  # GeV, parent energy 1 GeV
    width = momentum / PROXY_MASS * HBARC / PROXY_DECAY_LENGTH       # GeV
    proxy = xs.InteractionCollection(P.N4, [xs.IsotropicTwoBodyDecay(signature, width, width)])
    fiducial = siren.geometry.Sphere(
        siren.geometry.Placement(Vector3D(0, 0, fiducial_centre)), FIDUCIAL_RADIUS, 0.0)

    source = inj.PrimaryInjectionProcess()
    source.primary_type = P.NuMu
    source.interactions = first
    source.distributions = [
        dist.PrimaryMass(0),
        dist.Monoenergetic(1.0),  # GeV
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.PointSourcePositionDistribution(Vector3D(0, 0, 0), FIRST_PATH),
    ]
    second_injection = inj.SecondaryInjectionProcess()
    second_injection.primary_type = P.NuMu
    second_injection.interactions = second
    second_injection.distributions = [dist.SecondaryDecayRangePositionDistribution(
        fiducial, proxy, PROXY_MASS, PROXY_MOMENTUM_FRACTION)]

    physical = inj.PhysicalProcess()
    physical.primary_type = P.NuMu
    physical.interactions = first
    physical.distributions = source.distributions[:-1]
    second_physical = inj.PhysicalProcess()
    second_physical.primary_type = P.NuMu
    second_physical.interactions = second
    second_physical.distributions = []

    injector = inj._Injector(
        ATTEMPTS, detector, source, [second_injection], utilities.SIREN_random(seed))
    # The neutrino after the second scatter is not followed.
    injector.SetStoppingCondition(lambda tree, datum, i: datum.depth(tree) >= 1)
    weighter = inj._Weighter([injector], detector, physical, [second_physical])
    return injector, weighter


@pytest.fixture(scope="module")
def chain():
    injector, weighter = make_injector_and_weighter(FIDUCIAL_CENTRE, seed=7)
    events = [injector.GenerateEvent() for _ in range(ATTEMPTS)]
    return injector, weighter, events


def test_summed_weight_matches_the_scatter_probability(chain):
    # The distribution places the second vertex between its creation point x
    # and the far edge S = 40 m of the fiducial sphere, so the weights sum to
    # the probability that the second scatter happens there:
    #   int_0^L k1 exp(-k1 x) (1 - exp(-k2 (S - x))) dx,  k1 = 1 / L, k2 = 1 / SECOND_LENGTH.
    # A closed form is used because no distribution of main has this support.
    _, weighter, events = chain
    assert all(len(event.tree) == 2 for event in events)
    weights = [weighter.EventWeight(event) for event in events]

    k1, k2, far = 1.0 / FIRST_PATH, 1.0 / SECOND_LENGTH, FIDUCIAL_CENTRE + FIDUCIAL_RADIUS
    expected = (1.0 - math.exp(-1.0)) - math.exp(-k2 * far) * k1 * (
        1.0 - math.exp(-(k1 - k2) * FIRST_PATH)) / (k1 - k2)
    # Five standard deviations of the sum, estimated from the weights, plus
    # 2e-3 of the expectation for the constants and the adaptive integral.
    total = sum(weights)
    mean = total / ATTEMPTS
    spread = math.sqrt(max(sum(w * w for w in weights) / ATTEMPTS - mean * mean, 0.0) * ATTEMPTS)
    assert abs(total - expected) <= 5.0 * spread + 2e-3 * expected


def test_weights_are_the_same_after_the_cache_is_dropped(chain):
    # A pickled event is restored without the normalization kept at
    # generation, so the weighter computes it again.
    _, weighter, events = chain
    for event in events[:50]:
        restored = pickle.loads(pickle.dumps(event))
        assert weighter.EventWeight(restored) == weighter.EventWeight(event)


def test_second_vertices_lie_where_the_proxy_can_reach_the_fiducial_sphere(chain):
    _, _, events = chain
    for event in events:
        created = event.tree[1].record.primary_initial_position
        vertex = event.tree[1].record.interaction_vertex
        assert vertex[0] == pytest.approx(0.0, abs=1e-9)
        assert vertex[1] == pytest.approx(0.0, abs=1e-9)
        assert created[2] <= vertex[2] <= FIDUCIAL_CENTRE + FIDUCIAL_RADIUS


def test_a_ray_that_misses_the_fiducial_sphere_is_a_failed_attempt():
    # The fiducial sphere lies behind the source, so every second scatter fails.
    injector, _ = make_injector_and_weighter(-FIDUCIAL_CENTRE, seed=8)
    attempts = 20
    trees = [injector.GenerateEvent() for _ in range(attempts)]
    assert all(len(tree.tree) == 0 for tree in trees)
    assert injector.InjectionAttempts() == attempts
    assert injector.FailedEvents() == attempts
    key = (1, int(P.NuMu), utilities.FailureReason.NoPathThroughVolume)
    assert list(injector.GetFailureLedger().entries()) == [key]


"""The DarkNews upscattering sampler draws Q2 from dsigma/dQ2.

DarkNewsCrossSection::SampleFinalState runs a Metropolis-Hastings chain whose
proposals are uniform in log10(Q2). A Python cross section with an analytic
dipole dsigma/dQ2 drives the native sampler here, so no DarkNews tables are
needed. Without the proposal Jacobian in the acceptance ratio the chain draws
(dsigma/dQ2)/Q2 instead, and this test fails by a wide margin.
"""

import math

import numpy as np
import pytest

siren = pytest.importorskip("siren")

if not hasattr(siren.interactions, "DarkNewsCrossSection"):
    pytest.skip("siren.interactions.DarkNewsCrossSection not available", allow_module_level=True)

ParticleType = siren.dataclasses.Particle.ParticleType

TARGET_MASS = 0.938272  # GeV
HNL_MASS = 0.1  # GeV
LAMBDA2 = 0.1  # GeV^2, dipole scale of the test cross section


def _q2_bounds(energy, m3, m_target):
    """Physical (Q2min, Q2max) of nu(massless) + target(at rest) -> m3 + target,
    from the centre-of-momentum momenta."""
    s = m_target**2 + 2.0 * m_target * energy
    root_s = math.sqrt(s)
    p1 = (s - m_target**2) / (2.0 * root_s)
    e3 = (s + m3**2 - m_target**2) / (2.0 * root_s)
    p3 = math.sqrt(e3**2 - m3**2)
    return 2.0 * (p1 * e3 - p1 * p3) - m3**2, 2.0 * (p1 * e3 + p1 * p3) - m3**2


class DipoleUpscattering(siren.interactions.DarkNewsCrossSection):
    """dsigma/dQ2 proportional to 1/(1 + Q2/LAMBDA2)^2 inside the physical range."""

    def __init__(self):
        siren.interactions.DarkNewsCrossSection.__init__(self)

    def _bounds(self, energy):
        lo, hi = _q2_bounds(energy, HNL_MASS, TARGET_MASS)
        # Stay strictly inside the physical range so every proposal is kept.
        return lo * 1.01, hi * 0.99

    def Q2Min(self, record):
        return self._bounds(record.primary_momentum[0])[0]

    def Q2Max(self, record):
        return self._bounds(record.primary_momentum[0])[1]

    def TargetMass(self, target_type):
        return TARGET_MASS

    def SecondaryMasses(self, secondary_types):
        return [HNL_MASS, TARGET_MASS]

    def SecondaryHelicities(self, record):
        return [record.primary_helicity, record.target_helicity]

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if Q2 is None:
            raise NotImplementedError("the sampler uses the (primary, target, energy, Q2) form")
        lo, hi = self._bounds(energy)
        if Q2 < lo or Q2 > hi:
            return 0.0
        return 1.0 / (1.0 + Q2 / LAMBDA2) ** 2


def _dipole_cdf(q2, lo, hi):
    """CDF at q2 of the dipole dsigma/dQ2 of DipoleUpscattering restricted to [lo, hi]."""
    def primitive(x):
        return LAMBDA2 * (1.0 - 1.0 / (1.0 + x / LAMBDA2))

    return (primitive(q2) - primitive(lo)) / (primitive(hi) - primitive(lo))


def _ks_distance(cdf):
    """Kolmogorov-Smirnov distance between sorted draws and the analytic CDF,
    given that CDF at the draws. Below 1.95 / sqrt(n) at a significance of 0.001."""
    n = len(cdf)
    return max(np.max(np.arange(1, n + 1) / n - cdf), np.max(cdf - np.arange(0, n) / n))


def _sample_q2(xs, energy, n, seed):
    """Q2 (GeV^2) of n final states that the native sampler of `xs` draws for a
    nu_mu of `energy` GeV on a proton at rest."""
    signature = siren.dataclasses.InteractionSignature()
    signature.primary_type = ParticleType.NuMu
    signature.target_type = ParticleType.PPlus
    signature.secondary_types = [ParticleType.N4, ParticleType.PPlus]
    random = siren.utilities.SIREN_random(seed)
    p1 = np.array([energy, 0.0, 0.0, energy])
    q2 = np.empty(n)
    for i in range(n):
        record = siren.dataclasses.InteractionRecord()
        record.signature = signature
        record.primary_mass = 0.0
        record.primary_momentum = list(p1)
        record.primary_helicity = -0.5
        record.target_mass = TARGET_MASS
        csdr = siren.dataclasses.CrossSectionDistributionRecord(record)
        xs.SampleFinalState(csdr, random)
        q = p1 - np.array(csdr.get_secondary_particle_record(0).four_momentum)
        q2[i] = -(q[0] ** 2 - q[1] ** 2 - q[2] ** 2 - q[3] ** 2)
        del csdr, record
    return q2


@pytest.mark.parametrize("energy", [0.8, 3.0])
def test_sampled_q2_follows_dsigma_dq2(energy):
    """The draws follow the dipole dsigma/dQ2, in their distribution and in their mean log10 Q2."""
    xs = DipoleUpscattering()
    n = 3000
    q2 = np.sort(_sample_q2(xs, energy, n, seed=20261130 + int(10 * energy)))
    lo, hi = xs._bounds(energy)
    assert np.all(q2 > lo * 0.999) and np.all(q2 < hi * 1.001)

    # Kolmogorov-Smirnov distance to the analytic CDF of dsigma/dQ2.
    distance = _ks_distance(_dipole_cdf(q2, lo, hi))
    assert distance < 1.95 / math.sqrt(n), f"KS distance {distance:.4f}"

    # The draws without the Jacobian follow (dsigma/dQ2)/Q2, whose mean log10 Q2
    # is more than a decade lower here; the sampled mean must sit at the target's.
    grid = np.logspace(math.log10(lo), math.log10(hi), 20001)
    density = 1.0 / (1.0 + grid / LAMBDA2) ** 2
    weights = density * grid  # density in log Q2
    expected = np.sum(np.log10(grid) * weights) / np.sum(weights)
    spread = math.sqrt(np.sum((np.log10(grid) - expected) ** 2 * weights) / np.sum(weights))
    assert abs(np.mean(np.log10(q2)) - expected) < 5 * spread / math.sqrt(n)


class NegativeBelowCut(DipoleUpscattering):
    """The dipole above CUT; a negative value below it, as DarkNews can return near Q2min."""

    CUT = 1e-3  # GeV^2

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        value = DipoleUpscattering.DifferentialCrossSection(self, arg1, target, energy, Q2)
        return -value if Q2 < self.CUT else value


def test_negative_density_is_never_sampled():
    """A negative dsigma/dQ2 counts as zero: no draw lands there, and the rest is unbiased."""
    xs = NegativeBelowCut()
    energy, n = 3.0, 2000
    q2 = np.sort(_sample_q2(xs, energy, n, seed=20261201))
    _, hi = xs._bounds(energy)
    assert q2[0] >= xs.CUT

    # the draws follow the dipole restricted to Q2 >= CUT
    distance = _ks_distance(_dipole_cdf(q2, xs.CUT, hi))
    assert distance < 1.95 / math.sqrt(n), f"KS distance {distance:.4f}"


class NarrowWindow(DipoleUpscattering):
    """Positive on 8% of the proposal's log10(Q2) range only, rising steeply inside it."""

    LOW, HIGH, POWER = 0.02, 0.06, 3  # GeV^2, GeV^2, dsigma/dQ2 ~ Q2^POWER

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if Q2 < self.LOW or Q2 > self.HIGH:
            return 0.0
        return (Q2 / self.LOW) ** self.POWER


def test_small_support_is_sampled_without_bias():
    """Every draw has a positive density, and the draws follow it inside the window.

    Most proposals miss the window, and the sampler draws them again.
    Accepting them would return events at zero density; counting them as steps
    of the chain would leave it near its starting point, uniform in log Q2.
    """
    xs = NarrowWindow()
    energy, n = 3.0, 600
    q2 = np.sort(_sample_q2(xs, energy, n, seed=20261202))
    assert q2[0] >= xs.LOW and q2[-1] <= xs.HIGH

    # CDF of Q2^POWER on [LOW, HIGH]
    power = xs.POWER + 1
    cdf = (q2**power - xs.LOW**power) / (xs.HIGH**power - xs.LOW**power)
    distance = _ks_distance(cdf)
    assert distance < 1.95 / math.sqrt(n), f"KS distance {distance:.4f}"


class Constant(DipoleUpscattering):
    """A channel whose differential cross section has one value everywhere."""

    def __init__(self, value):
        DipoleUpscattering.__init__(self)
        self.value = value

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        return self.value


@pytest.mark.parametrize("value", [0.0, -1.0, float("nan"), float("inf")])
def test_no_positive_density_is_an_explicit_failure(value):
    """No event is returned without a finite, positive density; the bounded search ends in an error."""
    with pytest.raises(RuntimeError, match="no Q2 with a positive differential cross section"):
        _sample_q2(Constant(value), 3.0, 1, seed=1)


class Sliver(NarrowWindow):
    """Positive on 0.2% of the proposal's log10(Q2) range."""

    LOW, HIGH = 0.0200, 0.0205


def test_unfinished_chain_is_an_explicit_failure():
    """A draw whose proposals run out before the chain's last step is not returned.

    A draw has 4200 proposals; about 7 of them fall in the sliver, fewer than
    the 41 steps of the chain.
    """
    with pytest.raises(RuntimeError, match="the Q2 chain took [0-9]+ of 41 steps"):
        _sample_q2(Sliver(), 3.0, 1, seed=1)


class _HydrogenChannel:
    """What an Injector asks of a channel before it samples the final state."""

    def _signature(self):
        signature = siren.dataclasses.InteractionSignature()
        signature.primary_type = ParticleType.NuMu
        signature.target_type = ParticleType.HNucleus
        signature.secondary_types = [ParticleType.N4, ParticleType.HNucleus]
        return signature

    def GetPossiblePrimaries(self):
        return [ParticleType.NuMu]

    def GetPossibleTargets(self):
        return [ParticleType.HNucleus]

    def GetPossibleTargetsFromPrimary(self, primary_type):
        return [ParticleType.HNucleus]

    def GetPossibleSignatures(self):
        return [self._signature()]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        return [self._signature()]

    def TotalCrossSection(self, arg1, energy=None, target=None):
        return 1e-38  # cm^2

    def InteractionThreshold(self, record):
        return 0.0


# NarrowWindow and Sliver as channels an Injector can use
class NarrowWindowChannel(_HydrogenChannel, NarrowWindow):
    pass


class SliverChannel(_HydrogenChannel, Sliver):
    pass


def _hydrogen_injector(channel, n_events):
    """3 GeV nu_mu from the centre of a hydrogen sphere, interacting within 25 m."""
    detector = siren.detector.DetectorModel()
    materials = detector.Materials
    materials.AddMaterial("HYDROGEN", {1000010010: 1.0})
    detector.Materials = materials
    sector = siren.detector.DetectorSector()
    sector.name = "hydrogen"
    sector.level = 0
    sector.material_id = materials.GetMaterialId("HYDROGEN")
    sector.geo = siren.geometry.Sphere(siren.geometry.Placement(siren.math.Vector3D(0, 0, 0)), 100.0, 0.0)
    sector.density = siren.detector.ConstantDensityDistribution(1.0)
    detector.AddSector(sector)

    injector = siren.injection.Injector()
    injector.number_of_events = n_events
    injector.seed = 234
    injector.detector_model = detector
    injector.primary_type = ParticleType.NuMu
    injector.primary_interactions = [channel]
    injector.primary_injection_distributions = [
        siren.distributions.PrimaryMass(0),
        siren.distributions.Monoenergetic(3.0),
        siren.distributions.FixedDirection(siren.math.Vector3D(0, 0, 1)),
        siren.distributions.PointSourcePositionDistribution(siren.math.Vector3D(0, 0, 0), 25.0),
    ]
    return injector


def test_sampler_failure_reaches_the_caller_of_the_generator():
    """A draw that fails is an error from GenerateEvents, not an empty event.

    The injector returns an empty event for an attempt that contributes
    nothing. A channel that was selected with a positive total cross section
    and then cannot be sampled does contribute, so its failure must not look
    like that.
    """
    from siren._util import GenerateEvents

    # The same set-up generates events when the chain can finish.
    injector = _hydrogen_injector(NarrowWindowChannel(), n_events=5)
    events, _ = GenerateEvents(injector)
    assert [len(event.tree) for event in events] == [1] * 5

    injector = _hydrogen_injector(SliverChannel(), n_events=5)
    with pytest.raises(RuntimeError, match="the Q2 chain took [0-9]+ of 41 steps"):
        GenerateEvents(injector)
    assert injector.injected_events == 0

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


def _q2_bounds(energy, m3, mass):
    """Physical Q2 range of nu(massless) + target(at rest) -> m3 + target."""
    s = mass**2 + 2.0 * mass * energy
    root_s = math.sqrt(s)
    p1 = (s - mass**2) / (2.0 * root_s)
    e3 = (s + m3**2 - mass**2) / (2.0 * root_s)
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
    def primitive(x):
        return LAMBDA2 * (1.0 - 1.0 / (1.0 + x / LAMBDA2))

    return (primitive(q2) - primitive(lo)) / (primitive(hi) - primitive(lo))


def _sample_q2(xs, energy, n, seed):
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
    xs = DipoleUpscattering()
    n = 3000
    q2 = np.sort(_sample_q2(xs, energy, n, seed=20261130 + int(10 * energy)))
    lo, hi = xs._bounds(energy)
    assert np.all(q2 > lo * 0.999) and np.all(q2 < hi * 1.001)

    # Kolmogorov-Smirnov distance to the analytic CDF of dsigma/dQ2.
    cdf = _dipole_cdf(q2, lo, hi)
    ecdf_hi = np.arange(1, n + 1) / n
    ecdf_lo = np.arange(0, n) / n
    distance = max(np.max(ecdf_hi - cdf), np.max(cdf - ecdf_lo))
    # 1.95/sqrt(n) is the KS critical value at a significance of 0.001.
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

    cdf = _dipole_cdf(q2, xs.CUT, hi)
    distance = max(np.max(np.arange(1, n + 1) / n - cdf), np.max(cdf - np.arange(0, n) / n))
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

    Most proposals miss the window. They are drawn again instead of being
    accepted (which returned events at zero density) or counted as steps of
    the chain (which would leave it near its starting point, uniform in log Q2).
    """
    xs = NarrowWindow()
    energy, n = 3.0, 600
    q2 = np.sort(_sample_q2(xs, energy, n, seed=20261202))
    assert q2[0] >= xs.LOW and q2[-1] <= xs.HIGH

    power = xs.POWER + 1
    cdf = (q2**power - xs.LOW**power) / (xs.HIGH**power - xs.LOW**power)
    distance = max(np.max(np.arange(1, n + 1) / n - cdf), np.max(cdf - np.arange(0, n) / n))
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

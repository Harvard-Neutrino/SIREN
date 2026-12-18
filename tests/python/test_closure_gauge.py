"""check_closure gauge: a correct model passes, a model whose density has the
wrong SHAPE fails via the flatness profile and worst_region, a model whose
density is off by a uniform SCALE fails via the absolute normalization, and
the result is deterministic under a fixed validation seed.
"""

import math

import pytest

siren = pytest.importorskip("siren")

from siren.errors import ClosureError
from siren._validation import build_template_record


# ------------------------------------------------------------------ #
#  A correct isotropic 2-body decay: sampler and density agree        #
# ------------------------------------------------------------------ #

class GoodIsoDecay(siren.DecayModel):
    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def sample(self, record, random):
        self.sample_isotropic(record, random)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return 1.0 / (4.0 * math.pi)

    def density_variables(self):
        return "cost"


def record_of(model):
    """An N4 of 20 MeV at rest, decaying into two massless daughters."""
    record = build_template_record(model.GetPossibleSignatures()[0],
                                   primary_mass=0.02, energy=0.02)
    record.secondary_masses = [0.0, 0.0]
    return record


def test_correct_model_passes_closure():
    report = siren.closure.check_closure(GoodIsoDecay(), record_of(GoodIsoDecay()), samples=3000, seed=0)
    assert report.ok, str(report)
    # The absolute normalization (integral of the density over the reference
    # measure) must sit at 1.0 for a correctly normalized density.
    est, _err = report.normalization
    assert abs(est - 1.0) < 0.2
    # The shape profile is flat, so the self-normalized flatness mean is ~1.0.
    fmean, _ferr = report.flatness
    assert abs(fmean - 1.0) < 0.2


def test_closure_report_renders_and_raises():
    report = siren.closure.check_closure(GoodIsoDecay(), record_of(GoodIsoDecay()), samples=2000, seed=1)
    text = str(report)
    assert "Closure report" in text
    # A passing report does not raise.
    report.raise_if_failed()


# ------------------------------------------------------------------ #
#  A broken density: FinalStateProbability skewed away from the        #
#  sampler by a cos-theta-dependent factor                            #
# ------------------------------------------------------------------ #

class SkewedDensityDecay(siren.DecayModel):
    """Samples isotropically but reports a density that rises with cos(theta),
    so the sampler and the stated density are different distributions."""

    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def sample(self, record, random):
        self.sample_isotropic(record, random)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        p = list(record.secondary_momenta[0])
        mag = math.sqrt(sum(c * c for c in p[1:]))
        cost = p[3] / mag if mag > 0 else 0.0
        # Strongly cos-theta-weighted density while the sampler stays isotropic.
        return (1.0 + 1.5 * cost) / (4.0 * math.pi)

    def density_variables(self):
        return "cost"


def test_broken_density_fails_closure():
    report = siren.closure.check_closure(SkewedDensityDecay(), record_of(SkewedDensityDecay()), samples=4000, seed=0)
    assert not report.ok
    assert report.worst_region  # names the worst-deviation bin


def test_broken_density_raises():
    report = siren.closure.check_closure(SkewedDensityDecay(), record_of(SkewedDensityDecay()), samples=4000, seed=2)
    with pytest.raises(ClosureError):
        report.raise_if_failed()


# ------------------------------------------------------------------ #
#  A uniform SCALE error: the density is off by a constant factor      #
#  everywhere. The shape stays flat, so only the absolute              #
#  normalization can catch it.                                        #
# ------------------------------------------------------------------ #

class ScaledDensityDecay(siren.DecayModel):
    """Samples isotropically and reports an isotropic density that is scaled by
    a uniform factor 2.0 everywhere. The f/g SHAPE is still flat, so the
    flatness check passes; only the absolute normalization (which fixes the
    scale) sees that the density integrates to 2.0 instead of 1.0."""

    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def sample(self, record, random):
        self.sample_isotropic(record, random)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        # Correct density would be 1/(4*pi); this is uniformly doubled.
        return 2.0 / (4.0 * math.pi)

    def density_variables(self):
        return "cost"


def test_uniform_scale_error_fails_via_normalization():
    report = siren.closure.check_closure(ScaledDensityDecay(), record_of(ScaledDensityDecay()), samples=4000, seed=0)
    # The absolute normalization estimate lands near 2.0, not 1.0, so the gauge
    # fails even though the shape is flat.
    est, _err = report.normalization
    assert abs(est - 2.0) < 0.3
    assert not report.ok
    # The flatness profile alone would NOT have caught this: its self-normalized
    # mean sits at ~1.0 regardless of the uniform scale.
    fmean, _ferr = report.flatness
    assert abs(fmean - 1.0) < 0.2


def test_uniform_scale_error_raises():
    report = siren.closure.check_closure(ScaledDensityDecay(), record_of(ScaledDensityDecay()), samples=4000, seed=3)
    with pytest.raises(ClosureError):
        report.raise_if_failed()


# ------------------------------------------------------------------ #
#  Determinism under a fixed validation seed                          #
# ------------------------------------------------------------------ #

def test_closure_deterministic_under_seed():

    # Both calls rerun the independent validation streams at the same seed.
    r1 = siren.closure.check_closure(GoodIsoDecay(), record_of(GoodIsoDecay()), samples=2000, seed=42)
    r2 = siren.closure.check_closure(GoodIsoDecay(), record_of(GoodIsoDecay()), samples=2000, seed=42)
    assert r1.normalization[0] == pytest.approx(r2.normalization[0])
    assert r1.flatness[0] == pytest.approx(r2.flatness[0])
    assert r1.worst_region == r2.worst_region


# ------------------------------------------------------------------ #
#  Cache keys on the instance, not the class + params                 #
# ------------------------------------------------------------------ #

class ScaleParamDecay(siren.DecayModel):
    """A model whose density scale is per-instance state, so two objects of the
    same class with the same call parameters must not share a cached report."""

    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def __init__(self, scale, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._scale = scale

    def sample(self, record, random):
        self.sample_isotropic(record, random)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return self._scale / (4.0 * math.pi)

    def density_variables(self):
        return "cost"


def test_distinct_model_state_is_rechecked():

    correct = ScaleParamDecay(1.0)
    scaled = ScaleParamDecay(2.0)
    # Same class, same call parameters, different internal state. Keying on the
    # class + params would return the first report for the second model; keying
    # on the instance keeps them distinct.
    r_correct = siren.closure.check_closure(correct, record_of(correct), samples=4000, seed=7)
    r_scaled = siren.closure.check_closure(scaled, record_of(scaled), samples=4000, seed=7)
    assert r_correct.ok, str(r_correct)
    assert not r_scaled.ok, str(r_scaled)
    assert abs(r_correct.normalization[0] - 1.0) < 0.2
    assert abs(r_scaled.normalization[0] - 2.0) < 0.3


# ------------------------------------------------------------------ #
#  check_closure tests models only                                    #
# ------------------------------------------------------------------ #

def test_a_mixture_is_not_a_model():
    mix = 0.98 * siren.proposals.isotropic() + 0.02 * siren.proposals.physical()
    with pytest.raises(TypeError, match="Decay or a CrossSection"):
        siren.closure.check_closure(mix, record_of(GoodIsoDecay()))

"""check_closure for three-body final states, in Recursive2Body and DalitzPair.

The toy models draw uniform three-body phase space and state its density.
In DalitzPair (ds_pair ds_spectator_first dOmega_pair dphi_sub) that density
is constant, 1 / (A 8 pi^2), with A the area of the Dalitz region in GeV^4.
In Recursive2Body (ds_pair dOmega_pair dOmega_sub) it is multiplied by the
Jacobian |ds_spectator_first / dcos(theta_sub)| = 2 p_s p_1, both momenta in
the pair rest frame. A correct density passes; one without the Jacobian, or
stated in the wrong measure, fails.
"""

import math

import pytest
from scipy.integrate import quad

siren = pytest.importorskip("siren")
from siren import closure

PROTON_MASS = siren.particles.mass("PPlus")


def two_body_momentum(s, m1, m2):
    """Momentum of either daughter in the rest frame of mass sqrt(s), GeV."""
    value = (s - (m1 + m2)**2) * (s - (m1 - m2)**2)
    return math.sqrt(max(value, 0.0)) / (2 * math.sqrt(s))


def isotropic_two_body(total, masses, random):
    """Two daughters of the four-momentum `total` (GeV), the first uniform in
    solid angle in its rest frame, boosted to the laboratory. Written apart
    from siren.closure, whose reference sampler this test checks."""
    energy, momentum = total[0], total[1:]
    mass = math.sqrt(energy**2 - sum(x * x for x in momentum))
    p = two_body_momentum(mass**2, *masses)
    cos_theta = random.Uniform(-1.0, 1.0)
    phi = random.Uniform(-math.pi, math.pi)
    sin_theta = math.sqrt(1.0 - cos_theta**2)
    direction = [sin_theta * math.cos(phi), sin_theta * math.sin(phi), cos_theta]
    beta = [x / energy for x in momentum]
    beta2 = sum(b * b for b in beta)
    gamma = energy / mass
    daughters = []
    for sign, m in zip((1.0, -1.0), masses):
        e_rest = math.hypot(p, m)
        p_rest = [sign * p * d for d in direction]
        b_dot_p = sum(b * x for b, x in zip(beta, p_rest))
        along = (gamma - 1.0) * b_dot_p / beta2 + gamma * e_rest if beta2 > 0 else 0.0
        daughters.append([gamma * (e_rest + b_dot_p)] + [x + along * b for x, b in zip(p_rest, beta)])
    return daughters


class UniformPhaseSpace:
    """Uniform three-body phase space of total mass M (GeV) for the pair
    (first, second) and the spectator of `measure`."""

    def __init__(self, total_mass, masses, measure):
        self.M = total_mass
        self.masses = masses
        self.measure = measure
        m_s, m_1, m_2 = (masses[measure.spectator], masses[measure.pair_first],
                         masses[measure.pair_second])
        self.s_low, self.s_high = (m_1 + m_2)**2, (total_mass - m_s)**2
        # At fixed s_pair, s_spectator_first spans 4 p_s p_1 (pair rest frame).
        self.area = quad(lambda s: 2 * self.jacobian(s), self.s_low, self.s_high)[0]
        self.largest = max(self.jacobian(self.s_low + (self.s_high - self.s_low) * k / 400)
                           for k in range(1, 400)) * 1.05

    def jacobian(self, s):
        """|ds_spectator_first / dcos(theta_sub)| = 2 p_s p_1 at s_pair = s."""
        m_s, m_1, m_2 = (self.masses[self.measure.spectator], self.masses[self.measure.pair_first],
                         self.masses[self.measure.pair_second])
        return 2 * two_body_momentum(self.M**2, m_s, math.sqrt(s)) * self.M / math.sqrt(s) \
            * two_body_momentum(s, m_1, m_2)

    def density(self, record, measure_type, with_jacobian=True):
        first = record.secondary_momenta[self.measure.pair_first]
        second = record.secondary_momenta[self.measure.pair_second]
        pair = [a + b for a, b in zip(first, second)]
        s = pair[0]**2 - sum(x * x for x in pair[1:])
        if not self.s_low < s < self.s_high:
            return 0.0
        dalitz = 1.0 / (self.area * 8 * math.pi**2)
        if measure_type == "DalitzPair" or not with_jacobian:
            return dalitz
        return dalitz * self.jacobian(s)

    def sample(self, record, total, random):
        """s_pair with weight 2 p_s p_1 by acceptance, then two isotropic decays."""
        while True:
            s = random.Uniform(self.s_low, self.s_high)
            if random.Uniform(0.0, self.largest) < self.jacobian(s):
                break
        m = self.masses
        spectator, first, second = (self.measure.spectator, self.measure.pair_first,
                                    self.measure.pair_second)
        momenta = [None] * 3
        momenta[spectator], pair = isotropic_two_body(total, [m[spectator], math.sqrt(s)], random)
        momenta[first], momenta[second] = isotropic_two_body(pair, [m[first], m[second]], random)
        for secondary, momentum, mass in zip(record.get_secondary_particle_records(), momenta, m):
            secondary.four_momentum = momentum
            secondary.mass = mass


# ------------------------------------------------------------------ #
#  Decay of a heavy neutral lepton at rest or in flight               #
# ------------------------------------------------------------------ #

class ThreeBodyDecay(siren.DecayModel):
    primary = "N4"
    secondaries = ("NuLight", "Gamma", "NuMu")

    def __init__(self, parent_mass, masses, measure, stated="Recursive2Body", with_jacobian=True):
        siren.DecayModel.__init__(self)
        self.measure = measure
        self.parent_mass = parent_mass
        self.daughter_masses = masses
        self.stated = stated
        self.with_jacobian = with_jacobian
        self.phase_space = UniformPhaseSpace(parent_mass, masses, measure)

    def SecondaryMasses(self, types):
        return list(self.daughter_masses)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return self.phase_space.density(record, self.stated, self.with_jacobian)

    def sample(self, record, random):
        self.phase_space.sample(record, list(record.record.primary_momentum), random)


def decay_record(model, boost=3.0):
    M = model.parent_mass
    record = siren.dataclasses.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = M
    record.primary_momentum = [M * boost, 0, 0, M * math.sqrt(boost**2 - 1)]
    record.secondary_masses = list(model.daughter_masses)
    return record


def decay(measure_type, pair=(0, 1, 2), masses=(0.05, 0.1, 0.15), stated=None,
          with_jacobian=True, parent_mass=0.5):
    measure = getattr(siren.Measure, measure_type)(*pair)
    return ThreeBodyDecay(parent_mass, list(masses), measure,
                          stated=stated or measure_type, with_jacobian=with_jacobian)


@pytest.mark.parametrize("measure_type", ["Recursive2Body", "DalitzPair"])
def test_uniform_phase_space_passes_in_both_measures(measure_type):
    model = decay(measure_type)
    report = closure.check_closure(model, decay_record(model), samples=20000, seed=3)
    assert report.ok, str(report)
    assert report.normalization[0] == pytest.approx(1.0, abs=0.03)
    assert {"u_dalitz", "costheta_pair_rest", "cosphi_sub", "u_costheta_pair"} <= set(report.moment_z)


def test_a_pair_other_than_the_default_passes():
    model = decay("Recursive2Body", pair=(2, 0, 1))
    report = closure.check_closure(model, decay_record(model), samples=20000, seed=4)
    assert report.ok, str(report)


def test_a_massless_pair_starts_at_zero_pair_mass():
    # As in muon decay: a light spectator and two massless neutrinos.
    model = decay("Recursive2Body", masses=(0.000511, 0.0, 0.0), parent_mass=0.10566)
    report = closure.check_closure(model, decay_record(model, boost=1.0), samples=20000, seed=5)
    assert report.ok, str(report)


def test_a_density_without_the_jacobian_fails():
    model = decay("Recursive2Body", with_jacobian=False)
    report = closure.check_closure(model, decay_record(model), samples=20000, seed=3)
    assert report.checks["normalization"] == "failed", str(report)


def test_a_density_stated_in_the_wrong_measure_fails():
    # The density of Recursive2Body, declared as DalitzPair.
    model = decay("DalitzPair", stated="Recursive2Body")
    report = closure.check_closure(model, decay_record(model), samples=20000, seed=3)
    assert report.status == "failed", str(report)


def test_a_sampler_that_is_not_isotropic_fails_in_the_shape():
    # The parent is at rest, and the spectator is kept only when it moves
    # into the backward hemisphere of the z axis. The density is unchanged.
    model = decay("Recursive2Body")
    sample = model.sample

    def forward(record, random):
        while True:
            sample(record, random)
            if record.get_secondary_particle_records()[0].four_momentum[3] <= 0:
                return

    model.sample = forward
    report = closure.check_closure(model, decay_record(model, boost=1.0), samples=4000, seed=6)
    assert report.checks["normalization"] == "passed"
    assert report.checks["shape"] == "failed", str(report)


# ------------------------------------------------------------------ #
#  Scattering into three bodies on a proton at rest                    #
# ------------------------------------------------------------------ #

class ThreeBodyScattering(siren.CrossSectionModel):
    primary = "NuMu"
    target = "PPlus"
    secondaries = ("NuMu", "PPlus", "Gamma")
    measure = siren.Measure.Recursive2Body(2, 0, 1)
    energy = 1.0  # GeV

    def __init__(self):
        siren.CrossSectionModel.__init__(self)
        s = PROTON_MASS**2 + 2 * self.energy * PROTON_MASS
        self.phase_space = UniformPhaseSpace(math.sqrt(s), [0.0, PROTON_MASS, 0.0], self.measure)

    def total_cross_section(self, record):
        return 1.0

    def differential_cross_section(self, record):
        return self.phase_space.density(record, "Recursive2Body")

    def sample(self, record, random):
        total = list(record.record.primary_momentum)
        total[0] += record.record.target_mass
        self.phase_space.sample(record, total, random)


def test_scattering_into_three_bodies_passes():
    model = ThreeBodyScattering()
    record = siren.dataclasses.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = 0.0
    record.primary_momentum = [model.energy, 0, 0, model.energy]
    record.target_mass = PROTON_MASS
    record.secondary_masses = [0.0, PROTON_MASS, 0.0]
    report = closure.check_closure(model, record, samples=20000, seed=8)
    assert report.ok, str(report)


def test_a_correct_three_body_model_passes_for_every_seed():
    # About 80 tests per check; with the threshold of all tests a correct
    # model fails with probability of order 1e-4, so none of these may fail.
    model = decay("Recursive2Body")
    record = decay_record(model)
    for seed in range(10):
        report = closure.check_closure(model, record, seed=100 + seed)
        assert report.status == "passed", "seed %d\n%s" % (seed, report)

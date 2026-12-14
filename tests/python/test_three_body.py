"""Independent kinematic and normalization checks for the public utilities."""
import math

import numpy as np
import pytest
from scipy.integrate import quad

import siren
from siren import three_body as tb


class FlatDecay:
    m_M, m_l, m_phi = 1.0, 0.2, 0.15
    E_nu_max = (m_M**2 - (m_l + m_phi)**2) / (2 * m_M)

    def _E_phi_limits(self, energy):
        return tb.dalitz_band(self.m_M, self.m_l, self.m_phi, energy)

    def _matel_sq(self, energy, other_energy):
        return 1.0


def _record(physics, momenta, parent):
    record = siren.dataclasses.InteractionRecord()
    signature = record.signature
    signature.primary_type = siren.particles.N4
    signature.secondary_types = [siren.particles.NuMu, siren.particles.Electron,
                                 siren.particles.Gamma]
    record.signature = signature
    record.primary_mass = physics.m_M
    record.primary_momentum = parent
    record.secondary_momenta = momenta
    record.secondary_masses = [0, physics.m_l, physics.m_phi]
    return record


def _reference_width(physics):
    """Unit-|M|^2 width from an independent invariant-mass phase-space integral."""
    M, a, b = physics.m_M, physics.m_l, physics.m_phi

    def integrand(s):
        lam = (M*M - (a + math.sqrt(s))**2) * (M*M - (a - math.sqrt(s))**2)
        return math.sqrt(max(lam, 0)) * (s - b*b) / s

    return quad(integrand, b*b, (M-a)**2, epsabs=1e-11)[0] / (256 * math.pi**3 * M**3)


def test_width_matches_independent_invariant_phase_space_integral():
    physics = FlatDecay()
    assert tb.dalitz_width(physics) == pytest.approx(_reference_width(physics), rel=2e-5, abs=0)


@pytest.mark.parametrize('scale', [1e6, 1.0, 1e-6, 1e-12, 1e-19])
def test_width_accuracy_does_not_depend_on_amplitude_normalization(scale):
    """Small couplings must not relax quadrature's relative accuracy.

    Scale the independent reference analytically. Disable pytest's default
    absolute tolerance too: it would accept even zero for tiny widths.
    """
    class Scaled(FlatDecay):
        def _matel_sq(self, energy, other_energy):
            return scale

    expected = _reference_width(FlatDecay()) * scale
    assert tb.dalitz_width(Scaled()) == pytest.approx(expected, rel=2e-5, abs=0)


@pytest.mark.parametrize('scale', [1.0, 1e-20])
def test_peaked_width_matches_resolved_one_dimensional_reference(scale):
    class Peaked(FlatDecay):
        def _matel_sq(self, energy, other_energy):
            return scale / (1 + ((energy - 0.137) / 0.003)**2)

    physics = Peaked()

    # The amplitude is constant in E_phi, so integrate that coordinate
    # analytically and resolve the peak explicitly in the reference integral.
    def marginal(energy):
        low, high = physics._E_phi_limits(energy)
        return (high - low) / (1 + ((energy - 0.137) / 0.003)**2)

    area = quad(marginal, 0, physics.E_nu_max, points=[0.137],
                epsabs=0, epsrel=1e-10)[0]
    expected = scale * area / (64 * math.pi**3 * physics.m_M)
    assert tb.dalitz_width(physics) == pytest.approx(expected, rel=2e-6, abs=0)


def test_energy_sampler_matches_the_nonuniform_band_marginal():
    physics = FlatDecay()
    rng = siren.utilities.SIREN_random(179)
    bound = tb.find_max_weight(physics)
    energies = np.array([tb.sample_energies(physics, bound, rng) for _ in range(4000)])
    area = quad(lambda e: np.diff(physics._E_phi_limits(e))[0], 0, physics.E_nu_max)[0]
    for edge in np.linspace(0.1, 0.9, 9) * physics.E_nu_max:
        expected = quad(lambda e: np.diff(physics._E_phi_limits(e))[0], 0, edge)[0] / area
        observed = np.mean(energies[:, 0] < edge)
        assert abs(observed - expected) < 5 * math.sqrt(expected*(1-expected)/len(energies))


@pytest.mark.parametrize('momentum', [[0, 0, 0], [0.3, -0.5, 2.0], [10, 2, -3]])
def test_mass_shells_conservation_boost_and_density(momentum):
    physics = FlatDecay()
    rng = siren.utilities.SIREN_random(278)
    parent = np.array([math.sqrt(physics.m_M**2 + np.dot(momentum, momentum)), *momentum])
    width, bound = tb.dalitz_width(physics), tb.find_max_weight(physics)
    for _ in range(30):
        energies = tb.sample_energies(physics, bound, rng)
        rest = np.array(tb.build_rest_momenta(physics, *energies, rng))
        lab = np.array([tb.boost_four_vector(parent, p, physics.m_M) for p in rest])
        np.testing.assert_allclose(rest.sum(axis=0), [physics.m_M, 0, 0, 0], atol=1e-14)
        np.testing.assert_allclose(lab.sum(axis=0), parent, atol=1e-13)
        np.testing.assert_allclose(lab[:, 0]**2 - np.sum(lab[:, 1:]**2, axis=1),
                                   [0, physics.m_l**2, physics.m_phi**2], atol=1e-13)
        np.testing.assert_allclose([tb.boost_to_rest(parent, p) for p in lab], rest, atol=1e-13)
        stationary = _record(physics, rest, [physics.m_M, 0, 0, 0])
        moving = _record(physics, lab, parent)
        expected = tb.final_state_probability(physics, width, 14, 22, stationary)
        assert expected > 0
        assert tb.final_state_probability(physics, width, 14, 22, moving) == pytest.approx(expected, rel=2e-11, abs=0)
        # Density identifies the two pair daughters by PDG, not record order.
        signature = moving.signature
        signature.secondary_types = list(reversed(signature.secondary_types))
        moving.signature = signature
        moving.secondary_momenta = list(reversed(moving.secondary_momenta))
        moving.secondary_masses = list(reversed(moving.secondary_masses))
        assert tb.final_state_probability(physics, width, 14, 22, moving) == pytest.approx(expected, rel=2e-11, abs=0)


def test_rest_orientation_is_isotropic():
    physics = FlatDecay()
    rng = siren.utilities.SIREN_random(279)
    energy = physics.E_nu_max * 0.4
    other = sum(physics._E_phi_limits(energy)) / 2
    directions = np.array([tb.build_rest_momenta(physics, energy, other, rng)[0][1:]
                           / energy for _ in range(4000)])
    assert np.max(np.abs(directions.mean(axis=0))) < 0.04
    np.testing.assert_allclose(directions.T @ directions / len(directions), np.eye(3)/3, atol=0.025)


def test_muon_width_matches_the_analytic_mass_correction():
    beam = siren.resources.processes.BeamDecays
    r = (beam.M_E / beam.M_MU)**2
    f = 1 - 8*r + 8*r**3 - r**4 - 12*r*r*math.log(r)
    expected = beam.G_F**2 * beam.M_MU**5 * f / (192 * math.pi**3)
    model = beam.MuonThreeBodyDecay(13)
    assert model._tree_width == pytest.approx(expected, rel=1e-6, abs=0)
    assert model.total_width() == pytest.approx(beam.HBAR / beam.TAU_MU, rel=1e-14, abs=0)


def test_outside_dalitz_support_has_zero_density():
    from test_authoring_bases import _template_record

    physics = FlatDecay()
    rec = _record(physics, [[.4, 0, 0, .4], [.45, 0, 0, -.4], [.15, 0, 0, 0]], [1., 0, 0, 0])
    assert tb.final_state_probability(physics, _reference_width(physics), 14, 22, rec) == 0

    beam = siren.resources.processes.BeamDecays
    model = beam.MuonThreeBodyDecay(13)
    rec = _template_record(model.GetPossibleSignatures()[0], beam.M_MU, beam.M_MU)
    rec.secondary_momenta = [[beam.M_E, 0, 0, 0], [.01, 0, 0, .01], [.06, 0, 0, -.06]]
    assert model.FinalStateProbability(rec) == 0


def test_float32_unit_polarization_roundoff():
    component = np.float32(1 / np.sqrt(3))
    # Use a rounded-up component representative of a stored direction cosine.
    component = np.nextafter(component, np.float32(1))
    axis = siren.resources.processes.BeamDecays.MuonThreeBodyDecay._polarization(
        dict.fromkeys(("pol_x", "pol_y", "pol_z"), component))
    assert np.linalg.norm(axis) == pytest.approx(1., abs=1e-15)


@pytest.mark.parametrize('charge', [-13, 13])
@pytest.mark.parametrize('polarization', [None, [0.2, 0.3, -0.7]])
def test_native_muon_sampling_preserves_mass_shells_and_density(charge, polarization):
    from test_authoring_bases import _template_record
    beam = siren.resources.processes.BeamDecays
    model = beam.MuonThreeBodyDecay(charge)
    rng = siren.utilities.SIREN_random(84)
    for _ in range(30):
        record = _template_record(model.GetPossibleSignatures()[0], energy=0.3, primary_mass=beam.M_MU)
        if polarization:
            record.interaction_parameters = dict(zip(['pol_x', 'pol_y', 'pol_z'], polarization))
        sample = siren.dataclasses.CrossSectionDistributionRecord(record)
        siren.interactions.Decay.SampleFinalState(model, sample, rng)
        sample.finalize(record)
        momenta = np.array(record.secondary_momenta)
        np.testing.assert_allclose(momenta.sum(axis=0), record.primary_momentum, atol=1e-14)
        np.testing.assert_allclose(momenta[:, 0]**2 - np.sum(momenta[:, 1:]**2, axis=1),
                                   [beam.M_E**2, 0, 0], atol=1e-14)
        assert model.FinalStateProbability(record) > 0


@pytest.mark.parametrize('bound', [0, -1, math.inf, math.nan])
def test_invalid_envelope_is_rejected(bound):
    with pytest.raises(ValueError, match='finite positive'):
        tb.sample_energies(FlatDecay(), bound, siren.utilities.SIREN_random(1))


class MidpointRandom:
    def Uniform(self, low, high):
        return (low + high) / 2


@pytest.mark.parametrize('weight', [-1, math.nan, math.inf])
def test_invalid_matrix_element_is_rejected(weight):
    physics = FlatDecay()
    physics._matel_sq = lambda *args: weight
    with pytest.raises(RuntimeError, match='invalid acceptance weight'):
        tb.sample_energies(physics, 1, MidpointRandom())


def test_envelope_overrun_is_rejected():
    with pytest.raises(RuntimeError, match='exceeds max_weight'):
        tb.sample_energies(FlatDecay(), 1e-10, MidpointRandom())


def test_exhaustion_does_not_return_an_unsampled_midpoint():
    physics = FlatDecay()
    physics._matel_sq = lambda *args: 0
    with pytest.raises(RuntimeError, match='exhausted 10000'):
        tb.sample_energies(physics, 1, MidpointRandom())


def test_zero_density_is_not_accepted_at_zero_uniform_draw():
    class ZeroRandom:
        def Uniform(self, low, high):
            return low

    physics = FlatDecay()
    physics._matel_sq = lambda *args: 0
    with pytest.raises(RuntimeError, match='exhausted 10000'):
        tb.sample_energies(physics, 1, ZeroRandom())


class UnusedRandom:
    def Uniform(self, low, high):
        pytest.fail('invalid inputs must be rejected before drawing randomness')


@pytest.mark.parametrize('masses', [
    (0, 0.2, 0.15), (-1, 0.2, 0.15),
    (1, -0.2, 0.15), (1, 0.2, -0.15),
    (1, 0.5, 0.5), (1, 0.7, 0.5), (1, 0, 0),
    (math.nan, 0.2, 0.15), (1, math.nan, 0.15), (1, 0.2, math.nan),
    (math.inf, 0.2, 0.15), (1, math.inf, 0.15), (1, 0.2, math.inf),
    (-math.inf, 0.2, 0.15),
])
@pytest.mark.parametrize('operation', [
    lambda d: tb.dalitz_band(d.m_M, d.m_l, d.m_phi, 0.2),
    lambda d: tb.dalitz_width(d),
    lambda d: tb.find_max_weight(d),
    lambda d: tb.sample_energies(d, 1, UnusedRandom()),
    lambda d: tb.build_rest_momenta(d, 0.2, 0.3, UnusedRandom()),
    lambda d: tb.final_state_probability(d, 0, 14, 22, None),
], ids=['band', 'width', 'envelope', 'energies', 'momenta', 'density'])
def test_unsupported_masses_fail_consistently(masses, operation):
    physics = FlatDecay()
    physics.m_M, physics.m_l, physics.m_phi = masses
    with pytest.raises(ValueError, match='masses'):
        operation(physics)


@pytest.mark.parametrize('energy', [math.nan, math.inf, -math.inf])
def test_band_rejects_nonfinite_energy(energy):
    with pytest.raises(ValueError, match='finite'):
        tb.dalitz_band(1, 0.2, 0.15, energy)


@pytest.mark.parametrize('energy', [-0.01, 0.5])
def test_band_returns_no_support_for_finite_outside_energy(energy):
    assert tb.dalitz_band(1, 0.2, 0.15, energy) == (None, None)


@pytest.mark.parametrize('energies', [
    (0.2, 0.7), (0.2, 0.1), (-0.1, 0.3), (0.5, 0.3),
    (math.nan, 0.3), (math.inf, 0.3), (-math.inf, 0.3),
    (0.2, math.nan), (0.2, math.inf), (0.2, -math.inf),
])
def test_momenta_reject_invalid_energies_before_sampling(energies):
    with pytest.raises(ValueError, match='energ'):
        tb.build_rest_momenta(FlatDecay(), *energies, UnusedRandom())


def _decimal_band(masses, fraction):
    """Resolve boundary energies independently at higher precision."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 80
        M, a, b = map(Decimal.from_float, masses)
        energy = Decimal.from_float(fraction) * (M*M - (a+b)**2) / (2*M)
        energy = float(energy)
    return energy, *_decimal_band_at_energy(masses, energy)


def _decimal_band_at_energy(masses, energy):
    """Evaluate at the exact supplied float, not its unrounded precursor."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = 80
        M, a, b = map(Decimal.from_float, masses)
        limit = (M*M - (a+b)**2) / (2*M)
        energy = min(Decimal.from_float(energy), limit)
        s = M*M - 2*M*energy
        center = (M-energy) * (s+b*b-a*a) / (2*s)
        half_band = energy * max(Decimal(0), (s-(a+b)**2)*(s-(a-b)**2)).sqrt() / (2*s)
        return float(center-half_band), float(center+half_band)


@pytest.mark.parametrize('masses', [
    (1., 0.2, 0.15), (1., 0.2, 0.), (1., 0., 0.15),
    (0.13957039, 0.10565837, 0.017), (0.49368, 0.000511, 0.020),
    (1., 0.4, 0.6-1e-10), (1e-6, 2e-7, 1.5e-7), (1e6, 2e5, 1.5e5),
])
@pytest.mark.parametrize('fraction', [0., 1e-12, 0.4, 1-1e-12, 1.])
def test_physical_boundaries_preserve_mass_shells(masses, fraction):
    physics = FlatDecay()
    physics.m_M, physics.m_l, physics.m_phi = masses
    e_nu, low, high = _decimal_band(masses, fraction)
    band = tb.dalitz_band(*masses, e_nu)
    assert band[0] is not None
    # Away from the precision fallback, small invariant-mass roundoff is
    # amplified in a nearly collapsed band. Also check its mass shells.
    if fraction in (0., 0.4, 1.):
        np.testing.assert_allclose(band, [low, high], rtol=0, atol=2e-14*masses[0])
    for e_phi in (low, (low+high)/2, high, *band):
        rest = np.array(tb.build_rest_momenta(
            physics, e_nu, e_phi, siren.utilities.SIREN_random(219))) / masses[0]
        np.testing.assert_allclose(rest.sum(axis=0), [1, 0, 0, 0], rtol=0, atol=3e-15)
        np.testing.assert_allclose(
            rest[:, 0]**2 - np.sum(rest[:, 1:]**2, axis=1),
            [0, (masses[1]/masses[0])**2, (masses[2]/masses[0])**2],
            rtol=0, atol=3e-14)
        assert np.all(rest[:, 0] >= 0)


@pytest.mark.parametrize('fraction', [0., 0.4, 1.])
@pytest.mark.parametrize('direction', [-math.inf, math.inf])
def test_boundary_roundoff_is_tolerated_but_material_violations_raise(fraction, direction):
    physics = FlatDecay()
    energy, low, high = _decimal_band((physics.m_M, physics.m_l, physics.m_phi), fraction)
    for e_phi in [low, high]:
        rest = np.array(tb.build_rest_momenta(
            physics, np.nextafter(energy, direction), np.nextafter(e_phi, direction),
            siren.utilities.SIREN_random(32)))
        np.testing.assert_allclose(rest.sum(axis=0), [1, 0, 0, 0], atol=1e-15)
        np.testing.assert_allclose(rest[:, 0]**2-np.sum(rest[:, 1:]**2, axis=1),
                                   [0, 0.04, 0.0225], rtol=0, atol=3e-14)
    # At a collapsed endpoint the mass-shell violation is quadratic in
    # this displacement; choose a violation well above floating roundoff.
    outside = low - 1e-5 if direction < 0 else high + 1e-5
    with pytest.raises(ValueError, match='energ'):
        tb.build_rest_momenta(physics, energy, outside, UnusedRandom())


def test_original_endpoint_support_witness():
    energy = 0.49999999999999484
    expected = _decimal_band_at_energy((1., 1e-7, 0.), energy)
    actual = tb.dalitz_band(1., 1e-7, 0., energy)
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-17)
    assert actual[1] > 0.015


@pytest.mark.parametrize('masses', [
    (1., 1e-7, 0.), (1., 0., 1e-7), (1., 1e-7, 2e-7), (1., .2, .15),
])
def test_adjacent_interior_energies_keep_resolved_band_width(masses):
    energy, _, _ = _decimal_band(masses, 1.)
    for _ in range(33):
        low, high = _decimal_band_at_energy(masses, energy)
        actual = tb.dalitz_band(*masses, energy)
        np.testing.assert_allclose(actual, [low, high], rtol=0,
                                   atol=4*np.spacing(float(masses[0])))
        if high-low > 4*np.spacing(float(masses[0])):
            assert actual[1] > actual[0]
        energy = np.nextafter(energy, 0.)


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.asarray])
@pytest.mark.parametrize('masses', [(1., .2, .15), (1., .4, .59999)])
def test_numpy_masses_use_the_same_precision_as_python_floats(dtype, masses):
    physics, promoted = FlatDecay(), FlatDecay()
    values = tuple(dtype(m) for m in masses)
    physics.m_M, physics.m_l, physics.m_phi = values
    exact = tuple(float(m) for m in values)
    promoted.m_M, promoted.m_l, promoted.m_phi = exact
    for fraction in (0., .4, 1.):
        energy, low, high = _decimal_band(exact, fraction)
        assert tb.dalitz_band(*values, energy) == tb.dalitz_band(*exact, energy)
        for e_phi in (low, (low+high)/2, high):
            actual = np.array(tb.build_rest_momenta(
                physics, energy, e_phi, siren.utilities.SIREN_random(219)))
            expected = np.array(tb.build_rest_momenta(
                promoted, energy, e_phi, siren.utilities.SIREN_random(219)))
            np.testing.assert_array_equal(actual, expected)
            np.testing.assert_allclose(actual[:, 0]**2-np.sum(actual[:, 1:]**2, axis=1),
                                       [0, exact[1]**2, exact[2]**2], rtol=0, atol=3e-14)


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.asarray])
def test_numpy_energy_scalars_are_promoted_before_arithmetic(dtype):
    energies = dtype(.2), dtype(.4)
    actual = tb.build_rest_momenta(FlatDecay(), *energies, siren.utilities.SIREN_random(219))
    expected = tb.build_rest_momenta(FlatDecay(), *map(float, energies),
                                     siren.utilities.SIREN_random(219))
    np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize('energy', [.4015659375, .43875*.914, .43875*.915])
def test_returned_band_edges_preserve_shells_at_phi_turning_point(energy):
    physics = FlatDecay()
    expected = _decimal_band_at_energy((1., .2, .15), energy)
    band = tb.dalitz_band(1., .2, .15, energy)
    np.testing.assert_allclose(band, expected, rtol=0, atol=2e-16)
    for e_phi in band:
        p = np.array(tb.build_rest_momenta(
            physics, energy, e_phi, siren.utilities.SIREN_random(219)))
        np.testing.assert_allclose(p[:, 0]**2-np.sum(p[:, 1:]**2, axis=1),
                                   [0, .04, .0225], rtol=0, atol=3e-14)


def test_turning_point_repair_does_not_relax_the_invariant_bound():
    # This was the old band helper's output. Its shell error exceeds the
    # tolerance, so accepting it unchanged would conceal the band defect.
    with pytest.raises(ValueError, match='energ'):
        tb.build_rest_momenta(FlatDecay(), .4015659375, .15000013605343188,
                              UnusedRandom())
    energy = .4*FlatDecay.E_nu_max
    low, high = _decimal_band_at_energy((1., .2, .15), energy)
    for outside in (low-1e-12, high+1e-12):
        with pytest.raises(ValueError, match='energ'):
            tb.build_rest_momenta(FlatDecay(), energy, outside, UnusedRandom())


@pytest.mark.parametrize("pdg", [-321, -211, 211, 321])
@pytest.mark.parametrize("recorded", [True, False])
def test_meson_width_branching_and_helicity(pdg, recorded):
    from test_authoring_bases import _template_record

    beam = siren.resources.processes.BeamDecays
    model = beam.MesonTwoBodyLeptonicDecay(pdg, recorded_channel=recorded)
    mass, tau, branching = ((beam.M_K, beam.TAU_K, beam.BR_K_MUNU)
                            if abs(pdg) == 321 else (beam.M_PI, beam.TAU_PI, beam.BR_PI_MUNU))
    record = _template_record(model.GetPossibleSignatures()[0], mass, mass)
    collection = siren.interactions.InteractionCollection(model.parent, [model])
    assert collection.TotalDecayWidthAllFinalStates(record) == pytest.approx(beam.HBAR / tau, abs=0)
    assert model.TotalDecayWidth(record) / (beam.HBAR / tau) == pytest.approx(1 if recorded else branching)
    assert model.FinalStateProbability(record) == pytest.approx(1 / (4 * math.pi))
    sample = siren.dataclasses.CrossSectionDistributionRecord(record)
    siren.interactions.Decay.SampleFinalState(model, sample, siren.utilities.SIREN_random(42))
    sample.finalize(record)
    assert record.secondary_helicities == ([-0.5] * 2 if pdg > 0 else [0.5] * 2)
    assert record.secondary_momenta[1][0] == pytest.approx((mass**2 - beam.M_MU**2) / (2 * mass))


def test_inverse_boost_keeps_known_mass_when_components_round_to_lightlike():
    parent = [1e10, 0., 0., 1e10]
    with pytest.raises(ValueError, match="explicit parent mass"):
        tb.boost_to_rest(parent, [1., 0., 0., 1.])
    rest = tb.boost_to_rest(parent, [1., 0., 0., 1.], 1., daughter_mass=0.)
    np.testing.assert_allclose(rest, [5e-11, 0., 0., 5e-11], atol=0., rtol=2e-12)
    np.testing.assert_allclose(tb.boost_four_vector(parent, rest, 1., daughter_mass=0.),
                               [1., 0., 0., 1.], atol=0., rtol=2e-12)


@pytest.mark.parametrize("params", [{"pol_z": 1}, {"pol_x": 2, "pol_y": 0, "pol_z": 0},
                                     {"pol_x": 0, "pol_y": math.nan, "pol_z": 0}])
def test_invalid_muon_polarization_raises(params):
    with pytest.raises(ValueError, match="polarization"):
        siren.resources.processes.BeamDecays.MuonThreeBodyDecay._polarization(params)


def test_polarized_muon_energy_and_angular_moments():
    from test_authoring_bases import _template_record

    beam = siren.resources.processes.BeamDecays
    model = beam.MuonThreeBodyDecay(-13)
    record = _template_record(model.GetPossibleSignatures()[0], beam.M_MU, beam.M_MU)
    record.interaction_parameters = dict(pol_x=0., pol_y=0., pol_z=0.75)
    rng = siren.utilities.SIREN_random(159)
    moments = []
    for _ in range(1800):
        sample = siren.dataclasses.CrossSectionDistributionRecord(record)
        model.SampleFinalState(sample, rng)
        sample.finalize(record)
        nue = record.secondary_momenta[2]
        numu = record.secondary_momenta[1]
        moments.append([nue[3] / nue[0], 2 * nue[0] / beam.M_MU,
                        numu[3] / numu[0], 2 * numu[0] / beam.M_MU])
    # Angular density (1 - P cos(theta))/2 and Michel energy law 12 x^2 (1-x).
    angle, energy, mu_angle, mu_energy = np.mean(moments, axis=0)
    assert angle == pytest.approx(-0.75 / 3, abs=0.055)
    assert energy == pytest.approx(0.6, abs=0.025)
    assert mu_angle == pytest.approx(0.75 / 9, abs=0.045)
    assert mu_energy == pytest.approx(0.7, abs=0.025)

    # Averaging over the spin direction removes the linear angular term exactly.
    record.interaction_parameters = {}
    unpolarized = model.FinalStateProbability(record)
    densities = []
    for axis in np.vstack([np.eye(3), -np.eye(3)]):
        record.interaction_parameters = dict(zip(("pol_x", "pol_y", "pol_z"), axis))
        densities.append(model.FinalStateProbability(record))
    assert np.mean(densities) == pytest.approx(unpolarized, rel=1e-12, abs=0)


def test_recursive_density_integrates_to_unity_in_its_declared_measure():
    physics = FlatDecay()
    M, a, b = physics.m_M, physics.m_l, physics.m_phi
    width = _reference_width(physics)
    parent = [M, 0., 0., 0.]
    # Parameterize the pair rest frame directly in s and cos(theta), then
    # integrate the two independent solid angles (4 pi and 2 pi azimuth).
    def marginal(s):
        q = math.sqrt(s)
        E = (M*M + s - a*a) / (2*M)
        p = math.sqrt((E-q)*(E+q))
        k = (s-b*b)/(2*q)
        Eb = q-k
        def density(c):
            t = k * math.sqrt(1-c*c)
            nu = [(E*k+p*k*c)/q, t, 0, (p*k+E*k*c)/q]
            phi = [(E*Eb-p*k*c)/q, -t, 0, (p*Eb-E*k*c)/q]
            return tb.final_state_probability(physics, width, 14, 22,
                    _record(physics, [nu, [M-E, 0, 0, -p], phi], parent))
        return 8 * math.pi**2 * quad(density, -1, 1)[0]
    assert quad(marginal, b*b, (M-a)**2)[0] == pytest.approx(1., rel=2e-8)


def test_a_beam_vertex_can_sample_and_weight_a_physical_kaon_decay():
    beam = siren.resources.processes.BeamDecays
    model = beam.MesonTwoBodyLeptonicDecay(321)
    distributions = [
        siren.dist.PrimaryMass(beam.M_K), siren.dist.Monoenergetic(1.),
        siren.dist.FixedDirection([0., 0., 1.]), siren.dist.PrimaryNeutrinoHelicityDistribution(),
        siren.distributions.SphereVolumePositionDistribution(siren.geometry.Sphere(1., 0.)),
    ]
    primary = siren.Vertex(model.parent, model, distributions=distributions, physical=distributions,
                           kinematics=siren.channels.physical(), weighting=siren.Fixed())
    injector = siren.injection.Injector(events=8, seed=83, detector=siren.detector.DetectorModel(),
                                        primary=primary)
    weighter = siren.injection.Weighter(injector)
    events = injector.generate(events=8, on_failure="raise", on_shortfall="raise")
    assert sum(weighter.event_weight(ev) for ev in events) == pytest.approx(beam.BR_K_MUNU)


def test_exhausted_spin_sampler_does_not_emit_the_last_proposal(monkeypatch):
    from test_authoring_bases import _template_record
    beam = siren.resources.processes.BeamDecays
    model = beam.MuonThreeBodyDecay(13)
    record = _template_record(model.GetPossibleSignatures()[0], beam.M_MU, beam.M_MU)
    record.interaction_parameters = dict(pol_x=0, pol_y=0, pol_z=1)
    sample = siren.dataclasses.CrossSectionDistributionRecord(record)
    monkeypatch.setattr(model, "_polarization_factor", lambda *_: 0.)
    with pytest.raises(RuntimeError, match="exhausted 1000 orientation"):
        model.SampleFinalState(sample, siren.utilities.SIREN_random(11))

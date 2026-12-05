"""Decay angles of polarized DarkNews HNLs: sampled final states against the
density SIREN weights with, and both against the physical distribution.

In the rest frame of the HNL, with z along its direction of flight, the boson X
of N -> nu X goes in direction theta with density rho(cos) = (1 + a cos) / 2.
For a Dirac N of helicity h (DarkNews's h_parent) and a massless left-handed
neutrino, explicit spinor amplitudes give

    Z'     (chiral vector):     a = +h (1 - 2 r^2) / (1 + 2 r^2),  r = m_Z' / m_N
    h'     (chiral scalar):     a = +h
    photon (transition dipole): a = -h

(|M|^2 summed over final spins with explicit Dirac spinors and polarization
vectors; the Z' slope is also the W-boson spin-analysing power of a polarized top
quark, the same V-A vertex with a massless daughter).

h is twice the helicity of an N, which a neutrino beam makes. An antineutrino
beam makes the antiparticle, and CP relates the two: an N-bar of helicity
lambda decays as the mirror image of an N of helicity -lambda, so its boson has
that N's slope. SIREN picks the decay case from the helicity stored on the
parent and the beam that made it; the tests go through that choice.

SIREN's weights use the density for generation and for physics alike, so a
sampler that disagrees with it is not corrected by the weights: the closure of
sampled angles against the density is tested here directly.
"""

import math
import os
import pickle
from unittest.mock import Mock

import numpy as np
import pytest

siren = pytest.importorskip("siren")
dn = pytest.importorskip("DarkNews")

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources",
    "processes",
    "DarkNewsTables",
)

M4 = 0.106  # GeV, the HNL
M_MEDIATOR = 0.030  # GeV, the Z' or h'
# The parent flies off the z axis, so that the rest frame is not built along z.
PARENT_ENERGY = 1.0  # GeV
PARENT_DIRECTION = np.array([0.48, -0.36, 0.80])


def _load():
    """DarkNewsDecay.py of the source tree, as a module."""
    path = os.path.join(DARKNEWS_DIR, "DarkNewsDecay.py")
    return _util.load_module("siren_test_darknews_decay_angles", path)


# DarkNews decay cases of a Dirac N4 for its h_parent (-1 or +1): the three
# bosons X of the module docstring.
def _dilepton(model, h_parent):
    """N4 -> nu e- e+ in `model`."""
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=h_parent, TheoryModel=model)


def _vector_case(h_parent, m4=M4, mzprime=M_MEDIATOR):
    """N4 -> nu Z'(-> e+ e-) in the three-portal benchmark; the Z' is on shell for the default masses (GeV)."""
    model = dn.model.ThreePortalModel(m4=m4, mzprime=mzprime, Umu4=math.sqrt(2.0e-10), UD4=1.0,
                                      epsilon=8e-4, gD=2.0, HNLtype="dirac")
    return _dilepton(model, h_parent)


def _scalar_case(h_parent):
    """N4 -> nu h'(-> e+ e-), the h' on shell."""
    model = dn.model.GenericHNLModel(m4=M4, mhprime=M_MEDIATOR, s_mu4=1e-3, deS=1e-5, HNLtype="dirac")
    return _dilepton(model, h_parent)


def _photon_case(h_parent):
    """N4 -> nu gamma through a transition magnetic moment."""
    model = dn.model.GenericHNLModel(m4=M4, mu_tr_mu4=6e-7, HNLtype="dirac")
    return dn.processes.FermionSinglePhotonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, h_parent=h_parent, TheoryModel=model)


CASES = {"vector": _vector_case, "scalar": _scalar_case, "photon": _photon_case}


BEAMS = [ParticleType.NuMu, ParticleType.NuMuBar]
BEAM_IDS = ["nu", "nubar"]


def _reference_slope(kind, beam, helicity):
    """Slope of the boson for a parent of physical `helicity` made by `beam`."""
    # an N has h = 2 helicity; an N-bar decays as an N of the opposite helicity (CP)
    h = 2.0 * helicity if beam == ParticleType.NuMu else -2.0 * helicity
    if kind == "vector":
        r2 = (M_MEDIATOR / M4) ** 2
        return h * (1.0 - 2.0 * r2) / (1.0 + 2.0 * r2)
    return {"scalar": +h, "photon": -h}[kind]


def _parent_record(decay, helicity, at_rest=False):
    """An HNL of physical `helicity`, with PARENT_ENERGY along PARENT_DIRECTION or at rest."""
    record = siren.dataclasses.InteractionRecord()
    record.signature = decay.GetPossibleSignatures()[0]
    record.primary_mass = decay.dec_case.m_parent
    if at_rest:
        record.primary_momentum = [record.primary_mass, 0.0, 0.0, 0.0]
    else:
        momentum = math.sqrt(PARENT_ENERGY**2 - record.primary_mass**2)
        axis = PARENT_DIRECTION / np.linalg.norm(PARENT_DIRECTION)
        record.primary_momentum = [PARENT_ENERGY, *(momentum * axis)]
    record.primary_helicity = helicity
    return record


def _selected_decay(module, case, beam, helicity):
    """The decay case SIREN uses for a parent of physical `helicity` made by `beam`."""
    decays = [module.PyDarkNewsDecay(case(h)) for h in (-1, +1)]
    module.assign_helicity_cases(decays, beam)
    selected = [d for d in decays if d.TotalDecayWidthAllFinalStates(_parent_record(d, helicity)) > 0]
    assert len(selected) == 1
    return selected[0]


def _boost(p, beta):
    """Boost the four-vector p = (E, px, py, pz) by the velocity beta."""
    b2 = float(np.dot(beta, beta))
    if b2 == 0:
        return np.array(p, dtype=float)
    gamma = 1.0 / math.sqrt(1.0 - b2)
    bp = float(np.dot(beta, p[1:]))
    return np.array([gamma * (p[0] + bp), *(np.array(p[1:]) + ((gamma - 1.0) * bp / b2 + gamma * p[0]) * np.array(beta))])


def _parent_velocity(record):
    """Lab velocity of the parent, in units of c."""
    return np.array(record.primary_momentum[1:]) / record.primary_momentum[0]


def _parent_axis(record):
    """Direction of flight of the parent; z, by SIREN's convention, for a parent at rest."""
    beta = _parent_velocity(record)
    speed = np.linalg.norm(beta)
    return beta / speed if speed > 0 else np.array([0.0, 0.0, 1.0])


def _boson_cos(record, secondary_momenta):
    """cos(theta) of the photon or e+ e- pair in the parent rest frame, from the parent's axis."""
    types = list(record.signature.secondary_types)
    momenta = dict(zip(types, (np.array(p, dtype=float) for p in secondary_momenta)))
    visible = momenta[ParticleType.Gamma] if ParticleType.Gamma in momenta else (
        momenta[ParticleType.EMinus] + momenta[ParticleType.EPlus])
    rest = _boost(visible, -_parent_velocity(record))
    return float(np.dot(rest[1:], _parent_axis(record)) / np.linalg.norm(rest[1:]))


def _record_at(decay, helicity, at_rest, cos_x, phi=1.1, lepton_direction=None):
    """The parent's decay with the boson at cos(theta) = cos_x in its rest frame
    (and e- along lepton_direction, default e1, in the rest frame of a Z' or h')."""
    record = _parent_record(decay, helicity, at_rest)
    case = decay.dec_case
    m_x = 0.0 if isinstance(case, dn.processes.FermionSinglePhotonDecay) else (
        case.mzprime if case.vector_on_shell else case.mhprime)
    p_star = (case.m_parent**2 - m_x**2) / (2.0 * case.m_parent)
    beta = _parent_velocity(record)
    axis = _parent_axis(record)
    e1 = np.cross(axis, [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    sin_x = math.sqrt(1.0 - cos_x**2)
    direction = sin_x * math.cos(phi) * e1 + sin_x * math.sin(phi) * e2 + cos_x * axis
    nu = _boost([p_star, *(-p_star * direction)], beta)
    if m_x == 0:
        visible = {ParticleType.Gamma: _boost([p_star, *(p_star * direction)], beta)}
    else:
        # the decay's own lepton mass, so that the pair has the mediator's mass
        # (the density is zero off it)
        m_e = case.mm
        p_e = math.sqrt(m_x**2 / 4.0 - m_e**2)
        x_velocity = p_star / math.sqrt(p_star**2 + m_x**2) * direction
        n = e1 if lepton_direction is None else np.asarray(lepton_direction, dtype=float)
        visible = {ParticleType.EMinus: _boost(_boost([m_x / 2.0, *(p_e * n)], x_velocity), beta),
                   ParticleType.EPlus: _boost(_boost([m_x / 2.0, *(-p_e * n)], x_velocity), beta)}
    record.secondary_momenta = [list(visible.get(t, nu)) for t in record.signature.secondary_types]
    return record


def _density(decay, helicity, at_rest, cos_x):
    """The density of the boson's cos(theta). For Z' -> e+ e- the density also
    depends on the e- direction in the rest frame of the Z' (the Z' polarization
    is followed; test_darknews_zprime_polarization.py tests that part), so it is
    integrated over that direction: exactly, since it is quadratic in it."""
    case = decay.dec_case
    if not (isinstance(case, dn.processes.FermionDileptonDecay) and case.vector_on_shell):
        record = _record_at(decay, helicity, at_rest, cos_x)
        assert _boson_cos(record, record.secondary_momenta) == pytest.approx(cos_x, abs=1e-9)
        return decay.FinalStateProbability(record)
    nodes, weights = np.polynomial.legendre.leggauss(4)
    phis = (np.arange(6) + 0.5) * 2.0 * np.pi / 6
    total = 0.0
    for c, w in zip(nodes, weights):
        for phi_e in phis:
            s = math.sqrt(1.0 - c**2)
            record = _record_at(decay, helicity, at_rest, cos_x,
                                lepton_direction=[s * math.cos(phi_e), s * math.sin(phi_e), c])
            assert _boson_cos(record, record.secondary_momenta) == pytest.approx(cos_x, abs=1e-9)
            total += w * (2.0 * np.pi / 6) * decay.FinalStateProbability(record)
    return total


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("beam", BEAMS, ids=BEAM_IDS)
@pytest.mark.parametrize("kind", ["vector", "scalar", "photon"])
def test_density_is_the_physical_distribution(kind, beam, helicity, at_rest):
    """The density SIREN weights with is normalized and has the reference slope."""
    decay = _selected_decay(_load(), CASES[kind], beam, helicity)
    nodes, weights = np.polynomial.legendre.leggauss(6)
    rho = np.array([_density(decay, helicity, at_rest, c) for c in nodes])
    assert np.sum(weights * rho) == pytest.approx(1.0, rel=1e-9)
    # rho = (1 + a cos) / 2, so <cos> = a / 3
    assert 3.0 * np.sum(weights * nodes * rho) == pytest.approx(_reference_slope(kind, beam, helicity), abs=1e-9)


def _sample(decay, helicity, at_rest, count, seed):
    """cos(theta) of the boson for `count` decays drawn by SIREN, with conservation checks."""
    rng = siren.utilities.SIREN_random(seed)
    case = decay.dec_case
    masses = {ParticleType.Gamma: 0.0, ParticleType.NuLight: 0.0, ParticleType.NuLightBar: 0.0,
              ParticleType.EMinus: getattr(case, "mm", None), ParticleType.EPlus: getattr(case, "mp", None)}
    cosines = []
    for _ in range(count):
        record = _parent_record(decay, helicity, at_rest)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        decay.SampleFinalState(sampled, rng)
        sampled.finalize(record)
        momenta = np.array(record.secondary_momenta, dtype=float)
        np.testing.assert_allclose(momenta.sum(axis=0), record.primary_momentum, rtol=0, atol=1e-12)
        for kind, p, mass in zip(record.signature.secondary_types, momenta, record.secondary_masses):
            assert mass == masses[kind]
            assert p[0] ** 2 - p[1:] @ p[1:] == pytest.approx(masses[kind] ** 2, abs=1e-12)
        if ParticleType.Gamma not in record.signature.secondary_types:
            pair = momenta[[i for i, t in enumerate(record.signature.secondary_types)
                            if t in (ParticleType.EMinus, ParticleType.EPlus)]].sum(axis=0)
            m_x = case.mzprime if case.vector_on_shell else case.mhprime
            assert math.sqrt(pair[0] ** 2 - pair[1:] @ pair[1:]) == pytest.approx(m_x, rel=1e-9)
        cosines.append(_boson_cos(record, record.secondary_momenta))
    return np.array(cosines)


@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("beam,at_rest", [(ParticleType.NuMu, False), (ParticleType.NuMuBar, False), (ParticleType.NuMu, True)],
                         ids=["nu", "nubar", "nu at rest"])
@pytest.mark.parametrize("kind", ["vector", "scalar", "photon"])
def test_sampled_angles_follow_the_density(kind, beam, at_rest, helicity):
    """Boson angles that SIREN draws with the installed DarkNews close against the
    density SIREN weights with, and their mean gives the reference slope."""
    decay = _selected_decay(_load(), CASES[kind], beam, helicity)
    count = 4000
    seed = 20261202 + int(20 * helicity) + len(kind) + 100 * BEAMS.index(beam) + 1000 * at_rest
    cosines = _sample(decay, helicity, at_rest, count, seed)

    # Counts in ten bins of cos(theta) against the density integrated over each bin.
    edges = np.linspace(-1.0, 1.0, 11)
    nodes, weights = np.polynomial.legendre.leggauss(4)
    expected = []
    for low, high in zip(edges[:-1], edges[1:]):
        half = 0.5 * (high - low)
        expected.append(half * sum(w * _density(decay, helicity, at_rest, low + half * (x + 1.0))
                                   for x, w in zip(nodes, weights)))
    expected = count * np.array(expected)
    assert expected.sum() == pytest.approx(count, rel=1e-9)
    observed, _ = np.histogram(cosines, edges)
    chi2 = float(np.sum((observed - expected) ** 2 / expected))
    assert chi2 < 27.88, (chi2, observed.tolist(), expected.round(1).tolist())  # p = 0.001 at 9 dof

    slope = 3.0 * cosines.mean()
    error = 3.0 * cosines.std() / math.sqrt(count)
    assert abs(slope - _reference_slope(kind, beam, helicity)) < 4.0 * error, (slope, error)


@pytest.mark.parametrize("reuse_integrator", [False, True])
def test_three_body_decay_samples_on_installed_darknews(reuse_integrator, monkeypatch):
    """Off-shell mediators: SIREN calls DarkNews's SamplePS once, with arguments
    the released DarkNews accepts (existing_integrator only when SIREN holds a
    trained VEGAS integrator, as after unpickling), and samples valid decays."""
    module = _load()
    # m_Z' above m_N: N -> nu e+ e- through an off-shell Z'
    decay = module.PyDarkNewsDecay(_vector_case(-1, m4=0.15, mzprime=1.25))
    module.assign_helicity_cases([decay], ParticleType.NuMu)
    assert decay.dec_case.vector_off_shell and decay.dec_case.scalar_off_shell
    assert decay.DensityVariables() == "t,u,c3,phi34"
    if reuse_integrator:
        import vegas
        trained = vegas.Integrator(4 * [[0., 1.]], uses_jac=True)
        decay.decay_integrator = pickle.loads(pickle.dumps(trained))
    sampler = Mock(wraps=decay.dec_case.SamplePS)
    monkeypatch.setattr(decay.dec_case, "SamplePS", sampler)
    rng = siren.utilities.SIREN_random(7)
    for _ in range(20):
        record = _parent_record(decay, -0.5)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        decay.SampleFinalState(sampled, rng)
        sampled.finalize(record)
        momenta = np.array(record.secondary_momenta, dtype=float)
        np.testing.assert_allclose(momenta.sum(axis=0), record.primary_momentum, rtol=0, atol=1e-9)
        assert decay.DifferentialDecayWidth(record) > 0
    # the points DarkNews drew, one row per variable (t, u, c3, phi34)
    assert decay.PS_samples.shape[0] == 4
    if reuse_integrator:
        sampler.assert_called_once_with(existing_integrator=decay.decay_integrator)
    else:
        sampler.assert_called_once_with()


def _three_body_point(case, point):
    """DarkNews's variables (t, u, c3) at a point (t, u, c3, phi34) of the unit
    hypercube of its decay integrand, and its differential width there."""
    masses = (case.m_parent, case.mm, case.mp, case.m_daughter)
    t_min, t_max = dn.phase_space.three_body_tmin(*masses), dn.phase_space.three_body_tmax(*masses)
    t = t_min + (t_max - t_min) * point[0]
    u_min, u_max = dn.phase_space.three_body_umin(*masses, t), dn.phase_space.three_body_umax(*masses, t)
    u = u_min + (u_max - u_min) * point[1]
    c3 = 2.0 * point[2] - 1.0
    v = sum(m * m for m in masses) - t - u
    width = float(dn.decay_rates.diff_gamma_Ni_to_Nj_ell_ell([t, u, v, c3, 2.0 * math.pi * point[3]], case))
    return np.array([t, u, c3]), width


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("beam", BEAMS, ids=BEAM_IDS)
def test_three_body_momenta_are_those_of_the_point_drawn(beam, helicity, at_rest, monkeypatch):
    """Off-shell mediators: SIREN draws a point of DarkNews's decay integrand and
    writes its momenta. The density of the record written is the integrand at
    that point, so the momenta are read back as the point that made them. A
    parent at rest has no direction of flight; its decay is built about z and
    its daughters must be finite.

    The integrand is that of an N made by a neutrino. A parent made by an
    antineutrino decays as its CP image, which exchanges e- and e+, so its e+
    is where the point has DarkNews's l-."""
    module = _load()
    decay = _selected_decay(module, lambda h: _vector_case(h, m4=0.15, mzprime=1.25), beam, helicity)
    assert decay.DensityVariables() == "t,u,c3,phi34"
    drawn = []
    draw_point = decay.GetPSSample
    monkeypatch.setattr(decay, "GetPSSample", lambda random: drawn.append(draw_point(random)) or drawn[-1])
    masses = {ParticleType.EMinus: decay.dec_case.mm, ParticleType.EPlus: decay.dec_case.mp,
              ParticleType.NuLight: 0.0, ParticleType.NuLightBar: 0.0}
    rng = siren.utilities.SIREN_random(77)
    for _ in range(50):
        record = _parent_record(decay, helicity, at_rest)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        decay.SampleFinalState(sampled, rng)
        sampled.finalize(record)
        momenta = np.array(record.secondary_momenta, dtype=float)
        assert np.all(np.isfinite(momenta))
        np.testing.assert_allclose(momenta.sum(axis=0), record.primary_momentum, rtol=0, atol=1e-12)
        for kind, p in zip(record.signature.secondary_types, momenta):
            assert p[0] ** 2 - p[1:] @ p[1:] == pytest.approx(masses[kind] ** 2, abs=1e-12)
        variables, width = _three_body_point(decay.dec_case, drawn[-1])
        # the selected case carries the parent's whole width, so this is the shape itself
        assert decay.DifferentialDecayWidth(record) == pytest.approx(width, rel=1e-6, abs=0)
        # Read (t, u, c3) back from the momenta, with DarkNews's l- and l+ (the
        # e+ and e- of a parent made by an antineutrino): t = (l- + l+)^2,
        # u = (l- + nu)^2 and c3 the cosine of the l+ in the parent's rest
        # frame, about its direction of flight.
        by_type = dict(zip(record.signature.secondary_types, momenta))
        l_minus, l_plus = by_type[ParticleType.EMinus], by_type[ParticleType.EPlus]
        if beam == ParticleType.NuMuBar:
            l_minus, l_plus = l_plus, l_minus
        nu = by_type[ParticleType.NuLightBar if ParticleType.NuLightBar in by_type else ParticleType.NuLight]
        pair, minus_nu = l_minus + l_plus, l_minus + nu
        rest_plus = _boost(l_plus, -_parent_velocity(record))
        read_back = [pair[0] ** 2 - pair[1:] @ pair[1:], minus_nu[0] ** 2 - minus_nu[1:] @ minus_nu[1:],
                     rest_plus[1:] @ _parent_axis(record) / np.linalg.norm(rest_plus[1:])]
        np.testing.assert_allclose(read_back, variables, rtol=0, atol=1e-9)
    assert len(drawn) == 50


def test_two_body_rest_momenta_reject_closed_lepton_pair():
    """The two-body momenta of a closed channel are refused: a 0.8 MeV mediator
    cannot decay to e+ e- (2 m_e = 1.022 MeV)."""
    module = _load()
    with pytest.raises(ValueError, match="threshold"):
        module._two_body_rest_momenta(0.0008, 0.000511, 0.000511, np.array([0., 0., 1.]))

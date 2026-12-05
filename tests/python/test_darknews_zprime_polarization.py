"""N -> nu Z'(-> l- l+) with the Z' polarization followed: SIREN's density
against an explicit-spinor |M|^2 and against helicity-amplitude predictions,
and SIREN's sampled decays against the density.

A polarized HNL makes a polarized Z'. For m_Z' << m_N the Z' is mostly
longitudinal (a fraction F_L = 1 / (1 + 2 r^2), r = m_Z' / m_N), so l- goes as
sin^2(theta*) about the Z' direction rather than isotropically. The Z' helicity
is correlated with its direction, and its helicity 0 and transverse states
interfere in the l- azimuth. SIREN's weights use the density for generation
and for physics alike, so the sampler has to follow it; that is tested here
directly. The density itself is tested against an amplitude built in this file
from Dirac spinors and polarization vectors, which shares no code with
DarkNewsDecay.py.

As in test_darknews_decay_angles.py, the record carries the physical helicity
of the parent and the decay case is the one SIREN picks for it from the beam
that made the parent. An antineutrino beam makes the antiparticle; it decays,
by CP, as the mirror image of the particle of opposite helicity, with l- and
l+ exchanged. A parent at rest is polarized along z.
"""

import math
import os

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

# The benchmark: a 106 MeV Dirac HNL and a 30 MeV Z' that decays to e+ e-.
M4 = 0.106  # GeV
M_ZPRIME = 0.030  # GeV
PARENT_ENERGY = 1.0  # GeV
# The parent flies off the z axis, so that the rest frame is not built along z.
PARENT_DIRECTION = np.array([0.48, -0.36, 0.80])

# The charged leptons l- and l+ of the decays, e or mu
NEGATIVE = (ParticleType.EMinus, ParticleType.MuMinus)
POSITIVE = (ParticleType.EPlus, ParticleType.MuPlus)


# ----------------------------------------------------------------- decay cases
def _load():
    """DarkNewsDecay.py of the source tree, as a module."""
    path = os.path.join(DARKNEWS_DIR, "DarkNewsDecay.py")
    return _util.load_module("siren_test_darknews_zprime_polarization", path)


def _vector_case(h_parent, hnl_type="dirac", axial=None, lepton="electron", parent_mass=M4, mzprime=M_ZPRIME,
                 daughter_mass=None, vertex=None):
    """DarkNews's decay N -> nu Z'(-> l- l+), the Z' on shell, for h_parent (masses in GeV).

    Without daughter_mass: N4 -> nu Z' in the three-portal benchmark. With
    daughter_mass: N5 -> N4 Z', the N4 of daughter_mass, through the
    three-portal mixings, or through the transition coupling d_45 = vertex
    (which may be complex) when vertex is given. axial sets the Z' lepton
    couplings to Da = axial * Dv; lepton is "electron" or "muon".
    """
    mixing = math.sqrt(2.0e-10)
    lepton = getattr(dn.pdg, lepton)
    if daughter_mass is None:
        model = dn.model.ThreePortalModel(m4=parent_mass, mzprime=mzprime, Umu4=mixing, UD4=1.0,
                                          epsilon=8e-4, gD=2.0, HNLtype=hnl_type)
        parent, daughter = dn.pdg.neutrino4, dn.pdg.nulight
    elif vertex is not None:
        model = dn.model.GenericHNLModel(m4=daughter_mass, m5=parent_mass, mzprime=mzprime, d_45=vertex,
                                         deV=1e-3, deA=(axial or 0) * 1e-3, HNLtype=hnl_type)
        parent, daughter = dn.pdg.neutrino5, dn.pdg.neutrino4
    else:
        model = dn.model.ThreePortalModel(m4=daughter_mass, m5=parent_mass, mzprime=mzprime, Umu4=mixing, Umu5=mixing,
                                          UD4=math.sqrt(0.5), UD5=math.sqrt(0.5), epsilon=8e-4, gD=2.0,
                                          HNLtype=hnl_type)
        parent, daughter = dn.pdg.neutrino5, dn.pdg.neutrino4
    case = dn.processes.FermionDileptonDecay(
        nu_parent=parent, nu_daughter=daughter, final_lepton1=lepton,
        final_lepton2=-lepton, h_parent=h_parent, TheoryModel=model)
    assert case.vector_on_shell and case.scalar_off_shell
    if axial is not None:
        case.Da = axial * case.Dv
    return case


def _scalar_case(h_parent):
    """N4 -> nu h'(-> e+ e-), the h' on shell."""
    model = dn.model.GenericHNLModel(m4=M4, mhprime=M_ZPRIME, s_mu4=1e-3, deS=1e-5, HNLtype="dirac")
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=h_parent, TheoryModel=model)


def _photon_case(h_parent):
    """N4 -> nu gamma through a transition magnetic moment."""
    model = dn.model.GenericHNLModel(m4=M4, mu_tr_mu4=6e-7, HNLtype="dirac")
    return dn.processes.FermionSinglePhotonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, h_parent=h_parent, TheoryModel=model)


def _parent_record(decay, helicity, at_rest):
    """An HNL of physical `helicity`, with PARENT_ENERGY along PARENT_DIRECTION or at rest."""
    record = siren.dataclasses.InteractionRecord()
    record.signature = decay.GetPossibleSignatures()[0]
    m = decay.dec_case.m_parent
    record.primary_mass = m
    if at_rest:
        record.primary_momentum = [m, 0.0, 0.0, 0.0]
    else:
        momentum = math.sqrt(PARENT_ENERGY**2 - m**2)
        record.primary_momentum = [PARENT_ENERGY, *(momentum * PARENT_DIRECTION / np.linalg.norm(PARENT_DIRECTION))]
    record.primary_helicity = helicity
    return record


def _selected_decay(module, make_case, beam, helicity):
    """The decay case SIREN uses for a parent of physical `helicity` made by `beam`."""
    decays = [module.PyDarkNewsDecay(make_case(h)) for h in (-1, +1)]
    module.assign_helicity_cases(decays, beam)
    selected = [d for d in decays if d.TotalDecayWidthAllFinalStates(_parent_record(d, helicity, False)) > 0]
    assert len(selected) == 1
    return selected[0]


# ------------------------------------------------------------------ kinematics
def _boost(p, gamma_beta):
    """p from the rest frame of a body to the frame where it has gamma * beta = gamma_beta."""
    p = np.asarray(p, dtype=float)
    gb = np.asarray(gamma_beta, dtype=float)
    gamma = math.sqrt(1.0 + gb @ gb)
    gbp = gb @ p[1:]
    return np.concatenate([[gamma * p[0] + gbp], p[1:] + gb * (gbp / (gamma + 1.0) + p[0])])


def _mdot(a, b):
    """Minkowski product of four-vectors, metric (+,-,-,-)."""
    return a[0] * b[0] - a[1:] @ b[1:]


def _parent_frame(record):
    """Right-handed axes (e1, e2, n) with n the direction of flight; z for a parent at rest."""
    p = np.array(record.primary_momentum[1:], dtype=float)
    axis = p / np.linalg.norm(p) if np.linalg.norm(p) > 0 else np.array([0.0, 0.0, 1.0])
    e1 = np.cross(axis, [1.0, 0.0, 0.0])
    e1 /= np.linalg.norm(e1)
    return e1, np.cross(axis, e1), axis


def _helicity_axes(axis, boson_direction):
    """The Z' helicity frame: z* along the Z', y* along axis x z*, x* = y* x z*."""
    y = np.cross(axis, boson_direction)
    y /= np.linalg.norm(y)
    return np.cross(y, boson_direction), y, boson_direction


def _rest_frame_momenta(case, frame, cos_x, phi_x, cos_s, phi_s):
    """nu, l-, l+ in the parent's rest frame (lab orientation): the Z' at (cos_x, phi_x)
    from the direction of flight; l- at (cos_s, phi_s) in the Z' helicity frame,
    reached from the parent's rest frame by a boost along the Z'."""
    e1, e2, axis = frame
    m_parent, m_boson, m_lepton, m_daughter = case.m_parent, case.mzprime, case.mm, case.m_daughter
    p = math.sqrt((m_parent**2 - (m_boson + m_daughter) ** 2) * (m_parent**2 - (m_boson - m_daughter) ** 2)) / (2.0 * m_parent)
    sx = math.sqrt(1.0 - cos_x**2)
    nx = sx * math.cos(phi_x) * e1 + sx * math.sin(phi_x) * e2 + cos_x * axis
    q = np.array([math.sqrt(p**2 + m_boson**2), *(p * nx)])
    k = np.array([math.sqrt(p**2 + m_daughter**2), *(-p * nx)])
    xs, ys, zs = _helicity_axes(axis, nx)
    ss = math.sqrt(1.0 - cos_s**2)
    ns = ss * math.cos(phi_s) * xs + ss * math.sin(phi_s) * ys + cos_s * zs
    pl = math.sqrt(m_boson**2 / 4.0 - m_lepton**2)
    p1 = _boost([m_boson / 2.0, *(pl * ns)], q[1:] / m_boson)
    p2 = _boost([m_boson / 2.0, *(-pl * ns)], q[1:] / m_boson)
    return k, p1, p2


def _record_at(decay, helicity, at_rest, cos_x, phi_x, cos_s, phi_s):
    """A record of the parent's decay with the Z' and l- at the given angles (_rest_frame_momenta)."""
    record = _parent_record(decay, helicity, at_rest)
    k, p1, p2 = _rest_frame_momenta(decay.dec_case, _parent_frame(record), cos_x, phi_x, cos_s, phi_s)
    to_lab = np.array(record.primary_momentum[1:]) / record.primary_mass
    momenta = []
    for kind in record.signature.secondary_types:
        momenta.append(list(_boost(p1 if kind in NEGATIVE else p2 if kind in POSITIVE else k, to_lab)))
    record.secondary_momenta = momenta
    return record


def _rest_frame_secondaries(record):
    """(daughter, l-, l+) of a record, boosted to the parent's rest frame."""
    to_rest = -np.array(record.primary_momentum[1:]) / record.primary_mass
    found = {}
    for kind, p in zip(record.signature.secondary_types, record.secondary_momenta):
        name = "minus" if kind in NEGATIVE else "plus" if kind in POSITIVE else "daughter"
        found[name] = _boost(np.array(p, dtype=float), to_rest)
    return found["daughter"], found["minus"], found["plus"]


def _angles(record):
    """(cos_x, cos*, phi*) of a record, defined as in _rest_frame_momenta."""
    _, p1, p2 = _rest_frame_secondaries(record)
    q = p1 + p2
    m_x = math.sqrt(_mdot(q, q))
    axis = _parent_frame(record)[2]
    nx = q[1:] / np.linalg.norm(q[1:])
    xs, ys, zs = _helicity_axes(axis, nx)
    n = _boost(p1, -q[1:] / m_x)[1:]
    n /= np.linalg.norm(n)
    return float(nx @ axis), float(n @ zs), float(math.atan2(n @ ys, n @ xs))


# ------------------------------------------------- explicit-spinor reference |M|^2
# Dirac representation, metric (+,-,-,-), the parent at rest with its spin
# along z. Nothing here comes from SIREN or DarkNews.
_I2, _Z2 = np.eye(2), np.zeros((2, 2))
_SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex),
        np.array([[1, 0], [0, -1]], complex)]
_G0 = np.block([[_I2, _Z2], [_Z2, -_I2]]).astype(complex)
_GAMMA = [_G0] + [np.block([[_Z2, s], [-s, _Z2]]) for s in _SIG]
_G5 = np.block([[_Z2, _I2], [_I2, _Z2]]).astype(complex)
_PL, _PR = (np.eye(4) - _G5) / 2, (np.eye(4) + _G5) / 2
_METRIC = np.diag([1.0, -1.0, -1.0, -1.0])
_ETA = [np.array([1, 0], complex), np.array([0, 1], complex)]


def _slash(k):
    """gamma^mu k_mu."""
    k_lower = _METRIC @ k
    return sum(_GAMMA[mu] * k_lower[mu] for mu in range(4))


def _bar(u):
    """The Dirac adjoint u^dagger gamma^0."""
    return u.conj() @ _G0


def _u(p4, m, eta):
    """Dirac u(p) for the two-spinor eta (an orthonormal basis of eta sums to pslash + m)."""
    sp = sum(_SIG[i] * p4[1 + i] for i in range(3))
    return np.concatenate([math.sqrt(p4[0] + m) * eta, sp @ eta / math.sqrt(p4[0] + m)])


def _v(p4, m, eta):
    """Dirac v(p) (an orthonormal basis of eta sums to pslash - m)."""
    sp = sum(_SIG[i] * p4[1 + i] for i in range(3))
    return np.concatenate([sp @ eta / math.sqrt(p4[0] + m), math.sqrt(p4[0] + m) * eta])


def _polarizations(q, m):
    """Three polarization vectors of a massive vector: two transverse, one longitudinal."""
    n = q[1:] / np.linalg.norm(q[1:])
    t1 = np.cross(n, [0.3, -0.5, 0.8])
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(n, t1)
    long = np.concatenate([[np.linalg.norm(q[1:]) / m], q[0] / m * n])
    return [np.concatenate([[0.0], t1]), np.concatenate([[0.0], t2]), long]


def _spinor_msq(case, sz, k, p1, p2, antiparticle=False, coherent=True):
    """|M|^2 summed over final spins for N(at rest, S_z = sz) -> nu(k) [Z' -> l-(p1) l+(p2)],
    with the momenta in the frame where the parent's spin axis is z.

    The N vertex is ubar(k) gamma^mu P_L u(P). A Majorana N (case.HNLtype) adds
    the charge-conjugate channel, so that its vertex is
    ubar(k) gamma^mu (g P_L - g* P_R) u(P), with g = Dih. The two channels
    interfere only for a massive daughter (case.m_daughter); coherent=False
    leaves that interference out. antiparticle is the N-bar of a
    Dirac N, vertex vbar(P) gamma^mu P_L v(k), with sz its physical spin. The
    lepton vertex is ubar(p1) gamma^nu (cV - cA gamma^5) v(p2), with cV, cA the
    case's Dv, Da.
    """
    m_parent, m_lepton = case.m_parent, case.mm
    cv, ca = float(np.real(case.Dv)), float(np.real(case.Da))
    m_daughter = case.m_daughter
    if str(case.HNLtype).lower() != "majorana":
        projectors = [_PL]
    else:
        left, right = case.Dih * _PL, -np.conj(case.Dih) * _PR
        projectors = [left + right] if coherent else [left, right]
    eps = _polarizations(p1 + p2, case.mzprime)
    rest = np.zeros(2, complex)
    # a v spinor of physical spin up has the two-spinor of spin down
    rest[0 if (sz > 0) != antiparticle else 1] = 1.0
    if antiparticle:
        parent = np.concatenate([[0, 0], math.sqrt(2 * m_parent) * rest])
    else:
        parent = np.concatenate([math.sqrt(2 * m_parent) * rest, [0, 0]])
    lepton_vertex = cv * np.eye(4) - ca * _G5
    total = 0.0
    for projector in projectors:
        for eta_nu in _ETA:
            if antiparticle:
                nu_current = [_bar(parent) @ _slash(e) @ projector @ _v(k, m_daughter, eta_nu) for e in eps]
            else:
                nu_current = [_bar(_u(k, m_daughter, eta_nu)) @ _slash(e) @ projector @ parent for e in eps]
            for eta1 in _ETA:
                for eta2 in _ETA:
                    ub1, v2 = _bar(_u(p1, m_lepton, eta1)), _v(p2, m_lepton, eta2)
                    lepton_current = [ub1 @ _slash(e) @ lepton_vertex @ v2 for e in eps]
                    total += abs(sum(a * b for a, b in zip(nu_current, lepton_current))) ** 2
    return total


def _rotate_to_z(p, frame):
    """A four-vector from the lab orientation to the one where the direction of flight is z."""
    e1, e2, axis = frame
    return np.array([p[0], p[1:] @ e1, p[1:] @ e2, p[1:] @ axis])


def test_reference_spinors_and_polarizations():
    """The reference's own algebra: spin sums and the polarization sum."""
    p4 = np.array([0.5, 0.1, -0.2, 0.3])
    m = math.sqrt(_mdot(p4, p4))
    u_sum = sum(np.outer(_u(p4, m, e), _bar(_u(p4, m, e))) for e in _ETA)
    v_sum = sum(np.outer(_v(p4, m, e), _bar(_v(p4, m, e))) for e in _ETA)
    np.testing.assert_allclose(u_sum, _slash(p4) + m * np.eye(4), atol=1e-14)
    np.testing.assert_allclose(v_sum, _slash(p4) - m * np.eye(4), atol=1e-14)
    eps = _polarizations(p4, m)
    polarization_sum = sum(np.outer(e, e) for e in eps)
    expected = -np.linalg.inv(_METRIC) + np.outer(p4, p4) / m**2
    np.testing.assert_allclose(polarization_sum, expected, atol=1e-14)


# --------------------------------------------------------------------- the tests
def test_density_variables():
    """An on-shell Z' has a density in its angle and the l- direction (its
    polarization is followed); an h' or a photon in the boson angle alone."""
    module = _load()
    assert _selected_decay(module, _vector_case, ParticleType.NuMu, -0.5).DensityVariables() == "cost,cost_lepton,phi_lepton"
    assert _selected_decay(module, _scalar_case, ParticleType.NuMu, -0.5).DensityVariables() == "cost"
    assert _selected_decay(module, _photon_case, ParticleType.NuMu, -0.5).DensityVariables() == "cost"


# N5 (0.30 GeV) -> N4 (0.10 GeV) Z' (0.12 GeV), Majorana
MAJORANA_HEAVY_DAUGHTER = {"hnl_type": "majorana", "axial": 0.4, "parent_mass": 0.30, "mzprime": 0.12,
                           "daughter_mass": 0.10}

# name: (beam, options of _vector_case)
SPINOR_CASES = {
    "dirac nu": (ParticleType.NuMu, {}),
    "dirac nu V+A": (ParticleType.NuMu, {"axial": 0.4}),
    "dirac nubar V+A": (ParticleType.NuMuBar, {"axial": 0.4}),
    "majorana nu V+A": (ParticleType.NuMu, {"hnl_type": "majorana", "axial": 0.4}),
    "majorana nubar V+A": (ParticleType.NuMuBar, {"hnl_type": "majorana", "axial": 0.4}),
    # a heavy daughter, 0.10 GeV: the two charge channels of a Majorana N interfere
    "majorana nu V+A heavy daughter": (ParticleType.NuMu, dict(MAJORANA_HEAVY_DAUGHTER)),
    "majorana nubar V+A heavy daughter": (ParticleType.NuMuBar, dict(MAJORANA_HEAVY_DAUGHTER)),
    "majorana imaginary": (ParticleType.NuMu, dict(MAJORANA_HEAVY_DAUGHTER, vertex=1j)),
    "majorana mixed phase": (ParticleType.NuMu, dict(MAJORANA_HEAVY_DAUGHTER, vertex=0.6+0.8j)),
    "majorana nubar mixed phase": (ParticleType.NuMuBar, dict(MAJORANA_HEAVY_DAUGHTER, vertex=0.6+0.8j)),
    "majorana conjugate phase": (ParticleType.NuMu, dict(MAJORANA_HEAVY_DAUGHTER, vertex=0.6-0.8j)),
    # muons, whose mass terms are not small: m_mu / m_Z' = 0.42
    "dirac nubar V+A muons": (ParticleType.NuMuBar, {"axial": 0.4, "lepton": "muon", "parent_mass": 0.5,
                                                      "mzprime": 0.25}),
}


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("case", list(SPINOR_CASES))
def test_density_is_proportional_to_spinor_matrix_element(case, helicity, at_rest):
    """SIREN's density over (cos_x, l- direction) is the spinor |M|^2 of a parent of
    physical spin `helicity` along its direction of flight, up to a constant.

    The reference does not use h_parent: SIREN picks the decay case from the beam
    and the stored helicity, and for an antineutrino beam applies CP. A Majorana
    N has both charge channels and the same reference whichever beam made it.
    """
    beam, options = SPINOR_CASES[case]
    module = _load()
    decay = _selected_decay(module, lambda h: _vector_case(h, **options), beam, helicity)
    antiparticle = options.get("hnl_type", "dirac") == "dirac" and beam == ParticleType.NuMuBar
    rng = np.random.default_rng(31 + int(4 * helicity) + 10 * at_rest)
    ratios = []
    for _ in range(12):
        point = (rng.uniform(-0.95, 0.95), rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1), rng.uniform(0, 2 * np.pi))
        record = _record_at(decay, helicity, at_rest, *point)
        density = decay.FinalStateProbability(record)
        frame = _parent_frame(record)
        k, p1, p2 = (_rotate_to_z(p, frame) for p in _rest_frame_momenta(decay.dec_case, frame, *point))
        ratios.append(density / _spinor_msq(decay.dec_case, helicity, k, p1, p2, antiparticle))
    ratios = np.array(ratios)
    assert np.all(ratios > 0)
    np.testing.assert_allclose(ratios, ratios.mean(), rtol=1e-9)


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
def test_decay_only_nbar_has_the_lepton_roles_of_an_nbar(at_rest):
    """A decay-only N4Bar (no projectile) averages the two helicity cases, and CP
    still exchanges its l- and l+: each case has the density it has for an N-bar
    from an antineutrino beam, which the spinor test above checks."""
    module = _load()
    from_nubar = [module.PyDarkNewsDecay(_vector_case(h, axial=0.4)) for h in (-1, +1)]
    module.assign_helicity_cases(from_nubar, ParticleType.NuMuBar)
    decay_only = [module.PyDarkNewsDecay(_vector_case(h, axial=0.4)) for h in (-1, +1)]
    module.assign_helicity_cases(decay_only, None)
    for decay in decay_only:
        decay.conjugate_hnl = True  # as InputDarkNewsDecay sets up a decay-only N4Bar
    rng = np.random.default_rng(43 + at_rest)
    for _ in range(12):
        point = (rng.uniform(-0.95, 0.95), rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1), rng.uniform(0, 2 * np.pi))
        record = _record_at(from_nubar[0], 0.0, at_rest, *point)
        for nubar, alone in zip(from_nubar, decay_only):
            expected = nubar.DifferentialDecayWidth(record)
            assert expected > 0 and alone.DifferentialDecayWidth(record) == pytest.approx(expected, rel=1e-12, abs=0)


def _h_effective(beam, helicity):
    """h of the N whose decay the parent's mirrors: the N-bar of helicity lambda
    decays as the N of helicity -lambda (CP)."""
    return 2.0 * helicity if beam == ParticleType.NuMu else -2.0 * helicity


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("beam", [ParticleType.NuMu, ParticleType.NuMuBar], ids=["nu", "nubar"])
def test_density_marginals_follow_helicity_amplitudes(beam, helicity, at_rest):
    """Integrated over phi*, the density is that of the helicity amplitudes,

        F_L (1 + h cos_x) / 2 * f_L(cos*) + F_T (1 - h cos_x) / 2 * f_T(cos*).

    A left-handed neutrino allows the Z' helicities 0 (fraction F_L) and -1
    (F_T = 1 - F_L); f_L ~ 1 - beta^2 cos*^2 and f_T ~ (2 - beta^2) + beta^2 cos*^2
    are their normalized l- distributions, and h is h_parent of the N whose decay
    this one is (_h_effective). Integrated over cos* as well, the Z' angle keeps
    the (1 + a cos_x) / 2 of test_darknews_decay_angles.py. The Z' coupling to
    electrons is made purely vector: the benchmark's axial coupling
    (Da / Dv = 3.5e-8) would add a cos* asymmetry of that size.
    """
    module = _load()
    decay = _selected_decay(module, lambda h: _vector_case(h, axial=0.0), beam, helicity)
    h = _h_effective(beam, helicity)
    beta2 = 1.0 - 4.0 * decay.dec_case.mm**2 / M_ZPRIME**2
    f_long = lambda c: (1.0 - beta2 * c**2) / (2.0 - 2.0 * beta2 / 3.0)
    f_trans = lambda c: ((2.0 - beta2) + beta2 * c**2) / (2.0 * (2.0 - beta2) + 2.0 * beta2 / 3.0)
    r2 = (M_ZPRIME / M4) ** 2
    f_l = 1.0 / (1.0 + 2.0 * r2)
    # exact quadrature: the density is a polynomial of low degree in cos_x, cos* and
    # in cos(phi*), sin(phi*)
    nodes, weights = np.polynomial.legendre.leggauss(6)
    dphi = 2 * np.pi / 8
    phis = (np.arange(8) + 0.5) * dphi
    total = 0.0
    for cx, wx in zip(nodes, weights):
        marginal_x = 0.0
        for cs, ws in zip(nodes, weights):
            over_phi = dphi * sum(decay.FinalStateProbability(_record_at(decay, helicity, at_rest, cx, 0.4, cs, ps))
                                  for ps in phis)
            expected = f_l * (1 + h * cx) / 2 * f_long(cs) + (1 - f_l) * (1 - h * cx) / 2 * f_trans(cs)
            assert over_phi == pytest.approx(expected, rel=1e-9)
            marginal_x += ws * over_phi
        slope = h * (1 - 2 * r2) / (1 + 2 * r2)
        assert marginal_x == pytest.approx((1 + slope * cx) / 2, rel=1e-9)
        total += wx * marginal_x
    assert total == pytest.approx(1.0, rel=1e-9)


def _sample(decay, helicity, at_rest, count, seed):
    """Decays drawn by SIREN, with conservation checks; their angles and records."""
    rng = siren.utilities.SIREN_random(seed)
    m_boson = decay.dec_case.mzprime
    angles, records = [], []
    for _ in range(count):
        record = _parent_record(decay, helicity, at_rest)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        decay.SampleFinalState(sampled, rng)
        sampled.finalize(record)
        momenta = np.array(record.secondary_momenta, dtype=float)
        np.testing.assert_allclose(momenta.sum(axis=0), record.primary_momentum, rtol=0, atol=1e-12)
        pair = momenta[[i for i, t in enumerate(record.signature.secondary_types)
                        if t in NEGATIVE + POSITIVE]].sum(axis=0)
        assert math.sqrt(_mdot(pair, pair)) == pytest.approx(m_boson, rel=1e-9)
        angles.append(_angles(record))
        records.append(record)
    return np.array(angles), records


SAMPLED_CASES = {
    # (beam, axial / vector coupling, at rest)
    "nu": (ParticleType.NuMu, None, False),
    "nubar V+A": (ParticleType.NuMuBar, 0.4, False),
    "nu at rest": (ParticleType.NuMu, None, True),
}


@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("case", list(SAMPLED_CASES))
def test_sampled_leptons_follow_the_density(case, helicity):
    """SIREN's sampled decays against the density it weights with: counts in
    2 x 4 x 4 cells of (cos_x, cos*, phi*), and for a pure vector coupling two
    moments against the helicity amplitudes. An isotropic Z' decay fails it.
    The V+A coupling makes the distributions of l- and l+ differ, so the
    antineutrino case also tests that the sampler exchanges them as the density does.
    """
    beam, axial, at_rest = SAMPLED_CASES[case]
    module = _load()
    decay = _selected_decay(module, lambda h: _vector_case(h, axial=axial), beam, helicity)
    count = 4000
    seed = 20261204 + int(4 * helicity) + 100 * list(SAMPLED_CASES).index(case)
    angles, _ = _sample(decay, helicity, at_rest, count, seed)

    edges_x = np.array([-1.0, 0.0, 1.0])
    edges_s = np.linspace(-1.0, 1.0, 5)
    edges_p = np.linspace(-np.pi, np.pi, 5)
    nodes, weights = np.polynomial.legendre.leggauss(4)

    def points(low, high):
        half = 0.5 * (high - low)
        return low + half * (nodes + 1.0), half * weights

    # expected counts: the density integrated over each cell (4 Gauss-Legendre
    # points per variable; the density does not depend on the Z' azimuth)
    expected = np.zeros((2, 4, 4))
    for i in range(2):
        for j in range(4):
            for l in range(4):
                for cx, wx in zip(*points(edges_x[i], edges_x[i + 1])):
                    for cs, ws in zip(*points(edges_s[j], edges_s[j + 1])):
                        for ps, wp in zip(*points(edges_p[l], edges_p[l + 1])):
                            record = _record_at(decay, helicity, at_rest, cx, 0.4, cs, ps)
                            expected[i, j, l] += wx * ws * wp * decay.FinalStateProbability(record)
    # the density is per unit cos_x (the Z' azimuth is uniform) and per unit
    # solid angle of l-, so the cells add up to one
    assert expected.sum() == pytest.approx(1.0, rel=1e-3)
    expected *= count / expected.sum()
    observed, _ = np.histogramdd(angles, bins=(edges_x, edges_s, edges_p))
    chi2 = float(np.sum((observed - expected) ** 2 / expected))
    assert chi2 < 61.10, (chi2, observed.ravel().tolist(), expected.round(1).ravel().tolist())  # p = 0.001, 31 dof

    if axial is not None:
        return
    # The longitudinal share and the helicity interference, as moments, against
    # the helicity amplitudes (pure vector coupling up to 3.5e-8)
    h = _h_effective(beam, helicity)
    p2 = (3 * angles[:, 1] ** 2 - 1) / 2
    interference = 2 * angles[:, 1] * np.sqrt(1 - angles[:, 1] ** 2) * np.cos(angles[:, 2])
    beta2 = 1.0 - 4.0 * decay.dec_case.mm**2 / M_ZPRIME**2
    f_l = 1.0 / (1.0 + 2.0 * (M_ZPRIME / M4) ** 2)
    p2_long = -beta2 * (4.0 / 15.0) / (2.0 - 2.0 * beta2 / 3.0)
    p2_trans = beta2 * (4.0 / 15.0) / (2.0 * (2.0 - beta2) + 2.0 * beta2 / 3.0)
    expected_p2 = f_l * p2_long + (1 - f_l) * p2_trans
    assert abs(p2.mean() - expected_p2) < 4 * p2.std() / math.sqrt(count), (p2.mean(), expected_p2)
    # <sin(2 theta*) cos(phi*)> has the sign of h (0.0765 h at this benchmark)
    assert h * interference.mean() > 4 * interference.std() / math.sqrt(count)


@pytest.mark.parametrize("helicity", [-0.5, +0.5])
def test_lab_energy_sharing_closes_against_density(helicity):
    """A lab observable: <|E(e-) - E(e+)|> / (E(e-) + E(e+)) of sampled decays against
    its expectation under the density (uniform angles weighted by FinalStateProbability)."""
    module = _load()
    decay = _selected_decay(module, _vector_case, ParticleType.NuMu, helicity)
    _, records = _sample(decay, helicity, False, 3000, seed=77 + int(4 * helicity))

    def asymmetry(record):
        e = {("minus" if t in NEGATIVE else "plus" if t in POSITIVE else "nu"): p[0]
             for t, p in zip(record.signature.secondary_types, record.secondary_momenta)}
        return abs(e["minus"] - e["plus"]) / (e["minus"] + e["plus"])

    sampled = np.array([asymmetry(r) for r in records])
    rng = np.random.default_rng(5 + int(4 * helicity))
    values, weights = [], []
    for _ in range(6000):
        record = _record_at(decay, helicity, False, rng.uniform(-1, 1), rng.uniform(0, 2 * np.pi),
                            rng.uniform(-1, 1), rng.uniform(-np.pi, np.pi))
        values.append(asymmetry(record))
        weights.append(decay.FinalStateProbability(record))
    values, weights = np.array(values), np.array(weights)
    expected = np.sum(weights * values) / np.sum(weights)
    ess = weights.sum() ** 2 / np.sum(weights**2)
    error = math.hypot(sampled.std() / math.sqrt(len(sampled)), values.std() / math.sqrt(ess))
    assert abs(sampled.mean() - expected) < 4 * error, (sampled.mean(), expected, error)


def test_majorana_interference_has_the_sign_of_darknews_width():
    """For a heavy daughter the two charge channels of a Majorana N interfere, with a
    sign set by the relative phase of the two vertices. The reference takes
    gamma^mu (P_L - P_R); this checks that choice against DarkNews's Majorana width,
    whose interference term is 6 r1 r2^2 Re(g^2), r1 = m_k / m_N, r2 = m_Z' / m_N."""
    case = _vector_case(-1, **MAJORANA_HEAVY_DAUGHTER)
    frame = (np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
    nodes, node_weights = np.polynomial.legendre.leggauss(6)
    phis = 2 * np.pi * (np.arange(8) + 0.5) / 8
    totals = {True: 0.0, False: 0.0}
    for cos_x, wx in zip(nodes, node_weights):
        for cos_s, ws in zip(nodes, node_weights):
            for phi_s in phis:
                k, p1, p2 = _rest_frame_momenta(case, frame, cos_x, 0.3, cos_s, phi_s)
                for coherent in totals:
                    totals[coherent] += wx * ws * _spinor_msq(case, +0.5, k, p1, p2, coherent=coherent)
    r1, r2 = case.m_daughter / case.m_parent, case.mzprime / case.m_parent
    incoherent = r1**4 + (r2**2 - 2) * r1**2 - 2 * r2**4 + r2**2 + 1
    assert totals[True] / totals[False] == pytest.approx(1 + 6 * r1 * r2**2 / incoherent, rel=1e-10)
    # 35 % of the width at these masses: not a small correction
    assert totals[True] / totals[False] > 1.03
    widths = {t: dn.decay_rates.gamma_Ni_to_Nj_V(1.0, case.m_parent, case.m_daughter, case.mzprime, HNLtype=t)
              for t in ("majorana", "dirac")}
    assert totals[True] / totals[False] == pytest.approx(widths["majorana"] / (2 * widths["dirac"]), rel=1e-10)


@pytest.mark.parametrize("vertex", [1.0, 1j, 0.6+0.8j, 0.6-0.8j])
def test_majorana_width_and_integrated_density(vertex):
    """The width of a Majorana N -> N' Z' with the coupling g = vertex is the
    one of explicit spinors with the vertex gamma^mu (g P_L - g* P_R), and the
    density of N -> N' l- l+ integrates to it."""
    module = _load()
    case = _vector_case(+1, **MAJORANA_HEAVY_DAUGHTER, vertex=vertex)
    decay = module.PyDarkNewsDecay(case)
    module.assign_helicity_cases([decay], ParticleType.NuMu)

    # The reference width: |q| sum |M|^2 / (8 pi m_N^2) for a parent at rest
    # with spin up, summed over the daughter's spin and the Z' polarization.
    # The decay is isotropic, so one direction of the Z' is enough.
    k, p1, p2 = _rest_frame_momenta(case, np.eye(3), 0.4, 0.7, 0.2, 1.2)
    q = p1 + p2
    parent = _u(np.array([case.m_parent, 0, 0, 0]), case.m_parent, _ETA[0])
    vertex_matrix = vertex * _PL - np.conj(vertex) * _PR
    msq = sum(abs(_bar(_u(k, case.m_daughter, eta)) @ _slash(e) @ vertex_matrix @ parent)**2
              for eta in _ETA for e in _polarizations(q, case.mzprime))
    width = np.linalg.norm(q[1:]) * msq / (8 * np.pi * case.m_parent**2)
    assert decay.HelicityStateWidth() == pytest.approx(width, rel=1e-12, abs=0)

    # The density over the Z' direction (cos_x; its azimuth is 0.3) and the l-
    # direction in the Z' frame (cos_s, phi). It is a polynomial of low degree
    # in the two direction vectors, which these rules integrate exactly.
    nodes, weights = np.polynomial.legendre.leggauss(4)
    integral = 0.0
    for cx, wx in zip(nodes, weights):
        for cs, ws in zip(nodes, weights):
            for phi in np.arange(8) * np.pi/4:
                record = _record_at(decay, +0.5, True, cx, 0.3, cs, phi)
                integral += wx * ws * np.pi/4 * decay.DifferentialDecayWidth(record)
    assert integral == pytest.approx(width, rel=1e-10, abs=0)


@pytest.mark.parametrize("vertex", [0.6+0.8j, 0.6-0.8j])
def test_complex_phase_sampled_azimuth(vertex):
    """Sampled decays have the asymmetry that Im(g^2) gives the l- about the
    plane of the parent's spin and the Z'. The moment is the mean of
    sin(theta_x) sin(theta_s) sin(phi_s), in the angles of _rest_frame_momenta.
    Explicit spinors give it opposite signs for g and g*, and it would be zero
    without the Im(g^2) term."""
    decay = _selected_decay(_load(), lambda h: _vector_case(h, **MAJORANA_HEAVY_DAUGHTER, vertex=vertex),
                            ParticleType.NuMuBar, +0.5)
    # the moment of the spinor |M|^2, by quadrature over the two directions
    nodes, weights = np.polynomial.legendre.leggauss(4)
    norm = moment = 0.0
    for cx, wx in zip(nodes, weights):
        for cs, ws in zip(nodes, weights):
            for phi in np.arange(8) * np.pi/4:
                k, p1, p2 = _rest_frame_momenta(decay.dec_case, np.eye(3), cx, 0.0, cs, phi)
                weight = wx * ws * _spinor_msq(decay.dec_case, +0.5, k, p1, p2)
                norm += weight
                moment += weight * np.sqrt((1-cx**2) * (1-cs**2)) * np.sin(phi)
    expected = moment / norm
    # for this beam and spin the moment has the sign of -Im(g^2): -0.0483 and +0.0483
    assert expected * vertex.imag < 0

    angles, _ = _sample(decay, +0.5, False, 3000, seed=234)
    cx, cs, phi = angles.T
    sampled = np.sqrt((1-cx**2) * (1-cs**2)) * np.sin(phi)
    error = sampled.std() / np.sqrt(len(sampled))
    # the sample resolves the moment, and agrees with it
    assert abs(expected) > 4*error
    assert abs(sampled.mean() - expected) < 4*error


def test_complex_transition_through_resource_and_controller(tmp_path):
    """A model with a complex transition coupling d_45 gives the same width and
    final-state density from the resource loader, from a collection that
    writes a table directory, and from one that reopens it. The directory
    refuses the model with the conjugate coupling."""
    from siren.SIREN_DarkNews import PyDarkNewsInteractionCollection

    args = dict(m4=0.1, m5=0.3, mzprime=0.12, d_mu5=1e-4, d_45=0.6+0.8j,
                deV=1e-3, deA=4e-4, duV=1e-3, ddV=1e-3, HNLtype="majorana",
                decay_product="e+e-", nuclear_targets=["Ar40"])
    _, loaded, _, _ = siren.resources.load_processes(
        "DarkNewsTables", primary_type=ParticleType.NuMu, table_name=str(tmp_path/"resource"), **args)
    directory = str(tmp_path/"controller")
    built = PyDarkNewsInteractionCollection(table_dir=directory, projectile_type=ParticleType.NuMu, **args)
    built.SaveCrossSectionTables(fill_tables_at_exit=False)
    reopened = PyDarkNewsInteractionCollection(table_dir=directory, projectile_type=ParticleType.NuMu, **args)
    widths, densities = [], []
    for decays in (loaded[ParticleType.N5], built.decays, reopened.decays):
        decay = next(d for d in decays if d.dec_case.m_daughter == 0.1 and d.dec_case.h_parent == +1)
        record = _record_at(decay, +0.5, False, 0.4, 0.1, -0.2, 0.7)
        widths.append(decay.TotalDecayWidth(record))
        densities.append(decay.FinalStateProbability(record))
    for values in (widths, densities):
        assert values[0] > 0
        np.testing.assert_allclose(values, values[0], rtol=1e-12, atol=0)
    args["d_45"] = args["d_45"].conjugate()
    with pytest.raises(ValueError, match="different model"):
        PyDarkNewsInteractionCollection(table_dir=directory, projectile_type=ParticleType.NuMu, **args)


# ------------------------------------------- the helicity of a massive daughter
# name: (beam, options of _vector_case); N5 (0.30 GeV) -> N4 (0.10 GeV) Z' (0.12 GeV)
DIRAC_HEAVY_DAUGHTER = {"hnl_type": "dirac", "axial": 0.4, "parent_mass": 0.30, "mzprime": 0.12, "daughter_mass": 0.10}
HEAVY_DAUGHTER_CASES = {
    "dirac nu": (ParticleType.NuMu, DIRAC_HEAVY_DAUGHTER),
    "dirac nubar": (ParticleType.NuMuBar, DIRAC_HEAVY_DAUGHTER),
    "majorana nu": (ParticleType.NuMu, MAJORANA_HEAVY_DAUGHTER),
    "majorana nubar": (ParticleType.NuMuBar, MAJORANA_HEAVY_DAUGHTER),
    "majorana nu mixed phase": (ParticleType.NuMu, dict(MAJORANA_HEAVY_DAUGHTER, vertex=0.6+0.8j)),
    "majorana nubar mixed phase": (ParticleType.NuMuBar, dict(MAJORANA_HEAVY_DAUGHTER, vertex=0.6+0.8j)),
    "majorana nu imaginary": (ParticleType.NuMu, dict(MAJORANA_HEAVY_DAUGHTER, vertex=1j)),
}


def _eta_along(direction):
    """The two-spinor of spin up along `direction`."""
    sigma = sum(_SIG[i] * direction[i] for i in range(3))
    return np.linalg.eigh(sigma)[1][:, 1]


def _flight_direction(p):
    """Direction of flight of a four-momentum; z for a body at rest (SIREN's convention)."""
    return p[1:] / np.linalg.norm(p[1:]) if np.linalg.norm(p[1:]) > 0 else np.array([0.0, 0.0, 1.0])


def _daughter_index(record):
    """Index of the massive daughter among the secondaries (the one that is not a charged lepton)."""
    return next(i for i, kind in enumerate(record.signature.secondary_types) if kind not in NEGATIVE + POSITIVE)


def _with_daughter_helicity(record, helicity):
    """The record with `helicity` stored on its massive daughter (0 on the leptons)."""
    helicities = [0.0] * len(record.signature.secondary_types)
    helicities[_daughter_index(record)] = helicity
    record.secondary_helicities = helicities
    return record


def _daughter_helicity_rates_given_leptons(case, parent, daughter, lepton_minus, lepton_plus, parent_helicity,
                                           antiparticle):
    """|M|^2 of N -> N' Z'(-> l- l+) for the helicities (-1, +1) of the N', summed
    over the lepton spins, with explicit spinors in the lab. The Z' joins the
    two vertices coherently (summed over its polarizations in the amplitude).

    The momenta are lab momenta; the helicities are spins along the directions
    of flight in the lab (z for a parent at rest). The N vertex is gamma^mu P_L
    for a Dirac N, gamma^mu (g P_L - g* P_R) for a Majorana N, and
    vbar(P) gamma^mu P_L v(k) for the N-bar of a Dirac N; the lepton vertex is
    the one of _spinor_msq.
    """
    parent_spin = np.sign(parent_helicity) * _flight_direction(parent)
    if str(case.HNLtype).lower() == "majorana":
        vertex = case.Dih * _PL - np.conj(case.Dih) * _PR
    else:
        vertex = _PL
    cv, ca = float(np.real(case.Dv)), float(np.real(case.Da))
    lepton_vertex = cv * np.eye(4) - ca * _G5
    eps = _polarizations(lepton_minus + lepton_plus, case.mzprime)
    lepton_currents = []
    for eta1 in _ETA:
        for eta2 in _ETA:
            ub1, v2 = _bar(_u(lepton_minus, case.mm, eta1)), _v(lepton_plus, case.mp, eta2)
            lepton_currents.append([ub1 @ _slash(e) @ lepton_vertex @ v2 for e in eps])
    rates = []
    for sign in (-1, +1):
        daughter_spin = sign * _flight_direction(daughter)
        if antiparticle:
            # a v spinor of physical spin along n has the two-spinor of spin along -n
            left = _bar(_v(parent, case.m_parent, _eta_along(-parent_spin)))
            right = _v(daughter, case.m_daughter, _eta_along(-daughter_spin))
        else:
            left = _bar(_u(daughter, case.m_daughter, _eta_along(daughter_spin)))
            right = _u(parent, case.m_parent, _eta_along(parent_spin))
        nu_current = [left @ _slash(e) @ vertex @ right for e in eps]
        rates.append(sum(abs(np.dot(nu_current, lepton)) ** 2 for lepton in lepton_currents))
    return np.array(rates)


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
@pytest.mark.parametrize("case", list(HEAVY_DAUGHTER_CASES))
def test_density_with_a_daughter_helicity_is_its_spinor_share(case, helicity, at_rest):
    """The density of a record that stores the helicity of the massive daughter
    is the density without it times the share of that helicity given the
    directions of the two leptons, and the share is the one of the explicit
    spinors of the whole decay, Z' -> l- l+ included. The two helicities add
    up to the density without a helicity, so a record that stores none keeps
    the density summed over the daughter's helicity."""
    beam, options = HEAVY_DAUGHTER_CASES[case]
    decay = _selected_decay(_load(), lambda h: _vector_case(h, **options), beam, helicity)
    antiparticle = options["hnl_type"] == "dirac" and beam == ParticleType.NuMuBar
    rng = np.random.default_rng(57 + int(4 * helicity) + 10 * at_rest)
    for _ in range(8):
        point = (rng.uniform(-0.95, 0.95), rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1), rng.uniform(0, 2 * np.pi))
        record = _record_at(decay, helicity, at_rest, *point)
        momenta = {kind: np.array(p) for kind, p in zip(record.signature.secondary_types, record.secondary_momenta)}
        lepton_minus = next(p for kind, p in momenta.items() if kind in NEGATIVE)
        lepton_plus = next(p for kind, p in momenta.items() if kind in POSITIVE)
        expected = _daughter_helicity_rates_given_leptons(
            decay.dec_case, np.array(record.primary_momentum), np.array(record.secondary_momenta[_daughter_index(record)]),
            lepton_minus, lepton_plus, helicity, antiparticle)
        expected /= expected.sum()
        unconditioned = decay.FinalStateProbability(record)
        shares = [decay.FinalStateProbability(_with_daughter_helicity(record, stored)) / unconditioned
                  for stored in (-0.5, +0.5)]
        assert sum(shares) == pytest.approx(1.0, rel=1e-12)
        np.testing.assert_allclose(shares, expected, rtol=1e-9, atol=1e-12)


def _daughter_helicity_rates(case, parent, daughter, parent_helicity, antiparticle):
    """|M|^2 of N -> N' Z' for the helicities (-1, +1) of the N', summed over the
    Z' polarizations, with explicit spinors in the lab: the two-body decay
    alone, with the conventions and N vertex of _daughter_helicity_rates_given_leptons.
    """
    parent_spin = np.sign(parent_helicity) * _flight_direction(parent)
    if str(case.HNLtype).lower() == "majorana":
        vertex = case.Dih * _PL - np.conj(case.Dih) * _PR
    else:
        vertex = _PL
    rates = []
    for sign in (-1, +1):
        daughter_spin = sign * _flight_direction(daughter)
        rate = 0.0
        for eps in _polarizations(parent - daughter, case.mzprime):
            if antiparticle:
                # a v spinor of physical spin along n has the two-spinor of spin along -n
                amplitude = (_bar(_v(parent, case.m_parent, _eta_along(-parent_spin))) @ _slash(eps) @ vertex
                             @ _v(daughter, case.m_daughter, _eta_along(-daughter_spin)))
            else:
                amplitude = (_bar(_u(daughter, case.m_daughter, _eta_along(daughter_spin))) @ _slash(eps) @ vertex
                             @ _u(parent, case.m_parent, _eta_along(parent_spin)))
            rate += abs(amplitude) ** 2
        rates.append(rate)
    return np.array(rates)


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("case", list(HEAVY_DAUGHTER_CASES))
def test_daughter_helicity_over_all_lepton_directions_is_the_two_body_share(case, at_rest):
    """Integrated over the l- direction, the density with a stored daughter
    helicity gives that helicity the share of N -> N' Z' summed over the Z'
    polarizations; restricted to backward electrons it gives another one.

    The density is quadratic in the l- direction, so 4 Gauss-Legendre nodes in
    cos(theta*) and 6 azimuths integrate it exactly. For a Dirac N of 300 MeV
    at 1 GeV, an N' of 100 MeV and a Z' of 120 MeV, the negative helicity has a
    share of 0.787 over all directions and 0.636 in the backward bin
    (-1 < cos(theta*) < -0.8).
    """
    beam, options = HEAVY_DAUGHTER_CASES[case]
    decay = _selected_decay(_load(), lambda h: _vector_case(h, **options), beam, +0.5)
    antiparticle = options["hnl_type"] == "dirac" and beam == ParticleType.NuMuBar
    nodes, weights = np.polynomial.legendre.leggauss(4)
    phis = 2 * np.pi * np.arange(6) / 6 + 0.1

    def integrals(low, high, cos_x, phi_x):
        totals = np.zeros(3)  # negative, positive, none
        for x, w in zip(nodes, weights):
            cos_s = 0.5 * (high - low) * x + 0.5 * (high + low)
            for phi_s in phis:
                record = _record_at(decay, +0.5, at_rest, cos_x, phi_x, cos_s, phi_s)
                totals += w * np.array([decay.FinalStateProbability(_with_daughter_helicity(record, h))
                                        for h in (-0.5, +0.5, 0.0)])
        return totals

    rng = np.random.default_rng(71 + at_rest)
    for _ in range(3):
        cos_x, phi_x = rng.uniform(-0.95, 0.95), rng.uniform(0, 2 * np.pi)
        record = _record_at(decay, +0.5, at_rest, cos_x, phi_x, 0.0, 0.0)
        expected = _daughter_helicity_rates(decay.dec_case, np.array(record.primary_momentum),
                                            np.array(record.secondary_momenta[_daughter_index(record)]),
                                            +0.5, antiparticle)
        negative, positive, total = integrals(-1.0, 1.0, cos_x, phi_x)
        assert negative + positive == pytest.approx(total, rel=1e-12)
        np.testing.assert_allclose([negative / total, positive / total], expected / expected.sum(), rtol=1e-9)

    if case == "dirac nu" and not at_rest:
        negative, positive, total = integrals(-1.0, 1.0, 0.3, 0.4)
        assert negative / total == pytest.approx(0.786778, abs=1e-6)
        negative, positive, total = integrals(-1.0, -0.8, 0.3, 0.4)
        assert negative / total == pytest.approx(0.636496, abs=1e-6)


@pytest.mark.parametrize("case", ["dirac nubar", "majorana nu mixed phase"])
def test_sampled_daughter_helicity_follows_its_share(case):
    """Sampled decays store the helicity of the massive daughter, with the
    probability the density gives it at the sampled momenta."""
    beam, options = HEAVY_DAUGHTER_CASES[case]
    decay = _selected_decay(_load(), lambda h: _vector_case(h, **options), beam, +0.5)
    _, records = _sample(decay, +0.5, False, 2000, seed=311)
    stored, positive_share = [], []
    for record in records:
        index = _daughter_index(record)
        helicities = list(record.secondary_helicities)
        stored.append(helicities[index])
        assert stored[-1] in (-0.5, +0.5)
        # the share of the stored helicity: the density with it over the density without
        with_helicity = decay.FinalStateProbability(record)
        helicities[index] = 0.0
        record.secondary_helicities = helicities
        share = with_helicity / decay.FinalStateProbability(record)
        positive_share.append(share if stored[-1] > 0 else 1 - share)
    stored, positive_share = np.array(stored), np.array(positive_share)
    # both helicities are common enough for the comparison to mean something
    assert 0.05 < positive_share.mean() < 0.95
    error = math.sqrt(np.sum(positive_share * (1 - positive_share))) / len(stored)
    assert abs(np.mean(stored > 0) - positive_share.mean()) < 4 * error


def test_cascade_second_decay_follows_the_daughter_helicity(tmp_path):
    """N5 -> N4 Z' followed by N4 -> nu Z': the Z' of the second decay follows the
    helicity that the first decay gives the N4.

    A Dirac N5 (0.3 GeV) at rest with spin +z decays to an N4 (0.1 GeV) and a
    Z' (0.03 GeV). Explicit spinors give the N4 negative helicity in 99.72 % of
    the decays. An N4 of helicity h emits its Z' with the angular distribution
    (1 + h a cos) / 2 about its direction of flight, a = (1 - 2 r^2) / (1 + 2 r^2)
    with r = m_Z' / m_N4, so the mean cosine is h a / 3: -0.2303 for this
    mixture, and zero for an N4 of unknown helicity.
    """
    N4, N5 = ParticleType.N4, ParticleType.N5
    _, decays, _, _ = siren.resources.load_processes(
        "DarkNewsTables", primary_type=ParticleType.NuMu, table_name=str(tmp_path / "tables"),
        HNLtype="dirac", m6=0.800, m5=0.300, m4=0.100, mzprime=0.030, d_45=1.0, d_mu4=1e-4, d_mu5=1e-4,
        deV=1e-3, duV=1e-3, ddV=1e-3, deA=4e-4, decay_product="e+e-", nuclear_targets=["Ar40"])
    first = next(d for d in decays[N5] if d.dec_case.m_daughter == 0.100 and d.dec_case.h_parent == +1)

    # the reference share of negative helicity, from spinors, by quadrature over the N4 direction
    momentum = math.sqrt((0.3**2 - (0.1 + 0.03) ** 2) * (0.3**2 - (0.1 - 0.03) ** 2)) / (2 * 0.3)
    rates = np.zeros(2)
    for cos, weight in zip(*np.polynomial.legendre.leggauss(12)):
        daughter = np.array([math.hypot(momentum, 0.1), momentum * math.sqrt(1 - cos**2), 0.0, momentum * cos])
        rates += weight * _daughter_helicity_rates(first.dec_case, np.array([0.3, 0.0, 0.0, 0.0]), daughter, +0.5, False)
    share = rates[0] / rates.sum()
    assert share == pytest.approx(0.99717639, abs=1e-8)

    count = 3000
    stored, cosines = [], []
    for seed in range(count):
        record = _parent_record(first, +0.5, True)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        first.SampleFinalState(sampled, siren.utilities.SIREN_random(1000 + seed))
        sampled.finalize(record)
        index = [int(kind) for kind in record.signature.secondary_types].index(int(N4))
        stored.append(record.secondary_helicities[index])

        # the N4 decays through the case that its stored helicity selects
        second_record = siren.dataclasses.InteractionRecord()
        second_record.primary_mass = 0.100
        second_record.primary_momentum = record.secondary_momenta[index]
        second_record.primary_helicity = record.secondary_helicities[index]
        widths = []
        for second in decays[N4]:
            second_record.signature = second.GetPossibleSignatures()[0]
            widths.append(second.TotalDecayWidthAllFinalStates(second_record))
        assert sorted(widths)[0] == 0 and sorted(widths)[-1] > 0
        second = decays[N4][int(np.argmax(widths))]
        second_record.signature = second.GetPossibleSignatures()[0]
        sampled = siren.dataclasses.CrossSectionDistributionRecord(second_record)
        second.SampleFinalState(sampled, siren.utilities.SIREN_random(500000 + seed))
        sampled.finalize(second_record)
        cosines.append(_angles(second_record)[0])
    stored, cosines = np.array(stored), np.array(cosines)

    assert abs(np.mean(stored < 0) - share) < 4 * math.sqrt(share * (1 - share) / count)
    asymmetry = (1 - 2 * 0.3**2) / (1 + 2 * 0.3**2)  # r = 0.03 / 0.1
    expected = (1 - 2 * share) * asymmetry / 3
    assert expected == pytest.approx(-0.23033, abs=1e-5)
    error = cosines.std() / math.sqrt(count)
    assert abs(expected) > 10 * error
    assert abs(cosines.mean() - expected) < 4 * error


@pytest.mark.parametrize("beam", [ParticleType.NuMu, ParticleType.NuMuBar], ids=["nu", "nubar"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
def test_majorana_heavy_daughter_sampling_follows_the_density(helicity, beam, recwarn):
    """Sampled decays of a Majorana N to a heavy daughter: the means of cos* and
    cos*^2 of l- against their expectations under the density, which includes
    the interference of the two charge channels."""
    module = _load()
    decay = _selected_decay(module, lambda h: _vector_case(h, **MAJORANA_HEAVY_DAUGHTER), beam, helicity)
    angles, records = _sample(decay, helicity, False, 3000, seed=91 + int(4 * helicity))
    assert all(decay.FinalStateProbability(r) > 0 for r in records[:50])
    rng = np.random.default_rng(17 + int(4 * helicity))
    points = np.column_stack([rng.uniform(-1, 1, 6000), rng.uniform(0, 2 * np.pi, 6000),
                              rng.uniform(-1, 1, 6000), rng.uniform(-np.pi, np.pi, 6000)])
    weights = np.array([decay.FinalStateProbability(_record_at(decay, helicity, False, *point)) for point in points])
    ess = weights.sum() ** 2 / np.sum(weights**2)
    for observable in (lambda cos_s: cos_s, lambda cos_s: cos_s**2):
        sampled, uniform = observable(angles[:, 1]), observable(points[:, 2])
        expected = np.sum(weights * uniform) / np.sum(weights)
        error = math.hypot(sampled.std() / math.sqrt(len(sampled)), uniform.std() / math.sqrt(ess))
        assert abs(sampled.mean() - expected) < 4 * error, (sampled.mean(), expected, error)
    # and no warning that the interference of the two charge channels is left out
    assert not [w for w in recwarn if "interference" in str(w.message)]


@pytest.mark.parametrize("helicity", [-0.5, +0.5])
def test_scalar_leptons_are_isotropic(helicity):
    """The h' has spin 0: l- is isotropic in its rest frame, for either parent helicity."""
    module = _load()
    decay = _selected_decay(module, _scalar_case, ParticleType.NuMu, helicity)
    rng = siren.utilities.SIREN_random(11 + int(4 * helicity))
    cosines = []
    for _ in range(2000):
        record = _parent_record(decay, helicity, False)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        decay.SampleFinalState(sampled, rng)
        sampled.finalize(record)
        _, p1, p2 = _rest_frame_secondaries(record)
        q = p1 + p2
        n = _boost(p1, -q[1:] / math.sqrt(_mdot(q, q)))[1:]
        cosines.append(float(n @ q[1:]) / (np.linalg.norm(n) * np.linalg.norm(q[1:])))
    observed, _ = np.histogram(cosines, np.linspace(-1, 1, 11))
    chi2 = float(np.sum((observed - 200.0) ** 2 / 200.0))
    assert chi2 < 27.88, (chi2, observed.tolist())  # p = 0.001 at 9 dof

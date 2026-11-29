"""Three-body decay utilities for M -> l + nu + phi, with massless nu.

Masses, energies and four-momenta (E, px, py, pz) are in GeV. The energy
sampler and probability use a matrix element independent of orientation;
polarization or other angular correlations belong in the model.
The supported masses satisfy m_M > m_l + m_phi > 0, with m_l, m_phi >= 0.

Functions accepting ``physics`` use its ``m_M``, ``m_l``, ``m_phi``,
``E_nu_max``, ``_matel_sq(E_nu, E_phi)`` and ``_E_phi_limits(E_nu)``.
The latter returns (lower, upper) energies or (None, None) outside support.
No inheritance is required. See docs/three_body.md for the measure and
normalization conventions.
"""

import math

import numpy as np
from scipy import integrate as _integrate

from siren.math import FourMomentum, Vector3D

__all__ = [
    "dalitz_band", "dalitz_width", "find_max_weight", "sample_energies",
    "build_rest_momenta", "boost_four_vector", "boost_to_rest",
    "final_state_probability",
]


def _validate_masses(m_M, m_l, m_phi):
    """Return double-precision masses and the neutrino energy limit."""
    # NumPy's weak scalar promotion otherwise retains float32 arithmetic,
    # even though the tolerance and native random generator use doubles.
    m_M, m_l, m_phi = float(m_M), float(m_l), float(m_phi)
    if (not all(math.isfinite(m) for m in (m_M, m_l, m_phi))
            or m_l < 0 or m_phi < 0 or not m_M > m_l + m_phi > 0):
        raise ValueError(
            "three-body masses must be finite and satisfy "
            "m_M > m_l + m_phi > 0 with m_l, m_phi >= 0")
    limit = math.fsum((m_M, -m_l, -m_phi)) * ((m_M + m_l + m_phi) / (2*m_M))
    return m_M, m_l, m_phi, limit


def _momentum_triangle(m_M, m_l, m_phi, E_nu, E_phi):
    """Momentum and opening-angle terms, including daughters near rest."""
    E_l = m_M - E_nu - E_phi
    p_phi = math.sqrt(max((E_phi - m_phi) * (E_phi + m_phi), 0.0))
    numerator = (E_l - m_l) * (E_l + m_l) - E_nu**2 - p_phi**2
    return p_phi, numerator, 2.0 * E_nu * p_phi


def _precise_dalitz_band(m_M, m_l, m_phi, E_nu):
    """Resolve cancellation in the band without relaxing mass-shell checks.

    This rare fallback uses the exact supplied floats, including interior
    energies adjacent to threshold. Round resolved edges into the band so
    the momentum builder is not given an amplified outward rounding error.
    """
    from decimal import Decimal, localcontext

    with localcontext() as ctx:
        ctx.prec = 80
        M, a, b, energy = map(Decimal.from_float, (m_M, m_l, m_phi, E_nu))
        limit = (M*M - (a+b)**2) / (2*M)
        energy = min(max(energy, Decimal(0)), limit)
        s = max(M*M - 2*M*energy, (a+b)**2)
        center = (M-energy) * (s+b*b-a*a) / (2*s)
        half = energy * ((s-(a+b)**2)*(s-(a-b)**2)).sqrt() / (2*s)
        low, high = center-half, center+half
        lo, hi = float(low), float(high)
        if Decimal.from_float(lo) < low:
            lo = float(np.nextafter(lo, math.inf))
        if Decimal.from_float(hi) > high:
            hi = float(np.nextafter(hi, -math.inf))
        if lo > hi:
            # No float resolves the band; retain its nearest endpoint.
            # The builder still enforces the original invariant tolerance.
            lo = hi = float(center)
        return max(m_phi, lo), max(m_phi, hi)


def dalitz_band(m_M, m_l, m_phi, E_nu):
    """Kinematically allowed E_phi range at fixed E_nu (parent rest frame).

    At fixed E_nu the (l, phi) system recoils with momentum E_nu and
    invariant mass squared m_M^2 - 2 m_M E_nu; the band follows from the
    two-body decay of that system boosted back to the parent frame.
    Returns (None, None) for finite energies outside the Dalitz region.
    Invalid masses or nonfinite energy raise ValueError.
    """
    m_M, m_l, m_phi, E_nu_max = _validate_masses(m_M, m_l, m_phi)
    E_nu = float(E_nu)
    if not math.isfinite(E_nu):
        raise ValueError("E_nu must be finite")
    tolerance = 64 * float(np.spacing(m_M))
    if E_nu < -tolerance or E_nu > E_nu_max + tolerance:
        return None, None
    E_nu = max(E_nu, 0.0)

    M_lph2 = m_M ** 2 - 2.0 * m_M * E_nu
    if M_lph2 - (m_l + m_phi)**2 <= m_M * tolerance:
        return _precise_dalitz_band(m_M, m_l, m_phi, E_nu)

    M_lph = math.sqrt(M_lph2)
    lam = ((M_lph2 - (m_l + m_phi) ** 2)
           * (M_lph2 - (m_l - m_phi) ** 2))
    if lam < 0.0:
        return None, None

    pstar = math.sqrt(lam) / (2.0 * M_lph)
    Estar = (M_lph2 - m_l ** 2 + m_phi ** 2) / (2.0 * M_lph)

    gamma = (m_M - E_nu) / M_lph
    beta_gamma = E_nu / M_lph

    E_phi_hi = gamma * Estar + beta_gamma * pstar
    E_phi_lo = max(gamma * Estar - beta_gamma * pstar, m_phi)

    if m_M - E_nu - E_phi_lo < m_l - tolerance:
        return None, None
    for energy in (E_phi_lo, E_phi_hi):
        _, numerator, denominator = _momentum_triangle(
            m_M, m_l, m_phi, E_nu, energy)
        if abs(numerator) > denominator + m_M * tolerance:
            return _precise_dalitz_band(m_M, m_l, m_phi, E_nu)
    return E_phi_lo, max(E_phi_lo, E_phi_hi)


def _matrix_element(physics, energy, other_energy):
    value = float(physics._matel_sq(energy, other_energy))
    if not math.isfinite(value) or value < 0:
        raise ValueError("squared matrix element must be finite and nonnegative")
    return value


def dalitz_width(physics):
    """Three-body width [GeV]: |M|^2 integrated over the Dalitz region.

    dGamma = |M|^2 dE_nu dE_phi / (64 pi^3 m_M). The integral uses the
    same matrix element as the energy sampler; its relative error also
    affects the normalization of final_state_probability.

    Quadrature requests a relative tolerance of 1e-6 with no absolute
    error floor. A fixed absolute tolerance would relax the accuracy
    requirement when small couplings scale down the integrand.
    """
    d = physics
    m_M, m_l, _, _ = _validate_masses(d.m_M, d.m_l, d.m_phi)
    prefactor = 1.0 / (64.0 * math.pi ** 3 * m_M)

    def integrand(E_phi, E_nu):
        lims = d._E_phi_limits(E_nu)
        if lims[0] is None:
            return 0.0
        if E_phi < lims[0] or E_phi > lims[1]:
            return 0.0
        if m_M - E_nu - E_phi < m_l:
            return 0.0
        return _matrix_element(d, E_nu, E_phi)

    result, _ = _integrate.dblquad(
        integrand,
        0.0, float(d.E_nu_max),
        lambda E_nu: (d._E_phi_limits(E_nu)[0] or 0.0),
        lambda E_nu: (d._E_phi_limits(E_nu)[1] or 0.0),
        epsabs=0.0,
        epsrel=1e-6,
    )
    return max(result * prefactor, 0.0)


def find_max_weight(physics):
    """Estimate max(|M|^2 * band) on a 400-by-200 grid, with 20% padding.

    This is not a guaranteed bound for an arbitrary matrix element. Supply
    a model-specific bound when narrow peaks are not resolved by the grid.
    """
    d = physics
    _validate_masses(d.m_M, d.m_l, d.m_phi)
    best = 0.0
    for e_nu in np.linspace(0.0, float(d.E_nu_max), 400):
        lims = d._E_phi_limits(e_nu)
        if lims[0] is None:
            continue
        band = lims[1] - lims[0]
        for e_phi in np.linspace(lims[0], lims[1], 200):
            val = _matrix_element(d, e_nu, e_phi) * band
            if val > best:
                best = val
    return best * 1.2


def sample_energies(physics, max_weight, random):
    """Rejection-sample (E_nu, E_phi) from |M|^2 on the Dalitz region.

    The proposal draws E_nu uniformly and then E_phi uniformly within its
    E_nu-dependent kinematic band, so the proposal density carries a
    1/band(E_nu) factor. The acceptance weight is |M|^2 * band(E_nu): the
    band factors cancel and the accepted density is proportional to |M|^2
    alone, matching the Dalitz-plane density that FinalStateProbability
    and total_width integrate. max_weight bounds |M|^2 * band over the
    region (see find_max_weight). A nonpositive/nonfinite bound raises
    ValueError. Invalid weights, a bound overrun, or 10,000 rejected proposals
    raise RuntimeError; no substitute event is returned.
    """
    d = physics
    m_M, m_l, _, _ = _validate_masses(d.m_M, d.m_l, d.m_phi)
    max_weight = float(max_weight)
    if not math.isfinite(max_weight) or max_weight <= 0:
        raise ValueError("sample_energies requires a finite positive max_weight")
    for _ in range(10000):
        E_nu = random.Uniform(0.0, float(d.E_nu_max))
        lims = d._E_phi_limits(E_nu)
        if lims[0] is None:
            continue
        E_phi = random.Uniform(lims[0], lims[1])
        if m_M - E_nu - E_phi < m_l:
            continue
        weight = d._matel_sq(E_nu, E_phi) * (lims[1] - lims[0])
        if not math.isfinite(weight) or weight < 0:
            raise RuntimeError("sample_energies encountered an invalid acceptance weight")
        if weight > max_weight:
            raise RuntimeError("sample_energies acceptance weight exceeds max_weight")
        u = random.Uniform(0.0, max_weight)
        if weight > 0 and u <= weight:
            return E_nu, E_phi
    raise RuntimeError("sample_energies exhausted 10000 proposals")


def build_rest_momenta(physics, E_nu, E_phi, random):
    """Construct the three rest-frame four-momenta at a Haar-uniform
    orientation: the nu direction is isotropic, the phi direction sits at
    the opening angle fixed by momentum balance with a uniform azimuth
    around the nu axis, and the lepton carries the balancing momentum.
    The nu is massless; the phi momentum comes from physics.m_phi.

    Returns (P_nu, P_l, P_phi) as four-vectors in the parent rest frame.
    Invalid masses or energies raise ValueError before drawing randomness.
    Roundoff at the physical boundary is tolerated.
    """
    m_M, m_l, m_phi, E_nu_max = _validate_masses(
        physics.m_M, physics.m_l, physics.m_phi)
    E_nu, E_phi = float(E_nu), float(E_phi)
    if not math.isfinite(E_nu) or not math.isfinite(E_phi):
        raise ValueError("three-body energies must be finite")
    tolerance = 64 * float(np.spacing(m_M))
    if (E_nu < -tolerance or E_nu > E_nu_max + tolerance
            or E_phi < m_phi - tolerance
            or m_M - E_nu - E_phi < m_l - tolerance):
        raise ValueError("three-body energies are outside the Dalitz region")
    E_nu = min(max(E_nu, 0.0), E_nu_max)
    E_phi = max(m_phi, min(E_phi, m_M - E_nu - m_l))
    E_l = m_M - E_nu - E_phi

    p_nu = E_nu
    # Momentum closure requires |p_nu - p_phi| <= p_l <= p_nu + p_phi.
    # Check the squared relation before dividing by possibly tiny momenta.
    p_phi, numerator, denominator = _momentum_triangle(
        m_M, m_l, m_phi, E_nu, E_phi)
    if abs(numerator) > denominator + m_M * tolerance:
        raise ValueError("three-body energies are outside the Dalitz region")
    cos_open = numerator / denominator if denominator > 0 else 0.0
    cos_open = max(-1.0, min(1.0, cos_open))
    sin_open = math.sqrt(max(1.0 - cos_open ** 2, 0.0))

    cos_nu = random.Uniform(-1.0, 1.0)
    phi_nu = random.Uniform(0.0, 2.0 * math.pi)
    sin_nu = math.sqrt(max(1.0 - cos_nu ** 2, 0.0))
    nu_dir = np.array([sin_nu * math.cos(phi_nu),
                       sin_nu * math.sin(phi_nu),
                       cos_nu])

    perp1 = np.cross(nu_dir, np.array([0.0, 0.0, 1.0]))
    if np.linalg.norm(perp1) < 1e-10:
        perp1 = np.cross(nu_dir, np.array([0.0, 1.0, 0.0]))
    perp1 /= np.linalg.norm(perp1)
    perp2 = np.cross(nu_dir, perp1)

    azimuth = random.Uniform(0.0, 2.0 * math.pi)
    phi_dir = (cos_open * nu_dir
               + sin_open * math.cos(azimuth) * perp1
               + sin_open * math.sin(azimuth) * perp2)

    p_nu_vec = p_nu * nu_dir
    p_phi_vec = p_phi * phi_dir
    p_l_vec = -(p_nu_vec + p_phi_vec)

    return (np.array([E_nu, *p_nu_vec]),
            np.array([E_l, *p_l_vec]),
            np.array([E_phi, *p_phi_vec]))


def _boost(parent, daughter, parent_mass, daughter_mass, inverse):
    parent = np.asarray(parent, dtype=float)
    daughter = np.asarray(daughter, dtype=float)
    if (parent.shape != (4,) or daughter.shape != (4,)
            or not np.all(np.isfinite(parent)) or not np.all(np.isfinite(daughter))
            or parent[0] <= 0):
        raise ValueError("boost requires finite four-vectors and a positive-energy frame")
    if parent_mass is None:
        p = math.hypot(*parent[1:])
        if parent[0] <= p:
            raise ValueError("a timelike frame or an explicit parent mass is required")
        parent_mass = math.sqrt(parent[0] - p) * math.sqrt(parent[0] + p)
    if not math.isfinite(parent_mass) or parent_mass <= 0:
        raise ValueError("parent mass must be finite and positive")
    if daughter_mass is not None:
        frame = FourMomentum.from_mass(parent_mass, Vector3D(*parent[1:]))
        particle = FourMomentum.from_mass(daughter_mass, Vector3D(*daughter[1:]),
                                          daughter[0] < 0)
        direction = np.asarray(parent[1:])
        u_abs = math.hypot(*direction) / parent_mass
        # In a nearly cancelling boost rk can round a redshifted massless
        # energy to zero. Transform the two light-cone components separately.
        sign = -1. if daughter[0] < 0 else 1.
        if u_abs > 1 and np.dot(direction, daughter[1:]) * sign * (-1 if inverse else 1) < 0:
            axis = direction / math.hypot(*direction)
            if inverse:
                axis = -axis
            spatial = sign * daughter[1:]
            parallel = np.dot(axis, spatial)
            perp = np.cross(axis, np.cross(spatial, axis))
            minus = abs(particle.energy()) - parallel
            plus = (daughter_mass**2 + np.dot(perp, perp)) / minus
            scale = math.hypot(1., u_abs) + u_abs
            plus, minus = plus * scale, minus / scale
            return sign * np.r_[(plus + minus) / 2, perp + axis * ((plus - minus) / 2)]
        boosted = particle.boost_to_rest(frame) if inverse else particle.boost_to_lab(frame)
        return np.array(boosted.components())

    # With no declared daughter mass, transform the supplied components linearly.
    u = parent[1:] / parent_mass
    if inverse:
        u = -u
    gamma = math.hypot(1., *u)
    dot = np.dot(u, daughter[1:])
    return np.r_[gamma * daughter[0] + dot,
                 daughter[1:] + u * (daughter[0] + dot / (gamma + 1))]


def boost_four_vector(P_parent, P_rest, M_parent, *, daughter_mass=None):
    """Boost to the lab with the declared frame mass and optional daughter mass."""
    return _boost(P_parent, P_rest, M_parent, daughter_mass, False)


def boost_to_rest(P_parent, P_lab, M_parent=None, *, daughter_mass=None):
    """Apply the inverse boost in the lab basis. Supply known masses when available."""
    return _boost(P_parent, P_lab, M_parent, daughter_mass, True)


def final_state_probability(physics, total_width, pdgid_nu, pdgid_phi,
                             record):
    """Spin-averaged density over the Recursive2Body measure.

    Returns dGamma / (ds_pair dOmega_pair dOmega_sub Gamma_total) with the
    factorization M -> l(spectator) + (nu phi)(pair). The rest-frame
    energies are recovered from the record by inverse boost; the pair
    direction is isotropic for the spin-averaged element, so the density
    depends on (s_pair, cos_theta_sub) through the matrix element and the
    Recursive2Body-to-Dalitz Jacobian.
    """
    d = physics
    m_M, m_l, m_phi, limit = _validate_masses(d.m_M, d.m_l, d.m_phi)
    if not math.isfinite(total_width) or total_width < 0:
        raise ValueError("channel width must be finite and nonnegative")
    if total_width == 0:
        return 0.0
    ids = [int(p) for p in record.signature.secondary_types]
    if (len(ids) != 3 or pdgid_nu == pdgid_phi or ids.count(pdgid_nu) != 1
            or ids.count(pdgid_phi) != 1):
        return 0.0
    parent = record.primary_momentum
    nu, phi = (record.secondary_momenta[ids.index(pid)] for pid in (pdgid_nu, pdgid_phi))
    E_nu_rf = boost_to_rest(parent, nu, m_M, daughter_mass=0.)[0]
    E_phi_rf = boost_to_rest(parent, phi, m_M, daughter_mass=m_phi)[0]

    tolerance = 64 * float(np.spacing(m_M))
    if E_nu_rf < -tolerance or E_nu_rf > limit + tolerance:
        return 0.0
    E_nu_rf = min(max(E_nu_rf, 0.0), limit)
    low, high = d._E_phi_limits(E_nu_rf)
    if low is None or high is None or E_phi_rf < low - tolerance or E_phi_rf > high + tolerance:
        return 0.0
    E_phi_rf = min(max(E_phi_rf, low), high)

    matel_sq = _matrix_element(d, E_nu_rf, E_phi_rf)
    if matel_sq <= 0:
        return 0.0

    # Pair invariant mass from the spectator energy:
    # s_pair = (P - p_l)^2 = m_M^2 + m_l^2 - 2 m_M E_l.
    E_l_rf = m_M - E_nu_rf - E_phi_rf
    s_pair = m_M ** 2 + m_l ** 2 - 2.0 * m_M * E_l_rf
    if s_pair <= m_phi ** 2 or s_pair >= (m_M - m_l) ** 2:
        return 0.0
    sqrt_s = math.sqrt(s_pair)

    # Recursive2Body-to-Dalitz Jacobian |ds_13/dcos_sub|
    # = 2 * p_spectator_in_pair_frame * p_sub_in_pair_frame.
    lam_parent = ((m_M ** 2 - (m_l + sqrt_s) ** 2)
                  * (m_M ** 2 - (m_l - sqrt_s) ** 2))
    lam_pair = (s_pair - m_phi ** 2) * (s_pair - m_phi ** 2)
    if lam_parent <= 0 or lam_pair <= 0:
        return 0.0
    p_spec_pair = math.sqrt(lam_parent) / (2.0 * sqrt_s)
    p_sub_pair = math.sqrt(lam_pair) / (2.0 * sqrt_s)
    jacobian = 2.0 * p_spec_pair * p_sub_pair

    # Dalitz density |M|^2 / (256 pi^3 m_M^3), spread over the isotropic
    # pair direction (4 pi) and sub azimuth (2 pi).
    prefactor = jacobian / (2048.0 * math.pi ** 5 * m_M ** 3)

    return matel_sq * prefactor / total_width

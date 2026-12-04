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
SIREN's weights use the density for generation and for physics alike, so a
sampler that disagrees with it is not corrected by the weights: the closure of
sampled angles against the density is tested here directly.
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

M4 = 0.106
M_MEDIATOR = 0.030
# The parent flies off the z axis, so that the rest frame is not built along z.
PARENT_ENERGY = 1.0
PARENT_DIRECTION = np.array([0.48, -0.36, 0.80])


def _load():
    path = os.path.join(DARKNEWS_DIR, "DarkNewsDecay.py")
    return _util.load_module("siren_test_darknews_decay_angles", path)


def _dilepton(model, h_parent):
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=h_parent, TheoryModel=model)


def _vector_case(h_parent, m4=M4, mzprime=M_MEDIATOR):
    model = dn.model.ThreePortalModel(m4=m4, mzprime=mzprime, Umu4=math.sqrt(2.0e-10), UD4=1.0,
                                      epsilon=8e-4, gD=2.0, HNLtype="dirac")
    return _dilepton(model, h_parent)


def _scalar_case(h_parent):
    model = dn.model.GenericHNLModel(m4=M4, mhprime=M_MEDIATOR, s_mu4=1e-3, deS=1e-5, HNLtype="dirac")
    return _dilepton(model, h_parent)


def _photon_case(h_parent):
    model = dn.model.GenericHNLModel(m4=M4, mu_tr_mu4=6e-7, HNLtype="dirac")
    return dn.processes.FermionSinglePhotonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, h_parent=h_parent, TheoryModel=model)


CASES = {"vector": _vector_case, "scalar": _scalar_case, "photon": _photon_case}


def _reference_slope(kind, h):
    if kind == "vector":
        r2 = (M_MEDIATOR / M4) ** 2
        return h * (1.0 - 2.0 * r2) / (1.0 + 2.0 * r2)
    return {"scalar": +h, "photon": -h}[kind]


def _decays(module, kind):
    decays = {h: module.PyDarkNewsDecay(CASES[kind](h)) for h in (-1, +1)}
    module.assign_helicity_cases(list(decays.values()), ParticleType.NuMu)
    return decays


def _boost(p, beta):
    """Boost the four-vector p = (E, px, py, pz) by the velocity beta."""
    b2 = float(np.dot(beta, beta))
    gamma = 1.0 / math.sqrt(1.0 - b2)
    bp = float(np.dot(beta, p[1:]))
    return np.array([gamma * (p[0] + bp), *(np.array(p[1:]) + ((gamma - 1.0) * bp / b2 + gamma * p[0]) * np.array(beta))])


def _parent_record(decay, h_parent):
    """An HNL made by a neutrino in helicity case h_parent (stored as h_parent * +1/2)."""
    record = siren.dataclasses.InteractionRecord()
    record.signature = decay.GetPossibleSignatures()[0]
    record.primary_mass = decay.dec_case.m_parent
    momentum = math.sqrt(PARENT_ENERGY**2 - record.primary_mass**2)
    axis = PARENT_DIRECTION / np.linalg.norm(PARENT_DIRECTION)
    record.primary_momentum = [PARENT_ENERGY, *(momentum * axis)]
    record.primary_helicity = 0.5 * h_parent
    return record


def _parent_velocity(record):
    return np.array(record.primary_momentum[1:]) / record.primary_momentum[0]


def _boson_cos(record, secondary_momenta):
    """cos(theta) of the photon or e+ e- pair in the parent rest frame, from the parent direction."""
    types = list(record.signature.secondary_types)
    momenta = dict(zip(types, (np.array(p, dtype=float) for p in secondary_momenta)))
    visible = momenta[ParticleType.Gamma] if ParticleType.Gamma in momenta else (
        momenta[ParticleType.EMinus] + momenta[ParticleType.EPlus])
    beta = _parent_velocity(record)
    rest = _boost(visible, -beta)
    return float(np.dot(rest[1:], beta) / (np.linalg.norm(rest[1:]) * np.linalg.norm(beta)))


def _record_at(decay, h_parent, cos_x, phi=1.1):
    """The parent's decay with the boson at cos(theta) = cos_x in its rest frame."""
    record = _parent_record(decay, h_parent)
    case = decay.dec_case
    m_x = 0.0 if isinstance(case, dn.processes.FermionSinglePhotonDecay) else (
        case.mzprime if case.vector_on_shell else case.mhprime)
    p_star = (case.m_parent**2 - m_x**2) / (2.0 * case.m_parent)
    beta = _parent_velocity(record)
    axis = beta / np.linalg.norm(beta)
    e1 = np.cross(axis, [0.0, 0.0, 1.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    sin_x = math.sqrt(1.0 - cos_x**2)
    direction = sin_x * math.cos(phi) * e1 + sin_x * math.sin(phi) * e2 + cos_x * axis
    nu = _boost([p_star, *(-p_star * direction)], beta)
    if m_x == 0:
        visible = {ParticleType.Gamma: _boost([p_star, *(p_star * direction)], beta)}
    else:
        m_e = 0.000510998950
        p_e = math.sqrt(m_x**2 / 4.0 - m_e**2)
        x_velocity = p_star / math.sqrt(p_star**2 + m_x**2) * direction
        visible = {ParticleType.EMinus: _boost(_boost([m_x / 2.0, *(p_e * e1)], x_velocity), beta),
                   ParticleType.EPlus: _boost(_boost([m_x / 2.0, *(-p_e * e1)], x_velocity), beta)}
    record.secondary_momenta = [list(visible.get(t, nu)) for t in record.signature.secondary_types]
    return record


def _density(decay, h_parent, cos_x):
    record = _record_at(decay, h_parent, cos_x)
    assert _boson_cos(record, record.secondary_momenta) == pytest.approx(cos_x, abs=1e-9)
    return decay.FinalStateProbability(record)


@pytest.mark.parametrize("h_parent", [-1, +1])
@pytest.mark.parametrize("kind", ["vector", "scalar", "photon"])
def test_density_is_the_physical_distribution(kind, h_parent):
    """The density SIREN weights with is normalized and has the reference slope."""
    decay = _decays(_load(), kind)[h_parent]
    nodes, weights = np.polynomial.legendre.leggauss(6)
    rho = np.array([_density(decay, h_parent, c) for c in nodes])
    assert np.sum(weights * rho) == pytest.approx(1.0, rel=1e-9)
    # rho = (1 + a cos) / 2, so <cos> = a / 3
    assert 3.0 * np.sum(weights * nodes * rho) == pytest.approx(_reference_slope(kind, h_parent), abs=1e-9)


def _sample(decay, h_parent, count, seed):
    """cos(theta) of the boson for `count` decays drawn by SIREN, with conservation checks."""
    rng = siren.utilities.SIREN_random(seed)
    case = decay.dec_case
    masses = {ParticleType.Gamma: 0.0, ParticleType.NuLight: 0.0,
              ParticleType.EMinus: getattr(case, "mm", None), ParticleType.EPlus: getattr(case, "mp", None)}
    cosines = []
    for _ in range(count):
        record = _parent_record(decay, h_parent)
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


@pytest.mark.parametrize("h_parent", [-1, +1])
@pytest.mark.parametrize("kind", ["vector", "scalar", "photon"])
def test_sampled_angles_follow_the_density(kind, h_parent):
    """A fresh decay draw on the installed DarkNews; the sampled boson angles close
    against the density SIREN weights with (Linear SG-60: they were its mirror image)."""
    decay = _decays(_load(), kind)[h_parent]
    count = 4000
    cosines = _sample(decay, h_parent, count, seed=20261202 + 10 * h_parent + len(kind))

    # Counts in ten bins of cos(theta) against the density integrated over each bin.
    edges = np.linspace(-1.0, 1.0, 11)
    nodes, weights = np.polynomial.legendre.leggauss(4)
    expected = []
    for low, high in zip(edges[:-1], edges[1:]):
        half = 0.5 * (high - low)
        expected.append(half * sum(w * _density(decay, h_parent, low + half * (x + 1.0)) for x, w in zip(nodes, weights)))
    expected = count * np.array(expected)
    assert expected.sum() == pytest.approx(count, rel=1e-9)
    observed, _ = np.histogram(cosines, edges)
    chi2 = float(np.sum((observed - expected) ** 2 / expected))
    assert chi2 < 27.88, (chi2, observed.tolist(), expected.round(1).tolist())  # p = 0.001 at 9 dof

    slope = 3.0 * cosines.mean()
    error = 3.0 * cosines.std() / math.sqrt(count)
    assert abs(slope - _reference_slope(kind, h_parent)) < 4.0 * error, (slope, error)


@pytest.mark.parametrize("reuse_integrator", [False, True])
def test_three_body_decay_samples_on_installed_darknews(reuse_integrator, monkeypatch):
    """Off-shell mediators: DarkNews's SamplePS is called as released DarkNews accepts it."""
    module = _load()
    # m_Z' above m_N: N -> nu e+ e- through an off-shell Z'
    decay = module.PyDarkNewsDecay(_vector_case(-1, m4=0.15, mzprime=1.25))
    module.assign_helicity_cases([decay], ParticleType.NuMu)
    assert decay.dec_case.vector_off_shell and decay.dec_case.scalar_off_shell
    assert decay.DensityVariables() == "t,u,c3,phi34"
    if reuse_integrator:
        import vegas
        import pickle
        trained = vegas.Integrator(4 * [[0., 1.]], uses_jac=True)
        decay.decay_integrator = pickle.loads(pickle.dumps(trained))
    from unittest.mock import Mock
    sampler = Mock(wraps=decay.dec_case.SamplePS)
    monkeypatch.setattr(decay.dec_case, "SamplePS", sampler)
    rng = siren.utilities.SIREN_random(7)
    for _ in range(20):
        record = _parent_record(decay, -1)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        decay.SampleFinalState(sampled, rng)
        sampled.finalize(record)
        momenta = np.array(record.secondary_momenta, dtype=float)
        np.testing.assert_allclose(momenta.sum(axis=0), record.primary_momentum, rtol=0, atol=1e-9)
        assert decay.DifferentialDecayWidth(record) > 0
    assert decay.PS_samples.shape[0] == 4
    if reuse_integrator:
        sampler.assert_called_once_with(existing_integrator=decay.decay_integrator)
    else:
        sampler.assert_called_once_with()


def test_two_body_rest_momenta_reject_closed_lepton_pair():
    module = _load()
    with pytest.raises(ValueError, match="threshold"):
        module._two_body_rest_momenta(0.0008, 0.000511, 0.000511, np.array([0., 0., 1.]))

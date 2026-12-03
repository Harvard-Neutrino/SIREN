"""Widths of DarkNews HNL decays: on-shell vector width, helicity cases, angular
densities, serialization and the two entry points.

DarkNews makes one decay case per parent helicity, and each case carries the
parent's full width. A parent has one helicity, so SIREN must decay it through
the matching case only; adding both doubles the width. The on-shell vector
width is checked against Gamma(N -> nu V) for a chiral vector coupling g,

    g^2 m_N^3 / (32 pi m_V^2) (1 - r^2)^2 (1 + 2 r^2),   r = m_V / m_N,

derived by hand (twice that for a Majorana N, which also decays to nubar V).
"""

import math
import os
import pickle
from types import SimpleNamespace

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

HBARC_GEV_M = 1.973269804e-16


def _load(name, module_name):
    path = os.path.join(DARKNEWS_DIR, f"{name}.py")
    if not os.path.isfile(path):
        pytest.skip(f"{name}.py not present")
    try:
        return _util.load_module(module_name, path)
    except (ImportError, OSError, RuntimeError) as exc:
        pytest.skip(f"could not load {name}: {exc}")


def _decay_case(h_parent, hnl_type="dirac", m4=0.106, mzprime=0.030):
    model = dn.model.ThreePortalModel(
        m4=m4, mzprime=mzprime, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype=hnl_type
    )
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4,
        nu_daughter=dn.pdg.nulight,
        final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron,
        h_parent=h_parent,
        TheoryModel=model,
    )


def _chiral_vector_width(g2, m_parent, m_vector):
    r2 = (m_vector / m_parent) ** 2
    return g2 * m_parent**3 / (32.0 * math.pi * m_vector**2) * (1.0 - r2) ** 2 * (1.0 + 2.0 * r2)


@pytest.mark.parametrize("hnl_type,channels", [("dirac", 1.0), ("majorana", 2.0)])
@pytest.mark.parametrize("m4,mzprime", [(0.106, 0.030), (0.42, 0.030), (0.15, 0.12)])
def test_on_shell_vector_width(hnl_type, channels, m4, mzprime):
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    case = _decay_case(-1, hnl_type, m4, mzprime)
    assert case.vector_on_shell and case.scalar_off_shell
    width = module.PyDarkNewsDecay(case).HelicityStateWidth()
    expected = channels * _chiral_vector_width(abs(case.Dih) ** 2, case.m_parent, case.mzprime)
    assert width == pytest.approx(expected, rel=1e-10, abs=0)
    # DarkNews's analytic total_width() for this case lacks (m_N/m_V)^2.
    assert float(np.real(case.total_width())) == pytest.approx(width * (mzprime / m4) ** 2, rel=1e-10, abs=0)


def _helicity_pair(module, projectile_helicity=-0.5, case=None):
    case = case or _decay_case
    decays = {h: module.PyDarkNewsDecay(case(h)) for h in (-1, +1)}
    # as every entry point sets them up
    projectile = None if projectile_helicity is None else (
        ParticleType.NuMu if projectile_helicity < 0 else ParticleType.NuMuBar)
    module.assign_helicity_cases(list(decays.values()), projectile)
    return decays


def _hnl_record(decay, helicity, energy=1.0):
    record = siren.dataclasses.InteractionRecord()
    record.signature = decay.GetPossibleSignatures()[0]
    record.primary_mass = decay.dec_case.m_parent
    momentum = math.sqrt(energy**2 - record.primary_mass**2)
    record.primary_momentum = [energy, 0.0, 0.0, momentum]
    record.primary_helicity = helicity
    return record


def _upscattered_helicity(h_upscattered, projectile_helicity):
    """HNL helicity as PyDarkNewsCrossSection.SecondaryHelicities stores it."""
    xs_module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section_width")
    projectile = SimpleNamespace(pdgid=14 if projectile_helicity < 0 else -14)
    xs = xs_module.PyDarkNewsCrossSection(SimpleNamespace(h_upscattered=h_upscattered, nu_projectile=projectile))
    record = siren.dataclasses.InteractionRecord()  # no helicity on the beam record
    return xs.SecondaryHelicities(record)[0]


@pytest.mark.parametrize("projectile_helicity", [-0.5, 0.5])
@pytest.mark.parametrize("h_upscattered", [-1, +1])
def test_parent_decays_through_its_own_helicity_case(h_upscattered, projectile_helicity):
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module, projectile_helicity)
    width = decays[-1].HelicityStateWidth()
    helicity = _upscattered_helicity(h_upscattered, projectile_helicity)
    # the physical helicity: the beam's for conserving production, the opposite for flipping
    assert helicity == (projectile_helicity if h_upscattered == -1 else -projectile_helicity)
    record = _hnl_record(decays[-1], helicity)

    for h_parent, decay in decays.items():
        expected = width if h_parent == h_upscattered else 0.0
        assert decay.TotalDecayWidth(record) == pytest.approx(expected, rel=1e-6, abs=0)
        assert decay.TotalDecayWidthAllFinalStates(record) == pytest.approx(expected, rel=1e-6, abs=0)

    # The native sum over decays gives the decay length of one helicity case
    # (beta gamma c tau; SIREN's hbar c is rounded at the 1e-4 level).
    collection = siren.interactions.InteractionCollection(ParticleType.N4, list(decays.values()))
    length = collection.TotalDecayLengthAllFinalStates(record)
    assert length == pytest.approx(decays[h_upscattered].TotalDecayLengthAllFinalStates(record), rel=1e-12, abs=0)
    gamma_beta = math.sqrt(record.primary_momentum[0] ** 2 - record.primary_mass**2) / record.primary_mass
    assert length == pytest.approx(gamma_beta * HBARC_GEV_M / width, rel=1e-3, abs=0)


def test_untracked_helicity_is_treated_as_unpolarized():
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module)
    width = decays[-1].HelicityStateWidth()
    record = _hnl_record(decays[-1], helicity=0.0)
    assert sum(d.TotalDecayWidthAllFinalStates(record) for d in decays.values()) == pytest.approx(width, rel=1e-6, abs=0)
    assert decays[+1].TotalDecayWidth(record) == pytest.approx(0.5 * width, rel=1e-6, abs=0)


def test_width_is_computed_once(monkeypatch):
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _helicity_pair(module)[-1]
    calls = []
    original = module.PyDarkNewsDecay._compute_helicity_state_width

    def counting(self):
        calls.append(1)
        return original(self)

    monkeypatch.setattr(module.PyDarkNewsDecay, "_compute_helicity_state_width", counting)
    record = _hnl_record(decay, helicity=0.5)
    for _ in range(50):
        decay.TotalDecayWidth(record)
        decay.TotalDecayWidthAllFinalStates(record)
    assert len(calls) == 1


def test_helicity_cases_survive_pickling():
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = list(_helicity_pair(module).values())
    record = _hnl_record(decays[0], helicity=-0.5)  # helicity conserving from a neutrino
    restored = pickle.loads(pickle.dumps(decays))
    for before, after in zip(decays, restored):
        assert after.helicity_siblings == 2 and after.projectile_helicity == -0.5
        assert after.TotalDecayWidth(record) == before.TotalDecayWidth(record)
    length = siren.interactions.InteractionCollection(ParticleType.N4, decays).TotalDecayLengthAllFinalStates(record)
    assert siren.interactions.InteractionCollection(ParticleType.N4, restored).TotalDecayLengthAllFinalStates(
        record) == pytest.approx(length, rel=1e-12, abs=0)


def _boost(p, beta):
    """Boost the four-vector p = (E, px, py, pz) by the velocity beta."""
    b2 = float(np.dot(beta, beta))
    if b2 == 0:
        return np.array(p, dtype=float)
    gamma = 1.0 / math.sqrt(1.0 - b2)
    bp = float(np.dot(beta, p[1:]))
    return np.array([gamma * (p[0] + bp), *(np.array(p[1:]) + ((gamma - 1.0) * bp / b2 + gamma * p[0]) * np.array(beta))])


def _two_body_record(decay, helicity, cost, energy=1.0):
    """N -> nu + X with X at cos(theta) = cost in the N rest frame; X is a photon or a Z' -> e+ e-."""
    record = _hnl_record(decay, helicity, energy)
    case = decay.dec_case
    m_parent = case.m_parent
    m_x = getattr(case, "mzprime", 0.0) if hasattr(case, "vector_on_shell") else 0.0
    p_star = (m_parent**2 - m_x**2) / (2.0 * m_parent)
    direction = np.array([math.sqrt(1.0 - cost**2), 0.0, cost])
    to_lab = np.array([0.0, 0.0, math.sqrt(energy**2 - m_parent**2) / energy])
    nu = _boost([p_star, *(-p_star * direction)], to_lab)
    if m_x == 0:
        visible = {ParticleType.Gamma: _boost([p_star, *(p_star * direction)], to_lab)}
    else:
        m_e = 0.000510998950
        p_e = math.sqrt(m_x**2 / 4.0 - m_e**2)
        x_velocity = p_star / math.sqrt(p_star**2 + m_x**2) * direction
        visible = {ParticleType.EMinus: _boost(_boost([m_x / 2.0, 0.0, p_e, 0.0], x_velocity), to_lab),
                   ParticleType.EPlus: _boost(_boost([m_x / 2.0, 0.0, -p_e, 0.0], x_velocity), to_lab)}
    record.secondary_momenta = [list(visible.get(t, nu)) for t in record.signature.secondary_types]
    return record


def _photon_case(h_parent, hnl_type="dirac"):
    model = dn.model.GenericHNLModel(m4=0.106, mu_tr_mu4=6e-7, HNLtype=hnl_type)
    return dn.processes.FermionSinglePhotonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, h_parent=h_parent, TheoryModel=model)


@pytest.mark.parametrize("case", [_decay_case, _photon_case, lambda h: _photon_case(h, "majorana")],
                         ids=["vector-dilepton", "dipole-photon", "dipole-photon-majorana"])
@pytest.mark.parametrize("helicity", [-0.5, 0.0, +0.5])
def test_angular_density_integrates_to_one(case, helicity):
    """Summed over the helicity cases, the density of the final state is normalized.

    It does not depend on Gamma(Z' -> e+ e-), which DarkNews's differential
    width carries as a factor, and an untracked helicity (0) shares it between
    the cases instead of counting each in full.
    """
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = list(_helicity_pair(module, case=case).values())
    nodes, weights = np.polynomial.legendre.leggauss(12)
    total = sum(decay.TotalDecayWidthAllFinalStates(_hnl_record(decay, helicity)) for decay in decays)
    assert total == pytest.approx(decays[0].HelicityStateWidth(), rel=1e-6, abs=0)
    integral = 0.0
    for decay in decays:
        for cost, weight in zip(nodes, weights):
            record = _two_body_record(decay, helicity, cost)
            # the native FinalStateProbability: DifferentialDecayWidth / TotalDecayWidth
            integral += weight * decay.TotalDecayWidth(record) / total * decay.FinalStateProbability(record)
            assert decay.DifferentialDecayWidth(record) == pytest.approx(
                decay.TotalDecayWidth(record) * decay.FinalStateProbability(record), rel=1e-6, abs=0)
    assert integral == pytest.approx(1.0, rel=1e-9, abs=0)


def test_unpolarized_without_a_projectile():
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module, projectile_helicity=None)
    width = decays[-1].HelicityStateWidth()
    for helicity in (-0.5, 0.0, +0.5):
        record = _hnl_record(decays[-1], helicity)
        assert [d.TotalDecayWidth(record) for d in decays.values()] == pytest.approx([0.5 * width, 0.5 * width], rel=1e-6, abs=0)


def _old_controller_decay(module, estimate):
    """An off-shell decay holding what the controller class stored before it shared this class.

    That class kept the VEGAS estimate of the decay integral in decay_dict and
    DarkNews's adaptive sampler in decay_integrator.
    """
    vegas = pytest.importorskip("vegas")
    case = _decay_case(-1, mzprime=0.300)
    assert case.vector_off_shell and case.scalar_off_shell
    decay = module.PyDarkNewsDecay(case)
    decay.decay_dict = estimate
    decay.decay_integrator = vegas.Integrator([[0.0, 1.0]])
    decay.decay_norm = {"diff_decay_rate_0": 1.5e-24}
    return decay


def test_width_of_an_old_controller_pickle():
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _old_controller_decay(module, {"diff_decay_rate_0": SimpleNamespace(mean=2.0)})
    restored = pickle.loads(pickle.dumps(decay))
    assert restored.HelicityStateWidth() == pytest.approx(3.0e-24, rel=1e-12, abs=0)
    # and again, now that the width has been computed
    assert pickle.loads(pickle.dumps(restored)).HelicityStateWidth() == pytest.approx(3.0e-24, rel=1e-12, abs=0)


def test_width_is_recomputed_without_a_stored_estimate():
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _old_controller_decay(module, None)
    decay.dec_case.total_width = lambda: 4.0e-24
    assert decay.HelicityStateWidth() == pytest.approx(4.0e-24, rel=1e-12, abs=0)


VECTOR_MODEL = dict(m4=0.106, mzprime=0.030, Umu4=math.sqrt(2.0e-10), UD4=1.0,
                    epsilon=8e-4, gD=2.0, HNLtype="dirac", decay_product="e+e-")


def test_controller_and_loader_share_the_decays(tmp_path):
    """SIREN_Controller.InputDarkNewsModel and load_processes give one decay length."""
    from siren.SIREN_Controller import SIREN_Controller
    try:
        controller = SIREN_Controller(1, experiment="CCM")
    except (AttributeError, TypeError, OSError) as exc:
        pytest.skip(f"Cannot create CCM controller: {exc}")
    controller.InputDarkNewsModel(ParticleType.NuMu, str(tmp_path / "controller"), **VECTOR_MODEL)
    from_controller = [d for d in controller.DN_processes.decays
                       if ParticleType(d.dec_case.nu_parent.pdgid) == ParticleType.N4]
    _, decays, _, _ = siren.resources.load_processes(
        "DarkNewsTables", primary_type=ParticleType.NuMu, nuclear_targets=["Ar40"],
        table_name=str(tmp_path / "loader"), **VECTOR_MODEL)
    from_loader = decays[ParticleType.N4]

    assert type(from_controller[0]) is type(from_loader[0])
    assert type(controller.DN_processes.cross_sections[0]).__name__ == "PyDarkNewsCrossSection"
    assert hasattr(controller.DN_processes.cross_sections[0], "direct_evaluation_counts")
    lengths = []
    for cases in (from_controller, from_loader):
        record = _hnl_record(cases[0], helicity=+0.5)
        lengths.append(siren.interactions.InteractionCollection(ParticleType.N4, list(cases)).TotalDecayLengthAllFinalStates(record))
    assert lengths[0] == pytest.approx(lengths[1], rel=1e-12, abs=0)
    # 0.1790 mm at 1 GeV: c tau0 = 1.9083e-3 cm, as DarkNews's own generator reports
    assert lengths[0] == pytest.approx(1.79014e-4, rel=1e-4, abs=0)
    assert controller.DN_min_decay_width == pytest.approx(from_loader[0].HelicityStateWidth(), rel=1e-6, abs=0)

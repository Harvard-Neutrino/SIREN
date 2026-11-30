"""Widths of DarkNews HNL decays: on-shell vector width, helicity cases, caching.

DarkNews makes one decay case per parent helicity, and each case carries the
parent's full width. A parent has one helicity, so SIREN must decay it through
the matching case only; adding both doubles the width. The on-shell vector
width is checked against Gamma(N -> nu V) for a chiral vector coupling g,

    g^2 m_N^3 / (32 pi m_V^2) (1 - r^2)^2 (1 + 2 r^2),   r = m_V / m_N,

derived by hand (twice that for a Majorana N, which also decays to nubar V).
"""

import math
import os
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
    assert width == pytest.approx(expected, rel=1e-10)
    # DarkNews's analytic total_width() for this case lacks (m_N/m_V)^2.
    assert float(np.real(case.total_width())) == pytest.approx(width * (mzprime / m4) ** 2, rel=1e-10)


def _helicity_pair(module, projectile_helicity=-0.5):
    decays = {h: module.PyDarkNewsDecay(_decay_case(h)) for h in (-1, +1)}
    for decay in decays.values():  # as load_processes sets them up
        decay.helicity_siblings = 2
        decay.projectile_helicity = projectile_helicity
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
    xs = xs_module.PyDarkNewsCrossSection(SimpleNamespace(h_upscattered=h_upscattered, m_ups=0.106, MA=37.2))
    record = siren.dataclasses.InteractionRecord()
    record.primary_helicity = projectile_helicity
    record.target_helicity = 0.0
    return xs.SecondaryHelicities(record)[0]


@pytest.mark.parametrize("projectile_helicity", [-0.5, 0.5])
@pytest.mark.parametrize("h_upscattered", [-1, +1])
def test_parent_decays_through_its_own_helicity_case(h_upscattered, projectile_helicity):
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module, projectile_helicity)
    width = decays[-1].HelicityStateWidth()
    helicity = _upscattered_helicity(h_upscattered, projectile_helicity)
    record = _hnl_record(decays[-1], helicity)

    for h_parent, decay in decays.items():
        expected = width if h_parent == h_upscattered else 0.0
        assert decay.TotalDecayWidth(record) == pytest.approx(expected)
        assert decay.TotalDecayWidthAllFinalStates(record) == pytest.approx(expected)

    # The native sum over decays gives the decay length of one helicity case
    # (beta gamma c tau; SIREN's hbar c is rounded at the 1e-4 level).
    collection = siren.interactions.InteractionCollection(ParticleType.N4, list(decays.values()))
    length = collection.TotalDecayLengthAllFinalStates(record)
    assert length == pytest.approx(decays[h_upscattered].TotalDecayLengthAllFinalStates(record), rel=1e-12)
    gamma_beta = math.sqrt(record.primary_momentum[0] ** 2 - record.primary_mass**2) / record.primary_mass
    assert length == pytest.approx(gamma_beta * HBARC_GEV_M / width, rel=1e-3)


def test_untracked_helicity_is_treated_as_unpolarized():
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module)
    width = decays[-1].HelicityStateWidth()
    record = _hnl_record(decays[-1], helicity=0.0)
    assert sum(d.TotalDecayWidthAllFinalStates(record) for d in decays.values()) == pytest.approx(width)
    assert decays[+1].TotalDecayWidth(record) == pytest.approx(0.5 * width)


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

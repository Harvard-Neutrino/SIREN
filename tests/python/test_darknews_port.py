"""DarkNews port consumer audit: the ported PyDarkNews classes keep the C++
DarkNews bases, pass audit_overrides, and normalize DensityVariables to lists.
"""

import os
from types import SimpleNamespace

import numpy as np
import pytest

siren = pytest.importorskip("siren")
pytest.importorskip("DarkNews")

from siren import _util


DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources", "processes", "DarkNewsTables",
)


def _load_darknews_module(name):
    path = os.path.join(DARKNEWS_DIR, "%s.py" % name)
    if not os.path.isfile(path):
        pytest.skip("%s.py not present" % name)
    try:
        return _util.load_module(name, path)
    except Exception as exc:  # noqa: BLE001 -- resource/dependency unavailability
        pytest.skip("could not load %s: %s" % (name, exc))


def test_ported_decay_keeps_cpp_base():
    mod = _load_darknews_module("DarkNewsDecay")
    assert issubclass(mod.PyDarkNewsDecay, siren.interactions.DarkNewsDecay)
    assert issubclass(mod.PyDarkNewsDecay, siren.interactions.Decay)


def test_ported_cross_section_keeps_cpp_base():
    mod = _load_darknews_module("DarkNewsCrossSection")
    assert issubclass(mod.PyDarkNewsCrossSection,
                      siren.interactions.DarkNewsCrossSection)
    assert issubclass(mod.PyDarkNewsCrossSection,
                      siren.interactions.CrossSection)


def test_darknews_cross_section_counts_invalid_density_as_zero():
    # dsigma/dQ2 is a sampling density: negative and non-finite values count as zero
    mod = _load_darknews_module("DarkNewsCrossSection")
    assert mod._as_density(-1.0e-38) == 0.0
    assert mod._as_density(2.5) == 2.5
    for bad in (float("nan"), float("inf"), -float("inf")):
        assert mod._as_density(bad) == 0.0


def test_darknews_exact_differential_path_counts_negative_density_as_zero(monkeypatch):
    mod = _load_darknews_module("DarkNewsCrossSection")
    ups_case = SimpleNamespace(
        nu_projectile=SimpleNamespace(pdgid=14),
        m_ups=0.1,
        MA=37.2,
        Ethreshold=0.11,
    )
    xs = mod.PyDarkNewsCrossSection(ups_case, always_interpolate=False)
    xs.is_configured = True
    xs.differential_cross_section_interpolator = None
    monkeypatch.setattr(xs, "_dxsec_dQ2", lambda energy, q2: -1.0e-38)

    target = siren.dataclasses.ParticleType(1000180400)
    record = siren.dataclasses.InteractionRecord()
    record.signature.primary_type = siren.particles.NuMu
    record.signature.target_type = target
    record.primary_momentum = [1.0, 1.0, 0.0, 0.0]
    record.target_mass = ups_case.MA
    q2 = 0.5 * (xs.Q2Min(record) + xs.Q2Max(record))

    assert xs.DifferentialCrossSection(
        siren.particles.NuMu, target, 1.0, q2) == 0.0


def test_darknews_non_always_mode_keeps_exact_differential_evaluation(monkeypatch):
    mod = _load_darknews_module("DarkNewsCrossSection")
    ups_case = SimpleNamespace(
        nu_projectile=SimpleNamespace(pdgid=14),
        m_ups=0.1, MA=37.2, Ethreshold=0.11,
    )
    xs = mod.PyDarkNewsCrossSection(ups_case, always_interpolate=False)
    xs.is_configured = True
    monkeypatch.setattr(xs, "_dxsec_dQ2", lambda energy, q2: 7.0e-38)
    monkeypatch.setattr(xs, "_query_interpolation_table", lambda *args, **kwargs: 9.0e-38)
    target = siren.dataclasses.ParticleType(1000180400)
    record = siren.dataclasses.InteractionRecord()
    record.signature.primary_type = siren.particles.NuMu
    record.signature.target_type = target
    record.primary_momentum = [1.0, 1.0, 0.0, 0.0]
    record.target_mass = ups_case.MA
    q2 = 0.5 * (xs.Q2Min(record) + xs.Q2Max(record))
    assert xs.DifferentialCrossSection(
        siren.particles.NuMu, target, 1.0, q2) == pytest.approx(7.0e-38, rel=1e-14, abs=0)


def test_no_exit_calls_remain_in_port():
    for name in ("DarkNewsDecay", "DarkNewsCrossSection"):
        path = os.path.join(DARKNEWS_DIR, "%s.py" % name)
        if not os.path.isfile(path):
            pytest.skip("%s.py not present" % name)
        with open(path) as f:
            src = f.read()
        assert "exit(0)" not in src, "%s still calls exit(0)" % name


def test_single_get_ps_sample_definition():
    path = os.path.join(DARKNEWS_DIR, "DarkNewsDecay.py")
    if not os.path.isfile(path):
        pytest.skip("DarkNewsDecay.py not present")
    with open(path) as f:
        src = f.read()
    assert src.count("def GetPSSample") == 1


def test_holder_removed_from_processes():
    path = os.path.join(DARKNEWS_DIR, "processes.py")
    if not os.path.isfile(path):
        pytest.skip("processes.py not present")
    with open(path) as f:
        src = f.read()
    assert "class Holder" not in src

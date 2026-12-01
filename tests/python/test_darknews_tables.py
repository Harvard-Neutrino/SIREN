"""DarkNews interpolation tables: filling, coverage in Q2 and direct evaluations."""

import math
import os
from types import SimpleNamespace

import numpy as np
import pytest

siren = pytest.importorskip("siren")
pytest.importorskip("DarkNews")

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources",
    "processes",
    "DarkNewsTables",
)


def _load(name, module_name):
    path = os.path.join(DARKNEWS_DIR, f"{name}.py")
    if not os.path.isfile(path):
        pytest.skip(f"{name}.py not present")
    try:
        return _util.load_module(module_name, path)
    except (ImportError, OSError, RuntimeError) as exc:
        pytest.skip(f"could not load {name}: {exc}")


class _FillRecorder:
    """Stands in for a PyDarkNewsCrossSection in load_processes."""

    def __init__(self, pdgid):
        self.ups_case = SimpleNamespace(nu_projectile=SimpleNamespace(pdgid=pdgid))
        self.filled = []

    def GetPossibleSignatures(self):
        return [SimpleNamespace(primary_type=ParticleType(self.ups_case.nu_projectile.pdgid))]

    def FillInterpolationTables(self, Emax=None):
        self.filled.append(Emax)


def test_fill_tables_at_start_fills_every_cross_section(monkeypatch):
    processes = _load("processes", "siren_test_darknews_processes")
    cross_sections = {
        ("Ar40", "coherent", "conserving"): _FillRecorder(14),
        ("Ar40", "p-el", "conserving"): _FillRecorder(14),
    }
    monkeypatch.setattr(processes, "ModelContainer", lambda **kwargs: SimpleNamespace())
    monkeypatch.setattr(processes, "load_cross_sections", lambda models, **kwargs: dict(cross_sections))
    monkeypatch.setattr(processes, "load_decays", lambda models, **kwargs: {})

    primary, _, _, _ = processes.load_processes(
        primary_type=ParticleType.NuMu,
        nuclear_targets=["Ar40"],
        fill_tables_at_start=True,
        Emax=3.0,
        table_name="unused",
    )

    assert len(primary[ParticleType.NuMu]) == 2
    for xs in cross_sections.values():
        assert xs.filled == [3.0]


class _Particle:
    """Compares equal to its PDG code, like DarkNews particle objects."""

    def __init__(self, pdgid):
        self.pdgid = pdgid

    def __eq__(self, other):
        return int(other) == self.pdgid if isinstance(other, int) else other is self

    __hash__ = object.__hash__


def _dipole_ups_case():
    def diff_xsec_Q2(energy, q2):
        return np.atleast_1d(1e-40 / (1.0 + np.asarray(q2) / 0.01) ** 2)

    return SimpleNamespace(
        nuclear_target=SimpleNamespace(pdgid=1000180400, name="Ar40"),
        nu_projectile=_Particle(14),
        scattering_regime="coherent",
        Ethreshold=0.12,
        MA=37.2155,
        m_ups=0.1,
        diff_xsec_Q2=diff_xsec_Q2,
        total_xsec=lambda energy: 1e-40 * energy,
    )


def test_direct_evaluations_are_counted():
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus

    direct = module.PyDarkNewsCrossSection(_dipole_ups_case(), always_interpolate=False)
    assert direct.direct_evaluation_counts() == {"total": 0, "differential": 0, "invalid": 0}
    for q2 in (1e-3, 2e-3, 5e-3):
        assert direct.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, q2) > 0
    assert direct.direct_evaluation_counts()["differential"] == 3

    # With tables filled over the energy range used, nothing is computed directly.
    tabled = module.PyDarkNewsCrossSection(_dipole_ups_case(), interp_tolerance=0.2)
    tabled.FillInterpolationTables(Emax=0.5)
    for energy in (0.2, 0.3, 0.4):
        assert tabled.TotalCrossSection(ParticleType.NuMu, energy, target) > 0
        record = siren.dataclasses.InteractionRecord()
        record.primary_momentum = [energy, 0.0, 0.0, 0.0]
        q2 = 0.5 * (tabled.Q2Min(record) + tabled.Q2Max(record))
        assert tabled.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2) >= 0
    assert tabled.direct_evaluation_counts() == {"total": 0, "differential": 0, "invalid": 0}


def test_queries_below_the_table_are_computed_not_zero():
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus
    ups = _dipole_ups_case()
    xs = module.PyDarkNewsCrossSection(ups, interp_tolerance=0.2)
    xs.FillInterpolationTables(Emax=0.5)
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [0.3, 0.0, 0.0, 0.0]
    q2 = xs.Q2Min(record) * 1.001  # below the table's lowest z point
    value = xs.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, q2)
    assert value == pytest.approx(ups.diff_xsec_Q2(0.3, q2).item())
    assert xs.direct_evaluation_counts()["differential"] == 1


def _light_fermion_table(module, Emax=0.10):
    """A table whose rows start at different z: Q2max/Q2min grows quickly with E.

    dsigma/dQ2 falls steeply just above Q2min, like coherent scattering.
    """
    ups = _dipole_ups_case()
    ups.m_ups = 0.01
    ups.Ethreshold = 0.0101
    ups.diff_xsec_Q2 = lambda energy, q2: np.atleast_1d(1e-40 / (1.0 + np.asarray(q2) / 1e-6) ** 2)
    xs = module.PyDarkNewsCrossSection(ups, interp_tolerance=0.2)
    xs.FillInterpolationTables(Emax=Emax)
    table = xs.differential_cross_section_table
    energies = np.unique(table[:, 0])
    lowest_z = np.array([table[table[:, 0] == energy, 1].min() for energy in energies])
    return ups, xs, energies, lowest_z


def test_table_reaches_q2min_when_q2max_is_large():
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    _, xs, energies, lowest_z = _light_fermion_table(module)
    required = []
    for energy, z in zip(energies, lowest_z):
        record = siren.dataclasses.InteractionRecord()
        record.primary_momentum = [energy, 0.0, 0.0, 0.0]
        q2min, q2max = xs.Q2Min(record), xs.Q2Max(record)
        required.append(0.01 * q2min / (q2max - q2min))
        assert z <= required[-1] * (1 + 1e-9)
    # the highest rows need a lower start than the fixed 1e-6 of earlier versions
    assert min(required) < 1e-7


def test_lookup_below_the_neighbouring_rows_is_computed():
    """Rows at higher energies start lower in z; they must not answer for these."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    ups, xs, energies, lowest_z = _light_fermion_table(module)
    z = 9e-7
    # Between two adjacent rows that both start above z, yet inside the table's
    # convex hull: the triangulation answers from distant rows, and is wrong.
    for row in range(len(energies) - 1):
        energy = math.sqrt(energies[row] * energies[row + 1])
        interpolated = xs.differential_cross_section_interpolator([energy, z]).item()
        if lowest_z[row] > z and lowest_z[row + 1] > z and np.isfinite(interpolated):
            break
    else:
        pytest.fail("no lookup point below two adjacent rows inside the hull")
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [energy, 0.0, 0.0, 0.0]
    q2 = xs.Q2Min(record) + z * (xs.Q2Max(record) - xs.Q2Min(record))
    direct = ups.diff_xsec_Q2(energy, q2).item()
    assert abs(interpolated / direct - 1.0) > 0.05

    value = xs.DifferentialCrossSection(ParticleType.NuMu, ParticleType.Ar40Nucleus, energy, q2)
    assert value == pytest.approx(direct, rel=1e-12)
    assert xs.direct_evaluation_counts()["differential"] == 1


def test_negative_cross_sections_count_as_zero():
    """DarkNews can return dsigma/dQ2 < 0 next to Q2min; a density cannot be negative."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus
    ups = _dipole_ups_case()
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [0.3, 0.0, 0.0, 0.0]
    probe = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    q2min = probe.Q2Min(record)
    positive = ups.diff_xsec_Q2
    ups.diff_xsec_Q2 = lambda energy, q2: np.where(np.asarray(q2) < 1.5 * q2min, -1e-41, positive(energy, q2))

    direct = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    assert direct.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, 1.2 * q2min) == 0
    assert direct.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, 3.0 * q2min) > 0
    assert direct.direct_evaluation_counts() == {"total": 0, "differential": 2, "invalid": 1}

    tabled = module.PyDarkNewsCrossSection(ups, interp_tolerance=0.2)
    for energy in (0.25, 0.3, 0.35):
        tabled.FillTableAtEnergy(energy, total=False)
    assert tabled.differential_cross_section_table[:, 2].min() == 0
    assert tabled.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, 1.2 * q2min) == 0

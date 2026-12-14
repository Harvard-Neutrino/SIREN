"""DarkNews interpolation tables: filling, coverage in Q2, direct evaluations and versions.

A PyDarkNewsCrossSection tabulates sigma(E) and dsigma/dQ2(E, z), with
z = (Q2 - Q2min) / (Q2max - Q2min), and computes a value directly where the table
cannot answer. A saved table is used only if its version and numbers are current;
an unversioned one can hold DarkNews's own diff_xsec_Q2 or total_xsec.
"""

import math
import os
import pickle
import warnings
from functools import partial
from types import SimpleNamespace

import numpy as np
import pytest

siren = pytest.importorskip("siren")
dn = pytest.importorskip("DarkNews", minversion=siren.DARKNEWS_REQUIRED)

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources",
    "processes",
    "DarkNewsTables",
)


def _load(name, module_name):
    """`name`.py of the source tree as a module; skips if it is absent or does not load."""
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
    """load_processes with fill_tables_at_start fills the tables of every cross section up to Emax."""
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


def test_load_processes_needs_a_table_name():
    processes = _load("processes", "siren_test_darknews_processes")
    with pytest.raises(ValueError, match="table_name"):
        processes.load_processes(primary_type=ParticleType.NuMu, nuclear_targets=["Ar40"], m4=0.1, mu_tr_mu4=1e-6)


class _Particle:
    """Compares equal to its PDG code, like DarkNews particle objects."""

    def __init__(self, pdgid):
        self.pdgid = pdgid

    def __eq__(self, other):
        return int(other) == self.pdgid if isinstance(other, int) else other is self

    __hash__ = object.__hash__


def _dipole_ups_case():
    """A stand-in DarkNews case: nu_mu + Ar40 -> N (100 MeV) + Ar40, coherent, with
    dsigma/dQ2 = 1e-40 / (1 + Q2 / 0.01 GeV^2)^2 and sigma = 1e-40 E (cm^2, GeV)."""
    def diff_xsec_Q2(energy, q2):
        return np.atleast_1d(1e-40 / (1.0 + np.asarray(q2) / 0.01) ** 2)

    return SimpleNamespace(
        nuclear_target=SimpleNamespace(pdgid=1000180400, name="Ar40"),
        target=SimpleNamespace(pdgid=1000180400, name="Ar40", is_nucleus=False),  # no form factor to divide out
        nu_projectile=_Particle(14),
        scattering_regime="coherent",
        Ethreshold=0.12,
        MA=37.2155,
        m_ups=0.1,
        diff_xsec_Q2=diff_xsec_Q2,
        total_xsec=lambda energy: 1e-40 * energy,
    )


def _cross_section(module, ups, **options):
    """A PyDarkNewsCrossSection whose dsigma/dQ2 (_dxsec_dQ2, normally the DarkNews amplitude)
    is the stand-in's diff_xsec_Q2."""
    xs = module.PyDarkNewsCrossSection(ups, **options)
    xs._dxsec_dQ2 = lambda energy, q2: np.squeeze(ups.diff_xsec_Q2(energy, q2))[()]
    return xs


def test_direct_evaluations_are_counted():
    """Values computed directly are counted; lookups inside filled tables are not."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus

    direct = _cross_section(module, _dipole_ups_case(), always_interpolate=False)
    assert direct.direct_evaluation_counts() == {"total": 0, "differential": 0, "invalid": 0}
    for q2 in (1e-3, 2e-3, 5e-3):
        assert direct.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, q2) > 0
    assert direct.direct_evaluation_counts()["differential"] == 3

    # With tables filled over the energy range used, nothing is computed directly.
    tabled = _cross_section(module, _dipole_ups_case(), interp_tolerance=0.2)
    tabled.FillInterpolationTables(Emax=0.5)
    for energy in (0.2, 0.3, 0.4):
        assert tabled.TotalCrossSection(ParticleType.NuMu, energy, target) > 0
        record = siren.dataclasses.InteractionRecord()
        record.primary_momentum = [energy, 0.0, 0.0, 0.0]
        q2 = 0.5 * (tabled.Q2Min(record) + tabled.Q2Max(record))
        assert tabled.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2) >= 0
    assert tabled.direct_evaluation_counts() == {"total": 0, "differential": 0, "invalid": 0}


def test_queries_below_the_table_are_computed_not_zero():
    """A Q2 between Q2min and the table's lowest z point is computed directly."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus
    ups = _dipole_ups_case()
    xs = _cross_section(module, ups, interp_tolerance=0.2)
    xs.FillInterpolationTables(Emax=0.5)
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [0.3, 0.0, 0.0, 0.0]
    q2 = xs.Q2Min(record) * 1.001  # below the table's lowest z point
    value = xs.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, q2)
    assert value == pytest.approx(ups.diff_xsec_Q2(0.3, q2).item(), rel=1e-6, abs=0)
    assert xs.direct_evaluation_counts()["differential"] == 1


def _light_fermion_table(module, Emax=0.10):
    """Table of a 10 MeV fermion, whose rows start at different z (Q2max/Q2min grows quickly with E)
    and whose dsigma/dQ2 falls steeply above Q2min. Returns (ups, xs, row energies, each row's lowest z)."""
    ups = _dipole_ups_case()
    ups.m_ups = 0.01
    ups.Ethreshold = 0.0101
    ups.diff_xsec_Q2 = lambda energy, q2: np.atleast_1d(1e-40 / (1.0 + np.asarray(q2) / 1e-6) ** 2)
    xs = _cross_section(module, ups, interp_tolerance=0.2)
    xs.FillInterpolationTables(Emax=Emax)
    table = xs.differential_cross_section_table
    energies = np.unique(table[:, 0])
    lowest_z = np.array([table[table[:, 0] == energy, 1].min() for energy in energies])
    return ups, xs, energies, lowest_z


def test_table_reaches_q2min_when_q2max_is_large():
    """Every row starts at or below the z of 1.01 Q2min, whatever Q2max/Q2min is."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    _, xs, energies, lowest_z = _light_fermion_table(module)
    required = []
    for energy, z in zip(energies, lowest_z):
        record = siren.dataclasses.InteractionRecord()
        record.primary_momentum = [energy, 0.0, 0.0, 0.0]
        q2min, q2max = xs.Q2Min(record), xs.Q2Max(record)
        required.append(0.01 * q2min / (q2max - q2min))
        assert z <= required[-1] * (1 + 1e-9)
    # the highest rows must start below z = 1e-7, so a fixed lowest z of 1e-6
    # would not reach 1.01 Q2min there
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
        interpolated = xs._interpolated_differential(energy, z).item()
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
    assert value == pytest.approx(direct, rel=1e-12, abs=0)
    assert xs.direct_evaluation_counts()["differential"] == 1


def test_negative_cross_sections_count_as_zero():
    """A cross-section model can return dsigma/dQ2 < 0; a density cannot be negative."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus
    ups = _dipole_ups_case()
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [0.3, 0.0, 0.0, 0.0]
    probe = _cross_section(module, ups, always_interpolate=False)
    q2min = probe.Q2Min(record)
    positive = ups.diff_xsec_Q2
    ups.diff_xsec_Q2 = lambda energy, q2: np.where(np.asarray(q2) < 1.5 * q2min, -1e-41, positive(energy, q2))

    direct = _cross_section(module, ups, always_interpolate=False)
    assert direct.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, 1.2 * q2min) == 0
    assert direct.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, 3.0 * q2min) > 0
    assert direct.direct_evaluation_counts() == {"total": 0, "differential": 2, "invalid": 1}

    tabled = _cross_section(module, ups, interp_tolerance=0.2)
    for energy in (0.25, 0.3, 0.35):
        tabled.FillTableAtEnergy(energy, total=False)
    assert tabled.differential_cross_section_table[:, 2].min() == 0
    assert tabled.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, 1.2 * q2min) == 0


def test_outdated_differential_table_is_not_used(tmp_path):
    """A saved table of another function than the current dsigma/dQ2 is dropped on load: lookups
    outside it use the current dsigma/dQ2, and one density would mix two functions."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    target = ParticleType.Ar40Nucleus
    ups = _dipole_ups_case()
    energies = (0.25, 0.3, 0.35)

    written = _cross_section(module, ups, interp_tolerance=0.2)
    for energy in energies:
        written.FillTableAtEnergy(energy, total=False)
    written.save_to_table(str(tmp_path))
    rows = len(written.differential_cross_section_table)

    # The same function: the table is kept, and lookups inside it are not computed.
    same = _cross_section(module, ups, interp_tolerance=0.2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        same.load_from_table(str(tmp_path))
    assert len(same.differential_cross_section_table) == rows

    # Another function (10% away everywhere): the table is dropped, with a
    # warning, and the first lookup fills it again with the current function.
    def current(energy, q2):
        return 1.1 * np.squeeze(ups.diff_xsec_Q2(energy, q2))[()]

    changed = module.PyDarkNewsCrossSection(ups, interp_tolerance=0.2)
    changed._dxsec_dQ2 = current
    with pytest.warns(UserWarning, match="does not hold the current differential cross section"):
        changed.load_from_table(str(tmp_path))
    assert len(changed.differential_cross_section_table) == 0

    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [0.3, 0.0, 0.0, 0.0]
    q2 = math.sqrt(changed.Q2Min(record) * changed.Q2Max(record))
    value = changed.DifferentialCrossSection(ParticleType.NuMu, target, 0.3, q2)
    assert value == pytest.approx(current(0.3, q2), rel=0.02, abs=0)  # interpolated
    table = changed.differential_cross_section_table
    energy, z, stored = table[len(table) // 2]
    record.primary_momentum = [energy, 0.0, 0.0, 0.0]
    q2 = changed.Q2Min(record) + z * (changed.Q2Max(record) - changed.Q2Min(record))
    assert stored == pytest.approx(current(energy, q2), rel=1e-12, abs=0)

    # A restored pickle is configured after its table is set: the same check applies.
    restored = module.PyDarkNewsCrossSection(ups, interp_tolerance=0.2)
    restored._dxsec_dQ2 = current
    restored.differential_cross_section_table = written.differential_cross_section_table.copy()
    with pytest.warns(UserWarning, match="does not hold the current differential cross section"):
        restored.configure()
    assert len(restored.differential_cross_section_table) == 0


def test_differential_table_without_the_current_version_is_not_used(tmp_path):
    """A differential table without the current version is not used; saving leaves the unversioned
    file as it was. The version decides, since one old row among current ones can pass a comparison
    of a few entries; DIFFERENTIAL_TABLE_FILE and the pickled state carry it."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    ups = _dipole_ups_case()
    written = _cross_section(module, ups, interp_tolerance=0.2)
    for energy in (0.25, 0.3, 0.35):
        written.FillTableAtEnergy(energy, total=False)
    table = written.differential_cross_section_table.copy()

    def load(directory):
        xs = _cross_section(module, ups, interp_tolerance=0.2)
        xs.load_from_table(str(directory))
        return xs

    # The versioned file, with the current version: kept, without a warning.
    current = tmp_path / "current"
    current.mkdir()
    written.save_to_table(str(current), total=False)
    assert os.listdir(current) == [module.DIFFERENTIAL_TABLE_FILE]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert len(load(current).differential_cross_section_table) == len(table)

    # The unversioned file, here with the very same numbers: not read.
    unversioned = tmp_path / "unversioned"
    unversioned.mkdir()
    np.save(unversioned / module.UNVERSIONED_DIFFERENTIAL_TABLE_FILE, table)
    with pytest.warns(UserWarning, match="does not say which dsigma/dQ2 it holds"):
        xs = load(unversioned)
    assert len(xs.differential_cross_section_table) == 0
    # Saving writes the versioned file and leaves the unversioned one as it was, so
    # code that extends the unversioned file never adds rows to this table.
    xs.FillTableAtEnergy(0.3, total=False)
    xs.save_to_table(str(unversioned), total=False)
    assert sorted(os.listdir(unversioned)) == sorted(
        [module.DIFFERENTIAL_TABLE_FILE, module.UNVERSIONED_DIFFERENTIAL_TABLE_FILE])
    assert np.array_equal(np.load(unversioned / module.UNVERSIONED_DIFFERENTIAL_TABLE_FILE), table)

    # Another version in the table's own file: dropped.
    other = tmp_path / "other"
    other.mkdir()
    np.savez(other / module.DIFFERENTIAL_TABLE_FILE, table=table, version=module.TABLE_VERSION + 1)
    with pytest.warns(UserWarning, match="not the current version"):
        assert len(load(other).differential_cross_section_table) == 0

    # The pickled state carries the version; a restored state without one is dropped.
    assert written.get_representation()["differential_table_version"] == module.TABLE_VERSION
    restored = _cross_section(module, ups, interp_tolerance=0.2)
    restored.differential_cross_section_table = table.copy()
    del restored.differential_table_version
    with pytest.warns(UserWarning, match="has no version"):
        restored.configure()
    assert len(restored.differential_cross_section_table) == 0


def test_total_table_without_the_current_version_is_not_used(tmp_path):
    """Saved totals are used only with the current version and numbers. An unversioned table can hold
    DarkNews's own total, whose integral near threshold runs over an unphysical Q2 range."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    ups = _dipole_ups_case()
    written = _cross_section(module, ups, interp_tolerance=0.2)
    for energy in (0.25, 0.3, 0.35):
        written.FillTableAtEnergy(energy, diff=False)
    table = written.total_cross_section_table.copy()
    assert np.all(table[:, 1] > 0)

    def load(directory):
        xs = _cross_section(module, ups, interp_tolerance=0.2)
        xs.load_from_table(str(directory))
        return xs

    # The versioned file, with the current version: kept, without a warning.
    current = tmp_path / "current"
    current.mkdir()
    written.save_to_table(str(current), diff=False)
    assert os.listdir(current) == [module.TOTAL_TABLE_FILE]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert np.array_equal(load(current).total_cross_section_table, table)

    # The unversioned file, here with the very same numbers: not read, and left
    # as it was when the versioned file is saved next to it.
    unversioned = tmp_path / "unversioned"
    unversioned.mkdir()
    np.save(unversioned / module.UNVERSIONED_TOTAL_TABLE_FILE, table)
    with pytest.warns(UserWarning, match="total cross sections from DarkNews's own integral"):
        xs = load(unversioned)
    assert len(xs.total_cross_section_table) == 0
    xs.FillTableAtEnergy(0.3, diff=False)
    xs.save_to_table(str(unversioned), diff=False)
    assert sorted(os.listdir(unversioned)) == sorted([module.TOTAL_TABLE_FILE, module.UNVERSIONED_TOTAL_TABLE_FILE])
    assert np.array_equal(np.load(unversioned / module.UNVERSIONED_TOTAL_TABLE_FILE), table)

    # Another version in the table's own file: dropped.
    other = tmp_path / "other"
    other.mkdir()
    np.savez(other / module.TOTAL_TABLE_FILE, table=table, version=module.TABLE_VERSION - 1)
    with pytest.warns(UserWarning, match="total cross-section table has version %d, not the current version"
                      % (module.TABLE_VERSION - 1)):
        assert len(load(other).total_cross_section_table) == 0

    # The current version with other numbers (another model in the directory): dropped.
    scaled = tmp_path / "scaled"
    scaled.mkdir()
    np.savez(scaled / module.TOTAL_TABLE_FILE, table=table * [1.0, 1.01], version=module.TABLE_VERSION)
    with pytest.warns(UserWarning, match="does not hold the current total cross section"):
        assert len(load(scaled).total_cross_section_table) == 0

    # The pickled state carries the version; a restored state without one is dropped.
    assert written.get_representation()["total_table_version"] == module.TABLE_VERSION
    restored = _cross_section(module, ups, interp_tolerance=0.2)
    restored.total_cross_section_table = table.copy()
    del restored.total_table_version
    with pytest.warns(UserWarning, match="total cross-section table has no version"):
        restored.configure()
    assert len(restored.total_cross_section_table) == 0


def _proton_elastic_ups_case(helicity):
    """DarkNews's nu_mu p -> N4 p on Ar40 (proton-elastic) in the three-portal benchmark."""
    model = dn.model.ThreePortalModel(
        m4=0.106, mzprime=0.030, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype="dirac")
    return dn.processes.UpscatteringProcess(
        nu_projectile=dn.pdg.numu,
        nu_upscattered=model.neutrino4,
        nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"),
        scattering_regime="p-el",
        helicity=helicity,
        TheoryModel=model,
    )


def test_differential_table_survives_a_pickle_round_trip():
    """A pickled cross section keeps its table: the version is part of the pickled state."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    xs = module.PyDarkNewsCrossSection(_proton_elastic_ups_case("flipping"))
    xs.FillTableAtEnergy(1.0, total=False)
    rows = len(xs.differential_cross_section_table)
    assert rows > 0

    restored = pickle.loads(pickle.dumps(xs))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        restored.configure()
    assert restored.differential_table_version == module.TABLE_VERSION
    assert len(restored.differential_cross_section_table) == rows

    # A pickled state with the table but no version: the table is dropped.
    unversioned = pickle.loads(pickle.dumps(xs))
    del unversioned.differential_table_version
    with pytest.warns(UserWarning, match="has no version"):
        unversioned.configure()
    assert len(unversioned.differential_cross_section_table) == 0


@pytest.mark.parametrize("helicity,energy", [("conserving", 0.5), ("flipping", 1.0)])
def test_differential_cross_section_integrates_to_the_total(helicity, energy):
    """dsigma/dQ2 is positive, and its integral over Q2 is the total from DarkNews's integrand."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    ups = _proton_elastic_ups_case(helicity)
    xs = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    target = xs.GetPossibleTargets()[0]
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [energy, 0.0, 0.0, 0.0]
    q2 = np.logspace(math.log10(xs.Q2Min(record)), math.log10(xs.Q2Max(record)), 402)[1:-1]
    density = np.array([xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, x) for x in q2])
    assert np.all(density > 0)

    in_log_q2 = density * q2
    integral = np.sum(0.5 * (in_log_q2[1:] + in_log_q2[:-1]) * np.diff(np.log(q2)))
    total = float(np.squeeze(ups.total_xsec(energy, NINT=10, NEVAL=5000, NINT_warmup=5, NEVAL_warmup=1000, seed=1)))
    assert integral == pytest.approx(total, rel=1e-2, abs=0)
    # and the total of this class, its own integral of the same density
    assert xs.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(total, rel=2e-3, abs=0)


@pytest.mark.parametrize("regime,recoil", [
    ("coherent", ParticleType.Ar40Nucleus), ("p-el", ParticleType.PPlus), ("n-el", ParticleType.Neutron)])
def test_recoil_is_the_particle_scattered_on(regime, recoil):
    """The recoil of a finalized event is the nucleus, proton or neutron DarkNews scatters on; the target stays Ar40."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    model = dn.model.ThreePortalModel(
        m4=0.106, mzprime=0.030, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype="dirac")
    ups = dn.processes.UpscatteringProcess(
        nu_projectile=dn.pdg.numu, nu_upscattered=model.neutrino4,
        nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"), scattering_regime=regime,
        helicity="flipping", TheoryModel=model)
    xs = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    assert xs.GetPossibleTargets() == [ParticleType.Ar40Nucleus]
    signatures = xs.GetPossibleSignatures() + xs.GetPossibleSignaturesFromParents(
        ParticleType.NuMu, ParticleType.Ar40Nucleus)
    for signature in signatures:
        assert signature.target_type == ParticleType.Ar40Nucleus
        assert list(signature.secondary_types) == [ParticleType.N4, recoil]

    record = siren.dataclasses.InteractionRecord()
    record.signature = signatures[1]
    record.primary_mass = 0.0
    record.primary_momentum = [1.0, 0.0, 0.0, 1.0]
    record.primary_helicity = -0.5
    record.target_mass = xs.TargetMass(record.signature.target_type)
    sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
    xs.SampleFinalState(sampled, siren.utilities.SIREN_random(234))
    sampled.finalize(record)
    assert record.signature.secondary_types[1] == recoil
    momentum = np.array(record.secondary_momenta[1])
    assert math.sqrt(momentum[0] ** 2 - momentum[1:] @ momentum[1:]) == pytest.approx(ups.MA, rel=1e-6, abs=0)


def test_production_density_is_zero_off_the_fermion_mass():
    """An event made with a 106 MeV N4 has density zero in the model of a 150 MeV N4, and the other way
    round; each model's own event keeps its density."""
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")

    def cross_section(m4):
        model = dn.model.ThreePortalModel(
            m4=m4, mzprime=0.030, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype="dirac")
        ups = dn.processes.UpscatteringProcess(
            nu_projectile=dn.pdg.numu, nu_upscattered=model.neutrino4,
            nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"), scattering_regime="coherent",
            helicity="conserving", TheoryModel=model)
        return module.PyDarkNewsCrossSection(ups, always_interpolate=False)

    models = [cross_section(0.106), cross_section(0.150)]
    for made in models:
        record = siren.dataclasses.InteractionRecord()
        record.signature = made.GetPossibleSignatures()[0]
        record.primary_mass = 0.0
        record.primary_momentum = [1.0, 0.0, 0.0, 1.0]
        record.primary_helicity = -0.5
        record.target_mass = made.TargetMass(record.signature.target_type)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        made.SampleFinalState(sampled, siren.utilities.SIREN_random(234))
        sampled.finalize(record)
        for weighted in models:
            if weighted is made:
                assert weighted.DifferentialCrossSection(record) > 0 and weighted.FinalStateProbability(record) > 0
            else:
                assert weighted.DifferentialCrossSection(record) == 0 and weighted.FinalStateProbability(record) == 0


@pytest.mark.parametrize("name", ["Ar40", "C12", "Fe56", "O17"])
def test_scalar_nuclear_form_factor_matches_darknews(name):
    from DarkNews import const, nuclear_tools

    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    ups = _dipole_ups_case()
    ups.target = nuclear_tools.NuclearTarget(name)
    xs = _cross_section(module, ups)
    xs._q2_limits = lambda energy: (0., 1.)
    q2 = np.r_[0., np.geomspace(1e-14, 35., 251)]
    ff = ups.target.F1_EM
    if ff.func is nuclear_tools.nuclear_F1_fourier_bessel_EM:
        from scipy.optimize import brentq

        coeff = ff.keywords["array_coeff"]
        poles = (np.pi * (np.flatnonzero(coeff[:-1]) + 1) / (coeff[-1] * const.fm_to_GeV))**2
        q2 = np.r_[q2, poles, np.nextafter(poles, 0.), np.nextafter(poles, np.inf)]
        # Probe zeros of the alternating sum as well as its removable poles.
        radius, _, terms = module._fourier_bessel_terms(tuple(coeff))
        def expansion(x2):
            return sum(residue / (pole - x2) for pole, residue in terms)
        for (lower, _), (upper, _) in zip(terms, terms[1:]):
            lo, hi = lower + 1e-6, upper - 1e-6
            if expansion(lo) * expansion(hi) < 0:
                root = brentq(expansion, lo, hi) / (radius * const.fm_to_GeV)**2
                q2 = np.r_[q2, root, np.nextafter(root, np.inf)]
    with np.errstate(all="ignore"):
        expected = np.asarray(ff(q2))**2
        expected = np.where(expected > 0, expected, 1.)
        actual = [np.asarray(xs._form_factor_squared(1., q)).item() for q in q2]
        np.testing.assert_allclose(actual, expected, rtol=2e-9, atol=0.)
        np.testing.assert_array_equal(xs._form_factor_squared(1., q2), expected)


def test_form_factor_uses_current_coefficients_and_custom_callable():
    from DarkNews import nuclear_tools

    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    ups = _dipole_ups_case()
    ups.target = nuclear_tools.NuclearTarget("Ar40")
    xs = _cross_section(module, ups)
    xs._q2_limits = lambda energy: (0., 1.)
    original = ups.target.F1_EM
    coeff = original.keywords["array_coeff"].copy()
    ups.target.F1_EM = partial(original.func, array_coeff=coeff)
    before = xs._form_factor_squared(1., .03)
    coeff[1] *= 2.
    expected = ups.target.F1_EM(.03).item()**2
    assert xs._form_factor_squared(1., .03) == pytest.approx(expected, rel=1e-12, abs=0)
    assert before != pytest.approx(expected, rel=1e-3, abs=0)
    ups.target.F1_EM = lambda q2: .25
    assert xs._form_factor_squared(1., .03) == .25**2


def test_cached_total_invalidated_on_table_rebuild():
    module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section")
    xs = _cross_section(module, _dipole_ups_case())
    xs.configure()
    xs.total_cross_section_table = np.array([[.3, 2e-40], [.31, 3e-40]])
    xs._redefine_interpolation_objects(total=True)
    query = (ParticleType.NuMu, .305, ParticleType.Ar40Nucleus)
    first = xs.TotalCrossSection(*query)
    assert xs.TotalCrossSection(*query) == first
    xs.total_cross_section_table[:, 1] *= 2.
    xs._redefine_interpolation_objects(total=True)
    assert xs.TotalCrossSection(*query) == pytest.approx(2. * first, rel=1e-14, abs=0)

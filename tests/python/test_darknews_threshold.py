"""DarkNews upscattering near the production threshold: Q2 limits, total cross section, its table, events;
and, far above threshold, the total for every DarkNews mediator and target against DarkNews's own.

A massless projectile of energy E on a target of mass M at rest makes a fermion of
mass m above E = m + m^2 / (2 M). The references are independent of the code under
test: Q2 limits from centre-of-momentum two-body kinematics at 50 digits, and totals
from scipy's adaptive integration of dsigma/dQ2 between them. (DarkNews's own Q2min
is the m << E expansion whenever m < 1e-3 sqrt(s), on a nucleus down to threshold.)
"""

import math
import os
from decimal import Decimal, getcontext
from types import SimpleNamespace

import numpy as np
import pytest

siren = pytest.importorskip("siren")
dn = pytest.importorskip("DarkNews", minversion=siren.DARKNEWS_REQUIRED)
integrate = pytest.importorskip("scipy.integrate")

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources",
    "processes",
    "DarkNewsTables",
)

M_AR40 = 37.21554066538719  # GeV
M_PROTON = 0.93827208816  # GeV


def _module():
    """DarkNewsCrossSection.py of the source tree as a module; skips if it is absent or does not load."""
    path = os.path.join(DARKNEWS_DIR, "DarkNewsCrossSection.py")
    if not os.path.isfile(path):
        pytest.skip("DarkNewsCrossSection.py not present")
    try:
        return _util.load_module("siren_test_darknews_cross_section_threshold", path)
    except (ImportError, OSError, RuntimeError) as exc:
        pytest.skip(f"could not load DarkNewsCrossSection: {exc}")


def _two_body_q2_limits(energy, m, M):
    """(Q2min, Q2max) from the centre-of-momentum momenta, with 50 digits."""
    getcontext().prec = 50
    energy, m, M = (Decimal(repr(float(x))) for x in (energy, m, M))
    s = M * M + 2 * M * energy
    p1 = (s - M * M) / (2 * s.sqrt())
    e3 = (s + m * m - M * M) / (2 * s.sqrt())
    p3 = (e3 * e3 - m * m).sqrt()
    # t = m^2 - 2 (E1 E3 - p1 p3 cos), with E1 = p1
    return float(2 * p1 * (e3 - p3) - m * m), float(2 * p1 * (e3 + p3) - m * m)


@pytest.mark.parametrize("m,M", [(0.020, M_AR40), (0.106, M_AR40), (0.0005, M_AR40), (0.106, M_PROTON), (0.42, M_PROTON)])
@pytest.mark.parametrize("above_threshold", [1e-5, 1e-3, 0.01, 0.5, 10.0, 200.0])
def test_q2_limits_are_the_two_body_limits(m, M, above_threshold):
    """Q2Min and Q2Max are the two-body limits, at E - Ethreshold from 1e-5 to 200 times Ethreshold."""
    xs = _module().PyDarkNewsCrossSection(SimpleNamespace(m_ups=m, MA=M))
    threshold = m + m * m / (2.0 * M)
    energy = threshold * (1.0 + above_threshold)
    record = siren.dataclasses.InteractionRecord()
    record.primary_momentum = [energy, 0.0, 0.0, energy]
    q2min, q2max = _two_body_q2_limits(energy, m, M)
    assert q2max > q2min > 0
    # The width of the range is known as well as the energy above threshold
    # is: E - Ethreshold is a difference of numbers near m.
    assert xs.Q2Max(record) == pytest.approx(q2max, rel=1e-12, abs=0)
    assert xs.Q2Min(record) == pytest.approx(q2min, rel=1e-12, abs=0)
    assert xs.Q2Max(record) - xs.Q2Min(record) == pytest.approx(q2max - q2min, rel=1e-9 / above_threshold, abs=0)


def _coherent_ups_case(m4, helicity, mzprime=0.030):
    """DarkNews's coherent nu_mu Ar40 -> N4 Ar40 in the three-portal benchmark, for
    N4 and Z' masses in GeV and the "conserving" or "flipping" helicity case."""
    model = dn.model.ThreePortalModel(
        m4=m4, mzprime=mzprime, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype="dirac")
    return dn.processes.UpscatteringProcess(
        nu_projectile=dn.pdg.numu,
        nu_upscattered=model.neutrino4,
        nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"),
        scattering_regime="coherent",
        helicity=helicity,
        TheoryModel=model,
    )


def _reference_total(xs, energy):
    """dsigma/dQ2 integrated over the physical range by scipy, in Q2 itself."""
    ups = xs.ups_case
    q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
    total, error = integrate.quad(lambda q2: xs._dxsec_dQ2(energy, q2), q2min, q2max, epsabs=0, epsrel=1e-10, limit=200)
    assert error < 1e-8 * total
    return total


# 20 MeV on Ar40 is below 1e-3 sqrt(s), where DarkNews's Q2min is its expansion;
# 106 MeV is above it, where only the table near threshold is at stake.
NEAR_THRESHOLD = [(0.020, 0.02021), (0.020, 0.021), (0.020, 0.03), (0.106, 0.1062), (0.106, 0.107), (0.106, 0.11)]


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
@pytest.mark.parametrize("m4,energy", NEAR_THRESHOLD)
def test_total_cross_section_near_threshold(m4, energy, helicity):
    """Computed directly and read from the table, the total is the integral over the physical Q2 range."""
    module = _module()
    ups = _coherent_ups_case(m4, helicity)
    assert ups.Ethreshold < energy < 1.5 * ups.Ethreshold
    direct = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    target = direct.GetPossibleTargets()[0]
    reference = _reference_total(direct, energy)
    assert reference > 0
    assert direct.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(reference, rel=1e-7, abs=0)

    # the default: the table is filled up to this energy and read, except
    # between its first two rows, where the total is computed
    tabled = module.PyDarkNewsCrossSection(ups)
    assert tabled.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(reference, rel=1e-2, abs=0)
    in_first_interval = energy < tabled.total_cross_section_table[1, 0]
    assert tabled.direct_evaluation_counts()["total"] == (1 if in_first_interval else 0)


# A 420 MeV fermion has Q2 = 0.17 GeV^2 at threshold, among the minima of the Ar40 form factor;
# sigma / sqrt(E - Ethreshold) varies several-fold within 2% of threshold, so the table is looser.
@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
@pytest.mark.parametrize("m4,mzprime,table_tolerance", [(0.020, 0.030, 1e-2), (0.106, 0.030, 1e-2), (0.420, 1.25, 1e-1)])
def test_tabulated_total_near_threshold(m4, mzprime, table_tolerance, helicity):
    """The total is computed between the table's first two rows and read from the table after them."""
    module = _module()
    ups = _coherent_ups_case(m4, helicity, mzprime)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    xs.FillInterpolationTables(total=True, diff=False, Emax=1.25 * ups.Ethreshold)
    rows = xs.total_cross_section_table[:, 0].copy()
    assert rows[0] == pytest.approx(ups.Ethreshold, rel=1e-5, abs=0) and rows[1] > 1.01 * ups.Ethreshold

    def total_and_reference(energy):
        return xs.TotalCrossSection(ParticleType.NuMu, energy, target), _reference_total(xs, energy)

    # Between the row at threshold and the next one the Q2 range opens from a
    # point: the table is not interpolated there, and gets no rows either.
    fractions = (0.001, 0.02, 0.1, 0.3, 0.5, 0.8)
    for fraction in fractions:
        total, reference = total_and_reference(rows[0] + fraction * (rows[1] - rows[0]))
        assert total == pytest.approx(reference, rel=1e-7, abs=0)
    assert xs.direct_evaluation_counts()["total"] == len(fractions)
    assert np.array_equal(xs.total_cross_section_table[:, 0], rows)

    # In the following intervals it is.
    for low, high in zip(rows[1:4], rows[2:5]):
        for fraction in (0.02, 0.1, 0.3, 0.5, 0.8):
            total, reference = total_and_reference(low + fraction * (high - low))
            assert total == pytest.approx(reference, rel=table_tolerance, abs=0)
    assert xs.direct_evaluation_counts()["total"] == len(fractions)


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_tabulated_differential_near_threshold(helicity):
    """dsigma/dQ2 is computed inside the table's first energy interval and read from the table after it."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    xs.FillInterpolationTables(total=False, diff=True, Emax=1.1 * ups.Ethreshold)
    rows = np.unique(xs.differential_cross_section_table[:, 0])
    assert rows[0] == pytest.approx(ups.Ethreshold, rel=1e-5, abs=0) and rows[1] > 1.01 * ups.Ethreshold

    def tabled_and_amplitude(energy):
        q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
        q2 = q2min + np.array([0.1, 0.3, 0.5, 0.7]) * (q2max - q2min)
        tabled = [xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, value) for value in q2]
        return tabled, [xs._dxsec_dQ2(energy, value) for value in q2]

    # Between the row at threshold and the next one the Q2 range opens from a
    # point: the table is not interpolated there.
    for fraction in (0.01, 0.3, 0.9):
        before = xs.direct_evaluation_counts()["differential"]
        tabled, amplitude = tabled_and_amplitude(rows[0] + fraction * (rows[1] - rows[0]))
        assert tabled == pytest.approx(amplitude, rel=1e-12, abs=0)
        assert xs.direct_evaluation_counts()["differential"] == before + len(amplitude)

    # In the following intervals it is, within its tolerance.
    before = xs.direct_evaluation_counts()["differential"]
    for low, high in zip(rows[1:4], rows[2:5]):
        for fraction in (0.2, 0.5, 0.8):
            tabled, amplitude = tabled_and_amplitude(low + fraction * (high - low))
            assert tabled == pytest.approx(amplitude, rel=xs.interp_tolerance, abs=0)
    assert xs.direct_evaluation_counts()["differential"] == before


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_differential_is_read_only_between_close_rows(helicity):
    """dsigma/dQ2 is not interpolated between rows filled far apart; the final-state density integrates to one."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    for energy in (0.30, 0.85, 1.10):
        xs.FillTableAtEnergy(energy)

    # 0.55 GeV lies between rows at 0.30 and 0.85 GeV, both far outside
    # interp_tolerance of it: computed
    energy = 0.55
    q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
    for q2 in np.geomspace(q2min, q2max, 7)[1:-1]:
        public = xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2)
        assert public == pytest.approx(xs._dxsec_dQ2(energy, q2), rel=1e-12, abs=0)

    def density(log_q2):
        q2 = math.exp(log_q2)
        return q2 * xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2)

    integral, error = integrate.quad(density, math.log(q2min), math.log(q2max), epsabs=0, epsrel=1e-9, limit=200)
    assert integral / xs.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(1.0, rel=1e-6, abs=0)


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_differential_is_read_from_a_row_at_its_energy(helicity):
    """At the energy of a row filled far from the others, dsigma/dQ2 is that row's, not computed; it integrates to one."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    for energy in (0.30, 0.85, 1.10):
        xs.FillTableAtEnergy(energy)
    table = xs.differential_cross_section_table
    for energy in (0.30, 0.85, 1.10):
        row = table[table[:, 0] == energy]
        q2min, q2max = xs._q2_limits(energy)
        before = xs.direct_evaluation_counts()["differential"]
        for z, stored in row[np.linspace(1, len(row) - 2, 64, dtype=int), 1:]:
            value = xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2min + z * (q2max - q2min))
            assert value == pytest.approx(stored, rel=1e-9, abs=0)
        assert xs.direct_evaluation_counts()["differential"] == before

    # between the stored points, linear in z (integrated in log Q2 with 8-point
    # Gauss-Legendre on 192 intervals: quad stalls on the kinks at the points)
    energy = 0.85
    q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    edges = np.linspace(math.log(q2min), math.log(q2max), 193)
    integral = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        for x, w in zip(nodes, weights):
            q2 = math.exp(0.5 * (b - a) * x + 0.5 * (a + b))
            integral += 0.5 * (b - a) * w * q2 * xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2)
    assert integral / _reference_total(xs, energy) == pytest.approx(1.0, rel=1e-3, abs=0)


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_a_single_prefilled_row_is_read_without_filling_the_grid(helicity):
    """With one row filled at an energy, a lookup at that energy reads the row:
    it neither computes the cross section nor fills the energy grid below it."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    energy = 0.30
    xs.FillTableAtEnergy(energy)
    differential_points = len(xs.differential_cross_section_table)
    total_rows = len(xs.total_cross_section_table)
    assert total_rows == 1

    row = xs.differential_cross_section_table
    q2min, q2max = xs._q2_limits(energy)
    for z, stored in row[[1, 150, len(row) - 2], 1:]:
        value = xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2min + z * (q2max - q2min))
        assert value == pytest.approx(stored, rel=1e-9, abs=0)
    assert xs.TotalCrossSection(ParticleType.NuMu, energy, target) == xs.total_cross_section_table[0, 1]

    assert len(xs.differential_cross_section_table) == differential_points
    assert len(np.unique(xs.differential_cross_section_table[:, 0])) == 1
    assert len(xs.total_cross_section_table) == total_rows
    assert xs.direct_evaluation_counts() == {"total": 0, "differential": 0, "invalid": 0}


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_differential_above_the_last_stored_z_is_computed(helicity):
    """Above the last z of a row (rows stop before z = 1), up to Q2max, dsigma/dQ2 is the
    amplitude's, not the row's last value."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    for energy in (0.115, 0.120, 0.300):
        xs.FillTableAtEnergy(energy)
    table = xs.differential_cross_section_table
    for energy in (0.115, 0.120, 0.300):
        last_z = table[table[:, 0] == energy, 1].max()
        assert last_z < 1
        q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
        before = xs.direct_evaluation_counts()["differential"]
        zs = last_z + (1 - last_z) * np.array([1e-3, 0.5, 0.99])
        for z in zs:
            q2 = q2min + z * (q2max - q2min)
            value = xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2)
            assert value == pytest.approx(module._as_density(xs._dxsec_dQ2(energy, q2)), rel=1e-12, abs=0)
        assert xs.direct_evaluation_counts()["differential"] == before + len(zs)

        # the interval above the last point integrates to the amplitude's integral
        low, high = q2min + last_z * (q2max - q2min), q2max
        nodes, weights = np.polynomial.legendre.leggauss(32)
        q2 = 0.5 * (high - low) * nodes + 0.5 * (high + low)
        public = sum(w * xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, x) for x, w in zip(q2, weights))
        reference, _ = integrate.quad(lambda x: xs._dxsec_dQ2(energy, x), low, high, epsabs=0, epsrel=1e-10)
        assert 0.5 * (high - low) * public == pytest.approx(reference, rel=1e-6, abs=0)


def _heavy_fermion_ups_case(helicity):
    """numu -> N5 (1 GeV) on Ar40 through a 600 MeV Z'; at threshold Q2 is 1 GeV^2, in the dips of the form factor."""
    model = dn.model.ThreePortalModel(m4=0.1, m5=1.0, mzprime=0.6, Umu4=0.001602, Umu5=0.0033912,
                                      UD4=1.0, UD5=1.0, gD=1.0, epsilon=0.01, HNLtype="dirac")
    # dn.pdg.neutrino5, which the model gives m5 (its own neutrino5 object carries m4)
    ups = dn.processes.UpscatteringProcess(
        nu_projectile=dn.pdg.numu, nu_upscattered=dn.pdg.neutrino5,
        nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"), scattering_regime="coherent",
        helicity=helicity, TheoryModel=model)
    assert ups.m_ups == 1.0
    return ups


def _reference_total_with_dips(xs, energy):
    """scipy's integral of dsigma/dQ2, with the dips of the form factor as break points."""
    q2min, q2max = _two_body_q2_limits(energy, xs.ups_case.m_ups, xs.ups_case.MA)
    grid = np.geomspace(q2min, q2max, 2001)
    form_factor = np.asarray(xs.ups_case.target.F1_EM(grid))
    dips = [grid[i] for i in range(1, len(grid) - 1)
            if form_factor[i] < form_factor[i - 1] and form_factor[i] <= form_factor[i + 1]]
    total, error = integrate.quad(lambda q2: xs._dxsec_dQ2(energy, q2), q2min, q2max, points=dips or None,
                                  epsabs=0, epsrel=1e-10, limit=500)
    return total


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_tables_follow_the_form_factor_dips_of_a_heavy_fermion(helicity):
    """For a 1 GeV fermion, from the second table interval above threshold to 30% above it, the tabulated
    total and integrated dsigma/dQ2 stay within 1% of scipy's integral across the form-factor dips."""
    module = _module()
    ups = _heavy_fermion_ups_case(helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    xs.FillInterpolationTables(Emax=1.4)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    for energy in (1.044042036, 1.064922877, 1.086221334, 1.130104676, 1.152706770, 1.272681416):
        reference = _reference_total_with_dips(xs, energy)
        before = xs.direct_evaluation_counts()["total"]
        assert xs.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(reference, rel=1e-2, abs=0)
        assert xs.direct_evaluation_counts()["total"] == before

        q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
        edges = np.linspace(math.log(q2min), math.log(q2max), 97)
        integral = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            for x, w in zip(nodes, weights):
                q2 = math.exp(0.5 * (b - a) * x + 0.5 * (a + b))
                integral += 0.5 * (b - a) * w * q2 * xs.DifferentialCrossSection(ParticleType.NuMu, target, energy, q2)
        assert integral == pytest.approx(reference, rel=1e-2, abs=0)


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_requested_totals_follow_the_form_factor_dips_and_are_saved_so(helicity, tmp_path):
    """Without always_interpolate each requested energy becomes a row; such rows are checked like
    filled ones across the form-factor dips, also after the table is saved and loaded."""
    module = _module()
    ups = _heavy_fermion_ups_case(helicity)
    xs = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    target = xs.GetPossibleTargets()[0]
    for k in range(7):
        energy = ups.Ethreshold * (1 + 1e-6) * 1.02**k
        assert xs.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(
            _reference_total_with_dips(xs, energy), rel=1e-6, abs=0)
    # saved before the energies below are asked for (each would become a row)
    xs.save_to_table(str(tmp_path), total=True, diff=False)
    loaded = module.PyDarkNewsCrossSection(ups)
    loaded.load_from_table(str(tmp_path))
    energies = (1.044042036, 1.064922877, 1.086221334, 1.130104676)
    for energy in energies:
        reference = _reference_total_with_dips(xs, energy)
        assert loaded.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(reference, rel=1e-2, abs=0)
        assert xs.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(reference, rel=1e-2, abs=0)
    assert loaded.direct_evaluation_counts()["total"] == 0


def test_totals_saved_before_requested_rows_were_refined_are_filled_again(tmp_path, monkeypatch):
    """Version-3 tables can hold requested totals without the rows _refine_total_rows adds next to them
    (SIREN before 672fe691), 43% low at 1.044 GeV here: such a table is dropped when loaded."""
    module = _module()
    ups = _heavy_fermion_ups_case("conserving")
    old = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    monkeypatch.setattr(old, "_refine_total_rows", lambda energy: None)
    target = old.GetPossibleTargets()[0]
    for k in range(7):
        old.TotalCrossSection(ParticleType.NuMu, ups.Ethreshold * (1 + 1e-6) * 1.02**k, target)
    np.savez(tmp_path / module.TOTAL_TABLE_FILE, table=old.total_cross_section_table, version=3)

    loaded = module.PyDarkNewsCrossSection(ups)
    with pytest.warns(UserWarning, match="version 3, not the current version"):
        loaded.load_from_table(str(tmp_path))
    energy = 1.044042036
    assert loaded.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(
        _reference_total_with_dips(loaded, energy), rel=1e-2, abs=0)


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_rows_at_or_below_threshold_are_not_kept(helicity):
    """A closed channel stores no rows, and a row at threshold does not break the tables above it."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups)
    target = xs.GetPossibleTargets()[0]
    threshold = ups.Ethreshold
    assert xs.FillTableAtEnergy(0.99 * threshold) == 0
    assert xs.FillTableAtEnergy(threshold) == 0
    assert len(xs.total_cross_section_table) == 0 and len(xs.differential_cross_section_table) == 0

    for energy in (1.10 * threshold, 1.12 * threshold, 1.14 * threshold):
        xs.FillTableAtEnergy(energy)
    # a zero row at threshold, which a saved table may hold, is left out
    xs.total_cross_section_table = np.vstack(([threshold, 0.0], xs.total_cross_section_table))
    xs._redefine_interpolation_objects(total=True)
    assert np.all(xs.total_cross_section_table[:, 0] > threshold)
    energy = 1.11 * threshold
    assert xs.TotalCrossSection(ParticleType.NuMu, energy, target) == pytest.approx(
        _reference_total(xs, energy), rel=1e-2, abs=0)
    assert xs.direct_evaluation_counts()["total"] == 0


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_requested_totals_are_read_only_between_close_rows(helicity):
    """Without always_interpolate the table holds the energies asked for; it is read only between close rows."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    target = xs.GetPossibleTargets()[0]

    def total(above_threshold):
        return xs.TotalCrossSection(ParticleType.NuMu, ups.Ethreshold * (1 + above_threshold), target)

    def reference(above_threshold):
        return _reference_total(xs, ups.Ethreshold * (1 + above_threshold))

    # two rows within the interpolation tolerance of the third energy, both
    # below it: no extrapolation
    for above_threshold in (1e-4, 1e-3, 1e-2):
        assert total(above_threshold) == pytest.approx(reference(above_threshold), rel=1e-7, abs=0)
    assert xs.direct_evaluation_counts()["total"] == 3

    # between two rows that are ten times apart above threshold: computed, too
    assert total(3e-3) == pytest.approx(reference(3e-3), rel=1e-7, abs=0)
    assert xs.direct_evaluation_counts()["total"] == 4

    # between two rows three times apart the table is read
    assert total(2e-3) == pytest.approx(reference(2e-3), rel=1e-2, abs=0)
    assert xs.direct_evaluation_counts()["total"] == 4

    # far above them all it is not
    assert total(1.0) == pytest.approx(reference(1.0), rel=1e-7, abs=0)
    assert xs.direct_evaluation_counts()["total"] == 5


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
@pytest.mark.parametrize("energy", [0.3, 2.0])
def test_total_cross_section_is_the_darknews_total_where_its_limits_hold(energy, helicity):
    """Far above threshold DarkNews's VEGAS total, over its own limits, is the same number."""
    module = _module()
    ups = _coherent_ups_case(0.106, helicity)
    xs = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    vegas = float(np.squeeze(ups.total_xsec(energy, seed=1)))
    assert xs.TotalCrossSection(ParticleType.NuMu, energy, xs.GetPossibleTargets()[0]) == pytest.approx(
        vegas, rel=5e-4, abs=0)


# Each mediator through which DarkNews upscatters, for a 106 MeV N4: (model, a test that the model
# has that mediator).
UPSCATTERING_MODELS = {
    "dark photon": (lambda: dn.model.ThreePortalModel(
        m4=0.106, mzprime=0.030, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype="dirac"),
        lambda theory: theory.has_vector_coupling),
    "Z-Z' mass mixing": (lambda: dn.model.ThreePortalModel(
        m4=0.106, mzprime=0.3, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, epsilonZ=1e-3, gD=2.0,
        HNLtype="dirac"),
        # the mass mixing gives the Z' an axial coupling to quarks, next to the vector one
        lambda theory: abs(theory.duA) > 0.1 * abs(theory.duV)),
    "scalar": (lambda: dn.model.GenericHNLModel(
        m4=0.106, mhprime=0.3, s_mu4=1e-3, duS=1e-3, ddS=1e-3, HNLtype="dirac"),
        lambda theory: theory.has_scalar_coupling),
    "dipole": (lambda: dn.model.GenericHNLModel(m4=0.106, mu_tr_mu4=6e-7, HNLtype="dirac"),
               lambda theory: theory.has_TMM),
}


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
@pytest.mark.parametrize("model,regime", [
    (model, regime) for model in UPSCATTERING_MODELS for regime in ("coherent", "p-el", "n-el")])
def test_every_mediator_and_target(model, regime, helicity):
    """For every mediator and target (Ar40, its protons, its neutrons), dsigma/dQ2 from the amplitude is
    positive over the physical Q2 range at 1 GeV, and the total is DarkNews's VEGAS total."""
    make_model, has_mediator = UPSCATTERING_MODELS[model]
    theory = make_model()
    assert has_mediator(theory)
    ups = dn.processes.UpscatteringProcess(
        nu_projectile=dn.pdg.numu, nu_upscattered=theory.neutrino4,
        nuclear_target=dn.nuclear_tools.NuclearTarget("Ar40"), scattering_regime=regime,
        helicity=helicity, TheoryModel=theory)
    xs = _module().PyDarkNewsCrossSection(ups, always_interpolate=False)
    energy = 1.0
    q2min, q2max = xs._q2_limits(energy)
    # the amplitude itself, before negative values would be counted as zero
    density = np.array([float(np.squeeze(xs._dxsec_dQ2(energy, q2))) for q2 in np.geomspace(q2min, q2max, 202)[1:-1]])
    assert np.all(density > 0)
    vegas = float(np.squeeze(ups.total_xsec(energy, NINT=10, NEVAL=5000, NINT_warmup=5, NEVAL_warmup=1000, seed=1)))
    assert xs.TotalCrossSection(ParticleType.NuMu, energy, xs.GetPossibleTargets()[0]) == pytest.approx(
        vegas, rel=1e-4, abs=0)


@pytest.mark.parametrize("helicity", ["conserving", "flipping"])
def test_events_near_threshold_are_physical(helicity):
    """The native sampler draws Q2 inside the two-body limits, 1% above threshold for a 20 MeV fermion."""
    module = _module()
    ups = _coherent_ups_case(0.020, helicity)
    xs = module.PyDarkNewsCrossSection(ups, always_interpolate=False)
    energy = 0.02021
    q2min, q2max = _two_body_q2_limits(energy, ups.m_ups, ups.MA)
    random = siren.utilities.SIREN_random(234)
    for _ in range(50):
        record = siren.dataclasses.InteractionRecord()
        record.signature = xs.GetPossibleSignatures()[0]
        record.primary_mass = 0.0
        record.primary_momentum = [energy, 0.0, 0.0, energy]
        record.primary_helicity = -0.5
        record.target_mass = xs.TargetMass(record.signature.target_type)
        sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
        xs.SampleFinalState(sampled, random)
        sampled.finalize(record)
        fermion = np.array(record.secondary_momenta[0])
        assert np.all(np.isfinite(fermion))
        transfer = np.array(record.primary_momentum) - fermion
        q2 = -(transfer[0] ** 2 - transfer[1:] @ transfer[1:])
        assert q2min * (1 - 1e-9) <= q2 <= q2max * (1 + 1e-9)
        assert fermion[0] ** 2 - fermion[1:] @ fermion[1:] == pytest.approx(ups.m_ups**2, rel=1e-6, abs=0)

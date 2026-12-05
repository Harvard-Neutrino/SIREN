import os
import warnings
import numpy as np
import functools
from scipy.interpolate import LinearNDInterpolator, PchipInterpolator
from typing import List, Tuple

from siren import _util

base_path = os.path.dirname(os.path.abspath(__file__))
logger_file = os.path.join(base_path, "logger.py")
_util.load_module("logger", logger_file)

# SIREN methods
from siren.interactions import DarkNewsCrossSection
from siren import dataclasses
from siren.dataclasses import Particle

# DarkNews methods
from DarkNews import amplitudes


# What the saved tables hold. The version is written with each table, in its
# file and in a pickle, and a table that does not carry the current one is not
# used (see _drop_outdated_tables). Raise it whenever a table filled by an
# earlier revision could differ from one filled now.
#   no version: saved before tables carried one. dsigma/dQ2 filled from
#               DarkNews's diff_xsec_Q2 or from _dxsec_dQ2 (the table does not
#               say which); totals from DarkNews's total_xsec
#   1: dsigma/dQ2 from _dxsec_dQ2, at z between DarkNews's Q2 limits; the
#      totals still without a version
#   2: Q2 limits from _q2_limits, for z and for the total; the total is the
#      integral of dsigma/dQ2 between them (_total_xsec)
#   3: the total table also holds the rows that FillTableAtEnergy adds where an
#      interval does not read its midpoint correctly (_refine_total_rows)
TABLE_VERSION = 3
# How closely the interpolated total must match the computed one at the
# midpoint of an interval, relative to the larger of the two rows' totals.
TOTAL_CHECK_TOLERANCE = 1e-3
# A versioned table has its own file. Revisions from before the versions read
# and write only the unversioned files, so they cannot add rows to a current
# table. A revision with another version drops a table it finds in these files.
TOTAL_TABLE_FILE = "total_cross_section_table.npz"
DIFFERENTIAL_TABLE_FILE = "differential_cross_section_table.npz"
UNVERSIONED_TOTAL_TABLE_FILE = "total_cross_sections.npy"
UNVERSIONED_DIFFERENTIAL_TABLE_FILE = "differential_cross_sections.npy"


# dsigma/dQ2 is used as a sampling density, so it cannot be negative. Negative
# and non-finite values count as zero wherever they enter: in filled tables, in
# interpolated values and in direct evaluations. (DarkNews's diff_xsec_Q2
# returned negative values; _dxsec_dQ2 below says why it is not used.)
def _as_density(value):
    return value if 0 < value < np.inf else 0.0


# A class representing a single ups_case DarkNews class
# Only handles methods concerning the upscattering part
class PyDarkNewsCrossSection(DarkNewsCrossSection):
    def __init__(
        self,
        ups_case,  # DarkNews UpscatteringProcess instance
        tolerance=1e-6,  # supposed to represent machine epsilon
        interp_tolerance=5e-2,  # relative interpolation tolerance
        always_interpolate=True,  # bool whether to always interpolate the total/differential cross section
    ):
        DarkNewsCrossSection.__init__(self)  # C++ constructor

        self.is_configured = False
        self.ups_case = ups_case
        self.signed_hnl = True
        self.tolerance = tolerance
        self.interp_tolerance = interp_tolerance
        self.always_interpolate = always_interpolate

        # 2D table in E, sigma
        self.total_cross_section_table = np.empty((0, 2), dtype=float)
        # 3D table in E, z, dsigma/dQ2 where z = (Q2 - Q2min) / (Q2max - Q2min)
        self.differential_cross_section_table = np.empty((0, 3), dtype=float)
        self.total_table_version = TABLE_VERSION
        self.differential_table_version = TABLE_VERSION

    # Number of cross sections computed from the DarkNews amplitude instead of
    # read from the interpolation tables ("total", "differential"); each direct
    # evaluation costs milliseconds of Python. "invalid" counts the direct
    # differential evaluations that came out negative or non-finite, which are
    # used as zero.
    def direct_evaluation_counts(self):
        counts = self.__dict__.setdefault(
            "_direct_evaluations", {"total": 0, "differential": 0, "invalid": 0}
        )
        return dict(counts)

    def _count_direct_evaluation(self, mode):
        counts = self.__dict__.setdefault(
            "_direct_evaluations", {"total": 0, "differential": 0, "invalid": 0}
        )
        counts[mode] += 1

    def load_from_table(self, table_dir):
        # Make the table directory where will we store cross section tables
        if not os.path.exists(table_dir):
            try:
                os.makedirs(table_dir, exist_ok=False)
            except OSError as error:
                raise RuntimeError("Directory '%s' cannot be created" % table_dir)

        # Look in table dir and check whether total/differential xsec tables exist
        total_xsec_file = os.path.join(table_dir, TOTAL_TABLE_FILE)
        unversioned_total_file = os.path.join(table_dir, UNVERSIONED_TOTAL_TABLE_FILE)
        if os.path.exists(total_xsec_file):
            with np.load(total_xsec_file) as saved:
                self.total_cross_section_table = saved["table"]
                self.total_table_version = int(saved["version"])
        elif os.path.exists(unversioned_total_file):
            warnings.warn(
                "%s was written by an earlier version of SIREN, with total cross "
                "sections from DarkNews's own integral. It is not read; the table "
                "will be filled again and saved as %s." % (unversioned_total_file, TOTAL_TABLE_FILE)
            )
        diff_xsec_file = os.path.join(table_dir, DIFFERENTIAL_TABLE_FILE)
        unversioned_file = os.path.join(table_dir, UNVERSIONED_DIFFERENTIAL_TABLE_FILE)
        if os.path.exists(diff_xsec_file):
            with np.load(diff_xsec_file) as saved:
                self.differential_cross_section_table = saved["table"]
                self.differential_table_version = int(saved["version"])
        elif os.path.exists(unversioned_file):
            warnings.warn(
                "%s was written by an earlier version of SIREN and does not say "
                "which dsigma/dQ2 it holds. It is not read; the table will be "
                "filled again and saved as %s." % (unversioned_file, DIFFERENTIAL_TABLE_FILE)
            )

        self.configure()

    def save_to_table(self, table_dir, total=True, diff=True):
        # A table that has not been checked yet is checked before it is written
        self._ensure_configured()
        if total:
            self._redefine_interpolation_objects(total=True)
            with open(os.path.join(table_dir, TOTAL_TABLE_FILE), "wb") as f:
                np.savez(
                    f,
                    table=self.total_cross_section_table,
                    version=self.total_table_version,
                )
        if diff:
            self._redefine_interpolation_objects(diff=True)
            with open(os.path.join(table_dir, DIFFERENTIAL_TABLE_FILE), "wb") as f:
                np.savez(
                    f,
                    table=self.differential_cross_section_table,
                    version=self.differential_table_version,
                )

    # serialization method
    def get_representation(self):
        return {
            "total_cross_section_table": self.total_cross_section_table,
            "total_table_version": getattr(self, "total_table_version", None),
            "differential_cross_section_table": self.differential_cross_section_table,
            "differential_table_version": getattr(self, "differential_table_version", None),
            "ups_case": self.ups_case,
            "signed_hnl": getattr(self, "signed_hnl", False),
            "tolerance": self.tolerance,
            "interp_tolerance": self.interp_tolerance,
            "always_interpolate": self.always_interpolate,
            "is_configured": False,
        }

    # Configure function to set up member variables
    # assumes we have defined the following:
    #   ups_case, total_cross_section_table, differential_cross_section_table,
    #   tolerance, interp_tolerance, always_interpolate
    #   kwargs argument can be used to set any of these
    def configure(self, **kwargs):
        for k, v in kwargs.items():
            self.__setattr__(k, v)

        # Define the target particle
        # make sure protons are stored as H nuclei
        self.target_type = Particle.ParticleType(self.ups_case.nuclear_target.pdgid)
        if self.target_type == Particle.ParticleType.PPlus:
            self.target_type = Particle.ParticleType.HNucleus
        # The outgoing recoil is the particle DarkNews scatters on: the nucleus
        # for coherent scattering, a proton or a neutron for p-el and n-el
        # (ups_case.target, whose mass TargetMass and SecondaryMasses give). The
        # detector target above stays the nucleus, whose number density the
        # interaction rate uses.
        self.recoil_type = Particle.ParticleType(self.ups_case.target.pdgid)

        self._drop_outdated_tables()

        # Initialize interpolation objects
        self.total_cross_section_interpolator = None
        self.differential_cross_section_interpolator = None
        self._redefine_interpolation_objects(total=True, diff=True)
        self.is_configured = True

    # A stored table is used only if it holds what this revision computes: the
    # totals of _total_xsec, and _dxsec_dQ2 at z between the limits of
    # _q2_limits. Tables of earlier revisions hold other things (TABLE_VERSION
    # lists them), while lookups outside a table are computed with the current
    # functions: keeping such a table would put two different functions into
    # one cross section.
    #
    # Two checks for each table. It must carry the current version: a revision
    # from before the versions writes none, into a file or into a pickle, so a
    # table it wrote, or added rows to, arrives here without one. And a few
    # entries must agree with the current function, which catches a table of
    # the current version filled with other numbers (another DarkNews, another
    # model in the same directory). A table that fails either is dropped, and
    # it is filled again like a new one: by FillInterpolationTables, which a
    # lookup calls when it finds no table.
    def _drop_outdated_tables(self):
        total_version = getattr(self, "total_table_version", None)
        differential_version = getattr(self, "differential_table_version", None)
        self.total_table_version = TABLE_VERSION
        self.differential_table_version = TABLE_VERSION

        def version_message(version):
            return "%s, not the current version %d" % (
                "no version" if version is None else "version %s" % version, TABLE_VERSION)

        def probes(table):
            return table[np.linspace(0, len(table) - 1, 5).astype(int)]

        table = self.total_cross_section_table
        if len(table) > 0:
            reason = None
            if total_version != TABLE_VERSION:
                reason = "has " + version_message(total_version)
            else:
                for E, stored in probes(table):
                    current = self._total_xsec(E)
                    if not np.isclose(stored, current, rtol=1e-6, atol=0):
                        reason = (
                            "does not hold the current total cross section "
                            "(at E = %g GeV: %g stored, %g computed)" % (E, stored, current)
                        )
                        break
            if reason is not None:
                warnings.warn(
                    "A stored DarkNews total cross-section table %s. "
                    "It is not used and will be filled again." % reason
                )
                self.total_cross_section_table = np.empty((0, 2), dtype=float)

        table = self.differential_cross_section_table
        if len(table) > 0:
            reason = None
            if differential_version != TABLE_VERSION:
                reason = "has " + version_message(differential_version)
            else:
                for E, z, stored in probes(table):
                    Q2min, Q2max = self._q2_limits(E)
                    current = _as_density(self._dxsec_dQ2(E, Q2min + z * (Q2max - Q2min)))
                    if not np.isclose(stored, current, rtol=1e-6, atol=0):
                        reason = (
                            "does not hold the current differential cross section "
                            "(at E = %g GeV, z = %g: %g stored, %g computed)" % (E, z, stored, current)
                        )
                        break
            if reason is not None:
                warnings.warn(
                    "A stored DarkNews dsigma/dQ2 table %s. "
                    "It is not used and will be filled again." % reason
                )
                self.differential_cross_section_table = np.empty((0, 3), dtype=float)

    # Sorts and redefines scipy interpolation objects
    #
    # Both tables are interpolated in sqrt(E - Ethreshold) and not in E. Just
    # above threshold the momentum of the final state in the centre-of-momentum
    # frame grows as sqrt(E - Ethreshold), and with it the width of the Q2
    # range: the total cross section rises from zero in proportion to it, and
    # the Q2 of a table point at a fixed z moves in proportion to it. Both are
    # too steep in E for an interpolant on the table's energies. (Between the
    # first row, at threshold, and the second, 2% above it, the tables are not
    # read at all: see _bracketing_rows.)
    def _redefine_interpolation_objects(self, total=False, diff=False):
        # A row at or below threshold carries no information (the cross section
        # is zero there) and has no sqrt(E - Ethreshold) to interpolate in.
        # FillTableAtEnergy stores none, but a table may hold one (filled by an
        # earlier revision, or edited by hand).
        #
        # Each table is redefined on its own: a total table of one row (or
        # none) leaves the differential table's objects to be built all the
        # same, so that a single differential row can be read.
        if total:
            self._redefine_total_interpolation()
        if diff:
            self._redefine_differential_interpolation()

    def _redefine_total_interpolation(self):
        threshold = self.ups_case.Ethreshold
        table = self.total_cross_section_table
        self.total_cross_section_table = table[table[:, 0] > threshold]
        if len(self.total_cross_section_table) <= 1:
            return
        idxs = np.argsort(self.total_cross_section_table[:, 0])
        self.total_cross_section_table = self.total_cross_section_table[idxs]
        # sigma / sqrt(E - Ethreshold) varies slowly with the energy, and
        # that is what is interpolated (_interpolated_total)
        rise = np.sqrt(self.total_cross_section_table[:, 0] - self.ups_case.Ethreshold)
        self.total_cross_section_interpolator = PchipInterpolator(
            rise, self.total_cross_section_table[:, 1] / rise
        )

    def _redefine_differential_interpolation(self):
        threshold = self.ups_case.Ethreshold
        table = self.differential_cross_section_table
        self.differential_cross_section_table = table[table[:, 0] > threshold]
        if len(self.differential_cross_section_table) == 0:
            self._row_energies = np.empty(0)
            self._row_lowest_z = self._row_highest_z = np.empty(0)
            return
        idxs = np.lexsort(
            (
                self.differential_cross_section_table[:, 1],
                self.differential_cross_section_table[:, 0],
            )
        )
        self.differential_cross_section_table = (
            self.differential_cross_section_table[idxs]
        )
        # Energy, lowest z and highest z of each row (the table is sorted
        # by E, then z)
        self._row_energies, first_of_row = np.unique(
            self.differential_cross_section_table[:, 0], return_index=True
        )
        last_of_row = np.append(first_of_row[1:], len(self.differential_cross_section_table)) - 1
        self._row_lowest_z = self.differential_cross_section_table[first_of_row, 1]
        self._row_highest_z = self.differential_cross_section_table[last_of_row, 1]
        # dsigma/dQ2 without the coherent form factor squared, which is
        # what is interpolated (see _form_factor_squared)
        table = self.differential_cross_section_table
        factor = np.empty(len(table))
        for energy in self._row_energies:
            in_row = table[:, 0] == energy
            factor[in_row] = self._form_factor_squared(energy, table[in_row, 1])
        self._differential_without_form_factor = table[:, 2] / factor
        # If we only have two energy points, don't try to construct interpolator
        if len(self._row_energies) <= 2:
            return
        rise = np.sqrt(table[:, 0] - self.ups_case.Ethreshold)
        self.differential_cross_section_interpolator = LinearNDInterpolator(
            np.column_stack((rise, table[:, 1])),
            self._differential_without_form_factor,
            rescale=True,
        )

    # The tabulated cross sections at an energy above threshold (see
    # _redefine_interpolation_objects for the variables)
    def _interpolated_total(self, energy):
        # a row at the energy itself is read as stored (with a single row
        # there is no interpolator yet)
        table = self.total_cross_section_table
        at_energy = table[:, 0] == energy
        if np.any(at_energy):
            return float(table[at_energy, 1][0])
        rise = np.sqrt(energy - self.ups_case.Ethreshold)
        return float(rise * self.total_cross_section_interpolator(rise))

    #
    # dsigma/dQ2 is interpolated without the form factor of coherent scattering
    # and multiplied by it afterwards (_form_factor_squared).
    #
    # At the energy of a row, dsigma/dQ2 is read from that row alone, linearly
    # in z, so that the stored values come back at their own z. The
    # triangulation need not have the row's segments as edges: for rows filled
    # at 0.30, 0.85 and 1.10 GeV it is up to 8e-4 off at the stored points of
    # the middle row.
    def _interpolated_differential(self, energy, z):
        row = np.searchsorted(self._row_energies, energy)
        if row < len(self._row_energies) and self._row_energies[row] == energy:
            in_row = self.differential_cross_section_table[:, 0] == energy
            value = np.interp(z, self.differential_cross_section_table[in_row, 1],
                              self._differential_without_form_factor[in_row])
        elif self.differential_cross_section_interpolator is None:
            return np.nan  # two rows or fewer: computed instead
        else:
            rise = np.sqrt(energy - self.ups_case.Ethreshold)
            value = self.differential_cross_section_interpolator([rise, z])
        return value * self._form_factor_squared(energy, z)

    # The factor of dsigma/dQ2 that the table does not interpolate: for
    # coherent scattering, the square of the nuclear form factor F(Q2), at the
    # Q2 of (energy, z); for scattering on a nucleon, one.
    #
    # On a nucleus every form factor of DarkNews's amplitude is the same
    # F(Q2) (nuclear_tools.assign_form_factors) or zero, so dsigma/dQ2 is
    # F(Q2)^2 times a function of E and Q2 without the dips of F. Where Q2 is
    # large, as for heavy fermions (1 GeV^2 at threshold for a 1 GeV fermion on
    # Ar40), dsigma/dQ2 itself falls by orders of magnitude into each dip, and
    # neither the 4% steps of the z lattice nor those of the rows follow it:
    # interpolated, it integrated to up to 24% off the total. A dip of F is
    # not a zero (F > 0 throughout), and where F is zero the factor is one.
    def _form_factor_squared(self, energy, z):
        target = self.ups_case.target
        if not target.is_nucleus:
            return 1.0
        Q2min, Q2max = self._q2_limits(energy)
        factor = np.asarray(target.F1_EM(Q2min + np.asarray(z) * (Q2max - Q2min)), dtype=float) ** 2
        return np.where(factor > 0, factor, 1.0)

    # Check whether we have close-enough entries in the intrepolation tables
    def _interpolation_flags(self, inputs, mode):
        #
        # returns UseSinglePoint,Interpolate,closest_idx
        # UseSinglePoint: whether to use a single point in table
        # Interpolate: whether to interpolate bewteen different points
        # closest_idx: index of closest point in table (for UseSinglePoint)

        # Determine which table we are using
        if mode == "total":
            interp_table = self.total_cross_section_table
        elif mode == "differential":
            interp_table = self.differential_cross_section_table
        else:
            print("Invalid interpolation table mode %s" % mode)
            exit(0)

        # first check if we have saved table points already
        if len(interp_table) == 0:
            return False, False, -1

        # bools to keep track of whether to use a single point or interpolate
        UseSinglePoint = False
        Interpolate = True
        # order events by the relative difference
        rel_diff = np.abs((interp_table[:, :-1] - inputs) / inputs)
        rel_diff_length = np.sqrt(np.sum(rel_diff**2, axis=-1))
        closest_idx_abs = np.argmin(rel_diff_length, axis=-1)
        # First check whether we have a close-enough single point
        if np.all(np.abs(rel_diff[closest_idx_abs]) < self.tolerance):
            UseSinglePoint = True
        # Ensure we have enough points to interpolate
        if len(interp_table) < len(inputs) + 1:
            Interpolate = False
        # Require that we have at least len(inputs)+1 close points to interpolate
        else:
            close = np.all(rel_diff < self.interp_tolerance, axis=-1)
            if sum(close) < len(inputs) + 1:
                Interpolate = False
        return UseSinglePoint, Interpolate, closest_idx_abs

    # return entries in interpolation table if we have inputs
    def _query_interpolation_table(self, inputs, mode):
        #
        # returns:
        # 0 if we are not close enough to any points in the interpolation table
        # otherwise, returns the desired interpolated value

        # First make sure we are configured
        self._ensure_configured()

        # Determine which table we are using
        if mode == "total":
            interp_table = self.total_cross_section_table
            interpolator = self.total_cross_section_interpolator
        elif mode == "differential":
            interp_table = self.differential_cross_section_table
            interpolator = self.differential_cross_section_interpolator
        else:
            print("Invalid interpolation table mode %s" % mode)
            exit(0)

        if self.always_interpolate:
            # check if energy is within table range. A row at the energy itself
            # is read whatever else the table holds: filling the table around
            # a single prefilled row would compute every row of the grid below
            # it first.
            at_row = self._has_row_at(inputs[0], mode)
            if not at_row and (interpolator is None or inputs[0] > interp_table[-1, 0]):
                print(
                    "Requested interpolation at %2.2f GeV. Either this is above the table boundary or the interpolator doesn't yet exist. Filling %s table"
                    % (inputs[0], mode)
                )
                n = self.FillInterpolationTables(
                    total=(mode == "total"),
                    diff=(mode == "differential"),
                    Emax=(1 + self.interp_tolerance) * inputs[0],
                )
                print("Added %d points" % n)
                if mode == "total":
                    interpolator = self.total_cross_section_interpolator
                elif mode == "differential":
                    interpolator = self.differential_cross_section_interpolator
            elif not at_row and inputs[0] < interp_table[0, 0]:
                print(
                    "Requested interpolation at %2.2f GeV below table boundary. Requring calculation"
                    % inputs[0]
                )
                return -1
            if mode == "differential" and not self._rows_support(*inputs):
                return -1
            if mode == "total":
                if not self._total_rows_support(inputs[0]):
                    return -1
                val = self._interpolated_total(inputs[0])
            else:
                val = self._interpolated_differential(*inputs)
            if hasattr(val, "item"):
                val = val.item()
            if not np.isfinite(val):
                # Outside the table's convex hull: compute the cross section
                # instead of returning zero.
                return -1
            return _as_density(val)

        UseSinglePoint, Interpolate, closest_idx = self._interpolation_flags(
            inputs, mode
        )

        if UseSinglePoint:
            if closest_idx < 0:
                print(
                    "Trying to use a single table point, but no closest idx found. Exiting..."
                )
                exit(0)
            return interp_table[closest_idx, -1]
        elif Interpolate:
            if mode == "differential" and not self._rows_support(*inputs):
                return -1
            if mode == "total":
                if not self._total_rows_support(inputs[0]):
                    return -1
                val = self._interpolated_total(inputs[0])
            else:
                val = self._interpolated_differential(*inputs)
            if hasattr(val, "item"):
                val = val.item()
            return _as_density(val) if np.isfinite(val) else -1
        else:
            return -1

    # Whether a table has a row at exactly this energy
    def _has_row_at(self, energy, mode):
        if mode == "total":
            return bool(np.any(self.total_cross_section_table[:, 0] == energy))
        return bool(np.any(getattr(self, "_row_energies", np.empty(0)) == energy))

    # The two rows of a table that bracket an energy, and whether they are close
    # enough above threshold to interpolate between them. If they are not, the
    # cross section is computed directly.
    #
    # Just above threshold the Q2 range opens from a point, and neither cross
    # section is smooth enough between the first row of a filled table, at
    # threshold, and the second, 2% above it. At a fixed z the Q2 of a table
    # point follows the width of the Q2 range, and dsigma/dQ2 interpolated
    # between those rows is up to tens of per cent off at the ends of the range.
    # The total divided by sqrt(E - Ethreshold) is smooth there for most
    # channels, but where the narrow Q2 range passes over minima of the nuclear
    # form factor it changes several-fold (coherent scattering of a 420 MeV
    # fermion on Ar40: an interpolated total is up to 7 times off). The lower
    # row has to be at least a quarter as far above threshold as the upper one,
    # which every later pair of rows of a filled table is.
    #
    # A row at the energy itself brackets it on both sides: it is read alone,
    # whatever its neighbours are.
    def _bracketing_rows(self, row_energies, energy):
        upper = min(np.searchsorted(row_energies, energy), len(row_energies) - 1)
        lower = upper if row_energies[upper] == energy else max(upper - 1, 0)
        above_threshold = row_energies[[lower, upper]] - self.ups_case.Ethreshold
        return lower, upper, bool(above_threshold[0] >= 0.25 * above_threshold[1])

    # Whether the total table can be read at an energy.
    #
    # There must be a row within interp_tolerance of the energy on each side of
    # it. Without always_interpolate the table holds the energies that were
    # asked for, and rows that are close but all on one side would be
    # extrapolated: just above threshold, from rows at 1e-4 and 1e-3 of the
    # threshold energy above it to 1e-2, that is several per cent off.
    #
    # And the two bracketing rows must not be too far apart above threshold.
    def _total_rows_support(self, energy):
        rows = self.total_cross_section_table[:, 0]
        near = np.abs(rows - energy) < self.interp_tolerance * energy
        if not (np.any(near & (rows <= energy)) and np.any(near & (rows >= energy))):
            return False
        return self._bracketing_rows(rows, energy)[2]

    # Whether the dsigma/dQ2 table can be read at an energy and a z.
    #
    # As for the total, the two bracketing rows must lie within interp_tolerance
    # of the energy, one on each side of it, and must not be too far apart above
    # threshold. Rows filled one energy at a time (FillTableAtEnergy) can be far
    # apart: between rows at 0.30 and 0.85 GeV, dsigma/dQ2 interpolated at
    # 0.55 GeV integrates to 16 times the total.
    #
    # And both rows must reach down to z. Rows start at different z
    # (FillTableAtEnergy, and tables saved by earlier versions), so below the
    # neighbouring rows' lowest point a triangle of the triangulation spans
    # distant rows and returns a finite but wrong value.
    #
    # Nor may z lie above the highest point of either row. FillTableAtEnergy
    # stops before z = 1, and above the last point a row read alone would hold
    # its last value: in coherent helicity-conserving scattering dsigma/dQ2
    # falls steeply towards Q2max, and at 0.115 GeV and z = 0.9999 (last point
    # at z = 0.990) the held value was 91 times the amplitude. Above that point
    # dsigma/dQ2 is computed.
    def _rows_support(self, energy, z):
        rows = self._row_energies
        if len(rows) == 0:
            return False
        lower, upper, close_above_threshold = self._bracketing_rows(rows, energy)
        if not (energy - self.interp_tolerance * energy < rows[lower] <= energy <= rows[upper]
                < energy + self.interp_tolerance * energy):
            return False
        return (close_above_threshold
                and max(self._row_lowest_z[lower], self._row_lowest_z[upper])
                <= z <= min(self._row_highest_z[lower], self._row_highest_z[upper]))

    def FillTableAtEnergy(
        self, E: float, total: bool = True, diff: bool = True, factor: float = 0.8
    ) -> int:
        num_added_points = 0
        new_total_points: List[Tuple[float, float]] = []
        new_diff_points: List[Tuple[float, float, float]] = []

        # The channel is closed at or below its threshold: nothing to store.
        # (A collection fills every channel at the same energies, and one that
        # is open for coherent scattering can be below the proton-elastic
        # threshold.)
        if E <= self.ups_case.Ethreshold:
            return 0

        if total:
            new_total_points.append((E, self._total_xsec(E)))
            num_added_points += 1

        if diff:
            interaction = dataclasses.InteractionRecord()
            interaction.signature.primary_type = self.GetPossiblePrimaries()[0]
            interaction.signature.target_type = self.GetPossibleTargets()[0]
            interaction.target_mass = self.ups_case.MA
            interaction.primary_momentum = [E, 0, 0, 0]
            zmin, zmax = self.tolerance, 1
            Q2min = self.Q2Min(interaction)
            Q2max = self.Q2Max(interaction)
            # z is linear in Q2, so a fixed lowest z leaves out the low-Q2
            # region once Q2max/Q2min is large (several per cent of coherent
            # upscattering at 4 GeV). Extend the z lattice downwards until the
            # first point lies within 1% of Q2min. Points stay on the same
            # lattice at every energy so the (E, z) triangulation pairs them.
            step = 1 + factor * self.interp_tolerance
            if Q2max > Q2min > 0:
                z_floor = 0.01 * Q2min / (Q2max - Q2min)
                if z_floor < zmin:
                    zmin *= step ** (-np.ceil(np.log(zmin / z_floor) / np.log(step)))
            z = zmin
            while z < zmax:
                Q2 = Q2min + z * (Q2max - Q2min)
                dxsec = self._dxsec_dQ2(E, Q2)
                new_diff_points.append((E, z, _as_density(dxsec)))
                num_added_points += 1
                z *= 1 + factor * self.interp_tolerance

        if new_total_points:
            self.total_cross_section_table = np.vstack(
                (self.total_cross_section_table, new_total_points)
            )
        if new_diff_points:
            self.differential_cross_section_table = np.vstack(
                (self.differential_cross_section_table, new_diff_points)
            )

        self._redefine_interpolation_objects(total=total, diff=diff)
        if new_total_points:
            num_added_points += self._refine_total_rows(E)
        return num_added_points

    # Adds rows to the total table next to the row at `energy` until each
    # interval that the table is read in (_total_rows_support) gives the total
    # at its midpoint to TOTAL_CHECK_TOLERANCE of the larger of its two rows.
    # Returns the number of rows added.
    #
    # sigma / sqrt(E - Ethreshold) is smooth for most channels, but where the
    # Q2 range lies in the dips of the coherent form factor it is not: for a
    # 1 GeV fermion on Ar40, from threshold to 60% above it, rows 2% and 4%
    # apart in energy were up to 17% off between them. Each check costs one
    # computed total. Intervals narrower than 1e-4 of their energy are not
    # divided further.
    def _refine_total_rows(self, energy):
        added = 0
        unchecked = [energy]
        while unchecked:
            row_energy = unchecked.pop()
            rows = self.total_cross_section_table[:, 0]
            i = int(np.searchsorted(rows, row_energy))
            for low, high in ((i - 1, i), (i, i + 1)):
                if low < 0 or high >= len(rows) or rows[high] - rows[low] < 1e-4 * rows[high]:
                    continue
                middle = 0.5 * (rows[low] + rows[high])
                if not self._total_rows_support(middle):
                    continue
                computed = self._total_xsec(middle)
                scale = max(self.total_cross_section_table[low, 1], self.total_cross_section_table[high, 1], computed)
                if abs(self._interpolated_total(middle) - computed) <= TOTAL_CHECK_TOLERANCE * scale:
                    continue
                self.total_cross_section_table = np.vstack((self.total_cross_section_table, [middle, computed]))
                self._redefine_interpolation_objects(total=True)
                added += 1
                # the new row's intervals, and row_energy's with its new neighbour
                unchecked += [row_energy, middle]
                break
        return added

    # Fills the total and differential cross section tables within interp_tolerance
    def FillInterpolationTables(self, total=True, diff=True, factor=0.8, Emax=None):
        increment_factor = 0.5 * factor * self.interp_tolerance
        Emin = (1.0 + self.tolerance) * self.ups_case.Ethreshold
        if Emax is None:
            if (
                len(self.total_cross_section_table)
                + len(self.differential_cross_section_table)
            ) <= 0:
                return 0
            Emax = max(
                np.max([0] + list(self.total_cross_section_table[:, 0])),
                np.max([0] + list(self.differential_cross_section_table[:, 0])),
            )
        num_added_points = 0
        E = Emin
        E_existing_total = np.unique(self.total_cross_section_table[:, 0])
        E_existing_diff = np.unique(self.differential_cross_section_table[:, 0])
        while E < Emax:
            # sample more coarsely past 1.5*threshold
            if E > 1.5 * self.ups_case.Ethreshold:
                increment_factor = factor * self.interp_tolerance
            n = self.FillTableAtEnergy(
                E,
                total=(total and (E not in E_existing_total)),
                diff=(diff and (E not in E_existing_diff)),
                factor=factor,
            )
            num_added_points += n
            E *= 1 + increment_factor
        self._redefine_interpolation_objects(total=total, diff=diff)
        return num_added_points

    def GetPossiblePrimaries(self):
        return [Particle.ParticleType(self.ups_case.nu_projectile.pdgid)]

    def _ensure_configured(self):
        if not self.is_configured:
            self.configure()

    def GetPossibleTargetsFromPrimary(self, primary_type):
        self._ensure_configured()
        if Particle.ParticleType(self.ups_case.nu_projectile.pdgid) == primary_type:
            return [self.target_type]
        return []

    def GetPossibleTargets(self):
        self._ensure_configured()
        return [self.target_type]

    def _hnl_type(self):
        case = self.ups_case
        pdg = int(case.nu_upscattered.pdgid)
        if (getattr(self, "signed_hnl", False) and case.nu_projectile.pdgid < 0
                and case.TheoryModel.HNLtype.lower() == "dirac"):
            pdg = -abs(pdg)
        return Particle.ParticleType(pdg)

    def GetPossibleSignatures(self):
        self._ensure_configured()
        signature = dataclasses.InteractionSignature()
        signature.primary_type = Particle.ParticleType(self.ups_case.nu_projectile.pdgid)
        signature.target_type = self.target_type
        signature.secondary_types = [self._hnl_type(), self.recoil_type]
        return [signature]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        signatures = self.GetPossibleSignatures()
        sig = signatures[0]
        return signatures if (sig.primary_type, sig.target_type) == (primary_type, target_type) else []

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if type(arg1) == dataclasses.InteractionRecord:
            interaction = arg1
            # The record of a sampled interaction carries the helicity of the
            # upscattered fermion, which says which helicity case made it. The
            # density of that final state under the other case is zero, so the
            # weight follows the case that the decay of this fermion uses. A
            # record without a stored helicity is not conditioned.
            secondaries = interaction.signature.secondary_types
            if secondaries and secondaries[0] != self._hnl_type():
                return 0
            helicities = interaction.secondary_helicities
            if len(helicities) > 0 and helicities[0] != 0:
                if not np.isclose(helicities[0], self._upscattered_helicity()):
                    return 0
            # Calculate Q2 assuming we are in the target rest frame
            m1sq = interaction.primary_momentum[0] ** 2 - np.sum(
                [p**2 for p in interaction.primary_momentum[1:]]
            )
            m3sq = interaction.secondary_momenta[0][0] ** 2 - np.sum(
                [p**2 for p in interaction.secondary_momenta[0][1:]]
            )
            p1p3 = interaction.primary_momentum[0] * interaction.secondary_momenta[0][
                0
            ] - np.sum(
                [
                    p1 * p3
                    for p1, p3 in zip(
                        interaction.primary_momentum[1:],
                        interaction.secondary_momenta[0][1:],
                    )
                ]
            )
            Q2 = -(m1sq + m3sq - 2 * p1p3)
            energy = interaction.primary_momentum[0]
        else:
            primary = arg1
            interaction = dataclasses.InteractionRecord()
            interaction.signature.primary_type = primary
            interaction.signature.target_type = target
            interaction.primary_momentum = [energy, 0, 0, 0]
            interaction.target_mass = self.ups_case.MA
        if interaction.signature.primary_type != Particle.ParticleType(
            self.ups_case.nu_projectile.pdgid
        ):
            return 0
        if interaction.primary_momentum[0] < self.InteractionThreshold(interaction):
            return 0
        Q2min = self.Q2Min(interaction)
        Q2max = self.Q2Max(interaction)
        if Q2 < Q2min or Q2 > Q2max:
            return 0
        z = (Q2 - Q2min) / (Q2max - Q2min)

        if self.always_interpolate:
            # Check if we can interpolate
            val = self._query_interpolation_table([energy, z], mode="differential")
            if val >= 0:
                # we have recovered the differential cross section from the interpolation table
                return val

        # If we have reached this block, we must compute the differential cross section using DarkNews
        self._count_direct_evaluation("differential")
        dxsec = self._dxsec_dQ2(energy, Q2)
        if _as_density(dxsec) != dxsec:
            self._count_direct_evaluation("invalid")
        return _as_density(dxsec)

    # dsigma/dQ2 in cm^2/GeV^2 from the DarkNews amplitude, for a massless
    # projectile of this energy on the target at rest, at one Q2 or an array.
    #
    # This replaces ups_case.diff_xsec_Q2, which in the DarkNews releases up to
    # 0.4.10 builds the Mandelstam variable u with m_ups where m_ups^2 belongs
    # (corrected on the DarkNews main branch in December 2026, not yet in a
    # release). DarkNews's integrand, which gives total_xsec and DarkNews's own
    # events, uses s + t + u = 2 MA^2 + m_ups^2, as here. With the other u the
    # helicity-flipping dsigma/dQ2 is negative over most or all of the Q2 range
    # and the proton-elastic one is up to several per cent low; with this u the
    # integral of dsigma/dQ2 over Q2 equals total_xsec for every channel,
    # wherever DarkNews's Q2 limits are right (see _q2_limits).
    def _dxsec_dQ2(self, energy, Q2):
        ups = self.ups_case
        s = ups.MA**2 + 2 * energy * ups.MA
        t = -Q2
        u = 2 * ups.MA**2 + ups.m_ups**2 - s - t
        dxsec = amplitudes.upscattering_dxsec_dQ2([s, t, u], process=ups, diagrams=["total"])
        dxsec = np.squeeze(dxsec) * ups.target_multiplicity
        return float(dxsec) if np.ndim(dxsec) == 0 else dxsec

    # Total cross section in cm^2: the integral of dsigma/dQ2, counted as it is
    # sampled (see _as_density), between the limits of _q2_limits. Gauss-Legendre
    # quadrature with 8 points in log(Q2), on panels at most an eighth of an
    # e-fold wide. Up to 20 GeV the result agrees with adaptive integration,
    # and with panels half as wide, to better than 1e-5 (in most channels to
    # 1e-8). Far above that the amplitude of the helicity-suppressed channel
    # (flipping for a vector mediator, conserving for a dipole) is a small
    # difference of large terms and loses its digits, and the integral is no
    # better than the amplitude: 1e-3 at 100 GeV and tens of per cent at 1 TeV,
    # where that channel is a 1e-8 part of the cross section or less.
    #
    # This replaces ups_case.total_xsec, DarkNews's VEGAS estimate of the same
    # integral between its own limits. Where those limits are right the two
    # agree within the scatter of the estimate, a few parts in 1e5. (DarkNews
    # also stops at Q2 = 4 GeV^2 for coherent and 25 GeV^2 for nucleon-elastic
    # scattering; up to 20 GeV what lies beyond is below 1e-6 of the total.)
    def _total_xsec(self, energy):
        Q2min, Q2max = self._q2_limits(energy)
        if not Q2max > Q2min > 0:
            return 0.0
        log_range = np.log(Q2max / Q2min)
        edges = np.log(Q2min) + log_range * np.linspace(0, 1, 1 + int(np.ceil(log_range / 0.125)))
        half_widths = 0.5 * np.diff(edges)[:, None]
        nodes, weights = np.polynomial.legendre.leggauss(8)
        Q2 = np.exp(0.5 * (edges[:-1] + edges[1:])[:, None] + half_widths * nodes)
        density = np.asarray(self._dxsec_dQ2(energy, Q2.ravel()), dtype=float).reshape(Q2.shape)
        density = np.where((density > 0) & (density < np.inf), density, 0.0)
        return float(np.sum(half_widths * weights * Q2 * density))

    # Limits of Q2 = -t for a massless projectile of energy E on the target of
    # mass M at rest, producing a fermion of mass m. In the centre-of-momentum
    # frame the projectile has the momentum p = M E / sqrt(s), and the fermion
    #
    #     E3 = (2 M E + m^2) / (2 sqrt(s)),
    #     p3 = sqrt((2 M (E - m) - m^2) (2 M (E + m) - m^2)) / (2 sqrt(s)),
    #
    # so that Q2max = 2 p (E3 + p3) - m^2 and Q2min = 2 p (E3 - p3) - m^2. The
    # product of the two is m^4 M^2 / s, which gives Q2min without the
    # cancellation between its terms.
    #
    # This replaces phase_space.upscattering_Q2min and upscattering_Q2max. For
    # m < 1e-3 sqrt(s), DarkNews's Q2min is m^4 / (4 E^2), the leading term for
    # m << E. On a nucleus that covers every fermion lighter than a thousandth
    # of the nucleus (37 MeV on Ar40) at all energies, down to threshold, where
    # E is about m: there the true limit is up to 4 times higher, DarkNews's
    # total includes the range in between, and it comes out many times too
    # large for the helicity-conserving channels and negative for the flipping
    # ones. Above that mass DarkNews evaluates these limits in closed form and
    # agrees with them to 1e-8, except that its Q2min loses digits where
    # m is just above 1e-3 sqrt(s) (1e-4 for 106 MeV on Ar40 at 100 GeV).
    def _q2_limits(self, energy):
        m, M = self.ups_case.m_ups, self.ups_case.MA
        s = M**2 + 2 * M * energy
        above_threshold = max(2 * M * (energy - m) - m**2, 0.0)
        Q2max = M * energy / s * (
            2 * M * energy + m**2 + np.sqrt(above_threshold * (2 * M * (energy + m) - m**2))
        ) - m**2
        return m**4 * M**2 / (s * Q2max), Q2max

    def TargetMass(self, target_type):
        target_mass = self.ups_case.MA
        return target_mass

    def SecondaryMasses(self, secondary_types):
        secondary_masses = []
        secondary_masses.append(self.ups_case.m_ups)
        secondary_masses.append(self.ups_case.MA)
        return secondary_masses

    # Helicity stored for the upscattered fermion: its physical helicity, as
    # DarkNews's event writer assigns it (DarkNews/MC.py). The projectile has
    # helicity -1/2 (neutrino) or +1/2 (antineutrino), as
    # PrimaryNeutrinoHelicityDistribution assigns it, whether or not the
    # primary's record carries one. Helicity-conserving production
    # (h_upscattered = -1) passes it on to the fermion, and helicity-flipping
    # production (h_upscattered = +1) reverses it. The record form of
    # DifferentialCrossSection and PyDarkNewsDecay.HelicityFraction read it back.
    #
    # Records written before this convention store the opposite sign, or zero
    # when the beam record carried no helicity. Nothing in a record says which
    # convention wrote it, so those events cannot be reweighted with this
    # class: with the old sign each one would be given to the other helicity
    # case. They have to be generated again.
    def _upscattered_helicity(self):
        projectile_helicity = -0.5 if self.ups_case.nu_projectile.pdgid > 0 else 0.5
        return -self.ups_case.h_upscattered * projectile_helicity

    def SecondaryHelicities(self, record):
        return [self._upscattered_helicity(), record.target_helicity]

    def TotalCrossSection(self, arg1, energy=None, target=None):
        # Handle overloaded arguments
        if type(arg1) == dataclasses.InteractionRecord:
            primary = arg1.signature.primary_type
            energy = arg1.primary_momentum[0]
            target = arg1.signature.target_type
        elif energy is not None and target is not None:
            primary = arg1
        else:
            print("Incorrect function call to TotalCrossSection!")
            exit(0)
        if int(primary) != self.ups_case.nu_projectile:
            return 0
        interaction = dataclasses.InteractionRecord()
        interaction.signature.primary_type = primary
        interaction.signature.target_type = target
        interaction.primary_momentum[0] = energy
        if energy <= self.InteractionThreshold(interaction):
            # at threshold the Q2 range is a single point
            return 0

        # Check if we can interpolate
        val = self._query_interpolation_table([energy], mode="total")
        if val >= 0:
            # we have recovered the cross section from the interpolation table
            return val

        # If we have reached this block, we must compute the cross section
        self._count_direct_evaluation("total")
        xsec = self._total_xsec(energy)
        if not self.always_interpolate:
            # this mode tabulates the energies that are asked for; the other
            # keeps to the rows of FillInterpolationTables. A row added here is
            # checked against its neighbours like one of FillTableAtEnergy
            # (_refine_total_rows): otherwise rows asked for 2% apart, where the
            # Q2 range of a heavy fermion moves through the dips of the
            # coherent form factor, are read up to 43% low between them, here
            # and, once saved, by every reader of the table.
            self.total_cross_section_table = np.vstack(
                (self.total_cross_section_table, [[energy, xsec]])
            )
            self._redefine_interpolation_objects(total=True)
            self._refine_total_rows(energy)
        return xsec

    def InteractionThreshold(self, interaction):
        return self.ups_case.Ethreshold

    def Q2Min(self, interaction):
        return self._q2_limits(interaction.primary_momentum[0])[0]

    def Q2Max(self, interaction):
        return self._q2_limits(interaction.primary_momentum[0])[1]

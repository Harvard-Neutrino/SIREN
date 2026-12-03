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
from DarkNews import phase_space


# What a saved dsigma/dQ2 table holds. The version is written with the table,
# in its file and in a pickle, and a table that does not carry the current one
# is not used (see _drop_outdated_differential_table). Raise it whenever a
# table filled by an earlier revision could differ from one filled now.
#   no version: saved before tables carried one, filled from DarkNews's
#               diff_xsec_Q2 or from _dxsec_dQ2; the table does not say which
#   1: the DarkNews amplitude with u = 2 MA^2 + m_ups^2 - s - t (_dxsec_dQ2)
DIFFERENTIAL_TABLE_VERSION = 1
# A versioned table has its own file. Earlier revisions read and write only the
# unversioned file, so they cannot add their rows to a current table.
DIFFERENTIAL_TABLE_FILE = "differential_cross_section_table.npz"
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
        self.tolerance = tolerance
        self.interp_tolerance = interp_tolerance
        self.always_interpolate = always_interpolate

        # 2D table in E, sigma
        self.total_cross_section_table = np.empty((0, 2), dtype=float)
        # 3D table in E, z, dsigma/dQ2 where z = (Q2 - Q2min) / (Q2max - Q2min)
        self.differential_cross_section_table = np.empty((0, 3), dtype=float)
        self.differential_table_version = DIFFERENTIAL_TABLE_VERSION

    # Number of cross sections computed by DarkNews itself instead of read from
    # the interpolation tables ("total", "differential"); each direct
    # differential evaluation costs milliseconds of Python. "invalid" counts the
    # direct differential evaluations that DarkNews returned negative or
    # non-finite, which are used as zero.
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
        total_xsec_file = os.path.join(table_dir, "total_cross_sections.npy")
        if os.path.exists(total_xsec_file):
            self.total_cross_section_table = np.load(total_xsec_file)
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
            with open(os.path.join(table_dir, "total_cross_sections.npy"), "wb") as f:
                np.save(f, self.total_cross_section_table)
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
            "differential_cross_section_table": self.differential_cross_section_table,
            "differential_table_version": getattr(self, "differential_table_version", None),
            "ups_case": self.ups_case,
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

        self._drop_outdated_differential_table()

        # Initialize interpolation objects
        self.total_cross_section_interpolator = None
        self.differential_cross_section_interpolator = None
        self._redefine_interpolation_objects(total=True, diff=True)
        self.is_configured = True

    # A stored dsigma/dQ2 table is used only if it holds what _dxsec_dQ2 gives.
    # A table filled before _dxsec_dQ2 replaced DarkNews's diff_xsec_Q2 holds
    # that function's values (zero for the helicity-flipping channels), while
    # lookups outside the table are computed with _dxsec_dQ2: keeping it would
    # put two different functions into one density.
    #
    # Two checks. The table must carry the current version: an earlier revision
    # writes none, into a file or into a pickle, so a table it wrote, or added
    # rows to, arrives here without one. And a few entries must agree with
    # _dxsec_dQ2, which catches a table of the current version filled with
    # other numbers (another DarkNews, another model in the same directory).
    # A table that fails either is dropped, and it is filled again like a new
    # one: by FillInterpolationTables, which a lookup calls when it finds no
    # table.
    def _drop_outdated_differential_table(self):
        table = self.differential_cross_section_table
        version = getattr(self, "differential_table_version", None)
        self.differential_table_version = DIFFERENTIAL_TABLE_VERSION
        if len(table) == 0:
            return
        if version != DIFFERENTIAL_TABLE_VERSION:
            warnings.warn(
                "A stored DarkNews dsigma/dQ2 table has %s, not the current version %d. "
                "It is not used and will be filled again."
                % ("no version" if version is None else "version %s" % version, DIFFERENTIAL_TABLE_VERSION)
            )
            self.differential_cross_section_table = np.empty((0, 3), dtype=float)
            return
        record = dataclasses.InteractionRecord()
        for E, z, stored in table[np.linspace(0, len(table) - 1, 5).astype(int)]:
            record.primary_momentum = [E, 0, 0, 0]
            Q2min, Q2max = self.Q2Min(record), self.Q2Max(record)
            current = _as_density(self._dxsec_dQ2(E, Q2min + z * (Q2max - Q2min)))
            if not np.isclose(stored, current, rtol=1e-6, atol=0):
                warnings.warn(
                    "A stored DarkNews dsigma/dQ2 table does not hold the current "
                    "differential cross section (at E = %g GeV, z = %g: %g stored, "
                    "%g computed). It is not used and will be filled again."
                    % (E, z, stored, current)
                )
                self.differential_cross_section_table = np.empty((0, 3), dtype=float)
                return

    # Sorts and redefines scipy interpolation objects
    def _redefine_interpolation_objects(self, total=False, diff=False):
        if total:
            if len(self.total_cross_section_table) <= 1:
                return
            idxs = np.argsort(self.total_cross_section_table[:, 0])
            self.total_cross_section_table = self.total_cross_section_table[idxs]
            self.total_cross_section_interpolator = PchipInterpolator(
                self.total_cross_section_table[:, 0],
                self.total_cross_section_table[:, 1],
            )
        if diff:
            if len(self.differential_cross_section_table) <= 1:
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
            # Energy and lowest z of each row (the table is sorted by E, then z)
            self._row_energies, first_of_row = np.unique(
                self.differential_cross_section_table[:, 0], return_index=True
            )
            self._row_lowest_z = self.differential_cross_section_table[first_of_row, 1]
            # If we only have two energy points, don't try to construct interpolator
            if len(np.unique(self.differential_cross_section_table[:, 0])) <= 2:
                return
            self.differential_cross_section_interpolator = LinearNDInterpolator(
                self.differential_cross_section_table[:, :2],
                self.differential_cross_section_table[:, 2],
                rescale=True,
            )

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
            # check if energy is within table range

            if interpolator is None or inputs[0] > interp_table[-1, 0]:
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
            elif inputs[0] < interp_table[0, 0]:
                print(
                    "Requested interpolation at %2.2f GeV below table boundary. Requring calculation"
                    % inputs[0]
                )
                return -1
            if mode == "differential" and not self._rows_reach(*inputs):
                return -1
            val = interpolator(inputs)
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
            if mode == "differential" and not self._rows_reach(*inputs):
                return -1
            val = interpolator(inputs)
            if hasattr(val, "item"):
                val = val.item()
            return _as_density(val) if np.isfinite(val) else -1
        else:
            return -1

    # Whether the two energy rows that bracket E both reach down to z. Rows
    # start at different z (FillTableAtEnergy, and tables saved by earlier
    # versions), so below the neighbouring rows' lowest point a triangle of the
    # (E, z) triangulation spans distant rows and returns a finite but wrong
    # value. Such lookups are computed directly instead.
    def _rows_reach(self, energy, z):
        upper = min(np.searchsorted(self._row_energies, energy), len(self._row_energies) - 1)
        lower = max(upper - 1, 0)
        return z >= max(self._row_lowest_z[lower], self._row_lowest_z[upper])

    def FillTableAtEnergy(
        self, E: float, total: bool = True, diff: bool = True, factor: float = 0.8
    ) -> int:
        num_added_points = 0
        new_total_points: List[Tuple[float, float]] = []
        new_diff_points: List[Tuple[float, float, float]] = []

        if total:
            xsec = self.ups_case.total_xsec(E)
            new_total_points.append((E, xsec))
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
        return num_added_points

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

    def GetPossibleSignatures(self):
        self._ensure_configured()
        signature = dataclasses.InteractionSignature()
        signature.primary_type = Particle.ParticleType(
            self.ups_case.nu_projectile.pdgid
        )
        signature.target_type = self.target_type
        # assign the whole list: appending to signature.secondary_types changes a copy
        signature.secondary_types = [
            Particle.ParticleType(self.ups_case.nu_upscattered.pdgid),
            Particle.ParticleType(self.ups_case.nuclear_target.pdgid),
        ]
        return [signature]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        if (
            Particle.ParticleType(self.ups_case.nu_projectile.pdgid) == primary_type
        ) and ((self.target_type == target_type)):
            signature = dataclasses.InteractionSignature()
            signature.primary_type = Particle.ParticleType(
                self.ups_case.nu_projectile.pdgid
            )
            signature.target_type = self.target_type
            secondary_types = []
            secondary_types.append(
                Particle.ParticleType(self.ups_case.nu_upscattered.pdgid)
            )
            secondary_types.append(
                Particle.ParticleType(self.ups_case.nuclear_target.pdgid)
            )
            signature.secondary_types = secondary_types
            return [signature]
        return []

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if type(arg1) == dataclasses.InteractionRecord:
            interaction = arg1
            # The record of a sampled interaction carries the helicity of the
            # upscattered fermion, which says which helicity case made it. The
            # density of that final state under the other case is zero, so the
            # weight follows the case that the decay of this fermion uses. A
            # record without a stored helicity is not conditioned.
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
    # projectile of this energy on the target at rest.
    #
    # This replaces ups_case.diff_xsec_Q2, which in the DarkNews releases up to
    # 0.4.10 builds the Mandelstam variable u with m_ups where m_ups^2 belongs
    # (corrected on the DarkNews main branch in December 2026, not yet in a
    # release). DarkNews's integrand, which gives total_xsec and DarkNews's own
    # events, uses s + t + u = 2 MA^2 + m_ups^2, as here. With the other u the
    # helicity-flipping dsigma/dQ2 is negative over most or all of the Q2 range
    # and the proton-elastic one is up to several per cent low; with this u the
    # integral of dsigma/dQ2 over Q2 equals total_xsec for every channel.
    def _dxsec_dQ2(self, energy, Q2):
        ups = self.ups_case
        s = ups.MA**2 + 2 * energy * ups.MA
        t = -Q2
        u = 2 * ups.MA**2 + ups.m_ups**2 - s - t
        dxsec = amplitudes.upscattering_dxsec_dQ2([s, t, u], process=ups, diagrams=["total"])
        return float(np.squeeze(dxsec)) * ups.target_multiplicity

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
        if energy < self.InteractionThreshold(interaction):
            # print("Python: energy %2.2f < self.InteractionThreshold(interaction) %2.2f"%(energy,self.InteractionThreshold(interaction)))
            return 0

        # Check if we can interpolate
        val = self._query_interpolation_table([energy], mode="total")
        if val >= 0:
            # we have recovered the cross section from the interpolation table
            return val

        # If we have reached this block, we must compute the cross section using DarkNews
        self._count_direct_evaluation("total")
        xsec = self.ups_case.total_xsec(energy)
        if hasattr(xsec, "item"):
            xsec = xsec.item()
        self.total_cross_section_table = np.vstack(
            (self.total_cross_section_table, [[energy, xsec]])
        )
        self._redefine_interpolation_objects(total=True)
        return xsec

    def InteractionThreshold(self, interaction):
        return self.ups_case.Ethreshold

    def Q2Min(self, interaction):
        return phase_space.upscattering_Q2min(
            interaction.primary_momentum[0],
            self.ups_case.m_ups,
            self.ups_case.MA,
        )

    def Q2Max(self, interaction):
        return phase_space.upscattering_Q2max(
            interaction.primary_momentum[0],
            self.ups_case.m_ups,
            self.ups_case.MA,
        )

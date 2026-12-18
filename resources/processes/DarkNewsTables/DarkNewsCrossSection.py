import logging
import math
import os
import warnings
from functools import lru_cache, partial
import numpy as np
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
import DarkNews
from DarkNews import amplitudes, const, nuclear_tools

logger = logging.getLogger(__name__)


# Version of what the saved tables hold, saved with each table. Raise it when
# a change alters their numbers: _drop_outdated_tables drops other versions.
#   none: dsigma/dQ2 from diff_xsec_Q2 or _dxsec_dQ2; totals from total_xsec
#   1: dsigma/dQ2 from _dxsec_dQ2, at z between DarkNews's Q2 limits
#   2: Q2 limits from _q2_limits, for z and totals; totals from _total_xsec
#   3: totals include the rows added by _refine_total_rows
#   4: rows are refined next to totals requested without always_interpolate too
TABLE_VERSION = 4
# Allowed relative error of an interpolated total (_refine_total_rows)
TOTAL_CHECK_TOLERANCE = 1e-3
# A record's upscattered fermion is on this model's mass shell if its mass squared is
# within 1e-12 E_projectile E_fermion, the rule of DarkNewsDecay.MASS_SHELL_TOLERANCE
MASS_SHELL_TOLERANCE = 1e-12
# A mass stored in a record is the model's if they agree to this relative
# precision (both are the same double unless the record was written as text)
STORED_VALUE_TOLERANCE = 1e-12
# Versioned tables are saved in .npz files. Older SIREN versions read and
# write only the unversioned .npy files, so they cannot add rows to these.
TOTAL_TABLE_FILE = "total_cross_section_table.npz"
DIFFERENTIAL_TABLE_FILE = "differential_cross_section_table.npz"
UNVERSIONED_TOTAL_TABLE_FILE = "total_cross_sections.npy"
UNVERSIONED_DIFFERENTIAL_TABLE_FILE = "differential_cross_sections.npy"


# dsigma/dQ2 is a sampling density, so negative and non-finite values count
# as zero in filled tables, in interpolated values and in direct evaluations.
def _as_density(value):
    return value if 0 < value < np.inf else 0.0


@lru_cache(maxsize=128)
def _fourier_bessel_terms(coefficients):
    """Terms independent of momentum transfer for one measured charge density."""
    radius = coefficients[-1]
    a = np.asarray(coefficients[:-1])
    n = np.flatnonzero(a) + 1
    amplitudes = a[n - 1]
    normalization = np.sum(nuclear_tools.fourier_bessel_integral_terms(radius, n) * amplitudes)
    poles = (n * np.pi) ** 2
    residues = radius**3 * (-1.0)**n * amplitudes
    return float(radius), float(normalization), tuple(zip(poles.tolist(), residues.tolist()))


def _scalar_form_factor_squared(form_factor, q2):
    # Use the actual callable and coefficients. Custom targets and vector
    # evaluations keep their DarkNews implementation.
    if type(form_factor) is partial and not form_factor.args and math.isfinite(q2) and q2 >= 0:
        if form_factor.func is nuclear_tools.nuclear_F1_fourier_bessel_EM:
            radius, norm, terms = _fourier_bessel_terms(tuple(form_factor.keywords["array_coeff"]))
            x = math.sqrt(q2) * const.fm_to_GeV * radius
            x2 = x * x
            expansion = magnitude = 0.0
            for pole, residue in terms:
                denominator = pole - x2
                if abs(denominator) <= 1e-9 * pole:
                    break  # Preserve DarkNews's evaluation at a removable singularity.
                term = residue / denominator
                expansion += term
                magnitude += abs(term)
            else:
                # At a diffraction minimum, regrouping this alternating sum
                # can change even the sign of its last significant digit.
                # Keep the original operation order when cancellation is severe.
                if norm and abs(expansion) > 1e-6 * magnitude:
                    value = (math.sin(x) / x if x else 1.0) * expansion / norm
                    squared = value * value
                    return squared if squared > 0 else 1.0
    return None


# The SIREN cross section of one DarkNews upscattering case, projectile +
# target -> upscattered fermion + recoil: the total, and dsigma/dQ2 for
# sampling and weighting Q2, from DarkNews's amplitude, kept in interpolation
# tables filled on demand and saved between runs. The decay is PyDarkNewsDecay.
class PyDarkNewsCrossSection(DarkNewsCrossSection):
    def __init__(
        self,
        ups_case,  # DarkNews UpscatteringProcess instance
        tolerance=1e-6,  # small relative offset: lowest z of a row, first table energy, match to a stored point
        interp_tolerance=5e-2,  # relative interpolation tolerance; also sets the steps of the tables
        always_interpolate=True,  # bool whether to always interpolate the total/differential cross section
    ):
        DarkNewsCrossSection.__init__(self)  # C++ constructor

        self.is_configured = False
        self.ups_case = ups_case
        # pickled with the object; saved_model.load_pickled compares it
        self.darknews_version = DarkNews.__version__
        # Antiparticle type for a Dirac fermion from an antineutrino (_hnl_type)
        self.signed_hnl = True
        self.tolerance = tolerance
        self.interp_tolerance = interp_tolerance
        self.always_interpolate = always_interpolate

        # Rows (E in GeV, sigma in cm^2)
        self.total_cross_section_table = np.empty((0, 2), dtype=float)
        # Rows (E in GeV, z, dsigma/dQ2 in cm^2/GeV^2), with
        # z = (Q2 - Q2min) / (Q2max - Q2min) between the limits of _q2_limits
        self.differential_cross_section_table = np.empty((0, 3), dtype=float)
        # TABLE_VERSION of each table; a loaded one keeps its own until checked
        self.total_table_version = TABLE_VERSION
        self.differential_table_version = TABLE_VERSION

    # Sets the state that is not pickled (particle types, interpolators) and
    # drops outdated stored tables. Keyword arguments first overwrite
    # attributes, as the controller does when it reopens a pickle.
    def configure(self, **kwargs):
        for k, v in kwargs.items():
            self.__setattr__(k, v)

        # Define the target particle
        # make sure protons are stored as H nuclei
        self.target_type = Particle.ParticleType(self.ups_case.nuclear_target.pdgid)
        if self.target_type == Particle.ParticleType.PPlus:
            self.target_type = Particle.ParticleType.HNucleus
        # The recoil is the particle DarkNews scatters on (ups_case.target, of
        # mass MA): the nucleus, or a proton or neutron for p-el and n-el. The
        # target above stays the nucleus, whose number density sets the rate.
        self.recoil_type = Particle.ParticleType(self.ups_case.target.pdgid)

        self._drop_outdated_tables()

        # Initialize interpolation objects
        self.total_cross_section_interpolator = None
        self.differential_cross_section_interpolator = None
        self._redefine_interpolation_objects(total=True, diff=True)
        self.is_configured = True

    def _ensure_configured(self):
        if not self.is_configured:
            self.configure()

    # ------------------------------------------- the cross section from DarkNews

    # Limits of Q2 = -t for a massless projectile of energy E on the target of
    # mass M at rest, producing a fermion of mass m. In the centre-of-momentum
    # frame the projectile has the momentum p = M E / sqrt(s), and the fermion
    #
    #     E3 = (2 M E + m^2) / (2 sqrt(s)),
    #     p3 = sqrt((2 M (E - m) - m^2) (2 M (E + m) - m^2)) / (2 sqrt(s)),
    #
    # so Q2max = 2 p (E3 + p3) - m^2 and Q2min = 2 p (E3 - p3) - m^2. Q2min is
    # taken from the product Q2min Q2max = m^4 M^2 / s, which avoids the
    # cancellation between its terms.
    #
    # DarkNews's phase_space.upscattering_Q2min and upscattering_Q2max agree away
    # from threshold. Within about 1e-9 (relative) above it they lose accuracy,
    # and below it they are not finite.
    def _q2_limits(self, energy):
        m, M = self.ups_case.m_ups, self.ups_case.MA
        s = M**2 + 2 * M * energy
        above_threshold = max(2 * M * (energy - m) - m**2, 0.0)
        Q2max = M * energy / s * (
            2 * M * energy + m**2 + np.sqrt(above_threshold * (2 * M * (energy + m) - m**2))
        ) - m**2
        return m**4 * M**2 / (s * Q2max), Q2max

    # dsigma/dQ2 in cm^2/GeV^2 from the DarkNews amplitude, for a massless
    # projectile of this energy on the target at rest, at one Q2 or an array.
    # ups_case.diff_xsec_Q2 gives the same values, but it is zero at and outside
    # DarkNews's Q2 limits (see _q2_limits), so it cannot give the ends of the range.
    def _dxsec_dQ2(self, energy, Q2):
        ups = self.ups_case
        s = ups.MA**2 + 2 * energy * ups.MA
        t = -Q2
        u = 2 * ups.MA**2 + ups.m_ups**2 - s - t
        dxsec = amplitudes.upscattering_dxsec_dQ2([s, t, u], process=ups, diagrams=["total"])
        dxsec = np.squeeze(dxsec) * ups.target_multiplicity
        return float(dxsec) if np.ndim(dxsec) == 0 else dxsec

    # Total cross section in cm^2: the integral of dsigma/dQ2, counted as it is
    # sampled (_as_density), between the limits of _q2_limits. 8-point
    # Gauss-Legendre quadrature in log(Q2), on panels at most 1/8 e-fold wide,
    # is accurate to 1e-5 up to 20 GeV. Far above, the helicity-suppressed
    # amplitude (flipping for a vector mediator, conserving for a dipole) loses
    # digits, but that channel is then negligible. Used instead of
    # ups_case.total_xsec, DarkNews's VEGAS estimate between its own Q2 limits.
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

    # ------------------------------------------- what SIREN calls

    def TotalCrossSection(self, arg1, energy=None, target=None):
        # Handle overloaded arguments
        if type(arg1) == dataclasses.InteractionRecord:
            primary = arg1.signature.primary_type
            energy = arg1.primary_momentum[0]
            target = arg1.signature.target_type
        elif energy is not None and target is not None:
            primary = arg1
        else:
            raise TypeError("TotalCrossSection expects an InteractionRecord or (energy, target)")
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
        # Geometry, generation and weighting repeatedly ask the same case
        # for the total at one unchanged beam energy.
        if self.is_configured and self.always_interpolate:
            previous = self._last_tabled_total
            if previous is not None and previous[:2] == (energy, self.interp_tolerance):
                return previous[2]
        val = self._query_interpolation_table([energy], mode="total")
        if val >= 0:
            # we have recovered the cross section from the interpolation table
            if self.always_interpolate:
                self._last_tabled_total = (energy, self.interp_tolerance, val)
            return val

        # Not in the table: computed from the amplitude
        self._count_direct_evaluation("total")
        xsec = self._total_xsec(energy)
        if not self.always_interpolate:
            # This mode tabulates the energies that are asked for. A row added
            # here is checked against its neighbours (_refine_total_rows).
            self.total_cross_section_table = np.vstack(
                (self.total_cross_section_table, [[energy, xsec]])
            )
            self._redefine_interpolation_objects(total=True)
            self._refine_total_rows(energy)
        return xsec

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if type(arg1) == dataclasses.InteractionRecord:
            interaction = arg1
            # A stored (non-zero) fermion helicity says which helicity case
            # made the record; under the other case its density is zero.
            secondaries = interaction.signature.secondary_types
            if secondaries and secondaries[0] != self._hnl_type():
                return 0
            helicities = interaction.secondary_helicities
            if len(helicities) > 0 and helicities[0] != 0:
                if not np.isclose(helicities[0], self._upscattered_helicity()):
                    return 0
            # A fermion of another mass belongs to another model. The stored
            # mass decides: for keV masses at GeV energies two models differ by
            # less in m^2 than the momenta round. The four-momentum must then
            # be on that mass shell, within its rounding.
            p1 = np.asarray(interaction.primary_momentum, dtype=float)
            p3 = np.asarray(interaction.secondary_momenta[0], dtype=float)
            m_ups = self.ups_case.m_ups
            stored_masses = interaction.secondary_masses
            if len(stored_masses) > 0 and not np.isclose(stored_masses[0], m_ups, rtol=STORED_VALUE_TOLERANCE, atol=0):
                return 0
            rounding = MASS_SHELL_TOLERANCE * p1[0] * abs(p3[0])
            m3sq = p3[0] ** 2 - p3[1:] @ p3[1:]
            if abs(m3sq - m_ups**2) > rounding:
                return 0
            # Q2 = -(p1 - p3)^2 of the massless projectile p1 and the fermion
            # p3. The sampler stores the Q2 it drew, because the difference
            # below loses a Q2 smaller than the rounding of E1 E3 (forward
            # scattering of a light fermion: Q2min = 4e-25 GeV^2 for 2 keV at
            # 3 GeV). The stored Q2 must agree with the momenta within that
            # rounding. Without one, Q2 is taken from the momenta if they
            # resolve it to 1%.
            Q2_of_momenta = 2 * (p1[0] * p3[0] - p1[1:] @ p3[1:]) - m3sq
            Q2 = interaction.interaction_parameters.get("Q2")
            if Q2 is None:
                Q2 = Q2_of_momenta
                if 8 * np.finfo(float).eps * p1[0] * abs(p3[0]) > 0.01 * abs(Q2):
                    raise ValueError(
                        "Q2 = %g GeV^2 is below the rounding of this record's momenta, and the record "
                        "stores no interaction_parameters['Q2']: its density cannot be evaluated" % Q2)
            elif abs(Q2 - Q2_of_momenta) > rounding:
                return 0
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

        # Not in the table: computed from the amplitude
        self._count_direct_evaluation("differential")
        dxsec = self._dxsec_dQ2(energy, Q2)
        if _as_density(dxsec) != dxsec:
            self._count_direct_evaluation("invalid")
        return _as_density(dxsec)

    def InteractionThreshold(self, interaction):
        return self.ups_case.Ethreshold

    def Q2Min(self, interaction):
        return self._q2_limits(interaction.primary_momentum[0])[0]

    def Q2Max(self, interaction):
        return self._q2_limits(interaction.primary_momentum[0])[1]

    def TargetMass(self, target_type):
        return self.ups_case.MA

    def SecondaryMasses(self, secondary_types):
        return [self.ups_case.m_ups, self.ups_case.MA]

    # Physical helicity of the upscattered fermion, as DarkNews's event writer
    # assigns it (DarkNews/MC.py). The projectile's is -1/2 (neutrino) or +1/2
    # (antineutrino), as PrimaryNeutrinoHelicityDistribution assigns it, even
    # if its record has none. Helicity-conserving production keeps it
    # (h_upscattered = -1) and flipping reverses it (+1). Events from older
    # SIREN versions use another convention and cannot be reweighted here.
    def _upscattered_helicity(self):
        projectile_helicity = -0.5 if self.ups_case.nu_projectile.pdgid > 0 else 0.5
        return -self.ups_case.h_upscattered * projectile_helicity

    def SecondaryHelicities(self, record):
        return [self._upscattered_helicity(), record.target_helicity]

    def GetPossiblePrimaries(self):
        return [Particle.ParticleType(self.ups_case.nu_projectile.pdgid)]

    def GetPossibleTargetsFromPrimary(self, primary_type):
        self._ensure_configured()
        if Particle.ParticleType(self.ups_case.nu_projectile.pdgid) == primary_type:
            return [self.target_type]
        return []

    def GetPossibleTargets(self):
        self._ensure_configured()
        return [self.target_type]

    # Type of the upscattered fermion: DarkNews's nu_upscattered, or (with
    # signed_hnl) its antiparticle for a Dirac fermion from an antineutrino.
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

    # Counts of cross sections computed from the amplitude (milliseconds each)
    # instead of read from the tables ("total", "differential"), and of direct
    # dsigma/dQ2 values used as zero ("invalid"). Not pickled, hence setdefault.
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

    # ------------------------------------------- reading the tables

    # The tabulated cross section at `inputs`, [E] for mode "total" and [E, z]
    # for mode "differential", or -1 where the table cannot be read there.
    def _query_interpolation_table(self, inputs, mode):
        self._ensure_configured()

        # Determine which table we are using
        if mode == "total":
            interp_table = self.total_cross_section_table
            interpolator = self.total_cross_section_interpolator
        elif mode == "differential":
            interp_table = self.differential_cross_section_table
            interpolator = self.differential_cross_section_interpolator
        else:
            raise ValueError("invalid interpolation table mode %s" % mode)

        if self.always_interpolate:
            # Fill the table up to the energy unless it reaches it or has a row
            # there (filling around a lone prefilled row would compute every
            # grid row below it). Below the first row it is computed directly.
            at_row = bool(np.any(interp_table[:, 0] == inputs[0]))
            if not at_row and (interpolator is None or inputs[0] > interp_table[-1, 0]):
                logger.info(
                    "Extending %s cross-section interpolation table up to %.2f GeV"
                    % (mode, inputs[0])
                )
                n = self.FillInterpolationTables(
                    total=(mode == "total"),
                    diff=(mode == "differential"),
                    Emax=(1 + self.interp_tolerance) * inputs[0],
                )
                logger.info("Added %d point(s) to the %s table" % (n, mode))
            elif not at_row and inputs[0] < interp_table[0, 0]:
                logger.debug(
                    "Energy %.2f GeV is below the %s interpolation range; computed directly"
                    % (inputs[0], mode)
                )
                return -1
        else:
            # A stored point within `tolerance` (relative, in each coordinate) is
            # returned as stored; otherwise len(inputs) + 1 points must lie
            # within interp_tolerance.
            if len(interp_table) == 0:
                return -1
            rel_diff = np.abs((interp_table[:, :-1] - inputs) / inputs)
            closest = np.argmin(np.sqrt(np.sum(rel_diff**2, axis=-1)), axis=-1)
            if np.all(rel_diff[closest] < self.tolerance):
                return interp_table[closest, -1]
            if len(interp_table) < len(inputs) + 1:
                return -1
            close = np.all(rel_diff < self.interp_tolerance, axis=-1)
            if sum(close) < len(inputs) + 1:
                return -1

        if mode == "total":
            if not self._total_rows_support(inputs[0]):
                return -1
            val = self._interpolated_total(inputs[0])
        else:
            if not self._differential_rows_support(*inputs):
                return -1
            val = self._interpolated_differential(*inputs)
        if hasattr(val, "item"):
            val = val.item()
        # NaN where dsigma/dQ2 cannot be interpolated: computed, not zero
        return _as_density(val) if np.isfinite(val) else -1

    # The two rows of a table that bracket an energy (a row at the energy
    # brackets it alone), and whether they are close enough above threshold to
    # interpolate between: (lower index, upper index, bool). Neither table is
    # smooth between the first row of a filled table, at threshold, and the
    # second, 2% above it: the Q2 range opens from a point, and the total varies
    # several-fold where it crosses form-factor dips. So the lower row must be
    # at least a quarter as far above threshold as the upper one, as every
    # later pair of rows of a filled table is.
    def _bracketing_rows(self, row_energies, energy):
        upper = min(np.searchsorted(row_energies, energy), len(row_energies) - 1)
        lower = upper if row_energies[upper] == energy else max(upper - 1, 0)
        above_threshold = row_energies[[lower, upper]] - self.ups_case.Ethreshold
        return lower, upper, bool(above_threshold[0] >= 0.25 * above_threshold[1])

    # Whether the total table can be read at an energy: there must be a row
    # within interp_tolerance on each side of it (without always_interpolate,
    # nearby rows may all lie on one side and would be extrapolated), and the
    # bracketing rows must be close enough above threshold (_bracketing_rows).
    def _total_rows_support(self, energy):
        rows = self.total_cross_section_table[:, 0]
        near = np.abs(rows - energy) < self.interp_tolerance * energy
        if not (np.any(near & (rows <= energy)) and np.any(near & (rows >= energy))):
            return False
        return self._bracketing_rows(rows, energy)[2]

    # Whether the dsigma/dQ2 table can be read at an energy and a z. As for the
    # total, the bracketing rows must lie within interp_tolerance on each side
    # (rows filled one energy at a time can be far apart) and be close enough
    # above threshold. And z must lie within both rows: below a row's lowest
    # point the triangulation spans distant rows, and between its last point
    # and Q2max dsigma/dQ2 can fall steeply.
    def _differential_rows_support(self, energy, z):
        rows = self._row_energies
        if len(rows) == 0:
            return False
        lower, upper, close_above_threshold = self._bracketing_rows(rows, energy)
        if not (energy - self.interp_tolerance * energy < rows[lower] <= energy <= rows[upper]
                < energy + self.interp_tolerance * energy):
            return False
        lowest_z = max(self._row_lowest_z[lower], self._row_lowest_z[upper])
        highest_z = min(self._row_highest_z[lower], self._row_highest_z[upper])
        return close_above_threshold and lowest_z <= z <= highest_z

    # The total from its table where _total_rows_support holds: a row at the
    # energy as stored, otherwise sigma / sqrt(E - Ethreshold) interpolated.
    def _interpolated_total(self, energy):
        table = self.total_cross_section_table
        at_energy = table[:, 0] == energy
        if np.any(at_energy):
            return float(table[at_energy, 1][0])
        rise = np.sqrt(energy - self.ups_case.Ethreshold)
        return float(rise * self.total_cross_section_interpolator(rise))

    # dsigma/dQ2 from its table, interpolated without the coherent form factor
    # and multiplied by it afterwards; NaN with fewer than three rows or outside
    # the triangulation. At a row's energy it is read from that row alone,
    # linearly in z, which unlike the triangulation returns the stored values.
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

    # The factor of dsigma/dQ2 that the table does not interpolate: F(Q2)^2,
    # with F the nuclear form factor at the Q2 of (energy, z), or one on a
    # nucleon. On a nucleus every form factor of DarkNews's amplitude is F(Q2)
    # or zero (nuclear_tools.assign_form_factors), so dsigma/dQ2 / F^2 has no
    # dips. At the large Q2 of heavy fermions dsigma/dQ2 falls by orders of
    # magnitude into each dip, too steeply for the table's steps. F > 0 in the
    # dips; where F = 0 the factor is one.
    def _form_factor_squared(self, energy, z):
        target = self.ups_case.target
        if not target.is_nucleus:
            return 1.0
        Q2min, Q2max = self._q2_limits(energy)
        if np.isscalar(z):
            squared = _scalar_form_factor_squared(target.F1_EM, Q2min + z * (Q2max - Q2min))
            if squared is not None:
                return squared
        factor = np.asarray(target.F1_EM(Q2min + np.asarray(z) * (Q2max - Q2min)), dtype=float) ** 2
        return np.where(factor > 0, factor, 1.0)

    # Sorts the tables selected by total and diff, drops their rows at or below
    # threshold, and rebuilds their interpolators in sqrt(E - Ethreshold). Near
    # threshold the centre-of-momentum momentum, and with it the width of the
    # Q2 range, the total and the Q2 at fixed z, change as sqrt(E - Ethreshold).
    def _redefine_interpolation_objects(self, total=False, diff=False):
        # A row at or below threshold has zero cross section and no
        # sqrt(E - Ethreshold); FillTableAtEnergy stores none, other tables may.
        threshold = self.ups_case.Ethreshold
        if total:
            self._last_tabled_total = None
            table = self.total_cross_section_table
            table = table[table[:, 0] > threshold]
            table = table[np.argsort(table[:, 0])]
            self.total_cross_section_table = table
            # sigma / sqrt(E - Ethreshold) varies slowly and is interpolated;
            # a single row is read as stored.
            if len(table) > 1:
                rise = np.sqrt(table[:, 0] - threshold)
                self.total_cross_section_interpolator = PchipInterpolator(rise, table[:, 1] / rise)
        if diff:
            table = self.differential_cross_section_table
            table = table[table[:, 0] > threshold]
            table = table[np.lexsort((table[:, 1], table[:, 0]))]  # by E, then z
            self.differential_cross_section_table = table
            # Energy, lowest z and highest z of each row
            self._row_energies, first_of_row = np.unique(table[:, 0], return_index=True)
            self._row_lowest_z = table[first_of_row, 1]
            self._row_highest_z = np.maximum.reduceat(table[:, 1], first_of_row)
            # What is interpolated: dsigma/dQ2 / F^2 (_form_factor_squared)
            factor = np.empty(len(table))
            for energy in self._row_energies:
                in_row = table[:, 0] == energy
                factor[in_row] = self._form_factor_squared(energy, table[in_row, 1])
            self._differential_without_form_factor = table[:, 2] / factor
            # The (E, z) interpolator needs three rows; a row at the energy
            # itself is read alone (_interpolated_differential).
            if len(self._row_energies) > 2:
                rise = np.sqrt(table[:, 0] - threshold)
                self.differential_cross_section_interpolator = LinearNDInterpolator(
                    np.column_stack((rise, table[:, 1])),
                    self._differential_without_form_factor,
                    rescale=True,
                )

    # ------------------------------------------- filling the tables

    # Fills the tables on an energy grid from just above threshold to Emax (by
    # default the highest energy either table holds), skipping energies a table
    # holds. Steps are 0.5 * factor * interp_tolerance (2%) up to 1.5 times the
    # threshold, factor * interp_tolerance (4%) above. Returns the number added.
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

    # Adds a row at energy E to the total (total) and dsigma/dQ2 (diff) tables;
    # the dsigma/dQ2 row has z in relative steps of factor * interp_tolerance.
    def FillTableAtEnergy(
        self, E: float, total: bool = True, diff: bool = True, factor: float = 0.8
    ) -> int:
        num_added_points = 0
        new_total_points: List[Tuple[float, float]] = []
        new_diff_points: List[Tuple[float, float, float]] = []

        # The channel is closed: nothing to store. A collection fills every
        # channel at the same energies, some below this channel's threshold.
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
            # z is linear in Q2, so a fixed lowest z misses low Q2 once
            # Q2max/Q2min is large. Extend the lattice down to within 1% of
            # Q2min. It is the same lattice at every energy, so the (E, z)
            # triangulation pairs points of neighbouring rows.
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
                z *= step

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
    # interval it is read in (_total_rows_support) gives the total at its
    # midpoint to TOTAL_CHECK_TOLERANCE, which fails where the Q2 range crosses
    # form-factor dips. Each check costs one computed total. Intervals narrower
    # than 1e-4 of their energy are not divided. Returns the number added.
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

    # ------------------------------------------- saving and loading

    def load_from_table(self, table_dir):
        # Make the table directory where we will store cross section tables
        if not os.path.exists(table_dir):
            try:
                os.makedirs(table_dir, exist_ok=False)
            except OSError:
                raise RuntimeError("Directory '%s' cannot be created" % table_dir)

        # Read the total and differential tables if the directory holds them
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

    # The pickled state. The getattr defaults describe an unconfigured object
    # from an older SIREN version: no table or DarkNews version, signed_hnl False.
    def get_representation(self):
        return {
            "total_cross_section_table": self.total_cross_section_table,
            "total_table_version": getattr(self, "total_table_version", None),
            "differential_cross_section_table": self.differential_cross_section_table,
            "differential_table_version": getattr(self, "differential_table_version", None),
            "ups_case": self.ups_case,
            "darknews_version": getattr(self, "darknews_version", None),
            "signed_hnl": getattr(self, "signed_hnl", False),
            "tolerance": self.tolerance,
            "interp_tolerance": self.interp_tolerance,
            "always_interpolate": self.always_interpolate,
            "is_configured": False,
        }

    # Drops a stored table that does not hold what this code computes: totals
    # of _total_xsec, and _dxsec_dQ2 at z between the limits of _q2_limits.
    # Lookups outside the table use these functions, so it must agree with
    # them; a lookup refills a dropped table. A table is dropped if it does not
    # carry TABLE_VERSION (older SIREN versions write none) or if one of five
    # entries spread over it is more than 1e-6 off the current function
    # (another DarkNews, another model in the same directory).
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

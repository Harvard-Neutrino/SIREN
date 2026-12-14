import collections
import os
import re
import warnings
from types import SimpleNamespace
import numpy as np
import vegas as vg
import pickle

from siren import _util

base_path = os.path.dirname(os.path.abspath(__file__))
logger_file = os.path.join(base_path, "logger.py")
_util.load_module("logger", logger_file)
saved_model = _util.load_module(
    "siren.resources.processes.DarkNewsTables.saved_model", os.path.join(base_path, "saved_model.py"))

# SIREN methods
from siren.interactions import DarkNewsDecay
from siren import dataclasses
from siren.dataclasses import Particle

# DarkNews methods
from DarkNews.processes import FermionDileptonDecay, FermionSinglePhotonDecay
from DarkNews import Cfourvec as Cfv
from DarkNews import phase_space
from DarkNews import decay_rates
import DarkNews

# (major, minor) of the installed DarkNews
_DARKNEWS_VERSION = tuple(int(n) for n in re.match(r"(\d+)\.(\d+)", DarkNews.__version__).groups())
# DarkNews 1.1 or later, told by a method it added: development builds of 1.1
# carry a 1.0 version number
_DARKNEWS_1_1 = hasattr(FermionDileptonDecay, "vanishes")

# Four-momenta are (E, px, py, pz) in GeV, with the metric (+, -, -, -).


def _dot(p, q):
    """Minkowski product p.q of two four-vectors."""
    return p[0] * q[0] - p[1:] @ q[1:]


def _boost(p, gamma_beta):
    """Four-vector p, given in a body's rest frame, in the frame where the body has
    gamma * beta = gamma_beta (P / m of a parent: rest to lab; -P / m: lab to rest)."""
    p = np.asarray(p, dtype=float)
    gb = np.asarray(gamma_beta, dtype=float)
    gamma = np.sqrt(1.0 + gb @ gb)
    gb_p = gb @ p[1:]
    return np.concatenate([[gamma * p[0] + gb_p], p[1:] + gb * (gb_p / (gamma + 1.0) + p[0])])


def _direction(axis, cos_theta, phi):
    """Unit vector at polar angle theta from `axis` and azimuth phi about it."""
    axis = np.asarray(axis, dtype=float)
    helper = np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(axis, helper)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    sin_theta = np.sqrt(max(0.0, 1.0 - cos_theta**2))
    return sin_theta * np.cos(phi) * e1 + sin_theta * np.sin(phi) * e2 + cos_theta * axis


def _flight_axis(four_momentum):
    """Direction of flight; z for a particle at rest."""
    p = np.asarray(four_momentum, dtype=float)[1:]
    norm = np.linalg.norm(p)
    return p / norm if norm > 0 else np.array([0.0, 0.0, 1.0])


def _rest_frame_cosine(parent, mass, momentum):
    """Cosine of the angle of `momentum` from the flight direction of `parent` (z at
    rest), in the parent's rest frame (mass `mass`); 0 if `momentum` vanishes there."""
    parent_momentum = np.linalg.norm(parent[1:])
    axis = _flight_axis(parent)
    along = momentum[1:] @ axis
    transverse_squared = max(momentum[1:] @ momentum[1:] - along**2, 0.0)
    # the boost acts along the direction of flight only
    along_rest = (parent[0] * along - parent_momentum * momentum[0]) / mass
    magnitude = np.sqrt(along_rest**2 + transverse_squared)
    return along_rest / magnitude if magnitude > 0 else 0.0


def _two_body_rest_momenta(m0, m1, m2, direction):
    """Four-momenta of the decay m0 -> m1 m2 at rest, particle 1 along `direction`."""
    if not (m0 > 0 and m1 >= 0 and m2 >= 0 and m0 >= m1 + m2):
        raise ValueError("Two-body decay requires an open mass threshold")
    p = np.sqrt(max(0.0, (m0**2 - (m1 + m2) ** 2) * (m0**2 - (m1 - m2) ** 2))) / (2.0 * m0)
    e1 = (m0**2 + m1**2 - m2**2) / (2.0 * m0)
    e2 = (m0**2 + m2**2 - m1**2) / (2.0 * m0)
    return np.concatenate([[e1], p * direction]), np.concatenate([[e2], -p * direction])


# Whether p lies on the mass shell of `mass` within rounding. Momenta built in
# the parent's rest frame and boosted to the lab have p^2 off by about
# eps * E_parent * E (E = p[0]); the tolerance 1e-12 E_parent E is far above that
# and still separates masses of 2.00 and 2.05 MeV for parents up to about 450 GeV.
MASS_SHELL_TOLERANCE = 1e-12


def _on_mass_shell(p, mass, parent_energy):
    return abs(_dot(p, p) - mass**2) <= MASS_SHELL_TOLERANCE * parent_energy * abs(p[0])


# Whether a mass stored in a record is the decay's: to 1e-12, since both are
# the same double unless the record was written as text.
def _same_stored_mass(stored, mass):
    return abs(stored - mass) <= 1e-12 * abs(mass)


_NEGATIVE_LEPTONS = (
    dataclasses.Particle.ParticleType.EMinus,
    dataclasses.Particle.ParticleType.MuMinus,
    dataclasses.Particle.ParticleType.TauMinus,
)
_POSITIVE_LEPTONS = (
    dataclasses.Particle.ParticleType.EPlus,
    dataclasses.Particle.ParticleType.MuPlus,
    dataclasses.Particle.ParticleType.TauPlus,
)


def _secondary_indices(secondary_types):
    """Positions in `secondary_types`: a dict with the keys "photon",
    "lepton_minus", "lepton_plus" and "daughter" (neutrino), for those present."""
    index = {}
    for i, kind in enumerate(secondary_types):
        if kind == dataclasses.Particle.ParticleType.Gamma:
            index["photon"] = i
        elif kind in _NEGATIVE_LEPTONS:
            index["lepton_minus"] = i
        elif kind in _POSITIVE_LEPTONS:
            index["lepton_plus"] = i
        else:
            index["daughter"] = i
    if "daughter" not in index or not ("photon" in index or {"lepton_minus", "lepton_plus"} <= set(index)):
        raise ValueError("Expected a neutrino and a photon or two charged leptons, found %s" % list(secondary_types))
    return index


# Dirac matrices (Dirac basis) and the metric, for _majorana_polarized_weight
_I4 = np.eye(4, dtype=complex)
_PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex),
          np.array([[1, 0], [0, -1]], complex)]
_GAMMA = np.array([np.diag([1, 1, -1, -1]).astype(complex)]
                  + [np.block([[np.zeros((2, 2)), s], [-s, np.zeros((2, 2))]]) for s in _PAULI])
_G5 = 1j * _GAMMA[0] @ _GAMMA[1] @ _GAMMA[2] @ _GAMMA[3]
_PL, _PR = (_I4 - _G5) / 2, (_I4 + _G5) / 2
_METRIC = np.diag([1.0, -1.0, -1.0, -1.0])


def get_decay_momenta_from_vegas_samples(vsamples, MC_case, decay_case, PN_LAB):
    """
    Four-momenta of the three-body decay N -> l- l+ nu (both mediators off shell)
    from a point of DarkNews's decay integrand in the unit hypercube.

    Args:
            vsamples (np.ndarray): (t, u, c3, phi34) of the point, each in [0, 1].
            MC_case: provides rng for the variables vsamples does not fix.
            decay_case (DarkNews.processes.FermionDileptonDecay): the decay.
            PN_LAB (np.ndarray): lab four-momentum of the decaying N, [E, pX, pY, pZ].

    Returns:
            dict: four-momenta of the parent, l-, l+ (DarkNews's roles) and daughter.
    """
    if not (type(decay_case) == FermionDileptonDecay and decay_case.vector_off_shell and decay_case.scalar_off_shell):
        raise ValueError("get_decay_momenta_from_vegas_samples handles three-body decays only")

    # A parent at rest has no flight direction for the boost angles (0 / 0); its
    # decay stays in the rest frame, about z, the axis _rest_frame_cosine uses.
    if np.any(PN_LAB[:, 1:]):
        boost_scattered_N = {
            "EP_LAB": PN_LAB.T[0],
            "costP_LAB": Cfv.get_cosTheta(PN_LAB),
            "phiP_LAB": np.arctan2(PN_LAB.T[2], PN_LAB.T[1]),
        }
    else:
        boost_scattered_N = False
    N_decay_samples = {
        "unit_t": vsamples[0],
        "unit_u": vsamples[1],
        "unit_c3": vsamples[2],
        "unit_phi34": vsamples[3],
    }
    # Ni (k1) --> ell-(k2)  ell+(k3)  Nj(k4)
    masses_decay = {
        "m1": decay_case.m_parent,  # Ni
        "m2": decay_case.mm,  # ell-
        "m3": decay_case.mp,  # ell+
        "m4": decay_case.m_daughter,  # Nj
    }
    P1LAB_decay, P2LAB_decay, P3LAB_decay, P4LAB_decay = phase_space.three_body_decay(
        N_decay_samples, boost=boost_scattered_N, **masses_decay, rng=MC_case.rng
    )
    return {
        "P_decay_N_parent": P1LAB_decay,
        "P_decay_ell_minus": P2LAB_decay,
        "P_decay_ell_plus": P3LAB_decay,
        "P_decay_N_daughter": P4LAB_decay,
    }


# DarkNews makes one decay case per parent helicity h_parent = h_upscattered
# (-1 helicity conserving, +1 flipping), each with the full width. Call this
# once on all decays of a model so that a parent decays only through the case
# of its own helicity. It sets on each case:
# - conjugate_hnl: the parents are N-bar (a Dirac N made by an antineutrino,
#   with signed_hnl only);
# - helicity_siblings: the number of cases with the same final state;
# - projectile_helicity: -1/2 (neutrino) or +1/2 (antineutrino), as in DarkNews
#   and PrimaryNeutrinoHelicityDistribution; None without a projectile
#   (parents unpolarized).
def assign_helicity_cases(decays, projectile_type=None, *, signed_hnl=True):
    def final_state(decay):
        signature = decay.GetPossibleSignatures()[0]
        return (int(signature.primary_type), tuple(int(t) for t in signature.secondary_types))

    for decay in decays:
        decay.conjugate_hnl = (signed_hnl and projectile_type is not None
                               and int(projectile_type) < 0 and decay.dec_case.HNLtype.lower() == "dirac")
    cases_per_final_state = collections.Counter(final_state(decay) for decay in decays)
    projectile_helicity = None
    if projectile_type is not None:
        projectile_helicity = -0.5 if int(projectile_type) > 0 else 0.5
    for decay in decays:
        decay.helicity_siblings = cases_per_final_state[final_state(decay)]
        decay.projectile_helicity = projectile_helicity


# Raises for a decay case whose DarkNews rate is wrong: before DarkNews 1.1 the Dirac
# N -> nu l- l+ rate counts the pseudoscalar h' lepton coupling with a negative |M|^2
# (from 1.1 the lepton vertex is dS + i dP gamma^5 and the rate is positive). Called
# on construction and by the loaders on every decay restored from a pickle.
def refuse_unsupported_decay(dec_case):
    if _DARKNEWS_1_1:
        return
    if (isinstance(dec_case, FermionDileptonDecay) and dec_case.vector_off_shell and dec_case.scalar_off_shell
            and dec_case.HNLtype.lower() == "dirac" and dec_case.Sih != 0 and dec_case.Dp != 0):
        raise NotImplementedError("DarkNews's Dirac three-body rate is wrong with a pseudoscalar h' lepton coupling")


# One DarkNews decay case, dec_case, as a SIREN decay: its signature, its
# widths, the density of its final states, and a sampler of them.
class PyDarkNewsDecay(DarkNewsDecay):
    def __init__(self, dec_case):
        DarkNewsDecay.__init__(self)  # C++ constructor
        refuse_unsupported_decay(dec_case)
        self.dec_case = dec_case

        # Set by assign_helicity_cases
        self.helicity_siblings = None
        self.projectile_helicity = None
        self.conjugate_hnl = False

        # Three-body decay: decay_integrator, a vegas.Integrator of DarkNews's
        # integrand (SamplePS reuses it) or DarkNews's integration result (VEGAS
        # estimate in "diff_decay_rate_0"); decay_norm, its normalization;
        # PS_samples, weighted points of the unit hypercube (columns), with
        # weights PS_weights and their running sum PS_weights_CDF.
        self.decay_integrator = None
        self.decay_norm = None
        self.PS_samples = None
        self.PS_weights = None
        self.PS_weights_CDF = None
        # set with the width (HelicityStateWidth) and pickled, but not read
        self.total_width = None

    # A restored decay (pickle.load, a SIREN archive) passes the check of a new one.
    def __setstate__(self, state):
        DarkNewsDecay.__setstate__(self, state)
        refuse_unsupported_decay(self.dec_case)

    # Load the decay integrator saved in table_dir, if it was saved for this
    # decay's model; create table_dir if missing.
    def load_from_table(self, table_dir):
        if not os.path.exists(table_dir):
            try:
                os.makedirs(table_dir, exist_ok=False)
            except OSError:
                raise RuntimeError("Directory '%s' cannot be created" % table_dir)

        decay_file = os.path.join(table_dir, "decay.pkl")
        if os.path.isfile(decay_file):
            with open(decay_file, "rb") as f:
                stored = pickle.load(f)
            if stored.get("model") == saved_model.model_parameters(self.dec_case):
                self.decay_norm = stored["decay_norm"]
                self.decay_integrator = stored["decay_integrator"]
            else:
                warnings.warn("%s holds the integral of another model. It is not used; the "
                              "integral is computed for this model." % decay_file)

    def save_to_table(self, table_dir):
        with open(os.path.join(table_dir, "decay.pkl"),'wb') as f:
            pickle.dump({
                "model": saved_model.model_parameters(self.dec_case),
                "decay_integrator": self.decay_integrator,
                "decay_norm": self.decay_norm
            }, f)

    # Pickling stores this dict, and loading restores it as the object's __dict__.
    def get_representation(self):
        return {"decay_integrator": self.decay_integrator,
                # set only on objects restored from old controller pickles
                "decay_dict": getattr(self, "decay_dict", None),
                "decay_norm": self.decay_norm,
                "dec_case": self.dec_case,
                "PS_samples": self.PS_samples,
                "PS_weights": self.PS_weights,
                "PS_weights_CDF": self.PS_weights_CDF,
                "total_width": self.total_width,
                # getattr: objects pickled by earlier versions lack these
                "helicity_siblings": getattr(self, "helicity_siblings", None),
                "conjugate_hnl": getattr(self, "conjugate_hnl", False),
                "projectile_helicity": getattr(self, "projectile_helicity", None),
                "_helicity_state_width": getattr(self, "_helicity_state_width", None),
               }

    def SetIntegratorAndNorm(self, decay_norm, decay_integrator):
        self.decay_norm = decay_norm
        self.decay_integrator = decay_integrator

    # SIREN's type of a DarkNews neutrino; its antiparticle when conjugate_hnl.
    def _neutrino_type(self, particle):
        pdg = int(particle.pdgid)
        return Particle.ParticleType(-pdg if getattr(self, "conjugate_hnl", False) else pdg)

    def GetPossibleSignatures(self):
        signature = dataclasses.InteractionSignature()
        signature.primary_type = self._neutrino_type(self.dec_case.nu_parent)
        signature.target_type = Particle.ParticleType.Decay
        signature.secondary_types = [self._neutrino_type(self.dec_case.nu_daughter)] + [
            Particle.ParticleType(p.pdgid) for p in self.dec_case.secondaries
        ]
        return [signature]

    def GetPossibleSignaturesFromParent(self, primary_type):
        return self.GetPossibleSignatures() if primary_type == self._neutrino_type(self.dec_case.nu_parent) else []

    # ------------------------------------------------------------------ widths

    # Width this case adds to the parent's total width (lifetime), visible or not.
    def TotalDecayWidthAllFinalStates(self, arg1):
        record = None
        if isinstance(arg1, dataclasses.InteractionRecord):
            record = arg1
            primary = arg1.signature.primary_type
        elif isinstance(arg1, dataclasses.Particle.ParticleType):
            primary = arg1
        else:
            print("Incorrect function call to TotalDecayWidthAllFinalStates!")
            exit(0)
        if primary != self._neutrino_type(self.dec_case.nu_parent):
            return 0
        return self.HelicityFraction(record) * self.HelicityStateWidth()

    # Width to the final state of `record`; for a parent type, all final states.
    def TotalDecayWidth(self, arg1):
        if isinstance(arg1, dataclasses.Particle.ParticleType):
            return self.TotalDecayWidthAllFinalStates(arg1)
        record = arg1
        sig = self.GetPossibleSignatures()[0]
        if (
            (record.signature.primary_type != sig.primary_type)
            or (record.signature.target_type != sig.target_type)
            or (len(record.signature.secondary_types) != len(sig.secondary_types))
            or (
                np.any(
                    [
                        record.signature.secondary_types[i] != sig.secondary_types[i]
                        for i in range(len(sig.secondary_types))
                    ]
                )
            )
        ):
            return 0
        # DarkNews takes BR(Z' or h' -> this pair) = 1 for an on-shell mediator;
        # one without lepton couplings cannot decay to it: zero visible width.
        dec = self.dec_case
        if isinstance(dec, FermionDileptonDecay):
            if dec.vector_on_shell and dec.scalar_off_shell and dec.Dv == 0 and dec.Da == 0:
                return 0
            if dec.vector_off_shell and dec.scalar_on_shell and dec.Ds == 0 and dec.Dp == 0:
                return 0
        return self.HelicityFraction(record) * self.HelicityStateWidth()

    # Fraction of the parent's decays this case describes: 1 for the case of its
    # helicity, 0 for the others, an equal share if the helicity cannot be matched.
    def HelicityFraction(self, record=None):
        siblings = getattr(self, "helicity_siblings", None)
        if siblings is None:
            if not getattr(self, "_warned_unknown_helicity", False):
                self._warned_unknown_helicity = True
                warnings.warn(
                    "assign_helicity_cases was not called on this PyDarkNewsDecay: "
                    "it applies to every parent helicity, so the widths of decay "
                    "cases that differ only in h_parent add up",
                    RuntimeWarning,
                )
            return 1.0
        projectile_helicity = getattr(self, "projectile_helicity", None)
        helicity = 0.0 if record is None else record.primary_helicity
        if helicity == 0 or projectile_helicity is None:
            # no helicity, or no projectile to relate it to h_parent: unpolarized
            return 1.0 / siblings
        # The record holds the physical helicity -h_upscattered * (projectile
        # helicity) (PyDarkNewsCrossSection.SecondaryHelicities); DarkNews's case
        # has h_parent = h_upscattered, for neutrino and antineutrino beams alike.
        return 1.0 if np.isclose(-helicity / projectile_helicity, self.dec_case.h_parent) else 0.0

    # True when the parent's l- and l+ swap roles relative to DarkNews's decay
    # case, which describes an N made by a neutrino: by CP, an N-bar of helicity
    # h with l+ at p and l- at q decays like an N of helicity -h with l- at p and
    # l+ at q (HelicityFraction picks the case of opposite helicity). True for an
    # N-bar (also a decay-only N4Bar without a projectile) and a Majorana N from
    # an antineutrino beam; an unpolarized Majorana N decays the same either way.
    def _leptons_exchanged(self):
        if getattr(self, "conjugate_hnl", False):
            return True
        projectile_helicity = getattr(self, "projectile_helicity", None)
        return projectile_helicity is not None and projectile_helicity > 0

    # Full width to this final state of a parent in this helicity state, cached in
    # _helicity_state_width (total_width in old pickles lacks the on-shell correction).
    def HelicityStateWidth(self):
        width = getattr(self, "_helicity_state_width", None)
        if width is None:
            width = self._compute_helicity_state_width()
            self._helicity_state_width = width
            self.total_width = width
        if not width >= 0:  # also NaN, and a width restored from a pickle
            raise ValueError("DarkNews decay width %g GeV is not a nonnegative number" % width)
        return width

    def _compute_helicity_state_width(self):
        dec = self.dec_case
        if isinstance(dec, FermionDileptonDecay) and dec.vector_on_shell and dec.scalar_off_shell:
            # Integral of DarkNews's diff_gamma_Ni_to_Nj_V, the rate its generator
            # uses: g^2 m_N^3 / (32 pi m_V^2) (1 - r^2)^2 (1 + 2 r^2), r = m_V / m_N,
            # for a chiral coupling. Before DarkNews 1.0, total_width() (gamma_Ni_to_Nj_V)
            # is smaller by (m_N / m_V)^2. Linear in cos(theta): the quadrature is exact.
            cost, weights = np.polynomial.legendre.leggauss(8)
            diff = self._two_body_shape(cost)
            return float(np.real(np.sum(weights * diff)))
        if isinstance(dec, FermionDileptonDecay) and dec.vector_off_shell and dec.scalar_off_shell:
            # the saved VEGAS estimate, in decay_integrator or, in old controller
            # pickles, decay_dict (decay_integrator then holds a sampler without one)
            integral = None
            for stored in (getattr(self, "decay_dict", None), self.decay_integrator):
                try:
                    integral = stored["diff_decay_rate_0"].mean
                    break
                except (TypeError, KeyError, AttributeError):
                    continue
            if integral is not None and self.decay_norm is not None:
                width = integral * self.decay_norm["diff_decay_rate_0"]
            else:
                try:
                    width, dec_norm, dec_integrator = dec.total_width(
                        return_norm=True, return_dec=True
                    )
                    self.SetIntegratorAndNorm(dec_norm, dec_integrator)
                except TypeError:
                    # DarkNews versions whose total_width takes no return flags
                    width = dec.total_width()
            return float(np.real(width))
        return float(np.real(dec.total_width()))

    # ----------------------------------------------- density of final states

    # Variables of the density DifferentialDecayWidth returns:
    # - N -> nu gamma, N -> nu h' on shell: cost, the cosine of the boson's angle
    #   from the parent's direction of flight, in the parent's rest frame;
    # - N -> nu Z' on shell: cost and the l- direction in the Z' rest frame;
    # - N -> l- l+ nu off shell: DarkNews's t, u, c3, phi34 (_three_body_shape).
    def DensityVariables(self):
        if isinstance(self.dec_case, FermionSinglePhotonDecay):
            return "cost"
        elif isinstance(self.dec_case, FermionDileptonDecay):
            if self.dec_case.vector_on_shell and self.dec_case.scalar_on_shell:
                print("Can't have both the scalar and vector on shell")
                exit(0)
            elif self.dec_case.vector_on_shell and self.dec_case.scalar_off_shell:
                return "cost,cost_lepton,phi_lepton"
            elif self.dec_case.vector_off_shell and self.dec_case.scalar_on_shell:
                return "cost"
            elif self.dec_case.vector_off_shell and self.dec_case.scalar_off_shell:
                return "t,u,c3,phi34"
        else:
            print("%s is not a valid decay class type!" % type(self.dec_case))
            exit(0)
        return ""

    # Density of the final state of `record` in DensityVariables: DarkNews's rate
    # shape at the record's variables, normalized to one, times
    # TotalDecayWidth(record), which includes this case's share of the parents.
    def DifferentialDecayWidth(self, record):
        PN = np.array(record.primary_momentum, dtype=float)  # the parent, in the lab

        if isinstance(self.dec_case, FermionSinglePhotonDecay):
            gamma_idx = 0
            for secondary in record.signature.secondary_types:
                if secondary == dataclasses.Particle.ParticleType.Gamma:
                    break
                gamma_idx += 1
            if gamma_idx >= len(record.signature.secondary_types):
                print("No gamma found in the list of secondaries!")
                exit(0)

            boson = np.array(record.secondary_momenta[gamma_idx], dtype=float)
            nu_idx = 1 - gamma_idx  # the daughter is the other of the two secondaries
            Pnu = np.array(record.secondary_momenta[nu_idx], dtype=float)

        elif isinstance(self.dec_case, FermionDileptonDecay):
            lepminus_idx = -1
            lepplus_idx = -1
            nu_idx = -1
            for idx, secondary in enumerate(record.signature.secondary_types):
                if secondary in _NEGATIVE_LEPTONS:
                    lepminus_idx = idx
                elif secondary in _POSITIVE_LEPTONS:
                    lepplus_idx = idx
                else:
                    nu_idx = idx
            if -1 in [lepminus_idx, lepplus_idx, nu_idx]:
                print("Couldn't find two leptons and a neutrino in the final state!")
                exit(0)
            Pnu = np.array(record.secondary_momenta[nu_idx], dtype=float)
            Plepminus = np.array(record.secondary_momenta[lepminus_idx], dtype=float)
            Plepplus = np.array(record.secondary_momenta[lepplus_idx], dtype=float)
            boson = Plepminus + Plepplus
        else:
            print("%s is not a valid decay class type!" % type(self.dec_case))
            exit(0)
        width = self.TotalDecayWidth(record)
        if width == 0:
            return 0
        # A parent or daughter of another mass: not this decay. Masses stored
        # in the record decide (a parent mass of zero is one not stored): two
        # keV masses differ by less in m^2 than GeV momenta round. The momenta
        # must then lie on the mass shells within their rounding.
        stored_masses = record.secondary_masses
        if record.primary_mass != 0 and not _same_stored_mass(record.primary_mass, self.dec_case.m_parent):
            return 0
        if len(stored_masses) > nu_idx and not _same_stored_mass(stored_masses[nu_idx], self.dec_case.m_daughter):
            return 0
        if not _on_mass_shell(PN, self.dec_case.m_parent, PN[0]):
            return 0
        if not _on_mass_shell(Pnu, self.dec_case.m_daughter, PN[0]):
            return 0
        boson_mass = self._two_body_boson_mass()
        if boson_mass is not None:
            # on shell, the lepton pair has the mediator's mass
            if isinstance(self.dec_case, FermionDileptonDecay):
                if not _on_mass_shell(boson, boson_mass, PN[0]):
                    return 0
            cos_boson = _rest_frame_cosine(PN, self.dec_case.m_parent, boson)
            shape = self._two_body_shape(cos_boson)
            if isinstance(self.dec_case, FermionDileptonDecay) and self.dec_case.vector_on_shell:
                shape = shape * self._zprime_lepton_density(PN, Pnu, Plepminus, Plepplus)
                # conditioned on a massive daughter's stored helicity, if any
                helicities = record.secondary_helicities
                if self.dec_case.m_daughter > 0 and len(helicities) > 0 and helicities[nu_idx] != 0:
                    sign = +1 if helicities[nu_idx] > 0 else -1
                    shape = shape * self._daughter_helicity_probability(PN, Pnu, sign, Plepminus, Plepplus)
        else:
            # the leptons in DarkNews's roles (_leptons_exchanged)
            if self._leptons_exchanged():
                Plepminus, Plepplus = Plepplus, Plepminus
            shape = self._three_body_shape(PN, Plepminus, Plepplus, Pnu)
        return width * float(np.real(shape)) / self._differential_width_integral()

    # Integral of DifferentialDecayWidth's shape over its variables; computed once.
    def _differential_width_integral(self):
        integral = getattr(self, "_differential_integral", None)
        if integral is not None:
            return integral
        if self._two_body_boson_mass() is not None:
            # at most linear in cos(theta): the quadrature is exact (the l-
            # density of an on-shell Z' integrates to one by itself)
            cost, weights = np.polynomial.legendre.leggauss(8)
            integral = np.sum(weights * self._two_body_shape(cost))
        else:
            # the width integrates this same shape over (t, u, c3, phi34)
            integral = self.HelicityStateWidth()
        self._differential_integral = float(np.real(integral))
        return self._differential_integral

    # Mass of X in N -> nu X: zero for a photon, the mediator's mass for an
    # on-shell Z' or h'; None for the three-body decay.
    def _two_body_boson_mass(self):
        dec = self.dec_case
        if isinstance(dec, FermionSinglePhotonDecay):
            return 0.0
        if isinstance(dec, FermionDileptonDecay):
            if dec.vector_on_shell and dec.scalar_on_shell:
                raise NotImplementedError("DarkNews has no decay with both mediators on shell")
            if dec.vector_on_shell:
                return dec.mzprime
            if dec.scalar_on_shell:
                return dec.mhprime
        return None

    # DarkNews's differential width of N -> nu X (X a photon, or an on-shell Z'
    # or h') in cost, the cosine of the angle of X from the parent's direction of
    # flight in its rest frame. DarkNews >= 1.0 takes the daughter's cosine, -cost,
    # in all three formulas; before 1.0 only the vector formula did.
    # dec_case.differential_width's factor Gamma(X -> l+ l-) is left out: it is
    # constant in angle and, from deV or deS alone, zero for a deA-only mediator.
    def _two_body_shape(self, cost):
        dec = self.dec_case
        cost_photon_scalar = -cost if _DARKNEWS_VERSION >= (1, 0) else cost
        if isinstance(dec, FermionSinglePhotonDecay):
            return decay_rates.diff_gamma_Ni_to_Nj_gamma(
                cost=cost_photon_scalar, vertex_ij=dec.Tih, mi=dec.m_parent, mj=dec.m_daughter,
                HNLtype=dec.HNLtype, h=dec.h_parent)
        if dec.vector_on_shell:
            if str(dec.HNLtype).lower() == "majorana":
                # Isotropic: DarkNews's diff_gamma_Ni_to_Nj_V,
                #     m_N sqrt(lambda) / (32 pi v^2)
                #     * [6 r v^2 Re(g^2) + |g|^2 (r^4 + (v^2 - 2) r^2 - 2 v^4 + v^2 + 1)],
                # g = Dih, r = m_k / m_N, v = m_Z' / m_N, lambda = plus * minus. That
                # function raises for a complex g in DarkNews 0.4.8, so the bracket is
                # written as the axial (Re g) plus vector (Im g) rates: both nonnegative,
                # the second vanishing at threshold (minus = 0) without a cancellation.
                r = dec.m_daughter / dec.m_parent
                v = dec.mzprime / dec.m_parent
                plus = (1 + r - v) * (1 + r + v)
                minus = (1 - r - v) * (1 - r + v)
                g = dec.Dih
                bracket = (g.real**2 * plus * ((1 - r)**2 + 2*v**2)
                           + g.imag**2 * minus * ((1 + r)**2 + 2*v**2))
                rate = dec.m_parent * np.sqrt(plus * minus) * bracket / (32 * np.pi * v**2)
                return np.full_like(cost, rate, dtype=float)
            return decay_rates.diff_gamma_Ni_to_Nj_V(
                cost=-cost, vertex_ij=dec.Dih, mi=dec.m_parent, mj=dec.m_daughter,
                mV=dec.mzprime, HNLtype=dec.HNLtype, h=dec.h_parent)
        return decay_rates.diff_gamma_Ni_to_Nj_S(
            cost=cost_photon_scalar, vertex_ij=dec.Sih, mi=dec.m_parent, mj=dec.m_daughter,
            mS=dec.mhprime, HNLtype=dec.HNLtype, h=dec.h_parent)

    # DarkNews's differential width of N -> l- l+ nu (off-shell mediators) at the
    # momenta of a final state, in the variables of DarkNews's integrand and
    # generator (phase_space.three_body_decay), in the parent's rest frame:
    #     t = (p_l- + p_l+)^2,   u = (p_l- + p_nu)^2,
    #     c3 = cosine of the l+ angle from the parent's direction of flight,
    #     phi34 = azimuth of the nu about the l+ direction.
    # phi34 enters through the nu angle c4 = c3 c34 - s3 s34 cos(phi34), c34 fixed
    # by t and u, and from DarkNews 1.1 through a T-odd term in sin(phi34), present
    # for couplings with a relative phase or Dp != 0.
    # DarkNews 0.4.8's differential_width passes p_l-.p_l+ and
    # p_l-.p_nu as t and u, and an azimuth difference as phi34, so it is not used.
    # Zero outside phase space; leptons in DarkNews's roles (_leptons_exchanged).
    def _three_body_shape(self, parent, lepton_minus, lepton_plus, daughter):
        dec = self.dec_case
        m1, m2, m3, m4 = dec.m_parent, dec.mm, dec.mp, dec.m_daughter
        # as products of the momenta, which stay accurate when one of them is soft
        t = m2**2 + m3**2 + 2 * _dot(lepton_minus, lepton_plus)
        u = m2**2 + m4**2 + 2 * _dot(lepton_minus, daughter)
        c3 = _rest_frame_cosine(parent, m1, lepton_plus)
        c4 = _rest_frame_cosine(parent, m1, daughter)

        # Rounding can put t or u of an edge final state beyond its limits (by a
        # few eps E_parent^2; DarkNews's u limits by a few eps m1^4 / t). Within
        # `tolerance` it is moved `margin` inside (or to the middle of a narrower
        # range), where the rate is finite; further out it is not a final state.
        rounding = 16 * np.finfo(float).eps
        tolerance = 1e-9 * parent[0] ** 2

        def onto_range(value, low, high, margin):
            if value < low - tolerance or value > high + tolerance:
                return None
            margin = min(margin, 0.5 * (high - low))
            return min(max(value, low + margin), high - margin)

        t = onto_range(t, phase_space.three_body_tmin(m1, m2, m3, m4), phase_space.three_body_tmax(m1, m2, m3, m4),
                       rounding * m1**2)
        if t is None:
            return 0.0
        u = onto_range(u, phase_space.three_body_umin(m1, m2, m3, m4, t), phase_space.three_body_umax(m1, m2, m3, m4, t),
                       rounding * m1**4 / t)
        if u is None:
            return 0.0

        # l+ and nu energies in the parent's rest frame and c34, from t and u
        energy3 = (m1**2 + m3**2 - u) / (2 * m1)
        energy4 = (m1**2 + m4**2 - t) / (2 * m1)
        c34 = (t + u - m2**2 - m1**2 + 2 * energy3 * energy4) / (
            2 * np.sqrt(energy3**2 - m3**2) * np.sqrt(energy4**2 - m4**2))
        # phi34 from c4 = c3 c34 - s3 s34 cos(phi34), with the sign of z.(k3 x k4),
        # k3 the l+ and k4 the daughter. The triple product involves only components
        # transverse to the flight axis, so lab momenta give the rest-frame sign.
        sines = np.sqrt(max((1 - c3**2) * (1 - c34**2), 0.0))
        cos_phi34 = np.clip((c3 * c34 - c4) / sines, -1.0, 1.0) if sines > 0 else 1.0
        handedness = _flight_axis(parent) @ np.cross(lepton_plus[1:], daughter[1:])
        phi34 = np.copysign(np.arccos(cos_phi34), handedness)
        v = m1**2 + m2**2 + m3**2 + m4**2 - t - u
        return decay_rates.diff_gamma_Ni_to_Nj_ell_ell([t, u, v, c3, phi34], dec)

    # --------------------------------------- Z' -> l- l+ with the Z' on shell

    # Z' -> l- l+ after N -> nu Z' with the Z' on shell. The parent's
    # polarization makes the pair anisotropic in the Z' rest frame (DarkNews's
    # generator decays it isotropically). Summed over final spins, |M|^2 = 8 W,
    #
    #     W = (cV + cA)^2 (k.p1)(Q.p2) + (cV - cA)^2 (k.p2)(Q.p1)
    #         + m_l^2 [cV^2 (k.Q) - 2 cA^2 (k.q)(Q.q) / m_Z'^2],
    #
    # with k the daughter, p1 the l-, p2 the l+, q = p1 + p2, cV, cA DarkNews's
    # Dv, Da, and Q = P - m_N s for the parent of momentum P and spin
    # s = (0, h_parent n) in its rest frame, n its direction of flight (z at
    # rest). Vertices: ubar(k) gamma^mu P_L u(P), ubar(p1) gamma^nu (cV - cA gamma^5) v(p2).
    # tests/python/test_darknews_zprime_polarization.py checks W. Before DarkNews 1.1
    # its three-body |M|^2 lacks the cA^2 m_l^2 term (its Z' propagator omits q q / m_Z'^2).
    #
    # W is a sum of channels (Q, exchange), exchange swapping l- and l+:
    # - a parent with _leptons_exchanged has exchange set (matters only if cA != 0);
    # - a Majorana parent adds Q = P + m_N s with the opposite exchange (vertex
    #   gamma^mu P_R). For a massive daughter the two interfere: with the vertex
    #   gamma^mu (g P_L - g* P_R), g = Dih (real in DarkNews's Majorana width),
    #   |M|^2 = 8 |g|^2 W and W gains
    #       Re(g^2)/|g|^2 { 2 m_N m_k [(cV^2 + cA^2) p1.p2 + (2 cV^2 - cA^2) m_l^2]
    #                       - 4 m_k cV cA [(P.p1)(s.p2) - (P.p2)(s.p1)] }
    #       + Im(g^2)/|g|^2 4 m_k cV cA det(P, s, p1, p2),
    #   s the physical spin and det the determinant with the contravariant vectors
    #   as rows (m_N s.(p1 x p2) at rest), which is odd under reflecting the
    #   leptons in the plane of s and the Z', so it adds nothing to the width.

    # What W needs, in the parent's rest frame with direction of flight
    # `flight_axis`: cv, ca, m_lepton, m_zprime; channels, a list of
    # (Q, exchange); interference, None or, for a Majorana parent with a
    # massive daughter, its coefficients constant, in_plane and out_of_plane,
    # P at rest, the physical spin s and g / |g|.
    def _zprime_decay(self, flight_axis):
        dec = self.dec_case
        if not np.isclose(dec.mm, dec.mp):
            raise NotImplementedError("Z' -> l- l+ with unequal lepton masses")
        cv, ca = float(np.real(dec.Dv)), float(np.real(dec.Da))
        if cv == 0 and ca == 0:
            raise ValueError("DarkNews decay through an on-shell Z' that does not couple to the charged leptons")

        m = dec.m_parent
        at_rest = np.array([m, 0.0, 0.0, 0.0])
        spin = np.concatenate([[0.0], dec.h_parent * np.asarray(flight_axis, dtype=float)])
        antiparticle = self._leptons_exchanged()
        channels = [(at_rest - m * spin, antiparticle)]
        interference = None
        if str(dec.HNLtype).lower() == "majorana":
            channels.append((at_rest + m * spin, not antiparticle))
            if dec.m_daughter > 0 and dec.Dih != 0:
                # The interference term as
                #     constant - in_plane [(P.p1)(s.p2) - (P.p2)(s.p1)]
                #     + out_of_plane det(P, s, p1, p2);
                # constant uses p1.p2 = m_Z'^2 / 2 - m_l^2 on shell, and the other
                # two terms average to zero over the l- direction.
                phase = (dec.Dih / abs(dec.Dih)) ** 2  # g^2 / |g|^2
                spin_coefficient = 4 * dec.m_daughter * cv * ca
                interference = SimpleNamespace(
                    parent=at_rest,
                    # physical spin: h_parent is that of the N made by a neutrino,
                    # opposite to the parent's own for one made by an antineutrino
                    spin=-spin if antiparticle else spin,
                    constant=m * dec.m_daughter * phase.real * (
                        (cv**2 + ca**2) * dec.mzprime**2 + 2 * (cv**2 - 2 * ca**2) * dec.mm**2),
                    in_plane=phase.real * spin_coefficient,
                    out_of_plane=phase.imag * spin_coefficient,
                    coupling=dec.Dih / abs(dec.Dih),  # g / |g|
                )
        return SimpleNamespace(cv=cv, ca=ca, m_lepton=dec.mm, m_zprime=dec.mzprime, channels=channels,
                               interference=interference)

    # One channel's term of W for the daughter k, the l- p1 and the l+ p2; linear in k.
    @staticmethod
    def _zprime_channel_weight(zprime, k, Q, exchange, p1, p2):
        cv, ca, m_lepton, m_zprime = zprime.cv, zprime.ca, zprime.m_lepton, zprime.m_zprime
        q = p1 + p2
        a, b = (p2, p1) if exchange else (p1, p2)
        return (
            (cv + ca) ** 2 * _dot(k, a) * _dot(Q, b)
            + (cv - ca) ** 2 * _dot(k, b) * _dot(Q, a)
            + m_lepton**2 * (cv**2 * _dot(k, Q) - 2.0 * ca**2 * _dot(k, q) * _dot(Q, q) / m_zprime**2)
        )

    # W for the daughter k, the l- p1 and the l+ p2, all in the parent's rest frame.
    @staticmethod
    def _zprime_weight(zprime, k, p1, p2):
        total = sum(PyDarkNewsDecay._zprime_channel_weight(zprime, k, Q, exchange, p1, p2)
                    for Q, exchange in zprime.channels)
        term = zprime.interference
        if term is not None:
            P, s = term.parent, term.spin
            total += term.constant - term.in_plane * (_dot(P, p1) * _dot(s, p2) - _dot(P, p2) * _dot(s, p1))
            # det(P, s, p1, p2) in the parent's rest frame, where P = (m_N, 0)
            total += term.out_of_plane * P[0] * (s[1:] @ np.cross(p1[1:], p2[1:]))
        return total

    # Density W / (4 pi <W>) of the l- direction per unit solid angle in the Z'
    # rest frame given the Z' and the daughter (lab momenta), <W> the mean over
    # l- directions. Phase space is flat in it for a narrow Z', so the final-state
    # density is _two_body_shape times this; _sample_zprime_leptons draws from W.
    def _zprime_lepton_density(self, parent, daughter, lepton_minus, lepton_plus):
        to_rest = -parent[1:] / self.dec_case.m_parent
        k, p1, p2 = (_boost(p, to_rest) for p in (daughter, lepton_minus, lepton_plus))
        q = p1 + p2
        zprime = self._zprime_decay(_flight_axis(parent))
        w = self._zprime_weight(zprime, k, p1, p2)
        # <W> = C [k.Q + 2 (k.q)(Q.q) / m_Z'^2] for each channel, with
        # C = [cV^2 (m_Z'^2 + 2 m_l^2) + cA^2 (m_Z'^2 - 4 m_l^2)] / 6
        cv, ca, m_lepton, m_zprime = zprime.cv, zprime.ca, zprime.m_lepton, zprime.m_zprime
        c = (cv**2 * (m_zprime**2 + 2 * m_lepton**2) + ca**2 * (m_zprime**2 - 4 * m_lepton**2)) / 6.0
        mean = sum(c * (_dot(k, Q) + 2.0 * _dot(k, q) * _dot(Q, q) / m_zprime**2) for Q, _ in zprime.channels)
        if zprime.interference is not None:
            mean += zprime.interference.constant
        if not mean > 0:
            raise ValueError("Z' -> l- l+ density with a vanishing normalization")
        return w / (4.0 * np.pi * mean)

    # Probability that the massive daughter N' of N -> N' Z'(-> l- l+), Z' on
    # shell, has physical helicity `helicity` (+1 or -1) along its lab direction
    # of flight, as its own decay reads it, given the lab momenta of N, N' and the
    # leptons. Each channel contributes W(K) / 2 with K = k - m_k s_k (k + m_k s_k
    # with exchange), s_k the N' spin; the Majorana interference comes from Dirac
    # traces. Coherence between the helicities is not kept, so the N' decay is
    # azimuthally symmetric about its direction.
    def _daughter_helicity_probability(self, parent, daughter, helicity, lepton_minus, lepton_plus):
        dec = self.dec_case
        m, m_k = dec.m_parent, dec.m_daughter
        zprime = self._zprime_decay(_flight_axis(parent))
        to_rest = -parent[1:] / m
        k = _boost(daughter, to_rest)
        p1, p2 = _boost(lepton_minus, to_rest), _boost(lepton_plus, to_rest)
        # the spin four-vector of positive helicity, (|k|, E k^) / m_k in the lab
        lab_spin = np.concatenate([[np.linalg.norm(daughter[1:])], daughter[0] * _flight_axis(daughter)]) / m_k
        s_k = _boost(lab_spin, to_rest)

        rates = {}
        for sign in (+1, -1):
            if zprime.interference is not None:
                rate = self._majorana_polarized_weight(zprime, k, sign * s_k, p1, p2)
            else:
                rate = 0.0
                for Q, exchange in zprime.channels:
                    K = k + sign * m_k * s_k if exchange else k - sign * m_k * s_k
                    rate += 0.5 * self._zprime_channel_weight(zprime, K, Q, exchange, p1, p2)
            rates[sign] = max(rate, 0.0)  # rounding can push a zero rate below zero
        total = rates[+1] + rates[-1]
        if not total > 0:
            return 0.5  # |M|^2 vanishes at these momenta
        return rates[helicity] / total

    # |M|^2, up to a constant, of a Majorana N -> N' Z'(-> l- l+) with the N' in
    # spin state s_k and the N in its physical spin s, summed over lepton spins,
    # from Dirac traces in the parent's rest frame, with the vertices of W.
    # Summed over s_k it is proportional to W, interference included.
    @staticmethod
    def _majorana_polarized_weight(zprime, k, s_k, p1, p2):
        def slash(p):  # gamma^mu p_mu
            return np.einsum("m,mij->ij", _METRIC @ np.asarray(p, dtype=float), _GAMMA)

        def bar(matrix):  # gamma^0 M^dagger gamma^0
            return _GAMMA[0] @ matrix.conj().T @ _GAMMA[0]

        term = zprime.interference
        g = term.coupling  # g / |g|: only its phase matters for the ratio of the helicities
        m_parent, m_k = term.parent[0], np.sqrt(max(_dot(k, k), 0.0))  # the parent is at rest
        m_lepton, m_zprime = zprime.m_lepton, zprime.m_zprime
        # the vertices gamma^mu Gamma of the N line and of the lepton line
        vertex = [gamma @ (g * _PL - np.conj(g) * _PR) for gamma in _GAMMA]
        lepton_vertex = [gamma @ (zprime.cv * _I4 - zprime.ca * _G5) for gamma in _GAMMA]
        # spin projectors (p-slash + m)(1 + gamma^5 s-slash) / 2 of the N' and the N
        daughter = (slash(k) + m_k * _I4) @ (_I4 + _G5 @ slash(s_k)) / 2
        parent = (slash(term.parent) + m_parent * _I4) @ (_I4 + _G5 @ slash(term.spin)) / 2
        # the traces of the N line, H^{mu nu}, and of the lepton line, L^{mu nu}
        hadronic = np.einsum("mij,nji->mn", np.array([daughter @ v for v in vertex]),
                             np.array([parent @ bar(v) for v in vertex]))
        lepton = np.einsum("mij,nji->mn",
                           np.array([(slash(p1) + m_lepton * _I4) @ v for v in lepton_vertex]),
                           np.array([(slash(p2) - m_lepton * _I4) @ bar(v) for v in lepton_vertex]))
        # joined by the numerator of the on-shell Z' propagator at both ends
        q = _METRIC @ (p1 + p2)
        projector = -_METRIC + np.outer(q, q) / m_zprime**2
        return float(np.real(np.einsum("mn,ab,ma,nb->", hadronic, lepton, projector, projector)))

    # ---------------------------------------------------------------- sampling

    def SampleRecordFromDarkNews(self, record, random):
        if self._two_body_boson_mass() is not None:
            self._sample_two_body(record, random)
        else:
            self._sample_three_body(record, random)
        return record

    # N -> nu X in the parent's rest frame, boosted to the lab: the angle of X from
    # DifferentialDecayWidth's shape (linear in cos(theta) for a spin-1/2 parent,
    # so fixed by its end points), uniform azimuth; then Z' -> l- l+ from W, or
    # h' -> l- l+ isotropic (spin 0). A massive daughter gets a helicity with a Z' only.
    def _sample_two_body(self, record, random):
        dec = self.dec_case
        m_boson = self._two_body_boson_mass()
        parent = np.array(record.primary_momentum, dtype=float)
        axis = _flight_axis(parent)
        to_lab = parent[1:] / dec.m_parent

        # the shape at cos(theta) = +1 and -1: finite and, up to rounding, not negative
        endpoints = np.asarray(self._two_body_shape(np.array([1.0, -1.0])))
        scale = np.max(np.abs(endpoints))
        tol = 64 * np.finfo(float).eps * scale
        if (not np.all(np.isfinite(endpoints)) or np.any(np.abs(endpoints.imag) > tol)
                or np.any(endpoints.real < -tol) or scale == 0):
            raise ValueError("DarkNews decay requires finite, nonnegative angular rates")
        forward, backward = np.maximum(0., endpoints.real) / scale
        # cos(theta) of X with density (1 + slope cos(theta)) / 2 on [-1, 1], by
        # inverting its CDF in a form exact as slope -> 0
        slope = min(1.0, max(-1.0, (forward - backward) / (forward + backward)))
        c = 2.0 - slope - 4.0 * random.Uniform(0, 1)
        cos_boson = -c / (1.0 + np.sqrt(max(0.0, 1.0 - slope * c)))
        direction = _direction(axis, cos_boson, random.Uniform(0, 2 * np.pi))
        boson, daughter = _two_body_rest_momenta(dec.m_parent, m_boson, dec.m_daughter, direction)

        index = _secondary_indices(record.signature.secondary_types)
        secondaries = record.get_secondary_particle_records()
        secondaries[index["daughter"]].four_momentum = _boost(daughter, to_lab)
        secondaries[index["daughter"]].mass = dec.m_daughter
        if "photon" in index:
            secondaries[index["photon"]].four_momentum = _boost(boson, to_lab)
            secondaries[index["photon"]].mass = 0
            return
        if dec.vector_on_shell:
            lepton_minus, lepton_plus = self._sample_zprime_leptons(boson, daughter, axis, random)
        else:
            # h' -> l- l+, isotropic in the h' rest frame
            lepton_direction = _direction(np.array([0.0, 0.0, 1.0]), random.Uniform(-1, 1), random.Uniform(0, 2 * np.pi))
            lepton_minus, lepton_plus = _two_body_rest_momenta(m_boson, dec.mm, dec.mp, lepton_direction)
            lepton_minus = _boost(lepton_minus, boson[1:] / m_boson)
            lepton_plus = _boost(lepton_plus, boson[1:] / m_boson)
        secondaries[index["lepton_minus"]].four_momentum = _boost(lepton_minus, to_lab)
        secondaries[index["lepton_minus"]].mass = dec.mm
        secondaries[index["lepton_plus"]].four_momentum = _boost(lepton_plus, to_lab)
        secondaries[index["lepton_plus"]].mass = dec.mp
        if dec.vector_on_shell and dec.m_daughter > 0:
            # the daughter's helicity given the lepton directions, drawn after
            # the momenta (one more random number per decay)
            negative = self._daughter_helicity_probability(
                parent, _boost(daughter, to_lab), -1, _boost(lepton_minus, to_lab), _boost(lepton_plus, to_lab))
            secondaries[index["daughter"]].helicity = -0.5 if random.Uniform(0, 1) < negative else 0.5

    # Z' -> l- l+ given the Z' (boson) and the daughter in the parent's rest
    # frame, returning l- and l+ there. A uniform l- direction n in the Z' rest
    # frame, where l- = (E, p n) and l+ = (E, -p n), is kept with probability
    # W(n) / bound. With 3-vectors k, u, b and -(k.n)(u.n) <= (|k||u| - k.u) / 2,
    #     W(n) = a0 + b.n - p^2 (k.n)(u.n) <= a0 + |b| + p^2 (|k||u| - k.u) / 2.
    # A Majorana parent's interference term adds to a0 and b.
    def _sample_zprime_leptons(self, boson, daughter, axis, random, max_tries=100000):
        zprime = self._zprime_decay(axis)
        cv, ca, m_lepton, m_zprime = zprime.cv, zprime.ca, zprime.m_lepton, zprime.m_zprime
        energy = m_zprime / 2.0
        p = np.sqrt(max(0.0, energy**2 - m_lepton**2))
        to_zprime_rest = -boson[1:] / m_zprime

        k = _boost(daughter, to_zprime_rest)
        a0, b, u = 0.0, np.zeros(3), np.zeros(3)
        for Q, exchange in zprime.channels:
            Q = _boost(Q, to_zprime_rest)
            c1, c2 = (cv + ca) ** 2, (cv - ca) ** 2  # the factors of (k.p1)(Q.p2) and (k.p2)(Q.p1)
            if exchange:
                c1, c2 = c2, c1
            a0 += (c1 + c2) * k[0] * Q[0] * energy**2 + m_lepton**2 * (cv**2 * _dot(k, Q) - 2.0 * ca**2 * k[0] * Q[0])
            b += (c1 - c2) * energy * p * (k[0] * Q[1:] - Q[0] * k[1:])
            u += (c1 + c2) * Q[1:]
        term = zprime.interference
        if term is not None:
            P = _boost(term.parent, to_zprime_rest)
            s = _boost(term.spin, to_zprime_rest)
            a0 += term.constant
            b -= 2 * energy * p * term.in_plane * (P[0] * s[1:] - s[0] * P[1:])
            # in the Z' rest frame det(P, s, p1, p2) = -m_Z' p (P x s).n
            b -= m_zprime * p * term.out_of_plane * np.cross(P[1:], s[1:])
        bound = a0 + np.linalg.norm(b) + 0.5 * p**2 * (np.linalg.norm(k[1:]) * np.linalg.norm(u) - k[1:] @ u)
        if not bound > 0:
            raise ValueError("Z' -> l- l+ with a vanishing angular distribution")

        for _ in range(max_tries):
            n = _direction(np.array([0.0, 0.0, 1.0]), random.Uniform(-1, 1), random.Uniform(0, 2 * np.pi))
            lepton_minus = _boost(np.concatenate([[energy], p * n]), boson[1:] / m_zprime)
            lepton_plus = _boost(np.concatenate([[energy], -p * n]), boson[1:] / m_zprime)
            w = self._zprime_weight(zprime, daughter, lepton_minus, lepton_plus)
            if w > bound * (1.0 + 1e-9) or w < -1e-9 * bound:
                raise RuntimeError("Z' -> l- l+: W = %g outside [0, %g]" % (w, bound))
            if random.Uniform(0, bound) < w:
                return lepton_minus, lepton_plus
        raise RuntimeError("Z' -> l- l+: no direction accepted in %d tries" % max_tries)

    # N -> l- l+ nu off shell: a point of DarkNews's decay integrand from
    # weighted VEGAS samples made once, turned into momenta by DarkNews's generator.
    def _sample_three_body(self, record, random):
        if self.PS_samples is None or self.PS_weights is None:
            # released DarkNews (0.4.8) SamplePS returns samples and weights only
            if isinstance(self.decay_integrator, vg.Integrator):
                self.PS_samples, PS_weights_dict = self.dec_case.SamplePS(existing_integrator=self.decay_integrator)
            else:
                self.PS_samples, PS_weights_dict = self.dec_case.SamplePS()
            self.PS_weights = PS_weights_dict["diff_decay_rate_0"]
            self.PS_weights_CDF = None

        point = self.GetPSSample(random)
        # DarkNews draws the variables the point leaves free with rng(n): n
        # uniform numbers in [0, 1], here from SIREN's random
        uniform = np.frompyfunc(lambda _: random.Uniform(0, 1), 1, 1)
        mc_case = SimpleNamespace(rng=lambda n: uniform(np.empty(n)).astype(float))
        # DarkNews's functions take arrays of points: here one, as a column
        four_momenta = get_decay_momenta_from_vegas_samples(
            np.expand_dims(point, 0).T,
            mc_case,
            self.dec_case,
            np.expand_dims(np.array(record.primary_momentum), 0),
        )
        if not isinstance(self.dec_case, FermionDileptonDecay):
            return
        # DarkNews's leptons in the record's roles (_leptons_exchanged)
        minus, plus = "P_decay_ell_minus", "P_decay_ell_plus"
        if self._leptons_exchanged():
            minus, plus = plus, minus
        index = _secondary_indices(record.signature.secondary_types)
        secondaries = record.get_secondary_particle_records()
        for name, key, mass in (("lepton_minus", minus, self.dec_case.mm),
                                ("lepton_plus", plus, self.dec_case.mp),
                                ("daughter", "P_decay_N_daughter", self.dec_case.m_daughter)):
            secondaries[index[name]].four_momentum = np.squeeze(four_momenta[key])
            secondaries[index[name]].mass = mass

    # A point of PS_samples, drawn with probability proportional to its weight.
    def GetPSSample(self, random):
        if self.PS_weights_CDF is None:
            self.PS_weights_CDF = np.cumsum(self.PS_weights)

        total_weight = self.PS_weights_CDF[-1]
        if total_weight == 0:
            raise ValueError("Total weight is zero, cannot sample")

        x = random.Uniform(0, total_weight)
        # the first point whose cumulative weight reaches x
        PSidx = np.argmax(x - self.PS_weights_CDF <= 0)
        return self.PS_samples[:, PSidx]

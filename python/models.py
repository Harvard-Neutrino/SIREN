"""Base classes for interaction models written in Python.

A subclass of DecayModel or CrossSectionModel declares its particles and its
phase-space measure, and supplies three functions: the rate, the differential
rate, and a sampler that follows the differential rate. The base class derives
the signature methods, FinalStateProbability (differential rate over rate) and
the topology from these.

The measure names the coordinates of the differential rate. It does not fix
the distribution, so each model supplies its own ``sample(record, random)``.
"""

from . import interactions as _interactions
from . import dataclasses as _dataclasses
from . import injection as _injection
from . import particles as _particles
from ._validation import model_secondary_masses
from .errors import ConfigurationError

Particle = _dataclasses.Particle
InteractionSignature = _dataclasses.InteractionSignature
InteractionRecord = _dataclasses.InteractionRecord

PhaseSpaceTopology = _dataclasses.PhaseSpaceTopology
PhaseSpaceMeasure = _dataclasses.PhaseSpaceMeasure
PhaseSpaceMeasureType = _dataclasses.PhaseSpaceMeasureType

# Re-exported so that authors write measures as siren.Measure.SolidAngleRest().
Measure = PhaseSpaceMeasure


def _resolve_type(name_or_type):
    """Resolve a particle name or ParticleType to a ParticleType."""
    if isinstance(name_or_type, Particle.ParticleType):
        return name_or_type
    return _particles.resolve(name_or_type)


_RENAMED = {"parent": "primary", "daughters": "secondaries", "finals": "secondaries"}


def _check_declared(model):
    """Raise TypeError for a model that uses an old attribute name or leaves
    primary or secondaries empty. Attributes may be set in __init__, so the
    check runs once, before a model is used (_validation.audit_overrides)."""
    for old, new in _RENAMED.items():
        if hasattr(model, old):
            raise TypeError("%s: %s is now %s" % (type(model).__name__, old, new))
    if model.primary is None or not model.secondaries:
        raise TypeError("%s must state primary and secondaries" % type(model).__name__)


def _normalize_density_variables(value):
    """Coerce a DensityVariables result to a list of strings.

    Accepts a list/tuple of names or a single comma-or-space-separated string.
    """
    if value is None:
        return []
    if isinstance(value, str):
        parts = value.replace(",", " ").split()
        return list(parts)
    return [str(v) for v in value]


def _topology_from_arity(n_finals):
    """Map a final-state count to a decay topology."""
    if n_finals == 2:
        return PhaseSpaceTopology.Decay2Body
    if n_finals == 3:
        return PhaseSpaceTopology.Decay3Body
    return PhaseSpaceTopology.DecayNBody


class DecayModel(_interactions.Decay):
    """A decay written in Python.

    Class attributes:
        primary: the decaying particle (name, ParticleType or PDG code).
        secondaries: the final-state particles, in the order of the signature.
        measure: the coordinates of differential_width, for example
            Measure.SolidAngleRest().

    Methods to supply:
        partial_width(): width of this final state [GeV].
        differential_width(record): the width per unit of the measure, for
            the kinematics in an InteractionRecord.
        sample(record, random): draw a final state with that density and
            write it to the CrossSectionDistributionRecord. An isotropic
            two-body decay can call self.sample_isotropic(record, random).

    Two instances are equal if they have the same class and the same
    instance attributes. Override ``equal`` to compare otherwise.
    """

    primary = None
    secondaries = ()
    measure = None

    def equal(self, other):
        return type(self) is type(other) and vars(self) == vars(other)

    def SecondaryMasses(self, secondary_types):
        """Registered or built-in daughter masses; override for model parameters."""
        return [_particles.mass(ptype) for ptype in secondary_types]

    # ---- declared metadata -> signature methods ----

    def _signature(self):
        sig = InteractionSignature()
        sig.primary_type = _resolve_type(self.primary)
        sig.target_type = Particle.ParticleType.Decay
        sig.secondary_types = [_resolve_type(t) for t in self.secondaries]
        return sig

    def GetPossibleSignatures(self):
        return [self._signature()]

    def GetPossibleSignaturesFromParent(self, primary_type):
        if _resolve_type(self.primary) == primary_type:
            return [self._signature()]
        return []

    def Topology(self):
        return _topology_from_arity(len(self.secondaries))

    def Measure(self):
        if self.measure is None:
            return PhaseSpaceMeasure.Unspecified()
        return self.measure

    def TopologyForSignature(self, signature):
        # Membership in the advertised set, not equality with the default
        # signature: a subclass may override GetPossibleSignatures to
        # offer more channels, and each keeps the declared measure.
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceTopology.Unspecified
        return _topology_from_arity(len(signature.secondary_types))

    def MeasureForSignature(self, signature):
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceMeasure.Unspecified()
        return self.Measure()

    def DensityVariables(self):
        return _normalize_density_variables(self.density_variables())

    # ---- width overload pair from the single physics hook ----

    def _partial_width_value(self):
        return float(self.partial_width())

    def TotalDecayWidth(self, arg):
        if isinstance(arg, InteractionRecord):
            sig = self._signature()
            rsig = arg.signature
            if (rsig.primary_type != sig.primary_type
                    or rsig.target_type != sig.target_type
                    or list(rsig.secondary_types) != list(sig.secondary_types)):
                return 0.0
            return self._partial_width_value()
        if _resolve_type(self.primary) != arg:
            return 0.0
        return self._partial_width_value()

    def TotalDecayWidthAllFinalStates(self, arg):
        if isinstance(arg, InteractionRecord):
            primary = arg.signature.primary_type
        else:
            primary = arg
        if _resolve_type(self.primary) != primary:
            return 0.0
        return self._partial_width_value()

    def DifferentialDecayWidth(self, record):
        return float(self.differential_width(record))

    def FinalStateProbability(self, record):
        total = self._partial_width_value()
        if total <= 0.0:
            return 0.0
        return float(self.differential_width(record)) / total

    def SampleFinalState(self, record, random):
        self.sample(record, random)

    def sample_isotropic(self, record, random):
        """Sample a two-body decay uniformly in rest-frame solid angle."""
        if (len(self.secondaries) != 2
                or self.Measure().type != PhaseSpaceMeasureType.SolidAngleRest):
            raise ConfigurationError(
                "sample_isotropic requires a two-body SolidAngleRest decay")
        # A model called without a final-state proposal receives a record
        # whose lists of daughter masses and momenta are still empty.
        ir = record.record
        n = len(ir.signature.secondary_types)
        if len(ir.secondary_masses) != n:
            ir.secondary_masses = model_secondary_masses(self, ir.signature.secondary_types)
        if len(ir.secondary_momenta) != n:
            ir.secondary_momenta = [[0.0, 0.0, 0.0, 0.0]] * n
        _injection.Isotropic2BodyProposal().Sample(random, None, ir)
        for secondary, momentum, mass in zip(
                record.get_secondary_particle_records(), ir.secondary_momenta,
                ir.secondary_masses):
            secondary.four_momentum = momentum
            secondary.mass = mass

    # ---- physics hooks (subclass supplies these) ----

    def partial_width(self):
        raise NotImplementedError(
            "%s must implement partial_width()" % type(self).__name__)

    def differential_width(self, record):
        raise NotImplementedError(
            "%s must implement differential_width(record)"
            % type(self).__name__)

    def density_variables(self):
        """Names of the sampled kinematic variables (list or comma string)."""
        return []

    def sample(self, record, random):
        """Draw final-state kinematics with this model's physical density."""
        raise ConfigurationError(
            "%s must implement sample(record, random); a measure does not "
            "determine the sampling density" % type(self).__name__)


class CrossSectionModel(_interactions.CrossSection):
    """A scattering process written in Python.

    Class attributes:
        primary, target: the incoming particle and the target.
        secondaries: the final-state particles, in the order of the signature.
        measure: the coordinates of differential_cross_section.
        threshold: the interaction threshold [GeV], zero if not set.

    Methods to supply:
        total_cross_section(record): cross section [cm^2] for the initial
            state in an InteractionRecord.
        differential_cross_section(record): the cross section per unit of
            the measure.
        sample(record, random): draw a final state with that density and
            write it to the CrossSectionDistributionRecord.

    Two instances are equal if they have the same class and the same
    instance attributes. Override ``equal`` to compare otherwise.
    """

    primary = None
    target = None
    secondaries = ()
    measure = None
    threshold = 0.0

    def equal(self, other):
        return type(self) is type(other) and vars(self) == vars(other)

    def SecondaryMasses(self, secondary_types):
        """Registered or built-in daughter masses; override for model parameters."""
        return [_particles.mass(ptype) for ptype in secondary_types]

    # ---- declared metadata -> target/signature methods ----

    def _signature(self):
        sig = InteractionSignature()
        sig.primary_type = _resolve_type(self.primary)
        sig.target_type = _resolve_type(self.target)
        sig.secondary_types = [_resolve_type(t) for t in self.secondaries]
        return sig

    def GetPossiblePrimaries(self):
        return [_resolve_type(self.primary)]

    def GetPossibleTargets(self):
        return [_resolve_type(self.target)]

    def GetPossibleTargetsFromPrimary(self, primary_type):
        if _resolve_type(self.primary) == primary_type:
            return [_resolve_type(self.target)]
        return []

    def GetPossibleSignatures(self):
        return [self._signature()]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        if (_resolve_type(self.primary) == primary_type
                and _resolve_type(self.target) == target_type):
            return [self._signature()]
        return []

    def Topology(self):
        return (PhaseSpaceTopology.Scatter2to2 if len(self.secondaries) == 2
                else PhaseSpaceTopology.Scatter2to3)

    def Measure(self):
        if self.measure is None:
            return PhaseSpaceMeasure.Unspecified()
        return self.measure

    def TopologyForSignature(self, signature):
        # Membership in the advertised set, not equality with the default
        # signature: a subclass may override GetPossibleSignatures to
        # offer more targets, and each keeps the declared measure.
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceTopology.Unspecified
        return (PhaseSpaceTopology.Scatter2to2
                if len(signature.secondary_types) == 2
                else PhaseSpaceTopology.Scatter2to3)

    def MeasureForSignature(self, signature):
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceMeasure.Unspecified()
        return self.Measure()

    def DensityVariables(self):
        return _normalize_density_variables(self.density_variables())

    def InteractionThreshold(self, record):
        return float(self.threshold)

    # ---- cross-section hooks ----

    def TotalCrossSection(self, record):
        return float(self.total_cross_section(record))

    def DifferentialCrossSection(self, record):
        return float(self.differential_cross_section(record))

    def FinalStateProbability(self, record):
        total = float(self.total_cross_section(record))
        if total <= 0.0:
            return 0.0
        return float(self.differential_cross_section(record)) / total

    # ---- sampler supplied by the model ----

    def SampleFinalState(self, record, random):
        self.sample(record, random)

    # ---- physics hooks ----

    def total_cross_section(self, record):
        raise NotImplementedError(
            "%s must implement total_cross_section(record)" % type(self).__name__)

    def differential_cross_section(self, record):
        raise NotImplementedError(
            "%s must implement differential_cross_section(record)" % type(self).__name__)

    def density_variables(self):
        return []

    def sample(self, record, random):
        """Draw final-state kinematics with this model's physical density."""
        raise ConfigurationError(
            "%s must implement sample(record, random); a measure does not "
            "determine the sampling density" % type(self).__name__)

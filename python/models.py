"""Base classes for interaction models written in Python.

A subclass of DecayModel or CrossSectionModel declares its particles and its
phase-space measure, and supplies three functions: the rate, the differential
rate, and a sampler that follows the differential rate. The base class derives
the signature methods, FinalStateProbability (differential rate over rate) and
the topology from these.

The measure names the coordinates of the differential rate. It does not fix
the distribution, so each model supplies its own ``sample(record, random)``.

A fixed fact about a model is a class attribute. Some values can depend on the
parameters of a model: density_variables, threshold, partial_width and
parent_width. Each of these is a plain attribute or a method without
arguments.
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


def _declared(value):
    """The value of an item that is a plain attribute or a method without arguments."""
    return value() if callable(value) else value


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


def _scatter_topology_from_arity(n_finals):
    """Map a final-state count of a scattering to its topology."""
    if n_finals == 2:
        return PhaseSpaceTopology.Scatter2to2
    if n_finals == 3:
        return PhaseSpaceTopology.Scatter2to3
    return PhaseSpaceTopology.Unspecified


class DecayModel(_interactions.Decay):
    """A decay written in Python.

    Class attributes:
        primary: the decaying particle (name, ParticleType or PDG code).
        secondaries: the final-state particles, in the order of the signature.
        measure: the coordinates of differential_width, for example
            Measure.SolidAngleRest().
        width_unit: "GeV", the unit of partial_width and parent_width.
        differential_width_unit: the unit of differential_width, GeV per unit
            of the measure: "GeV sr^-1" for Measure.SolidAngleRest().
            SIREN refuses another unit for either. A model that states none
            gives an UnstatedUnitWarning.

    Attributes, or methods without arguments:
        partial_width: width of this final state [GeV].
        parent_width: the inclusive width of the parent [GeV], including
            decays that no model describes. Zero if the model does not
            declare it (see docs/decay_accounting.md).
        density_variables: names of the variables of the measure, as a
            list or as one string.

    Methods to supply:
        differential_width(record): the width per unit of the measure, for
            the kinematics in an InteractionRecord.
        sample(record, random): draw a final state with that density and
            write it to the CrossSectionDistributionRecord. An isotropic
            two-body decay can call self.sample_isotropic(record, random).

    One DecayModel is one decay channel, and partial_width is its width. Give
    one DecayModel per channel.

    Two instances are equal if they have the same class and the same
    instance attributes. Override ``equal`` to compare otherwise.
    """

    primary = None
    secondaries = ()
    measure = None
    parent_width = 0.0
    density_variables = ()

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
        # Only the channel of this model has a topology.
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceTopology.Unspecified
        return _topology_from_arity(len(signature.secondary_types))

    def MeasureForSignature(self, signature):
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceMeasure.Unspecified()
        return self.Measure()

    def DensityVariables(self):
        return _normalize_density_variables(_declared(self.density_variables))

    # ---- width overload pair from the single physics hook ----

    def _partial_width_value(self):
        return float(_declared(self.partial_width))

    def ParentDecayWidth(self, parent):
        if _resolve_type(self.primary) != parent:
            return 0.0
        return float(_declared(self.parent_width))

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
            "%s must give partial_width, as an attribute or a method"
            % type(self).__name__)

    def differential_width(self, record):
        raise NotImplementedError(
            "%s must implement differential_width(record)"
            % type(self).__name__)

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
        cross_section_unit: "cm^2", the unit of total_cross_section.
        differential_cross_section_unit: the unit of
            differential_cross_section, cm^2 per unit of the measure:
            "cm^2 sr^-1" for Measure.SolidAngleRest(), "cm^2 GeV^-2" for
            Measure.Q2(). SIREN refuses another unit for either. A model that
            states none gives an UnstatedUnitWarning.

    Attributes, or methods without arguments:
        threshold: the interaction threshold [GeV], zero if not set.
        density_variables: names of the variables of the measure, as a
            list or as one string.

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
    density_variables = ()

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
        return _scatter_topology_from_arity(len(self.secondaries))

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
        return _scatter_topology_from_arity(len(signature.secondary_types))

    def MeasureForSignature(self, signature):
        if signature not in self.GetPossibleSignatures():
            return PhaseSpaceMeasure.Unspecified()
        return self.Measure()

    def DensityVariables(self):
        return _normalize_density_variables(_declared(self.density_variables))

    def InteractionThreshold(self, record):
        return float(_declared(self.threshold))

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

    def sample(self, record, random):
        """Draw final-state kinematics with this model's physical density."""
        raise ConfigurationError(
            "%s must implement sample(record, random); a measure does not "
            "determine the sampling density" % type(self).__name__)

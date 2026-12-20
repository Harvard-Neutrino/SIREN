"""Checks of a configuration before the C++ injector or weighter is built.

The checks read what the C++ objects state about themselves:
``ProvidedVariables()``, ``RequiredVariables()`` and ``DensityVariables()`` of
a distribution, and the signatures of an interaction model. A new C++
distribution with these methods needs no change here.
"""

from collections import Counter

from . import distributions as _d
from . import particles as _particles
from .errors import ConfigurationError

DV = _d.DistributionVariable

_REQUIRED_INJECTION_VARIABLES = {
    DV.PrimaryEnergy,
    DV.PrimaryDirection,
}

_REQUIRED_INJECTION_VERTEX = {
    DV.InitialPosition,
    DV.InteractionVertex,
}

_PRIMARY_VERTEX_DENSITY = "InteractionVertexPosition"
_PRIMARY_AREA_DENSITY = "PointOfClosestApproach"
_PRIMARY_TRANSVERSE_DENSITIES = (
    "PrimaryPositionTransverse[0]",
    "PrimaryPositionTransverse[1]",
)
_PRIMARY_LONGITUDINAL_DENSITY = "PrimaryPositionLongitudinal"


def validate_ordering(distributions):
    """Check that each distribution's RequiredVariables are satisfied
    by the ProvidedVariables of preceding distributions.

    Parameters
    ----------
    distributions : list
        Ordered list of PrimaryInjectionDistribution objects.

    Raises
    ------
    ValueError
        If a distribution requires variables that haven't been set yet,
        with a message naming the distribution and the missing variables.
    """
    available = set()
    for i, dist in enumerate(distributions):
        if not hasattr(dist, "RequiredVariables"):
            continue
        required = dist.RequiredVariables()
        missing = required - available
        if missing:
            missing_names = sorted(v.name for v in missing)
            raise ValueError(
                f"Distribution {type(dist).__name__} (index {i}) requires "
                f"variables {missing_names} to be set first, but they are "
                f"not covered by preceding distributions. "
                f"Available so far: {sorted(v.name for v in available)}"
            )
        if hasattr(dist, "ProvidedVariables"):
            newly_set = dist.ProvidedVariables()
            overlap = newly_set & available
            if overlap:
                raise ValueError(
                    f"Distribution {type(dist).__name__} (index {i}) sets "
                    f"variables {sorted(v.name for v in overlap)} that have "
                    f"already been set by preceding distributions. "
                    f"Available so far: {sorted(v.name for v in available)}"
                )
            available |= newly_set


def validate_injection_distributions(distributions):
    """Check that injection distributions are complete and correctly ordered.

    Validates:
    1. All required variable roles are covered (energy, direction, vertex).
    2. Ordering constraints are satisfied (RequiredVariables).

    Parameters
    ----------
    distributions : list
        Ordered list of PrimaryInjectionDistribution objects.

    Raises
    ------
    ValueError
        If required distributions are missing or ordering is wrong.
    """
    covered = set()
    for distribution in distributions:
        if hasattr(distribution, "ProvidedVariables"):
            covered |= distribution.ProvidedVariables()

    missing = []
    for var in _REQUIRED_INJECTION_VARIABLES:
        if var not in covered:
            missing.append(var.name)

    has_vertex = bool(covered & _REQUIRED_INJECTION_VERTEX)
    if not has_vertex:
        missing.append("InitialPosition/InteractionVertex "
                       "(any VertexPositionDistribution subclass)")

    if missing:
        raise ValueError(
            "Missing injection distributions for:\n"
            + "\n".join(f"  - {m}" for m in missing)
        )

    validate_ordering(distributions)


def validate_creation_position(process, *, is_primary):
    """Check the position sampler of a process that charges creation survival.

    The weight uses the initial position that the sampler records as the
    creation point. The bounded and physical vertex samplers keep the creation
    point given by an earlier distribution. The volume, column depth, range,
    decay range and point source samplers, and FixedTargetPosition, set it
    themselves. A custom sampler states it by the initial position it records.
    """
    if not process.weighting_mode.survival_from_creation:
        return
    if is_primary:
        base = _d.VertexPositionDistribution
        sets_origin = (
            _d.CylinderVolumePositionDistribution,
            _d.SphereVolumePositionDistribution,
            _d.ColumnDepthPositionDistribution,
            _d.RangePositionDistribution,
            _d.DecayRangePositionDistribution,
            _d.PointSourcePositionDistribution,
            _d.FixedTargetPositionDistribution,
        )
    else:
        base = _d.SecondaryVertexPositionDistribution
        sets_origin = ()
    # A primary distribution that records only the origin is not a position
    # sampler; the sampler that sets the vertex keeps or replaces that origin.
    positions = [d for d in process.distributions if isinstance(d, base)
                 and (not is_primary or DV.InteractionVertex in d.ProvidedVariables())]
    # Without a position sampler there is no creation point to judge; the
    # checks of the required distributions report the missing position.
    if not positions:
        return
    if len(positions) != 1:
        raise ConfigurationError(
            "PropagatedFromCreation requires one position sampler to give the "
            "creation point; this process has {}.".format(len(positions))
        )
    position = positions[0]
    # These samplers replace an origin given by another distribution, so its
    # survival from that origin would be lost.
    if type(position) in sets_origin:
        if any(DV.InitialPosition in d.ProvidedVariables()
               for d in process.distributions if d is not position):
            raise ConfigurationError(
                "{} sets its own creation point; it cannot keep the external "
                "origin for PropagatedFromCreation.".format(type(position).__name__)
            )


def _effective_density_variables(distributions):
    """The variables in which the product of the densities is differential.

    Returns a Counter, so that a variable named by two distributions counts
    twice. A vertex position counts as two transverse coordinates and one
    longitudinal coordinate; a point of closest approach as the two
    transverse coordinates.
    """
    result = Counter()
    for distribution in distributions:
        for variable in distribution.DensityVariables():
            if variable == _PRIMARY_VERTEX_DENSITY:
                result.update(_PRIMARY_TRANSVERSE_DENSITIES)
                result[_PRIMARY_LONGITUDINAL_DENSITY] += 1
            elif variable == _PRIMARY_AREA_DENSITY:
                result.update(_PRIMARY_TRANSVERSE_DENSITIES)
            else:
                result[variable] += 1
    return result


def _format_density_variables(variables):
    return sorted(
        name if count == 1 else f"{name} (x{count})"
        for name, count in variables.items()
        if count > 0
    )


def validate_reweighting_compatibility(
    injection_distributions,
    physical_distributions,
    *,
    compute_interaction_probability=True,
    compute_position_probability=True,
):
    """Check that physical distributions can reweight injection distributions.

    Effective physical density variables must be a subset of the injection
    density variables.  Variables that are delta functions in both injection
    and physical are OK.

    Primary position measures are compared in transverse/longitudinal
    coordinates.  A ``VertexPositionDistribution`` supplies all three.  A
    ``PrimaryAreaDistribution`` supplies the two transverse coordinates, and
    the downstream normalized-position factor supplies the longitudinal
    coordinate when ``compute_position_probability`` is true.  Consequently,
    ordinary propagated weighting may leave two injection coordinates for an
    external flux-per-area factor, while a fixed-target area distribution plus
    normalized position density fully matches a fixed-target vertex
    distribution.  The interaction-probability factor is dimensionless, so
    ``compute_interaction_probability`` does not add a density variable.

    Parameters
    ----------
    injection_distributions : list
        Injection distributions.
    physical_distributions : list
        Physical distributions.
    compute_interaction_probability : bool, optional
        Whether downstream weighting includes the dimensionless interaction
        probability.  Accepted as part of the complete weighting-mode context;
        it does not change differential-variable compatibility.
    compute_position_probability : bool, optional
        Whether downstream weighting includes normalized position density.

    Raises
    ------
    ValueError
        If physical distributions are differential in variables that the
        injection distributions don't cover.
    """
    inj_density = _effective_density_variables(injection_distributions)
    phys_density = _effective_density_variables(physical_distributions)

    if compute_position_probability:
        phys_density[_PRIMARY_LONGITUDINAL_DENSITY] += 1

    extra = phys_density - inj_density
    if extra:
        raise ValueError(
            "Physical weighting is differential in variables "
            f"{_format_density_variables(extra)} that are not covered by "
            "injection distributions. "
            "Effective injection density variables: "
            f"{_format_density_variables(inj_density)}, effective physical "
            "density variables (including downstream weighting factors): "
            f"{_format_density_variables(phys_density)}"
        )


def validate_expansion_wiring(vertices):
    """Validate declarations and reachability from the primary vertex.

    Empty expansion terminates a vertex. A stopping condition can end a
    reachable daughter at runtime; it cannot make an undeclared daughter reachable.
    """
    from .expand import _ChildRule, _DepthBelowRule
    vertices = list(vertices)
    if not vertices:
        return
    secondary = {}
    for index, vertex in enumerate(vertices[1:], 1):
        particle = _particles.resolve(vertex.particle)
        if particle in secondary:
            raise ConfigurationError("Duplicate secondary vertex for {!r}".format(particle))
        secondary[particle] = index

    for vertex in vertices:
        daughters = getattr(vertex, "secondary_types", None)
        if daughters is not None:
            daughters = {_particles.resolve(t) for t in daughters}
        for rule in vertex.expand:
            if isinstance(rule, _ChildRule):
                particle = _particles.resolve(rule.name)
                if daughters is not None and particle not in daughters:
                    raise ConfigurationError(
                        "Vertex {!r} does not produce the declared daughter {!r}".format(
                            vertex.particle, rule.name))
                if particle not in secondary:
                    raise ConfigurationError(
                        "Vertex {!r} names child {!r}, but no secondary Vertex is registered".format(
                            vertex.particle, rule.name))
            elif not isinstance(rule, _DepthBelowRule):
                raise TypeError("expand entries must be child() or depth_below() rules")
        if len(vertices) == 1 and any(
                isinstance(rule, _DepthBelowRule) and rule.n > 0 for rule in vertex.expand):
            raise ConfigurationError("Expansion requires a registered secondary Vertex")

    pending = [(0, 0)]
    reached = {0}
    for index, depth in pending:
        vertex = vertices[index]
        daughters = getattr(vertex, "secondary_types", None)
        candidates = (set(secondary) if daughters is None
                      else {_particles.resolve(t) for t in daughters})
        signatures = getattr(vertex, "secondary_signatures", None)
        for rule in vertex.expand:
            if isinstance(rule, _ChildRule):
                particle = _particles.resolve(rule.name)
                if signatures is None:
                    matches = (rule.index is None or
                               (0 <= rule.index < 2**63 and rule.index == int(rule.index)))
                else:
                    matches = any(rule._matches(t, i) for signature in signatures
                                  for i, t in enumerate(signature))
                permitted = {particle} if matches else set()
            else:
                permitted = candidates if rule.n > depth else set()
            for particle in permitted:
                child_index = secondary.get(particle)
                if child_index is not None and child_index not in reached:
                    reached.add(child_index)
                    pending.append((child_index, depth + 1))
    for index, vertex in enumerate(vertices[1:], 1):
        if index not in reached:
            raise ConfigurationError(
                "Vertex {!r} is unreachable from the primary expand rules".format(vertex.particle))


def check_expansion_ends(vertices):
    """Raise if secondary Vertices would continue each other without end.

    `vertices` are the expand.VertexSpec records, the primary first, with the
    default rules already filled in. A child() rule of a secondary Vertex
    continues the Vertex of that daughter at every depth, so a chain of such
    rules that returns to its start never ends. depth_below(n) ends by itself
    and is not followed.
    """
    from .expand import _ChildRule
    children = {}
    for vertex in vertices[1:]:
        signatures = getattr(vertex, "secondary_signatures", None)
        continued = []
        for rule in vertex.expand:
            if not isinstance(rule, _ChildRule):
                continue
            daughter = _particles.resolve(rule.name)
            # A rule that no signature of the Vertex can match continues nothing.
            if signatures is None or any(rule._matches(t, i) for signature in signatures
                                         for i, t in enumerate(signature)):
                continued.append(daughter)
        children[_particles.resolve(vertex.particle)] = continued
    for start in children:
        pending = list(children[start])
        seen = set()
        while pending:
            particle = pending.pop()
            if particle == start:
                raise ConfigurationError(
                    "The secondary Vertex for {!r} would continue its own daughters "
                    "without end, through child() rules or Vertices without expand. "
                    "End the chain with expand=[] or expand=[siren.expand.depth_below(n)] "
                    "on one of its Vertices.".format(str(start)))
            if particle not in seen:
                seen.add(particle)
                pending.extend(children.get(particle, ()))


def model_secondary_masses(model, secondary_types):
    """The daughter masses from model.SecondaryMasses, one float per type."""
    types = list(secondary_types)
    label = type(model).__name__ + '.SecondaryMasses'
    try:
        masses = [float(mass) for mass in model.SecondaryMasses(types)]
    except (TypeError, ValueError, OverflowError) as exc:
        raise ConfigurationError(
            '%s must return numeric masses for %d secondary types: %s'
            % (label, len(types), exc)) from exc
    if len(masses) != len(types):
        raise ConfigurationError(
            '%s returned %d masses for %d secondary types'
            % (label, len(masses), len(types)))
    return masses


def build_template_record(signature, *, primary_mass=0.02, energy=0.05):
    """An InteractionRecord of this signature for checks that need some kinematics.

    The primary moves along z. Each daughter has a mass of 1 MeV and no
    momentum yet. The numbers are arbitrary; no event is generated from them.
    """
    import math
    import siren
    n_sec = len(signature.secondary_types)
    pz = math.sqrt(max(energy * energy - primary_mass * primary_mass, 0.0))
    rec = siren.dataclasses.InteractionRecord()
    rec.signature.primary_type = signature.primary_type
    rec.signature.target_type = signature.target_type
    rec.signature.secondary_types = list(signature.secondary_types)
    rec.primary_mass = primary_mass
    rec.primary_momentum = [energy, 0.0, 0.0, pz]
    rec.secondary_masses = [0.001] * n_sec
    rec.secondary_momenta = [[0.0, 0.0, 0.0, 0.0]] * n_sec
    rec.secondary_helicities = [0] * n_sec
    rec.interaction_vertex = [0.0, 0.0, 0.0]
    rec.primary_initial_position = [0.0, 0.0, 0.0]
    return rec


# The methods that the C++ classes Decay and CrossSection declare without an
# implementation.
_REQUIRED_DECAY_METHODS = (
    "equal",
    "GetPossibleSignatures", "GetPossibleSignaturesFromParent",
    "TotalDecayWidth", "TotalDecayWidthAllFinalStates",
    "DifferentialDecayWidth", "FinalStateProbability",
    "DensityVariables", "SampleFinalState",
)
_REQUIRED_CROSS_SECTION_METHODS = (
    "equal",
    "GetPossiblePrimaries", "GetPossibleTargets",
    "GetPossibleTargetsFromPrimary", "GetPossibleSignatures",
    "GetPossibleSignaturesFromParents", "TotalCrossSection",
    "DifferentialCrossSection", "InteractionThreshold",
    "FinalStateProbability", "DensityVariables", "SampleFinalState",
)


def python_subclass_offenders(primary_interactions, primary_distributions,
                               secondary_interactions, secondary_distributions):
    """One line for each interaction or distribution whose class is written
    in Python. The secondary arguments are dictionaries by particle type."""
    offenders = []
    for kind, objects in (("primary interaction", primary_interactions),
                          ("primary distribution", primary_distributions)):
        offenders.extend("{} {!r} is a Python subclass (not serializable)".format(
            kind, type(obj).__name__) for obj in objects if is_python_subclass(obj))
    for kind, by_type in (("secondary interaction", secondary_interactions),
                          ("secondary distribution", secondary_distributions)):
        for particle, objects in by_type.items():
            offenders.extend(
                "{} {!r} for type {} is a Python subclass (not serializable)".format(
                    kind, type(obj).__name__, str(particle))
                for obj in objects if is_python_subclass(obj))
    return offenders


def is_python_subclass(obj):
    """Whether the class of an interaction or distribution is defined in Python.

    The classes of the C++ library are the ones that the compiled modules
    export. Every other class is a Python subclass, also one that defines no
    method of its own. A file written by the C++ library cannot hold such an
    object.
    """
    from . import interactions as _interactions
    from . import injection as _injection
    return not any(type(obj) is value
                   for module in (_interactions, _d, _injection)
                   for value in vars(module).values())


def audit_overrides(interactions):
    """Raise ConfigurationError for a Python model that lacks a required method
    or leaves primary, secondaries or target empty.

    `interactions` is a list of models or an InteractionCollection. Calling a
    method that the C++ base class only declares ends the program inside C++
    without a message, so the check is made before the injector is built.

    A subclass of siren.DecayModel or siren.CrossSectionModel must also supply
    its sampler, its rate and its differential rate: the versions of the base
    class only raise.
    """
    from . import interactions as _interactions
    from . import models as _models

    if hasattr(interactions, "GetCrossSections"):
        interactions = list(interactions.GetCrossSections()) + list(interactions.GetDecays())
    for model in interactions or []:
        if not is_python_subclass(model):
            continue
        if isinstance(model, _interactions.CrossSection):
            cpp_base, required = _interactions.CrossSection, _REQUIRED_CROSS_SECTION_METHODS
            python_base = _models.CrossSectionModel
            rates = ("total_cross_section", "differential_cross_section")
        elif isinstance(model, _interactions.Decay):
            cpp_base, required = _interactions.Decay, _REQUIRED_DECAY_METHODS
            python_base = _models.DecayModel
            rates = ("partial_width", "differential_width")
        else:
            continue
        name = type(model).__name__
        # The attributes may be set in __init__, so they are checked here,
        # before the model is used, and not when the class is defined.
        if isinstance(model, (_models.DecayModel, _models.CrossSectionModel)):
            stated = ["primary", "secondaries"] + (
                ["target"] if isinstance(model, _models.CrossSectionModel) else [])
            empty = [attribute for attribute in stated
                     if getattr(model, attribute) is None or getattr(model, attribute) == ()]
            if empty:
                raise ConfigurationError("%s must state %s" % (name, " and ".join(empty)))

        # A method counts if a class below the C++ base defines it. That can
        # be the Python class or a C++ class in between, such as DarkNewsDecay.
        below_cpp_base = type(model).__mro__[:type(model).__mro__.index(cpp_base)]
        for method in required:
            if not any(method in vars(klass) for klass in below_cpp_base):
                raise ConfigurationError(
                    "%s does not implement the required method '%s' of its "
                    "interaction base; define or correctly spell it" % (name, method))

        if not isinstance(model, python_base):
            continue

        def supplied(method):
            # The model has its own callable, not the one of the base class.
            own = getattr(model, method, None)
            return callable(own) and (
                getattr(own, "__func__", own) is not getattr(python_base, method))

        if not (supplied("SampleFinalState") or supplied("sample")):
            raise ConfigurationError(
                "%s must implement sample(record, random); a measure does not "
                "determine the sampling density" % name)
        for rate in rates:
            if not supplied(rate):
                raise ConfigurationError(
                    "%s does not implement the required physics hook '%s'; "
                    "define it" % (name, rate))

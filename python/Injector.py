from . import utilities as _utilities
from . import dataclasses as _dataclasses
from . import detector as _detector
from . import interactions as _interactions
from . import distributions as _distributions
from . import injection as _injection
from . import _validation
from . import errors as _errors
from . import expand as _expand
from ._copy import copy_state
from .errors import ConfigurationError
from .report import InjectionReport
from .vertex import Vertex

import copy
import operator
import pickle
import warnings
from functools import wraps

_Injector = _injection._Injector

# Ordinary failures: a ray that misses the detector, or a path without a target.
_GEOMETRY_MISSES = (_utilities.FailureReason.NoPathThroughVolume,
                    _utilities.FailureReason.NoTargetsOnPath)

ParticleType = _dataclasses.ParticleType
CrossSection = _interactions.CrossSection
Decay = _interactions.Decay
DetectorModel = _detector.DetectorModel
SIREN_random = _utilities.SIREN_random
PrimaryInjectionDistribution = _distributions.PrimaryInjectionDistribution
SecondaryInjectionDistribution = _distributions.SecondaryInjectionDistribution
SecondaryInjectionProcess = _injection.SecondaryInjectionProcess
InteractionTreeDatum = _dataclasses.InteractionTreeDatum


def _positive_integer(value, name):
    """Return value as an int; raise TypeError if no integer, ValueError if not positive."""
    try:
        value = operator.index(value)
    except TypeError as error:
        raise TypeError("{} must be a positive integer, got {}".format(
            name, type(value).__name__)) from error
    if value <= 0:
        raise ValueError("{} must be a positive integer".format(name))
    return value


def _run_plan(attempts, events, max_attempts):
    """Return the C++ plan of a run from the keywords; raise TypeError or ValueError."""
    if attempts is not None and events is not None:
        raise TypeError("give attempts=N or events=N, not both")
    if attempts is None and events is None:
        raise TypeError("give attempts=N or events=N")
    if attempts is not None:
        if max_attempts is not None:
            raise TypeError("max_attempts applies only with events=N")
        return _injection.RunPlan.Attempts(_positive_integer(attempts, "attempts"))
    events = _positive_integer(events, "events")
    if max_attempts is None:
        max_attempts = min(1000 * events, 2**32 - 1)
    max_attempts = _positive_integer(max_attempts, "max_attempts")
    if max_attempts < events:
        raise ValueError("max_attempts must be at least events")
    return _injection.RunPlan.Events(events, max_attempts)


def _vertices_from_older_keywords(primary_type, primary_interactions,
                                  primary_injection_distributions,
                                  secondary_interactions,
                                  secondary_injection_distributions):
    """Return the primary Vertex and the secondary Vertices of the older keywords."""
    if primary_type is None:
        raise TypeError("primary_type must be provided")
    if not primary_interactions:
        raise TypeError("primary_interactions must be provided")
    if not primary_injection_distributions:
        raise TypeError("primary_injection_distributions must be provided")
    secondary_interactions = secondary_interactions or {}
    secondary_injection_distributions = secondary_injection_distributions or {}
    if sorted(secondary_interactions) != sorted(secondary_injection_distributions):
        raise ConfigurationError(
            "secondary_interactions and secondary_injection_distributions "
            "must have the same keys")
    primary = Vertex(primary_type, primary_interactions,
                     distributions=primary_injection_distributions)
    secondaries = [
        Vertex(secondary_type, models,
               distributions=secondary_injection_distributions[secondary_type])
        for secondary_type, models in secondary_interactions.items()]
    return primary, secondaries


def _models(process):
    """Return the interaction models of a C++ process: cross sections, then decays."""
    return (list(process.interactions.GetCrossSections())
            + list(process.interactions.GetDecays()))


class Injector:
    """Generates interaction trees from proposal distributions.

    Configure it with one Vertex per particle and the plan of the run::

        Injector(detector=..., primary=Vertex(...), secondaries=[Vertex(...)],
                 attempts=N)

    The plan is ``attempts=N`` (exactly N attempts) or ``events=N`` (attempts
    until N events exist, at most ``max_attempts``, default 1000 N). An attempt
    is one draw from the injector; an event is an attempt that returned a tree.
    The weight of an event divides by the total attempts of its run.

    ``seed`` is the seed of the random numbers. ``stopping_condition`` is a
    function ``(tree, parent, i)`` that returns True if daughter ``i`` of
    ``parent`` ends; give it or ``expand`` rules on the Vertex objects, not both.

    The older keywords (``detector_model``, ``primary_type``,
    ``primary_interactions``, ``primary_injection_distributions``, the two
    ``secondary_*`` dictionaries and ``number_of_events``) are read as the
    Vertex objects they describe and give a DeprecationWarning.

    The configuration is fixed when the injector is made. ``generate()`` gives
    the events of the run. ``plan`` and ``progress`` are the request and the
    state of the run, ``reset`` starts a new run, ``report()`` lists the
    failures by cause, and ``engine`` is the C++ injector.
    """

    def __init__(self, number_of_events=None, detector_model=None, seed=None,
                 primary_type=None, primary_interactions=None,
                 primary_injection_distributions=None,
                 secondary_interactions=None, secondary_injection_distributions=None,
                 stopping_condition=None, *,
                 detector=None, primary=None, secondaries=(),
                 attempts=None, events=None, max_attempts=None):
        # 1. The older keywords, read as the arguments that replace them.
        older_processes = [name for name, value in (
            ("primary_type", primary_type),
            ("primary_interactions", primary_interactions),
            ("primary_injection_distributions", primary_injection_distributions),
            ("secondary_interactions", secondary_interactions),
            ("secondary_injection_distributions", secondary_injection_distributions),
        ) if value is not None]
        if older_processes or detector_model is not None:
            warnings.warn(
                "{} of Injector are older keywords; give detector=, "
                "primary=Vertex(...) and secondaries=[Vertex(...)]".format(
                    ", ".join(older_processes + ["detector_model"] * (detector_model is not None))),
                DeprecationWarning, stacklevel=2)
        if number_of_events is not None:
            if attempts is not None or events is not None:
                raise TypeError("give attempts=N or events=N, not number_of_events as well")
            warnings.warn("number_of_events is the older name of attempts; "
                          "write Injector(attempts=N)", DeprecationWarning, stacklevel=2)
            attempts = number_of_events
        if detector_model is not None:
            if detector is not None:
                raise TypeError("Supply detector or detector_model, not both")
            detector = detector_model
        if older_processes:
            if primary is not None:
                raise TypeError("Cannot give both Vertex objects and process keywords: "
                                + ", ".join(older_processes))
            primary, secondaries = _vertices_from_older_keywords(
                primary_type, primary_interactions, primary_injection_distributions,
                secondary_interactions, secondary_injection_distributions)
            if secondaries and stopping_condition is None:
                # In the older form a daughter continues only if a function says so.
                warnings.warn(
                    "secondary processes are given for {} but no stopping_condition "
                    "is set. No daughter continues, so these processes are not "
                    "used.".format(sorted(str(v._resolved_particle) for v in secondaries)),
                    RuntimeWarning, stacklevel=2)
                stopping_condition = _injection.SecondaryExpansion([])

        # 2. The configuration. The C++ injector is built from it at the first use.
        if primary is None:
            raise TypeError("the injector needs the primary: Injector(primary=Vertex(...), ...). "
                            "All arguments are given here, not set as attributes later; "
                            "see docs/injector_keyword_form.md in the SIREN repository.")
        if detector is None:
            raise TypeError("the injector needs the detector: Injector(detector=..., ...)")
        if attempts is None and events is None:
            raise TypeError("the injector needs the plan of its run: "
                            "Injector(..., attempts=N) or Injector(..., events=N)")
        self.__seed = seed
        self.__plan = _run_plan(attempts, events, max_attempts)  # a C++ RunPlan
        self.__detector_model = detector
        self.__primary_vertex = primary
        self.__secondary_vertices = list(secondaries)
        # The function given here. After the build, what the C++ injector holds.
        self.__stopping_condition = stopping_condition
        self.__stopping_revision = None
        self.__injector = None

    def __setattr__(self, name, value):
        # A name that the class does not have would be stored and never read.
        # A subclass may have attributes of its own.
        if (type(self) is Injector and not name.startswith("_")
                and not hasattr(Injector, name)):
            raise AttributeError(
                "Injector has no attribute {!r}. Its configuration is given to the "
                "constructor; reset() starts a run with a new plan.".format(name))
        super().__setattr__(name, value)

    def _build(self):
        """Check the configuration and construct the C++ injector.

        The object changes only after the last check, so a failed build
        leaves the injector unbuilt.
        """
        if self.__injector is not None:
            return
        primary = self.__primary_vertex
        secondaries = self.__secondary_vertices
        vertices = [primary] + secondaries
        detector = self.__detector_model

        # 1. Which daughters continue: a stopping_condition function decides
        # alone. Without one, the expand rules of the Vertex objects do, and a
        # Vertex without `expand` continues every daughter that has a Vertex.
        secondary_types = [vertex._resolved_particle for vertex in secondaries]
        for ptype in secondary_types:
            if secondary_types.count(ptype) > 1:
                raise ConfigurationError(
                    "two secondary vertices have the same particle type {!r}; "
                    "one vertex per secondary type is allowed".format(str(ptype)))
        condition = self.__stopping_condition
        if condition is None:
            specs = [vertex.as_vertex_spec(secondary_types) for vertex in vertices]
            _expand.check_expansion(specs)
            if any(spec.expand for spec in specs):
                condition = _expand.compile_expansion(specs)
        elif any(vertex.expand is not None for vertex in vertices):
            raise ConfigurationError(
                "give expand rules on the Vertex objects or a stopping_condition "
                "function, not both")

        # 2. A Python model that leaves a required method to the abstract C++
        # base would abort inside C++ without a message.
        for vertex in vertices:
            _validation.audit_overrides(vertex.interactions)

        # 3. One C++ process per Vertex, then the C++ injector.
        primary_process = primary.compile(is_primary=True, detector=detector)
        _validation.validate_injection_distributions(list(primary_process.distributions))
        secondary_processes = [vertex.compile(is_primary=False, detector=detector)
                               for vertex in secondaries]
        seed = self.__seed
        if seed is None:
            random = _utilities.SIREN_random()
            seed = random.get_seed()
        else:
            random = _utilities.SIREN_random(seed)
        engine = _Injector(self.__plan, detector, primary_process, secondary_processes, random)
        if condition is not None:
            _set_stopping_condition(engine, condition)

        # A stated unit that SIREN does not work in is refused by the C++ injector.
        unstated = engine.UnstatedUnits()
        if unstated:
            warnings.warn(
                "No unit is stated for: {}. {}".format(
                    ", ".join(unstated), _errors.UnstatedUnitWarning.explanation),
                _errors.UnstatedUnitWarning)

        self.__seed = seed
        self.__stopping_condition = condition
        self.__stopping_revision = engine.GetStoppingConditionRevision()
        self.__injector = engine

    # ------------------------------------------------------------------ #
    #  Generation                                                          #
    # ------------------------------------------------------------------ #

    def generate(self, *, on_failure="count", on_shortfall="warn"):
        """Give the events of the run, one at a time, until the run is complete.

        A generator: ``for tree in injector.generate(): ...`` or
        ``trees = list(injector.generate())``. It makes no attempt until a
        loop asks for the first event, so ``injector.generate()`` alone does
        nothing. A failed attempt gives no event and is counted in the run.
        After a loop that stopped early, a second call continues the same run.
        After a complete run it gives no events and a RuntimeWarning.

        ``on_failure`` is ``'count'`` (default) or ``'raise'``. With ``'raise'``
        a failed attempt raises GenerationFailure, except a miss of the
        geometry (NoPathThroughVolume, NoTargetsOnPath) at any depth.

        ``on_shortfall`` applies to a plan of events that reaches
        ``max_attempts`` with fewer events: ``'warn'`` (default) gives an
        InjectionShortfallWarning when the loop ends, ``'raise'`` raises
        InjectionShortfall, ``'ignore'`` does nothing. The run is complete in
        each case and its weights divide by the attempts made.

        Neither option changes a weight.
        """
        if on_failure not in ("count", "raise"):
            raise ValueError("on_failure must be 'count' or 'raise', got {!r}".format(on_failure))
        if on_shortfall not in ("warn", "raise", "ignore"):
            raise ValueError("on_shortfall must be 'warn', 'raise' or 'ignore', got {!r}"
                             .format(on_shortfall))
        if self.__injector is None:
            self._build()
        if self.__injector.Finished():
            warnings.warn("the run of this injector is complete, so generate() gives no "
                          "events; reset(attempts=N) or reset(events=N) starts a new run",
                          RuntimeWarning, stacklevel=2)
        return self._generate(on_failure, on_shortfall)

    def _generate(self, on_failure, on_shortfall):
        """Run the loop of generate(), after its arguments are checked."""
        engine = self.__injector
        # The failure record counts each failed attempt by cause. A failed
        # attempt that adds no geometry miss had another cause.
        misses = self._geometry_misses() if on_failure == "raise" else 0
        # The call that completes the run reports a shortfall; a later call does not.
        finished_before = engine.Finished()
        while not engine.Finished():
            tree = engine.GenerateEvent()
            if not tree.empty:
                yield tree
                continue
            if on_failure == "count":
                continue
            if self._geometry_misses() > misses:
                misses += 1
                continue
            report = self.report()
            details = "\n".join(
                "{} at depth {}, particle {}: {}".format(
                    row.reason_name, row.depth, row.particle, row.exemplar)
                for row in report.by_vertex if row.reason not in _GEOMETRY_MISSES)
            raise _errors.GenerationFailure(
                "injection failed: " + (details or "no failure diagnosis"), report=report)

        plan = engine.Plan()
        progress = engine.Progress()
        shortfall = plan.CountsEvents() and progress.events < plan.events
        if shortfall and not finished_before and on_shortfall != "ignore":
            message = "requested {} events but only {} succeeded in {} attempts".format(
                plan.events, progress.events, progress.attempts)
            if on_shortfall == "raise":
                raise _errors.InjectionShortfall(message, report=self.report())
            warnings.warn(_errors.InjectionShortfallWarning(message, report=self.report()),
                          stacklevel=2)

    def _geometry_misses(self):
        """Return how many failed attempts of the present run missed the geometry."""
        # Entries map (depth, parent or primary PDG, reason) to (count, exemplar).
        return sum(count for (_, _, reason), (count, _)
                   in self.__injector.GetFailureLedger().entries().items()
                   if reason in _GEOMETRY_MISSES)

    def reset(self, *, attempts=None, events=None, max_attempts=None, seed=None):
        """Start a new run with a new plan: ``reset(attempts=N)`` or ``reset(events=N)``.

        The progress and the failure record return to zero and the run index
        increases by one. The random number stream continues; with ``seed`` it
        starts again from that seed. A seed used for an earlier run repeats
        the events of that run. The trees of the earlier run keep their
        weights only if the run was weighted or saved before the reset;
        otherwise a RuntimeWarning says so.
        """
        # An invalid plan or seed raises here, before the present run ends.
        plan = _run_plan(attempts, events, max_attempts)
        random = _utilities.SIREN_random(seed) if seed is not None else None
        if self.__injector is None:
            self.__plan = plan
        else:
            self.__injector.Reset(plan)
            if random is not None:
                self.__injector.SetRandom(random)
        if seed is not None:
            self.__seed = seed

    def report(self):
        """Return the failures of the present run by cause, as an InjectionReport."""
        if self.__injector is None:
            return InjectionReport(0, 0, [], None)
        progress = self.__injector.Progress()
        return InjectionReport.from_ledger(
            self.__injector.GetFailureLedger(),
            attempts=progress.attempts, successes=progress.events,
            last_failed_tree=self.__injector.GetLastFailedTree())

    # ------------------------------------------------------------------ #
    #  The plan and the state of the run                                   #
    # ------------------------------------------------------------------ #

    @property
    def plan(self):
        """
        The plan of the present run: what was requested.

        A read-only ``siren.injection.RunPlan``. Either ``attempts`` or
        ``events`` is set and the other is None. ``max_attempts`` is the limit
        of attempts of a plan of events, else None.
        """
        return self.__injector.Plan() if self.__injector is not None else self.__plan

    @property
    def progress(self):
        """
        What the present run has made so far.

        A read-only ``siren.injection.RunProgress`` with ``attempts``,
        ``events`` and ``failures``. ``finished`` is true once the run has
        reached its plan.
        """
        if self.__injector is None:
            return _injection.RunProgress()
        return self.__injector.Progress()

    @property
    def total_attempts(self):
        """The number that divides the weight of each event of the present run.

        For a plan of attempts it is the planned number at any time. For a plan
        of events it is the attempts made, and it raises RuntimeError until the
        run is complete.
        """
        return self.engine.TotalAttempts()

    # ------------------------------------------------------------------ #
    #  Introspection                                                       #
    # ------------------------------------------------------------------ #

    @property
    def engine(self):
        """The raw C++ injector, building it on first access."""
        if self.__injector is None:
            self._build()
        return self.__injector

    def _guard_serializable(self, keeps_stopping_function=False):
        """Raise NotSerializableError for what a pickle cannot hold.

        The pickle of the Injector keeps a stopping function beside the C++
        state. The pickle of a Weighter holds only the C++ injector, which
        cannot keep one.
        """
        offenders = []
        if (self.stopping_condition is not None and not keeps_stopping_function
                and not isinstance(self.stopping_condition, _injection.SecondaryExpansion)):
            offenders.append(
                "a stopping_condition function is set, which a saved weighter "
                "cannot hold; use Vertex(expand=[...])")
        offenders.extend(_validation.python_subclass_offenders(
            self.primary_interactions, self.primary_injection_distributions,
            self.secondary_interactions, self.secondary_injection_distributions))
        if offenders:
            raise _errors.NotSerializableError(
                "this injector cannot be saved without silently changing "
                "physics on reload:\n  - " + "\n  - ".join(offenders),
                offenders=offenders)

    # ------------------------------------------------------------------ #
    #  Copies                                                              #
    # ------------------------------------------------------------------ #

    # A copy draws its own run number. copy.copy shares the models; copy.deepcopy does not.
    def __copy__(self):
        result = copy_state(self)
        if self.__injector is not None:
            result.__injector = copy.copy(self.__injector)
        return result

    def __deepcopy__(self, memo):
        # The models are copied through the C++ archive, so the injector is built first.
        self._build()
        result = copy_state(self)
        memo[id(self)] = result
        result.__injector = copy.deepcopy(self.__injector, memo)
        result.__stopping_revision = result.__injector.GetStoppingConditionRevision()
        return result

    # ------------------------------------------------------------------ #
    #  Pickling                                                            #
    # ------------------------------------------------------------------ #

    def __getstate__(self):
        if self.__injector is None:
            self._build()
        self._guard_serializable(keeps_stopping_function=True)
        condition = self.stopping_condition
        if condition is not None and not isinstance(condition, _injection.SecondaryExpansion):
            # A callback set directly on the engine comes back as a pybind
            # wrapper, whose pickle error ("cannot pickle 'PyCapsule'") does
            # not say what to change.
            try:
                pickle.dumps(condition)
            except Exception as error:
                raise _errors.NotSerializableError(
                    "the stopping condition cannot be pickled ({}: {}). A callback "
                    "set directly with injector.engine.SetStoppingCondition loses "
                    "its Python identity; give a picklable function as "
                    "Injector(stopping_condition=...), or use Vertex(expand=[...])."
                    .format(type(error).__name__, error),
                    offenders=["stopping condition is not picklable"]) from error
        return (self.__seed, condition, self.__injector._getstate_without_callback())

    def __setstate__(self, state):
        if len(state) != 3:
            raise ValueError("Unsupported Injector pickle state")
        self.__seed, condition, injector_state = state
        self.__injector = _Injector.__new__(_Injector)
        if self.__injector is None:
            raise TypeError("Failed to create C++ Injector object")
        self.__injector.__setstate__(injector_state)
        # A loaded injector has the C++ injector and no Vertex objects.
        self.__plan = None
        self.__detector_model = None
        self.__primary_vertex = None
        self.__secondary_vertices = []
        if condition is not None:
            _set_stopping_condition(self.__injector, condition)
        self.__stopping_condition = condition
        self.__stopping_revision = self.__injector.GetStoppingConditionRevision()

    # ------------------------------------------------------------------ #
    #  Properties (read only)                                              #
    # ------------------------------------------------------------------ #

    @property
    def primary(self):
        """The primary Vertex. None for a loaded injector."""
        return self.__primary_vertex

    @property
    def secondaries(self):
        """The secondary Vertices, in the order given. Empty for a loaded injector."""
        return tuple(self.__secondary_vertices)

    @property
    def seed(self):
        """The seed of the random numbers. None until the build draws one.

        ``reset(..., seed=S)`` starts a new run from another seed.
        """
        return self.__seed

    @property
    def detector(self):
        """The detector model."""
        if self.__injector is not None:
            return self.__injector.GetDetectorModel()
        return self.__detector_model

    @property
    def detector_model(self):
        """The older name of detector."""
        return self.detector

    @property
    def stopping_condition(self):
        """What ends daughters: the function, or the compiled expand rules.

        None if no rule continues a daughter. Before the build it is the
        function given to the constructor.
        """
        if self.__injector is not None:
            # A condition set directly on the C++ injector is read back from it.
            revision = self.__injector.GetStoppingConditionRevision()
            if revision != self.__stopping_revision:
                condition = self.__injector.GetSecondaryExpansion()
                if condition is None and self.__injector.HasStoppingCondition():
                    condition = self.__injector.GetStoppingCondition()
                self.__stopping_condition = condition
                self.__stopping_revision = revision
        return self.__stopping_condition

    # The processes as the C++ injector holds them. Reading one builds the injector.
    @property
    def primary_type(self):
        """The particle type of the primary."""
        return self.engine.GetPrimaryProcess().primary_type

    @property
    def primary_interactions(self):
        """The interaction models of the primary: cross sections, then decays."""
        return _models(self.engine.GetPrimaryProcess())

    @property
    def primary_injection_distributions(self):
        """The injection distributions of the primary, in the order they are sampled."""
        return list(self.engine.GetPrimaryProcess().distributions)

    @property
    def secondary_interactions(self):
        """The interaction models of each secondary particle type, as a dictionary."""
        return {secondary_type: _models(process)
                for secondary_type, process in self.engine.GetSecondaryProcessMap().items()}

    @property
    def secondary_injection_distributions(self):
        """The injection distributions of each secondary particle type, as a dictionary."""
        return {secondary_type: list(process.distributions)
                for secondary_type, process in self.engine.GetSecondaryProcessMap().items()}

    # Deprecated names of the plan and the progress. Each gives a DeprecationWarning.
    @property
    def number_of_events(self):
        """The older name of the limit of attempts of the plan."""
        warnings.warn("number_of_events is the older name of attempts; read injector.plan",
                      DeprecationWarning, stacklevel=2)
        return self.plan.AttemptLimit()

    @property
    def injected_events(self):
        """The older name of progress.events."""
        warnings.warn("injector.injected_events is the older name of injector.progress.events",
                      DeprecationWarning, stacklevel=2)
        return self.progress.events

    def reset_injected_events(self):
        """Start a new run with the same plan: the older form of reset."""
        warnings.warn("reset_injected_events() is the older form of "
                      "reset(attempts=N) or reset(events=N)", DeprecationWarning, stacklevel=2)
        if self.__injector is not None:
            self.__injector.Reset(self.__injector.Plan())

    @wraps(_Injector.NewRecord)
    def new_record(self):
        return self.engine.NewRecord()
    new_record.__name__ = "new_record"
    new_record.__doc__ = _Injector.NewRecord.__doc__.replace("NewRecord", "new_record")

    @wraps(_Injector.GenerateEvent)
    def generate_event(self):
        return self.engine.GenerateEvent()
    generate_event.__name__ = "generate_event"
    generate_event.__doc__ = _Injector.GenerateEvent.__doc__.replace("GenerateEvent", "generate_event")

    @property
    def density_variables(self):
        """The density variables of the primary process; None before the build."""
        if self.__injector is not None:
            return self.__injector.DensityVariables()
        return None


def _set_stopping_condition(engine, condition):
    if isinstance(condition, _injection.SecondaryExpansion):
        engine.SetSecondaryExpansion(condition)
    else:
        engine.SetStoppingCondition(condition)

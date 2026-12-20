from . import utilities as _utilities
from . import math as _math
from . import dataclasses as _dataclasses
from . import geometry as _geometry
from . import detector as _detector
from . import interactions as _interactions
from . import distributions as _distributions
from . import injection as _injection

import copy
import operator
import warnings
from dataclasses import dataclass
from functools import wraps

from typing import Tuple, List, Dict, Optional, Union, Callable
from typing import TYPE_CHECKING

from ._validation import is_python_subclass
from .errors import ConfigurationError

if TYPE_CHECKING:
    import siren

_Injector = _injection._Injector

ParticleType = _dataclasses.ParticleType
CrossSection = _interactions.CrossSection
Decay = _interactions.Decay
DetectorModel = _detector.DetectorModel
SIREN_random = _utilities.SIREN_random
PrimaryInjectionDistribution = _distributions.PrimaryInjectionDistribution
SecondaryInjectionDistribution = _distributions.SecondaryInjectionDistribution
SecondaryInjectionProcess = _injection.SecondaryInjectionProcess
InteractionTreeDatum = _dataclasses.InteractionTreeDatum


class _ArchiveLoader:
    """Class loading constructs an injector; instance loading replaces it."""
    def __get__(self, instance, owner):
        def load(filename):
            warnings.warn("Injector.load is deprecated; use siren.load(path) on a file "
                          "written by siren.save", DeprecationWarning, stacklevel=2)
            target = owner() if instance is None else instance
            target._load_archive(filename)
            return target
        load.__doc__ = owner._load_archive.__doc__
        return load


def _positive_integer(value, name):
    """value as an int. A value that is not an integer, such as "10" or 10.0,
    raises TypeError; an integer that is not positive raises ValueError."""
    try:
        value = operator.index(value)
    except TypeError as error:
        raise TypeError("{} must be a positive integer, got {}".format(
            name, type(value).__name__)) from error
    if value <= 0:
        raise ValueError("{} must be a positive integer".format(name))
    return value


@dataclass(frozen=True)
class Plan:
    """The plan of a run: what the user requests. It does not change during a run.

    Either ``attempts`` or ``events`` is set and the other is None.
    ``max_attempts`` is the limit of attempts of a plan of events, else None.
    """
    attempts: Optional[int]
    events: Optional[int]
    max_attempts: Optional[int]


@dataclass(frozen=True)
class Progress:
    """What the present run has made. ``finished`` is true once the run is complete."""
    attempts: int
    events: int
    finished: bool


def _run_plan(attempts, events, max_attempts):
    """The C++ plan of a run from the keywords; raises TypeError or ValueError."""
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


def _describe_vertex(vertex):
    """The content of one Vertex as text. An object whose repr shows only a
    memory address is named by its class, so equal injectors give equal text.
    The parameters of such an object are not recorded: two PowerLaw
    distributions with different indices give the same text."""
    def text(value):
        if isinstance(value, (list, tuple)):
            return [text(item) for item in value]
        if isinstance(value, dict):
            return {str(key): text(item) for key, item in value.items()}
        shown = repr(value)
        if " at 0x" in shown or " object at " in shown:
            return "%s.%s" % (type(value).__module__, type(value).__qualname__)
        return shown
    return {"particle": str(vertex.particle),
            "interactions": text(vertex.interactions),
            "distributions": text(vertex.distributions),
            "final_state": text(vertex.final_state),
            "weighting": text(vertex.weighting),
            "expand": text(vertex.expand)}


class Injector:
    """Generates interaction trees from proposal distributions.

    Configure it with one Vertex per particle and the plan of the run::

        Injector(detector=..., primary=Vertex(...), secondaries=[Vertex(...)],
                 attempts=N)

    The plan is ``attempts=N`` (exactly N attempts) or ``events=N`` (attempts
    until N events exist, at most ``max_attempts``, default 1000 N). An attempt
    is one draw from the injector; an event is an attempt that returned a tree.
    The weight of an event divides by the total attempts of its run.

    The older keyword form (``primary_type``, ``primary_interactions``,
    ``primary_injection_distributions``, the two ``secondary_*`` dictionaries
    and ``stopping_condition``) still works. It offers no proposal for the
    final state, no choice of weighting mode and no selection of decays;
    those are arguments of Vertex. ``number_of_events`` is the older name of
    ``attempts`` and gives a warning.

    ``generate()`` gives the events of the run. ``plan`` and ``progress`` are
    the request and the state of the run, ``reset`` starts a new run,
    ``report()`` lists the failures by cause, and ``engine`` is the C++ injector.
    """

    def __init__(
        self,
        number_of_events: Optional[int] = None,
        detector_model: Optional[_detector.DetectorModel] = None,
        seed: Optional[int] = None,
        primary_type: Optional[_dataclasses.ParticleType] = None,
        primary_interactions: List[Union[_interactions.CrossSection, _interactions.Decay]] = None,
        primary_injection_distributions: List[_distributions.PrimaryInjectionDistribution] = None,
        secondary_interactions: Optional[Dict[_dataclasses.ParticleType, List[Union[_interactions.CrossSection, _interactions.Decay]]]] = None,
        secondary_injection_distributions: Optional[Dict[_dataclasses.ParticleType, List[_distributions.SecondaryInjectionDistribution]]] = None,
        stopping_condition: Optional[Callable[[_dataclasses.InteractionTree, _dataclasses.InteractionTreeDatum, int], bool]] = None,
        *,
        detector: Optional[_detector.DetectorModel] = None,
        primary=None,
        secondaries=(),
        attempts: Optional[int] = None,
        events: Optional[int] = None,
        max_attempts: Optional[int] = None,
    ):
        if primary is not None:
            keyword_form = {
                "primary_type": primary_type, "primary_interactions": primary_interactions,
                "primary_injection_distributions": primary_injection_distributions,
                "secondary_interactions": secondary_interactions,
                "secondary_injection_distributions": secondary_injection_distributions,
            }
            supplied = [key for key, value in keyword_form.items() if value is not None]
            if supplied:
                raise TypeError("Cannot give both Vertex objects and process keywords: "
                                + ", ".join(supplied))
        elif secondaries:
            raise TypeError("secondaries requires a primary Vertex")
        if number_of_events is not None:
            if attempts is not None or events is not None:
                raise TypeError("give attempts=N or events=N, not number_of_events as well")
            warnings.warn("number_of_events is the older name of attempts; "
                          "write Injector(attempts=N)", DeprecationWarning, stacklevel=2)
            attempts = number_of_events
        if detector is not None and detector_model is not None:
            raise TypeError("Supply detector or detector_model, not both")
        self.__seed = None
        # The plan of the first run (a C++ RunPlan), until the C++ injector
        # holds it. None when the assignment form gives it later.
        self.__plan = None
        if attempts is not None or events is not None or max_attempts is not None:
            self.__plan = _run_plan(attempts, events, max_attempts)
        self.__detector_model = None

        self.__primary_type = None
        self.__primary_interactions = []
        self.__primary_injection_distributions = []

        self.__secondary_interactions = {}
        self.__secondary_injection_distributions = {}
        self.__stopping_condition = None
        self.__stopping_revision = None

        self.__injector = None

        # The Vertex form. The keyword form leaves these empty.
        self.__primary_vertex = None
        self.__secondary_vertices = []
        self.__built_from = None

        detector_model = detector_model if detector_model is not None else detector
        if seed is not None:
            self.__seed = seed
        if detector_model is not None:
            self.__detector_model = detector_model
        if primary_type is not None:
            self.__primary_type = primary_type
        if primary_interactions is not None:
            self.__primary_interactions = primary_interactions
        if primary_injection_distributions is not None:
            self.__primary_injection_distributions = primary_injection_distributions
        if secondary_interactions is not None:
            self.__secondary_interactions = secondary_interactions
        if secondary_injection_distributions is not None:
            self.__secondary_injection_distributions = secondary_injection_distributions
        if stopping_condition is not None:
            self.__stopping_condition = stopping_condition

        if primary is not None:
            self.__primary_vertex = primary
            self.__secondary_vertices = list(secondaries)

    def _build(self):
        """Commit compiled state only after the complete configuration passes."""
        if self.__injector is not None:
            return
        from ._copy import copy_state
        candidate = copy_state(self)
        candidate.__secondary_interactions = dict(self.__secondary_interactions)
        candidate.__secondary_injection_distributions = dict(
            self.__secondary_injection_distributions)
        candidate._build_engine()
        self.__dict__.update(candidate.__dict__)

    def _build_engine(self):
        """Check the configuration and construct the C++ injector.

        Both forms of the constructor arrive here. Each process is stated as
        one Vertex, checked, and compiled by Vertex.compile.
        """
        from . import _validation
        from . import expand as _expand

        if self.__seed is None:
            random = _utilities.SIREN_random()
            self.__seed = random.get_seed()
        else:
            random = _utilities.SIREN_random(self.__seed)

        if self.__plan is None:
            raise TypeError("the injector needs the plan of its run: "
                            "Injector(..., attempts=N) or Injector(..., events=N)")

        if self.__detector_model is None:
            raise TypeError("detector_model must be provided")

        # 1. One Vertex per process. The keyword form states the same content
        # as lists and dictionaries, so it is turned into Vertex objects here.
        from .vertex import Vertex
        primary = self.__primary_vertex
        secondaries = list(self.__secondary_vertices)
        if primary is None:
            if self.__primary_type is None:
                raise TypeError("primary_type must be provided")
            if len(self.__primary_interactions) == 0:
                raise TypeError("primary_interactions must be provided")
            if len(self.__primary_injection_distributions) == 0:
                raise TypeError("primary_injection_distributions must be provided")
            if sorted(self.__secondary_interactions.keys()) != sorted(
                    self.__secondary_injection_distributions.keys()):
                raise ConfigurationError(
                    "secondary_interactions and secondary_injection_distributions "
                    "must have the same keys")
            primary = Vertex(self.__primary_type, self.__primary_interactions,
                             distributions=self.__primary_injection_distributions)
            secondaries = [
                Vertex(secondary_type, models,
                       distributions=self.__secondary_injection_distributions[secondary_type])
                for secondary_type, models in self.__secondary_interactions.items()]
            if secondaries and self.__stopping_condition is None:
                # As on main: without a stopping condition no daughter continues.
                warnings.warn(
                    "secondary processes are given for {} but no stopping_condition "
                    "is set. No daughter continues, so these processes are not "
                    "used.".format(sorted(str(v._resolved_particle) for v in secondaries)),
                    RuntimeWarning)
        else:
            self._read_vertices(primary, secondaries, _validation, _expand)

        # A Python model that leaves a required method to the abstract C++ base
        # would abort inside C++ without a message.
        for vertex in [primary] + secondaries:
            _validation.audit_overrides(vertex.interactions)
        self.__built_from = [_describe_vertex(v) for v in [primary] + secondaries]

        # 2. One process per Vertex, then the C++ injector.
        primary_process = primary.compile(is_primary=True, detector=self.__detector_model)
        _validation.validate_injection_distributions(list(primary_process.distributions))
        secondary_processes = [
            vertex.compile(is_primary=False, detector=self.__detector_model)
            for vertex in secondaries]

        self.__injector = _Injector(
            self.__plan,
            self.__detector_model,
            primary_process,
            secondary_processes,
            random,
        )

        if self.__stopping_condition is not None:
            self.stopping_condition = self.__stopping_condition

    def _read_vertices(self, primary, secondaries, _validation, _expand):
        """Take the expansion rules and the read-only properties from the Vertices."""
        all_vertices = [primary] + secondaries
        self.__primary_type = primary._resolved_particle
        self.__primary_interactions = list(primary.interactions)
        self.__primary_injection_distributions = list(primary.distributions)
        for vertex in secondaries:
            ptype = vertex._resolved_particle
            if ptype in self.__secondary_interactions:
                raise ConfigurationError(
                    "two secondary vertices have the same particle type {!r}; "
                    "one vertex per secondary type is allowed".format(str(ptype)))
            self.__secondary_interactions[ptype] = list(vertex.interactions)
            self.__secondary_injection_distributions[ptype] = list(vertex.distributions)

        # A stopping condition without any `expand` decides alone, as in the
        # keyword form. With `expand` it can also end daughters that the rules
        # continue.
        condition = self.__stopping_condition
        if condition is not None and all(vertex.expand is None for vertex in all_vertices):
            return
        # A Vertex without `expand` continues every daughter that has a Vertex.
        specs = [vertex.as_vertex_spec(self.__secondary_interactions.keys())
                 for vertex in all_vertices]
        _validation.validate_expansion_wiring(specs)
        _validation.check_expansion_ends(specs)
        self.__stopping_condition = None
        if any(spec.expand for spec in specs):
            self.__stopping_condition = _expand.compile_expansion(specs)
            if condition is not None:
                self.__stopping_condition = _expand.ExpansionWithStoppingCondition(
                    self.__stopping_condition, condition)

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

        ``on_failure`` is ``'count'`` (default) or ``'raise'``. With ``'raise'``
        a failed attempt raises GenerationFailure, except a miss of the
        geometry (NoPathThroughVolume, NoTargetsOnPath) at any depth: a
        secondary that leaves the detector without a target is an ordinary
        outcome of a run, as a primary that misses is.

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
        return self._generate(on_failure, on_shortfall)

    def _generate(self, on_failure, on_shortfall):
        """The loop of generate(), after its arguments are checked."""
        from . import errors as _errors
        from .utilities import FailureReason
        engine = self.__injector
        geometry_misses = (FailureReason.NoPathThroughVolume, FailureReason.NoTargetsOnPath)

        def count_misses(report):
            return sum(row.count for row in report.by_vertex if row.reason in geometry_misses)

        # The failure record counts each failed attempt by cause. A failed
        # attempt that adds no geometry miss had another cause.
        misses = count_misses(self.report()) if on_failure == "raise" else 0
        # The call that completes the run reports a shortfall; a later call does not.
        finished_before = engine.Finished()
        while not engine.Finished():
            tree = engine.GenerateEvent()
            if len(tree.tree) > 0:
                yield tree
                continue
            if on_failure == "count":
                continue
            report = self.report()
            if count_misses(report) > misses:
                misses += 1
                continue
            details = "\n".join(
                "{} at depth {}, particle {}: {}".format(
                    row.reason_name, row.depth, row.particle, row.exemplar)
                for row in report.by_vertex if row.reason not in geometry_misses)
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

    def reset(self, *, attempts=None, events=None, max_attempts=None):
        """Start a new run with a new plan: ``reset(attempts=N)`` or ``reset(events=N)``.

        The progress and the failure record return to zero, the run index
        increases by one, and the random number stream continues. The trees
        of the earlier run keep their weights only if the run was weighted or
        saved before the reset; otherwise a RuntimeWarning says so.
        """
        plan = _run_plan(attempts, events, max_attempts)
        if self.__injector is None:
            self.__plan = plan
        else:
            self.__injector.Reset(plan)

    def report(self):
        """The failures of the present run by cause, as an InjectionReport."""
        from .report import InjectionReport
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
        """The plan of the present run, a read-only Plan; None before one is given."""
        plan = self.__injector.Plan() if self.__injector is not None else self.__plan
        if plan is None:
            return None
        if plan.CountsEvents():
            return Plan(attempts=None, events=plan.events, max_attempts=plan.max_attempts)
        return Plan(attempts=plan.attempts, events=None, max_attempts=None)

    @property
    def progress(self):
        """What the present run has made, a read-only Progress."""
        if self.__injector is None:
            return Progress(attempts=0, events=0, finished=False)
        progress = self.__injector.Progress()
        return Progress(attempts=progress.attempts, events=progress.events,
                        finished=self.__injector.Finished())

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

    def save(self, filename):
        """Write the injector to a file.

        The file holds the processes with their weighting modes and final-state
        proposals, the `expand` rules and the state of the random number
        generator. It cannot hold a model or distribution written in Python,
        or a stopping_condition function. Each of these raises
        NotSerializableError. Use pickle to keep a stopping function. The
        physical side of the weight is saved with the Weighter.

        Deprecated: use siren.save(path, injector).
        """
        warnings.warn("Injector.save is deprecated; use siren.save(path, injector)",
                      DeprecationWarning, stacklevel=2)
        from . import errors as _errors
        if self.__injector is None:
            self._build()
        self._guard_serializable(_errors)
        self.__injector.SaveInjector(filename)

    def _guard_serializable(self, _errors, for_pickle=False):
        offenders = []
        # The stopping condition rides along in the pickle state tuple, so
        # pickle preserves it; the standalone C++ archive cannot.
        if (self.stopping_condition is not None and not for_pickle
                and not isinstance(self.stopping_condition, _injection.SecondaryExpansion)):
            offenders.append(
                "a stopping condition is set (not archived; use pickle, which "
                "preserves it)")
        for interaction in self.__primary_interactions:
            if is_python_subclass(interaction):
                offenders.append(
                    "primary interaction {!r} is a Python subclass (not "
                    "serializable)".format(type(interaction).__name__))
        for dist in self.__primary_injection_distributions:
            if is_python_subclass(dist):
                offenders.append(
                    "primary distribution {!r} is a Python subclass (not "
                    "serializable)".format(type(dist).__name__))
        for stype, interactions in self.__secondary_interactions.items():
            for interaction in interactions:
                if is_python_subclass(interaction):
                    offenders.append(
                        "secondary interaction {!r} for type {} is a Python "
                        "subclass (not serializable)".format(
                            type(interaction).__name__, str(stype)))
        for stype, dists in self.__secondary_injection_distributions.items():
            for dist in dists:
                if is_python_subclass(dist):
                    offenders.append(
                        "secondary distribution {!r} for type {} is a Python "
                        "subclass (not serializable)".format(
                            type(dist).__name__, str(stype)))
        if offenders:
            raise _errors.NotSerializableError(
                "this injector cannot be saved without silently changing "
                "physics on reload:\n  - " + "\n  - ".join(offenders),
                offenders=offenders)

    load = _ArchiveLoader()

    def _load_archive(self, filename):
        """Read an injector from a file written by save().

        The loaded injector continues the random number stream where the saved
        one stopped, and keeps the `expand` rules. A file of version 0 has no
        generator state; the loaded injector then starts a new unseeded stream.
        """
        condition = self.stopping_condition
        if self.__injector is None:
            random = (_utilities.SIREN_random() if self.__seed is None
                      else _utilities.SIREN_random(self.__seed))
            # The archive holds the plan; the one given here is not used.
            self.__injector = _Injector(1, filename, random)
        else:
            self.__injector.LoadInjector(filename)
        self.__seed = self.__injector.GetRandom().get_seed()
        self.__stopping_condition = self.__injector.GetSecondaryExpansion()
        if self.__injector.HasStoppingCondition():
            self.__stopping_condition = condition
        self._restore_engine_configuration()

    # ------------------------------------------------------------------ #
    #  Copies                                                              #
    # ------------------------------------------------------------------ #

    # A copy is a new injector: its C++ injector draws a run number of its
    # own. copy.copy shares the models with the original; copy.deepcopy does not.
    def __copy__(self):
        from ._copy import copy_state
        result = copy_state(self)
        if self.__injector is not None:
            result.__injector = copy.copy(self.__injector)
        return result

    def __deepcopy__(self, memo):
        # The models are copied through the archive of the C++ injector, as a
        # pickle copies them, so the injector is built first.
        from ._copy import copy_state
        self._build()
        result = copy_state(self)
        memo[id(self)] = result
        result.__injector = copy.deepcopy(self.__injector, memo)
        # The wrapper reads the copied models from the copied C++ injector. The
        # plan and the Vertex objects it was built from are kept.
        kept = (self.__plan, self.__primary_vertex, self.__secondary_vertices)
        result._restore_engine_configuration()
        result.__plan, result.__primary_vertex, result.__secondary_vertices = kept
        return result

    # ------------------------------------------------------------------ #
    #  Pickling                                                            #
    # ------------------------------------------------------------------ #

    def __getstate__(self):
        from . import errors as _errors
        if self.__injector is None:
            self._build()
        self._guard_serializable(_errors, for_pickle=True)
        condition = self.stopping_condition
        if condition is not None and not isinstance(condition, _injection.SecondaryExpansion):
            # A callback set directly on the engine comes back as a pybind
            # wrapper, whose pickle error ("cannot pickle 'PyCapsule'") does
            # not say what to change.
            import pickle
            try:
                pickle.dumps(condition)
            except Exception as error:
                raise _errors.NotSerializableError(
                    "the stopping condition cannot be pickled ({}: {}). A callback "
                    "set directly with injector.engine.SetStoppingCondition loses "
                    "its Python identity; set it through Injector.stopping_condition "
                    "with a picklable function, or use Vertex(expand=[...])."
                    .format(type(error).__name__, error),
                    offenders=["stopping condition is not picklable"]) from error
        return (self.__seed, condition, self.__injector._getstate_without_callback(),
                self.__built_from)

    def __setstate__(self, state):
        if len(state) not in (3, 4):
            raise ValueError("Unsupported Injector pickle state")
        self.__seed, self.__stopping_condition, injector_state = state[:3]
        self.__built_from = state[3] if len(state) == 4 else None
        self.__injector = _Injector.__new__(_Injector)
        if self.__injector is None:
            raise TypeError("Failed to create C++ Injector object")
        self.__injector.__setstate__(injector_state)
        self._restore_engine_configuration()
        if self.__stopping_condition is not None:
            self.stopping_condition = self.__stopping_condition

    def _restore_engine_configuration(self):
        """Read the configuration back from the C++ injector after a load."""
        self.__stopping_revision = self.__injector.GetStoppingConditionRevision()
        self.__plan = None
        self.__detector_model = self.__injector.GetDetectorModel()
        primary_process = self.__injector.GetPrimaryProcess()
        self.__primary_type = primary_process.primary_type
        self.__primary_interactions = list(primary_process.interactions.GetCrossSections()) + list(primary_process.interactions.GetDecays())
        self.__primary_injection_distributions = list(primary_process.distributions)
        self.__secondary_interactions = {}
        self.__secondary_injection_distributions = {}
        self.__primary_vertex = None
        self.__secondary_vertices = []
        for secondary_type, secondary_process in self.__injector.GetSecondaryProcessMap().items():
            self.__secondary_interactions[secondary_type] = list(secondary_process.interactions.GetCrossSections()) + list(secondary_process.interactions.GetDecays())
            self.__secondary_injection_distributions[secondary_type] = list(secondary_process.distributions)

    # ------------------------------------------------------------------ #
    #  Properties                                                          #
    # ------------------------------------------------------------------ #

    @property
    def primary(self):
        """The primary Vertex. None for the keyword form and for a loaded injector."""
        return self.__primary_vertex

    @property
    def built_from(self):
        """A description of the Vertex objects this injector was built from,
        one dictionary per Vertex, primary first. It is kept through a save
        and a load, for reading only; nothing is rebuilt from it. An object
        without a readable form is named by its class, without its parameters.
        None before the injector is built."""
        return self.__built_from

    @property
    def secondaries(self):
        """The secondary Vertices, in declaration order."""
        return tuple(self.__secondary_vertices)

    @property
    def seed(self):
        return self.__seed

    @seed.setter
    def seed(self, seed):
        self.__seed = seed
        if self.__injector is not None:
            # The engine exposes only SetRandom; install a fresh engine
            # seeded from the new value (streams restart, not resume).
            self.__injector.SetRandom(_utilities.SIREN_random(seed))

    # The names of main. Each works and gives a DeprecationWarning.
    @property
    def number_of_events(self):
        """The older name of the limit of attempts of the plan."""
        warnings.warn("number_of_events is the older name of attempts; read injector.plan",
                      DeprecationWarning, stacklevel=2)
        plan = self.__injector.Plan() if self.__injector is not None else self.__plan
        return plan.AttemptLimit() if plan is not None else 0

    @number_of_events.setter
    def number_of_events(self, number_of_events):
        warnings.warn("number_of_events is the older name of attempts; "
                      "write Injector(attempts=N)", DeprecationWarning, stacklevel=2)
        if self.__injector is not None:
            raise ValueError("Cannot change the number of events after initialization")
        self.__plan = _run_plan(number_of_events, None, None)

    @property
    def attempts(self):
        """The older name of progress.attempts."""
        warnings.warn("injector.attempts is the older name of injector.progress.attempts",
                      DeprecationWarning, stacklevel=2)
        return self.progress.attempts

    @property
    def injected_events(self):
        """The older name of progress.events."""
        warnings.warn("injector.injected_events is the older name of injector.progress.events",
                      DeprecationWarning, stacklevel=2)
        return self.progress.events

    def reset_injected_events(self):
        """The older form of reset: a new run with the same plan."""
        warnings.warn("reset_injected_events() is the older form of "
                      "reset(attempts=N) or reset(events=N)", DeprecationWarning, stacklevel=2)
        if self.__injector is not None:
            self.__injector.Reset(self.__injector.Plan())

    @property
    def detector_model(self):
        if self.__injector is not None:
            return self.__injector.GetDetectorModel()
        return self.__detector_model

    @detector_model.setter
    def detector_model(self, detector_model):
        if self.__injector is not None:
            self.__injector.SetDetectorModel(detector_model)
        self.__detector_model = detector_model

    @property
    def primary_type(self):
        return self.__primary_type

    @primary_type.setter
    def primary_type(self, primary_type):
        if self.__injector is not None:
            primary_process = self.__injector.GetPrimaryProcess()
            primary_process.primary_type = primary_type
        self.__primary_type = primary_type

    @property
    def primary_interactions(self):
        return self.__primary_interactions

    @primary_interactions.setter
    def primary_interactions(self, primary_interactions):
        if self.__injector is not None:
            primary_process = self.__injector.GetPrimaryProcess()
            primary_interaction_collection = _interactions.InteractionCollection(
                self.primary_type, primary_interactions
            )
            # The signature list of the process must hold for the new models.
            previous = primary_process.interactions
            primary_process.interactions = primary_interaction_collection
            try:
                primary_process.ValidateGeneratedSignatures()
            except Exception:
                primary_process.interactions = previous
                raise
        self.__primary_interactions = primary_interactions

    @property
    def primary_injection_distributions(self):
        return self.__primary_injection_distributions

    @primary_injection_distributions.setter
    def primary_injection_distributions(self, primary_injection_distributions):
        if self.__injector is not None:
            raise ConfigurationError(
                "Cannot replace distributions on a built Injector; construct a new Injector")
        self.__primary_injection_distributions = primary_injection_distributions

    @property
    def secondary_interactions(self):
        return self.__secondary_interactions

    @secondary_interactions.setter
    def secondary_interactions(self, secondary_interactions):
        if self.__injector is not None:
            secondary_processes = self.__injector.GetSecondaryProcessMap()
            current_secondary_types = sorted(list(secondary_processes.keys()))
            new_secondary_types = sorted(list(secondary_interactions.keys()))
            if current_secondary_types != new_secondary_types:
                raise ValueError("Cannot change the secondary types after initialization")
            # A rejected update must leave every process and the Python model
            # references unchanged, even when a later signature list is bad.
            previous = {secondary_type: secondary_process.interactions
                        for secondary_type, secondary_process in secondary_processes.items()}
            try:
                for secondary_type, secondary_process in secondary_processes.items():
                    secondary_process.interactions = _interactions.InteractionCollection(
                        secondary_type, secondary_interactions[secondary_type])
                    secondary_process.ValidateGeneratedSignatures()
            except Exception:
                for secondary_type, secondary_process in secondary_processes.items():
                    secondary_process.interactions = previous[secondary_type]
                raise
        self.__secondary_interactions = secondary_interactions

    @property
    def secondary_injection_distributions(self):
        return self.__secondary_injection_distributions

    @secondary_injection_distributions.setter
    def secondary_injection_distributions(self, secondary_injection_distributions):
        if self.__injector is not None:
            raise ConfigurationError(
                "Cannot replace distributions on a built Injector; construct a new Injector")
        self.__secondary_injection_distributions = secondary_injection_distributions

    @property
    def stopping_condition(self):
        if self.__injector is not None:
            revision = self.__injector.GetStoppingConditionRevision()
            if revision != self.__stopping_revision:
                condition = self.__injector.GetSecondaryExpansion()
                if condition is None and self.__injector.HasStoppingCondition():
                    condition = self.__injector.GetStoppingCondition()
                self.__stopping_condition = condition
                self.__stopping_revision = revision
        return self.__stopping_condition

    @stopping_condition.setter
    def stopping_condition(self, stopping_condition):
        if self.__injector is not None:
            _set_stopping_condition(self.__injector, stopping_condition)
            self.__stopping_revision = self.__injector.GetStoppingConditionRevision()
        self.__stopping_condition = stopping_condition

    @wraps(_Injector.NewRecord)
    def new_record(self):
        return self.__injector.NewRecord()
    new_record.__name__ = "new_record"
    new_record.__doc__ = _Injector.NewRecord.__doc__.replace("NewRecord", "new_record")

    @wraps(_Injector.GenerateEvent)
    def generate_event(self):
        if self.__injector is None:
            self._build()
        return self.__injector.GenerateEvent()
    generate_event.__name__ = "generate_event"
    generate_event.__doc__ = _Injector.GenerateEvent.__doc__.replace("GenerateEvent", "generate_event")

    @property
    def density_variables(self):
        if self.__injector is not None:
            return self.__injector.DensityVariables()
        return None


def _set_stopping_condition(engine, condition):
    if isinstance(condition, _injection.SecondaryExpansion):
        engine.SetSecondaryExpansion(condition)
    else:
        engine.SetStoppingCondition(condition)

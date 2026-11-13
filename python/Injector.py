from . import utilities as _utilities
from . import math as _math
from . import dataclasses as _dataclasses
from . import geometry as _geometry
from . import detector as _detector
from . import interactions as _interactions
from . import distributions as _distributions
from . import injection as _injection

import json
import operator
import warnings
from functools import wraps

from typing import Tuple, List, Dict, Optional, Union, Callable
from typing import TYPE_CHECKING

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
            target = owner() if instance is None else instance
            target._load_archive(filename)
            return target
        load.__doc__ = owner._load_archive.__doc__
        return load


def _positive_integer(value, name):
    """value as an int; raises ValueError naming the argument if it is not a positive integer."""
    try:
        value = operator.index(value)
    except TypeError as error:
        raise ValueError("{} must be a positive integer".format(name)) from error
    if value <= 0:
        raise ValueError("{} must be a positive integer".format(name))
    return value


class Injector:
    """Biased-sampling injector.

    Two authoring surfaces compile to one engine configuration:

    * the spec form ``Injector(detector=..., primary=Vertex(...),
      secondaries=(...), events=N)`` or ``attempts=N`` builds each process
      from a Vertex; and
    * the legacy keyword form (``number_of_events``, ``primary_type``,
      ``primary_interactions``, the four ``secondary_*`` dicts,
      ``stopping_condition``) is compiled through the same validation and
      assembly path -- a translation shim, not a parallel code path.

    Counting. An attempt is one draw from the injector. An event is an attempt
    that returned a tree. A failure is an attempt that returned an empty tree.
    So ``attempts = events + failures``.

    ``generate(attempts=N)`` makes exactly N attempts. ``generate(events=N)``
    retries failures until N events exist. A count given to the constructor
    as ``attempts=N`` or ``events=N`` is the default for ``generate()``. The
    legacy ``number_of_events`` is the attempt limit of the legacy loops and
    sets no default.

    ``report()`` renders the engine failure ledger; ``engine`` exposes the raw
    C++ injector.
    """

    def __init__(
        self,
        number_of_events: Optional[int] = None,
        detector_model: Optional[_detector.DetectorModel] = None,
        seed: Optional[int] = None,
        primary_type: Optional[_dataclasses.ParticleType] = None,
        primary_interactions: List[Union[_interactions.CrossSection, _interactions.Decay]] = None,
        primary_injection_distributions: List[_distributions.PrimaryInjectionDistribution] = None,
        primary_phase_spaces: Optional[Dict[_dataclasses.InteractionSignature, _injection.MixtureProposal]] = None,
        primary_weighting_mode=None,
        secondary_interactions: Optional[Dict[_dataclasses.ParticleType, List[Union[_interactions.CrossSection, _interactions.Decay]]]] = None,
        secondary_injection_distributions: Optional[Dict[_dataclasses.ParticleType, List[_distributions.SecondaryInjectionDistribution]]] = None,
        secondary_phase_spaces: Optional[Dict[_dataclasses.ParticleType, Dict[_dataclasses.InteractionSignature, _injection.MixtureProposal]]] = None,
        secondary_weighting_modes: Optional[Dict[_dataclasses.ParticleType, object]] = None,
        stopping_condition: Optional[Callable[[_dataclasses.InteractionTree, _dataclasses.InteractionTreeDatum, int], bool]] = None,
        *,
        detector: Optional[_detector.DetectorModel] = None,
        primary=None,
        secondaries=(),
        attempts: Optional[int] = None,
        events: Optional[int] = None,
        max_attempts: Optional[int] = None,
        primary_generated_decays=None,
        secondary_generated_decays=None,
    ):
        if primary is not None:
            legacy = {
                "primary_type": primary_type, "primary_interactions": primary_interactions,
                "primary_injection_distributions": primary_injection_distributions,
                "primary_phase_spaces": primary_phase_spaces,
                "primary_weighting_mode": primary_weighting_mode,
                "primary_generated_decays": primary_generated_decays,
                "secondary_interactions": secondary_interactions,
                "secondary_injection_distributions": secondary_injection_distributions,
                "secondary_phase_spaces": secondary_phase_spaces,
                "secondary_weighting_modes": secondary_weighting_modes,
                "secondary_generated_decays": secondary_generated_decays,
            }
            supplied = [key for key, value in legacy.items() if value is not None]
            if supplied:
                raise TypeError("Cannot mix Vertex and legacy process arguments: "
                                + ", ".join(supplied))
        elif secondaries:
            raise TypeError("secondaries requires a primary Vertex")
        if sum(count is not None for count in (number_of_events, attempts, events)) > 1:
            raise TypeError("Supply only one of attempts, events or number_of_events")
        if detector is not None and detector_model is not None:
            raise TypeError("Supply detector or detector_model, not both")
        self.__seed = None
        self.__number_of_events = 0
        # Which count generate() uses when it is given none: "attempts",
        # "events", or None when only the legacy number_of_events was given.
        self.__default_count = None
        self.__detector_model = None

        self.__primary_type = None
        self.__primary_interactions = []
        self.__primary_injection_distributions = []
        self.__primary_phase_spaces = {}
        self.__primary_generated_decays = primary_generated_decays
        self.__secondary_generated_decays = dict(secondary_generated_decays or {})

        self.__secondary_interactions = {}
        self.__secondary_injection_distributions = {}
        self.__secondary_phase_spaces = {}
        self.__primary_weighting_mode = None
        self.__secondary_weighting_modes = {}
        self.__stopping_condition = None
        self.__stopping_revision = None

        self.__injector = None

        # Spec-form fields (Vertex-based authoring).
        self.__primary_vertex = None
        self.__secondary_vertices = []
        self.__primary_compiled_process = None
        self.__secondary_compiled_processes = {}
        self.__max_attempts = max_attempts

        # Strong references to Python models/distributions/mixtures so their
        # pybind trampolines survive gc while the compiled processes hold them.
        self.__keepalive = []

        detector_model = detector_model if detector_model is not None else detector
        if attempts is not None:
            number_of_events, self.__default_count = attempts, "attempts"
        if events is not None:
            number_of_events, self.__default_count = events, "events"

        if seed is not None:
            self.__seed = seed
        if number_of_events is not None:
            self.__number_of_events = number_of_events
        if detector_model is not None:
            self.__detector_model = detector_model
        if primary_type is not None:
            self.__primary_type = primary_type
        if primary_interactions is not None:
            self.__primary_interactions = primary_interactions
        if primary_injection_distributions is not None:
            self.__primary_injection_distributions = primary_injection_distributions
        if primary_phase_spaces is not None:
            self.__primary_phase_spaces = primary_phase_spaces
        if secondary_interactions is not None:
            self.__secondary_interactions = secondary_interactions
        if secondary_injection_distributions is not None:
            self.__secondary_injection_distributions = secondary_injection_distributions
        if secondary_phase_spaces is not None:
            self.__secondary_phase_spaces = secondary_phase_spaces
        if primary_weighting_mode is not None:
            self.__primary_weighting_mode = primary_weighting_mode
        if secondary_weighting_modes is not None:
            self.__secondary_weighting_modes = secondary_weighting_modes
        if stopping_condition is not None:
            self.__stopping_condition = stopping_condition

        if primary is not None:
            self.__primary_vertex = primary
            self.__secondary_vertices = list(secondaries)

    # ------------------------------------------------------------------ #
    #  Build (single validation choke point)                              #
    # ------------------------------------------------------------------ #

    def _build(self):
        """Commit compiled state only after the complete configuration passes."""
        if self.__injector is not None:
            return
        from ._copy import copy_state
        candidate = copy_state(self)
        candidate.__keepalive = list(self.__keepalive)
        candidate.__secondary_interactions = dict(self.__secondary_interactions)
        candidate.__secondary_injection_distributions = dict(
            self.__secondary_injection_distributions)
        candidate.__secondary_generated_decays = dict(self.__secondary_generated_decays)
        candidate._build_engine()
        self.__dict__.update(candidate.__dict__)

    def _build_engine(self):
        """Validate the configuration and construct the engine injector.

        Every path -- spec Vertices or legacy kwargs -- lands here. It resolves
        the RNG streams, compiles processes, checks the injection
        distributions, expand wiring, per-signature name resolution and mixture
        measures, runs the detector-dependent channel-density probe, and builds
        the C++ injector.
        """
        from . import _validation
        from . import errors as _errors
        from . import expand as _expand

        if self.__seed is None:
            random = _utilities.SIREN_random()
            self.__seed = random.get_seed()
        else:
            random = _utilities.SIREN_random(self.__seed)
        # An independent stream for config-time validation probes, so a probe
        # draw never perturbs the generation stream. The seed is masked to the
        # 32-bit range the RNG constructor accepts.
        validation_random = _utilities.SIREN_random(int(self.__seed) & 0x7FFFFFFF)

        if self.__number_of_events is None:
            raise ValueError("number_of_events must be provided")
        elif self.__number_of_events <= 0:
            raise ValueError("number_of_events must be positive")

        if self.__detector_model is None:
            raise ValueError("detector_model must be provided")

        if self.__primary_vertex is not None:
            self._compile_from_vertices(_validation, _expand)

        if self.__primary_type is None:
            raise ValueError("primary_type must be provided")
        if len(self.__primary_interactions) == 0:
            raise ValueError("primary_interactions must be provided")
        if len(self.__primary_injection_distributions) == 0:
            raise ValueError("primary_injection_distributions must be provided")

        _validation.validate_injection_distributions(
            self.__primary_injection_distributions)

        # Cross-key validation of every secondary-keyed dict (a typo'd key in
        # any of the four dicts raises here rather than silently vanishing).
        _validation.validate_secondary_keys(
            ("secondary_interactions", self.__secondary_interactions),
            ("secondary_injection_distributions", self.__secondary_injection_distributions),
            ("secondary_phase_spaces", self.__secondary_phase_spaces),
            ("secondary_weighting_modes", self.__secondary_weighting_modes),
            ("secondary_generated_decays", self.__secondary_generated_decays),
        )
        if sorted(self.__secondary_interactions.keys()) != sorted(
                self.__secondary_injection_distributions.keys()):
            raise ValueError(
                "secondary_interactions and secondary_injection_distributions "
                "must have the same keys")

        if self.__secondary_interactions and self.__stopping_condition is None:
            raise _errors.ConfigurationError(
                "secondary processes are configured ({}) but no stopping "
                "condition governs their expansion; the engine's default "
                "stopping condition would silently prune every secondary. "
                "Provide stopping_condition=..., or (spec form) wire "
                "Vertex(expand=[...]).".format(
                    sorted(str(k) for k in self.__secondary_interactions)))
        # Every trampoline-derived model (authoring bases and legacy direct
        # subclasses alike) must implement its base's required virtuals; a
        # silent pure-virtual fall-through aborts opaquely in C++ otherwise.
        _validation.audit_overrides(self.__primary_interactions)
        for _models_list in self.__secondary_interactions.values():
            _validation.audit_overrides(_models_list)

        primary_process = self._assemble_primary_process()
        secondary_processes = self._assemble_secondary_processes()
        _validation.validate_creation_position(primary_process, is_primary=True)
        for process in secondary_processes:
            _validation.validate_creation_position(process, is_primary=False)

        self._probe_phase_spaces(
            _validation, primary_process, secondary_processes, validation_random)

        self.__injector = _Injector(
            self.__number_of_events,
            self.__detector_model,
            primary_process,
            secondary_processes,
            random,
        )

        if self.__stopping_condition is not None:
            self.stopping_condition = self.__stopping_condition

    def _compile_from_vertices(self, _validation, _expand):
        """Translate spec Vertices into the legacy field storage.

        The compiled processes and their distributions/phase spaces are read
        back into the same private fields the legacy path populates, so a
        single assembly path serves both surfaces.
        """
        primary = self.__primary_vertex
        all_vertices = [primary] + list(self.__secondary_vertices)
        has_expand = any(v.expand or v.continue_if is not None
                         for v in all_vertices)
        _validation.check_expand_vs_legacy_stopping(
            self.__stopping_condition is not None, has_expand)

        self.__keepalive.append(primary)
        self.__primary_type = primary._resolved_particle
        self.__primary_interactions = list(primary.interactions)
        self.__primary_generated_decays = primary.generated_decays
        self.__primary_injection_distributions = list(primary.distributions)

        specs = [primary.as_vertex_spec()]
        for sv in self.__secondary_vertices:
            self.__keepalive.append(sv)
            ptype = sv._resolved_particle
            # Two secondary vertices resolving to the same particle type would
            # each overwrite the other's interactions/distributions/process in
            # the by-type maps below; require a single vertex per type.
            if ptype in self.__secondary_interactions:
                from . import errors as _errors
                raise _errors.ConfigurationError(
                    "two secondary vertices resolve to the same particle type "
                    "{!r}; a chain admits one vertex per secondary type".format(
                        str(ptype)))
            self.__secondary_interactions[ptype] = list(sv.interactions)
            self.__secondary_generated_decays[ptype] = sv.generated_decays
            self.__secondary_injection_distributions[ptype] = list(sv.distributions)
            specs.append(sv.as_vertex_spec())

        if self.__stopping_condition is None:
            _validation.validate_expansion_wiring(specs)
        if has_expand:
            self.__stopping_condition = _expand.compile_expansion(specs)

        # Compile per-signature phase spaces from each Vertex's kinematics.
        primary_process = primary.compile(
            is_primary=True, detector=self.__detector_model)
        self.__primary_compiled_process = primary_process
        self.__secondary_compiled_processes = {}
        for sv in self.__secondary_vertices:
            proc = sv.compile(is_primary=False, detector=self.__detector_model)
            self.__secondary_compiled_processes[sv._resolved_particle] = proc

    def _assemble_primary_process(self):
        if self.__primary_compiled_process is not None:
            return self.__primary_compiled_process
        primary_interaction_collection = _interactions.InteractionCollection(
            self.__primary_type, self.__primary_interactions)
        primary_process = _injection.PrimaryInjectionProcess(
            self.__primary_type, primary_interaction_collection)
        if self.__primary_generated_decays is not None:
            from .vertex import _unselected_decays
            primary_process.SetSkippedSignatures(_unselected_decays(
                self.__primary_type, self.__primary_interactions, self.__primary_generated_decays))
        primary_process.distributions = self.__primary_injection_distributions
        for sig, ps in self.__primary_phase_spaces.items():
            primary_process.SetFinalStateProposal(sig, ps)
        if self.__primary_weighting_mode is not None:
            primary_process.weighting_mode = self.__primary_weighting_mode
        return primary_process

    def _assemble_secondary_processes(self):
        if self.__secondary_compiled_processes:
            return list(self.__secondary_compiled_processes.values())
        secondary_processes = []
        for secondary_type, sec_ints in self.__secondary_interactions.items():
            secondary_interaction_collection = _interactions.InteractionCollection(
                secondary_type, sec_ints)
            secondary_process = SecondaryInjectionProcess(
                secondary_type, secondary_interaction_collection)
            generated_decays = self.__secondary_generated_decays.get(secondary_type)
            if generated_decays is not None:
                from .vertex import _unselected_decays
                secondary_process.SetSkippedSignatures(_unselected_decays(
                    secondary_type, sec_ints, generated_decays))
            secondary_process.distributions = (
                self.__secondary_injection_distributions[secondary_type])
            if secondary_type in self.__secondary_phase_spaces:
                for sig, ps in self.__secondary_phase_spaces[secondary_type].items():
                    secondary_process.SetFinalStateProposal(sig, ps)
            if secondary_type in self.__secondary_weighting_modes:
                secondary_process.weighting_mode = (
                    self.__secondary_weighting_modes[secondary_type])
            secondary_processes.append(secondary_process)
        return secondary_processes

    def _probe_phase_spaces(self, _validation, primary_process,
                            secondary_processes, validation_random):
        """Run the detector-dependent ProbeMixtureDensities probe.

        Only mixtures actually registered on a process are probed. A typed
        SIREN error (a measure incompatibility, a configuration error, a weight
        calculation error, and every other error in ``errors.py``) is a real
        fault and propagates; a probe that simply cannot run on the synthetic
        template (unsolvable kinematics, missing target mass) surfaces as a bare
        ValueError/TypeError/RuntimeError and is skipped -- the config-time
        Mixture.validate() already screened measures without a detector.
        """
        typed_errors = _typed_siren_errors()
        processes = [primary_process] + list(secondary_processes)
        for process in processes:
            ps_map = process.GetFinalStateProposals()
            for sig, mcps in ps_map.items():
                try:
                    diagnostics = _validation.probe_channel_densities(
                        mcps, sig, self.__detector_model, validation_random)
                    for diagnostic in diagnostics:
                        warnings.warn(str(diagnostic), RuntimeWarning, stacklevel=3)
                except typed_errors:
                    raise
                except (ValueError, TypeError, RuntimeError) as error:
                    warnings.warn("Channel density probe skipped: " + str(error),
                                  RuntimeWarning, stacklevel=3)

    def __initialize_injector(self):
        self._build()

    # ------------------------------------------------------------------ #
    #  Generation                                                          #
    # ------------------------------------------------------------------ #

    def generate(self, *, attempts=None, events=None, max_attempts=None,
                 on_shortfall="warn", progress=None, min_efficiency=None,
                 on_failure="retry"):
        """Generate events and return their trees. Failed attempts return nothing.

        Give one count by keyword. A count without a keyword is refused,
        because the two counts give different statistics:

        * ``attempts=N`` makes exactly N attempts and returns the events among
          them. The number of events is binomial. The weights divide by the
          number of attempts, and their sum is an unbiased rate.
        * ``events=N`` retries failed attempts until N events exist, or until
          ``max_attempts`` attempts were made (default ``1000 * N``). Here the
          number of attempts is random, and the summed weight overestimates
          the rate by a relative amount of order ``(1 - acceptance) / N``.

        With no count, ``generate`` uses the one given to the constructor as
        ``attempts=`` or ``events=``.

        ``on_shortfall`` says what happens when ``events=N`` ends with fewer
        than N events: ``'warn'`` (default), ``'raise'`` or ``'ignore'``. Each
        carries an InjectionReport. ``min_efficiency`` ends the run early when
        events / attempts falls below it. ``on_failure='raise'`` raises
        GenerationFailure at a failed attempt, except for NoPathThroughVolume
        and NoTargetsOnPath, which are ordinary misses of the geometry.

        ``progress(done, total)`` is called after each attempt with
        ``attempts=`` and after each event with ``events=``.

        The counters keep growing over several calls until ``reset()``.
        Weight the trees of all calls together after the last call.
        """
        from . import errors as _errors

        if on_failure not in ("retry", "raise"):
            raise ValueError("on_failure must be 'retry' or 'raise'")
        if on_shortfall not in ("warn", "raise", "ignore"):
            raise ValueError("on_shortfall must be 'warn', 'raise', or 'ignore'")
        if min_efficiency is not None and not 0 <= min_efficiency <= 1:
            raise ValueError("min_efficiency must be between zero and one")
        if self.__injector is None:
            self._build()

        # 1. Which count ends the run.
        if attempts is not None and events is not None:
            raise TypeError("Supply attempts or events, not both")
        if attempts is None and events is None:
            if self.__default_count == "attempts":
                attempts = self.__number_of_events
            elif self.__default_count == "events":
                events = self.__number_of_events
            else:
                raise TypeError(
                    "generate() needs attempts=N (exactly N attempts) or "
                    "events=N (retry until N events)")
        fixed_attempts = attempts is not None

        # 2. How many attempts the run may make.
        previous_attempts = self.__injector.Attempts()
        remaining_in_counter = 2**32 - 1 - previous_attempts
        if fixed_attempts:
            if max_attempts is not None:
                raise TypeError("max_attempts applies only with events=")
            attempt_budget = _positive_integer(attempts, "attempts")
            if attempt_budget > remaining_in_counter:
                raise ValueError("Native attempt counter is exhausted; reset before a new run")
        else:
            events = _positive_integer(events, "events")
            if max_attempts is None:
                max_attempts = self.__max_attempts
            if max_attempts is None:
                max_attempts = events * 1000
            attempt_budget = min(_positive_integer(max_attempts, "max_attempts"),
                                 remaining_in_counter)
            if attempt_budget == 0:
                raise ValueError("Native attempt counter is exhausted; reset before a new run")

        # Give the efficiency estimate a minimum sample before it can end the
        # run, so that an unlucky start does not.
        min_efficiency_warmup = 50

        # 3. Attempt until the count is reached. The engine refuses attempts
        # beyond its limit, so the limit is raised for the length of this run.
        self.__injector._set_run_attempt_limit(previous_attempts + attempt_budget)
        trees = []
        made = 0
        try:
            while made < attempt_budget and (fixed_attempts or len(trees) < events):
                made += 1
                tree = self.__injector.GenerateEvent()
                if len(tree.tree) == 0:
                    if on_failure == "raise":
                        self.report()._raise_for_failure()
                else:
                    trees.append(tree)
                if progress is not None:
                    if fixed_attempts:
                        progress(made, attempt_budget)
                    elif len(tree.tree) > 0:
                        progress(len(trees), events)
                if (min_efficiency is not None and made >= min_efficiency_warmup
                        and (len(trees) / made) < min_efficiency):
                    message = (
                        "injection efficiency {:.2%} fell below min_efficiency "
                        "{:.2%} after {} attempts ({} succeeded)".format(
                            len(trees) / made, min_efficiency, made, len(trees)))
                    self._handle_shortfall(on_shortfall, message, self.report(), _errors)
                    return trees

            if not fixed_attempts and len(trees) < events:
                message = (
                    "requested {} events but only {} succeeded in {} attempts"
                    .format(events, len(trees), made))
                self._handle_shortfall(on_shortfall, message, self.report(), _errors)
            return trees
        finally:
            self.__injector._set_run_attempt_limit(None)

    def _handle_shortfall(self, on_shortfall, message, report, _errors):
        if on_shortfall == "ignore":
            return
        if on_shortfall == "raise":
            raise _errors.InjectionShortfall(message, report=report)
        if on_shortfall == "warn":
            warnings.warn(_errors.InjectionShortfall(message, report=report))
            return
        raise ValueError(
            "on_shortfall must be 'warn', 'raise', or 'ignore', got {!r}"
            .format(on_shortfall))

    def reset(self, count=None):
        """Set the counters and the failure record to zero.

        With ``count`` given, it replaces the count given to the constructor.
        """
        if self.__injector is None:
            if count is not None:
                self.__number_of_events = count
            return
        if count is not None:
            self.__injector.ResetCounters(count)
            self.__number_of_events = count
        else:
            self.__injector.ResetCounters()

    def report(self):
        """Render the engine failure ledger as an InjectionReport."""
        from .report import InjectionReport
        if self.__injector is None:
            return InjectionReport(0, 0, [], None)
        ledger = self.__injector.GetFailureLedger()
        attempts = self.__injector.Attempts()
        successes = self.__injector.Events()
        last_tree = self.__injector.GetLastFailedTree()
        return InjectionReport.from_ledger(
            ledger, attempts=attempts, successes=successes,
            last_failed_tree=last_tree,
            unregistered_secondaries=self.__injector.UnregisteredSecondaryCount())


    # ------------------------------------------------------------------ #
    #  Introspection                                                       #
    # ------------------------------------------------------------------ #

    @property
    def engine(self):
        """The raw C++ injector, building it on first access."""
        if self.__injector is None:
            self._build()
        return self.__injector

    def describe(self):
        """A short human-readable description of the configuration."""
        lines = ["Injector(events={}, primary={})".format(
            self.__number_of_events, self.__primary_type)]
        if self.__secondary_interactions:
            lines.append("  secondaries: {}".format(
                sorted(str(k) for k in self.__secondary_interactions)))
        return "\n".join(lines)

    def to_dict(self):
        """A plain-dict snapshot of the configuration counts."""
        return {
            "events": self.__number_of_events,
            "seed": self.__seed,
            "primary_type": str(self.__primary_type),
            "secondary_types": [str(k) for k in self.__secondary_interactions],
        }

    def save(self, filename):
        """Serialize the injector, refusing configurations that cannot survive.

        The engine archives processes, including weighting modes and phase-space
        maps and declarative expansion rules, but not Python stopping predicates.
        It cannot serialize Python
        trampoline-derived interactions/distributions or vertex physical
        declarations. Save the Weighter to archive its physical processes.
        Unsupported state raises NotSerializableError. Pickle preserves the stopping
        condition, so pickle a chain that needs one.
        """
        from . import errors as _errors
        if self.__injector is None:
            self._build()
        self._guard_serializable(_errors)
        self.__injector.SaveInjector(filename)

    def _guard_serializable(self, _errors, for_pickle=False, for_weighter=False):
        offenders = []
        # Injector archives contain sampling processes only. A Weighter archive
        # also stores the resolved physical processes, so it preserves these.
        if not for_weighter:
            if getattr(self, '_physical_target_in_weighter', False):
                offenders.append('tuned physical declarations belong to the returned tuning weighter; save that weighter instead')
            vertices = ([self.__primary_vertex] if self.__primary_vertex is not None else [])
            vertices += self.__secondary_vertices
            for vertex in vertices:
                if vertex.physical or vertex.physical_interactions is not None:
                    offenders.append(
                        "vertex {!r} declares physical models/distributions "
                        "(not archived by Injector; save the Weighter instead)"
                        .format(vertex.particle))
        # The stopping condition rides along in the pickle state tuple, so
        # pickle preserves it; the standalone C++ archive cannot.
        if self.stopping_condition is not None and not for_pickle and not _is_native_expansion(self.stopping_condition):
            offenders.append(
                "a stopping condition is set (not archived; use pickle, which "
                "preserves it)")
        for interaction in self.__primary_interactions:
            if _is_trampoline(interaction):
                offenders.append(
                    "primary interaction {!r} is a Python subclass (not "
                    "serializable)".format(type(interaction).__name__))
        for dist in self.__primary_injection_distributions:
            if _is_trampoline(dist):
                offenders.append(
                    "primary distribution {!r} is a Python subclass (not "
                    "serializable)".format(type(dist).__name__))
        for stype, interactions in self.__secondary_interactions.items():
            for interaction in interactions:
                if _is_trampoline(interaction):
                    offenders.append(
                        "secondary interaction {!r} for type {} is a Python "
                        "subclass (not serializable)".format(
                            type(interaction).__name__, str(stype)))
        for stype, dists in self.__secondary_injection_distributions.items():
            for dist in dists:
                if _is_trampoline(dist):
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
        """Construct an Injector from a saved archive.

        A version-1 or newer archive carries the RNG engine state, so the reloaded
        injector RESUMES its generation stream where the saved one left off.
        Version 0 archives omit the engine; the reloaded injector then
        starts a fresh unseeded stream. Version 2 also preserves native
        declarative expansion. Arbitrary Python predicates require pickle.
        """
        condition = self.stopping_condition
        if self.__injector is None:
            random = (_utilities.SIREN_random() if self.__seed is None
                      else _utilities.SIREN_random(self.__seed))
            self.__injector = _Injector(1, filename, random)
        else:
            self.__injector.LoadInjector(filename)
        self.__seed = self.__injector.GetRandom().get_seed()
        self.__stopping_condition = self.__injector.GetSecondaryExpansion()
        if self.__injector.HasStoppingCondition():
            self.__stopping_condition = condition
        self._restore_engine_configuration()

    # ------------------------------------------------------------------ #
    #  Pickling                                                            #
    # ------------------------------------------------------------------ #

    def __getstate__(self):
        from . import errors as _errors
        if self.__injector is None:
            self._build()
        self._guard_serializable(_errors, for_pickle=True)
        condition = self.stopping_condition
        if condition is not None and not _is_native_expansion(condition):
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
                    "with a picklable function, or use native expansion rules."
                    .format(type(error).__name__, error),
                    offenders=["stopping condition is not picklable"]) from error
        return (self.__seed, condition, self.__injector._getstate_without_callback(),
                self.__max_attempts, self.__default_count)

    def __setstate__(self, state):
        if len(state) not in (3, 4, 5):
            raise ValueError("Unsupported Injector pickle state")
        self.__seed, self.__stopping_condition, injector_state = state[:3]
        self.__injector = _Injector.__new__(_Injector)
        if self.__injector is None:
            raise TypeError("Failed to create C++ Injector object")
        self.__injector.__setstate__(injector_state)
        self._restore_engine_configuration()
        if len(state) >= 4:
            self.__max_attempts = state[3]
        if len(state) == 5:
            self.__default_count = state[4]
        if self.__stopping_condition is not None:
            self.stopping_condition = self.__stopping_condition

    def _restore_engine_configuration(self):
        """Restore the shared facade caches after either archive or pickle load."""
        self.__stopping_revision = self.__injector.GetStoppingConditionRevision()
        self.__number_of_events = self.__injector.AttemptLimit()
        self.__default_count = None
        self.__detector_model = self.__injector.GetDetectorModel()
        primary_process = self.__injector.GetPrimaryProcess()
        self.__primary_type = primary_process.primary_type
        self.__primary_interactions = list(primary_process.interactions.GetCrossSections()) + list(primary_process.interactions.GetDecays())
        self.__primary_injection_distributions = list(primary_process.distributions)
        self.__primary_phase_spaces = primary_process.GetFinalStateProposals()
        # The signature lists stay on the restored processes.
        self.__primary_generated_decays = None
        self.__secondary_generated_decays = {}
        self.__secondary_interactions = {}
        self.__secondary_injection_distributions = {}
        self.__secondary_phase_spaces = {}
        self.__primary_vertex = None
        self.__secondary_vertices = []
        self.__primary_compiled_process = None
        self.__secondary_compiled_processes = {}
        self.__keepalive = []
        self.__max_attempts = None
        for secondary_type, secondary_process in self.__injector.GetSecondaryProcessMap().items():
            self.__secondary_interactions[secondary_type] = list(secondary_process.interactions.GetCrossSections()) + list(secondary_process.interactions.GetDecays())
            self.__secondary_injection_distributions[secondary_type] = list(secondary_process.distributions)
            self.__secondary_phase_spaces[secondary_type] = secondary_process.GetFinalStateProposals()

    # ------------------------------------------------------------------ #
    #  Properties (legacy surface, retained)                              #
    # ------------------------------------------------------------------ #

    @property
    def primary(self):
        """The primary Vertex, or None for a legacy/loaded injector."""
        return self.__primary_vertex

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

    @property
    def number_of_events(self):
        if self.__injector is not None:
            return self.__injector.AttemptLimit()
        return self.__number_of_events

    @number_of_events.setter
    def number_of_events(self, number_of_events):
        if self.__injector is not None:
            raise ValueError("Cannot change the number of events after initialization")
        self.__number_of_events = number_of_events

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
            from .errors import ConfigurationError
            raise ConfigurationError(
                "Cannot replace distributions on a built Injector; construct a new Injector")
        self.__primary_injection_distributions = primary_injection_distributions

    @property
    def primary_phase_spaces(self):
        return self.__primary_phase_spaces

    @primary_phase_spaces.setter
    def primary_phase_spaces(self, phase_spaces):
        if self.__injector is not None:
            primary_process = self.__injector.GetPrimaryProcess()
            for sig, ps in phase_spaces.items():
                primary_process.SetFinalStateProposal(sig, ps)
        self.__primary_phase_spaces = phase_spaces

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
            from .errors import ConfigurationError
            raise ConfigurationError(
                "Cannot replace distributions on a built Injector; construct a new Injector")
        self.__secondary_injection_distributions = secondary_injection_distributions

    @property
    def secondary_phase_spaces(self):
        return self.__secondary_phase_spaces

    @secondary_phase_spaces.setter
    def secondary_phase_spaces(self, phase_spaces):
        if self.__injector is not None:
            secondary_processes = self.__injector.GetSecondaryProcessMap()
            for secondary_type, phase_space in phase_spaces.items():
                if secondary_type not in secondary_processes:
                    raise ValueError("Cannot set a phase space for an unknown secondary type")
                for sig, ps in phase_space.items():
                    secondary_processes[secondary_type].SetFinalStateProposal(sig, ps)
        self.__secondary_phase_spaces = phase_spaces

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

    # Counters since the last reset: attempts = events + failures.
    @property
    def attempts(self):
        return self.__injector.Attempts() if self.__injector is not None else 0

    @property
    def events(self):
        return self.__injector.Events() if self.__injector is not None else 0

    @property
    def failures(self):
        return self.__injector.Failures() if self.__injector is not None else 0

    # Deprecated names of attempts, events and reset.
    injection_attempts = attempts
    injected_events = events

    def reset_injected_events(self):
        self.reset()

    def __iter__(self):
        """Iterate raw generation attempts (yields empty trees on failure).

        Deprecated: kept for backward compatibility. Prefer generate(), which
        never returns an empty tree.
        """
        warnings.warn(
            "iterating an Injector yields raw attempts including empty trees; "
            "use generate(attempts=N) or generate(events=N)",
            DeprecationWarning, stacklevel=2)
        if self.__injector is None:
            self._build()
        for _ in range(self.number_of_events):
            yield self.__injector.GenerateEvent()

    def __len__(self):
        return self.number_of_events


def _typed_siren_errors():
    """The tuple of typed SIREN exception classes exported by ``errors.py``.

    Every name in ``errors.py`` derives from ``RuntimeError``; a probe raising
    any of them signals a real fault that must propagate rather than be treated
    as probe-inapplicability.
    """
    from . import errors as _errors
    classes = []
    for name in dir(_errors):
        obj = getattr(_errors, name)
        if isinstance(obj, type) and issubclass(obj, BaseException) \
                and issubclass(obj, RuntimeError):
            classes.append(obj)
    return tuple(classes)


def _is_native_expansion(condition):
    from . import injection
    return isinstance(condition, injection.SecondaryExpansion)


def _set_stopping_condition(engine, condition):
    if _is_native_expansion(condition):
        engine.SetSecondaryExpansion(condition)
    else:
        engine.SetStoppingCondition(condition)


def _is_trampoline(obj):
    """Whether `obj` is a Python subclass of a pybind base (a trampoline).

    Uses the same native-type identity check as ``audit_overrides``.
    """
    from . import _validation
    return _validation.is_trampoline(obj)

from . import utilities as _utilities
from . import dataclasses as _dataclasses
from . import detector as _detector
from . import interactions as _interactions
from . import injection as _injection
from . import Injector as _Injector_module
from . import particles as _particles
from . import errors as _errors
from ._copy import copy_state
from .errors import ConfigurationError
from ._validation import (
    audit_overrides, python_subclass_offenders, validate_reweighting_compatibility,
    validate_creation_position)

import math
import pickle
import warnings
from numbers import Real
from types import MappingProxyType
from typing import Callable, List, Optional

import numpy as np

_Injector = _injection._Injector
_Weighter = _injection._Weighter

_PyInjector = _Injector_module.Injector

ParticleType = _dataclasses.ParticleType
CrossSection = _interactions.CrossSection
Decay = _interactions.Decay
DetectorModel = _detector.DetectorModel
InteractionTree = _dataclasses.InteractionTree


def _checked_weight(value, label="event weight", *label_args):
    """Validate a real scalar, formatting diagnostic labels only on failure."""
    if not isinstance(value, Real):
        raise _utilities.WeightCalculationError(
            "{} must be a real scalar, got {!r}".format(
                label.format(*label_args), value))
    # A negative Real (e.g. Fraction) can underflow to -0.0 during float().
    if value < 0:
        raise _utilities.WeightCalculationError(
            "{} must be finite and nonnegative, got {!r}".format(
                label.format(*label_args), value))
    try:
        weight = float(value)
    except OverflowError as exc:
        raise _utilities.WeightCalculationError(
            "{} is not finite: {!r}".format(
                label.format(*label_args), value)) from exc
    if not math.isfinite(weight) or weight < 0:
        raise _utilities.WeightCalculationError(
            "{} must be finite and nonnegative, got {!r}".format(
                label.format(*label_args), value))
    return weight


_models = _Injector_module._models


def _same_models(first, second):
    """True if two lists hold equal interaction models, in any order."""
    return len(first) == len(second) and all(
        any(model == other for other in second) for model in first)


class Weighter:
    """
    The weight of an event: the physical probability of the event divided by
    the generation density of the injectors, summed over their attempts.

    The injectors state the generation side. The physical side, which is the
    flux and the interaction models of nature, is stated at this object.

    The pooled weight (``__call__`` / ``event_weight``) includes the optional
    ``event_factor``. The per-vertex ``interaction_probabilities`` and
    ``survival_probabilities`` give the C++ values for one chosen injector
    without this factor. Still finer per-vertex factors -- the individual generation
    and physical probability terms -- are reachable through the bound
    ``siren.injection.PrimaryProcessWeighter`` /
    ``siren.injection.SecondaryProcessWeighter`` classes, which expose
    ``InteractionProbability``, ``NormalizedPositionProbability``,
    ``PhysicalProbability``, ``GenerationProbability`` and ``EventWeight`` per
    interaction datum.
    """

    # Defaults for a pickle that has no event_factor.
    __event_factor = None
    __event_factors = ()

    def __init__(self, injectors=None, *,
                 physical_distributions=None, physical_interactions=None,
                 event_factor=None, detector=None,
                 detector_model=None, primary_type=None, primary_interactions=None,
                 primary_physical_distributions=None, secondary_interactions=None,
                 secondary_physical_distributions=None):
        """
        Give the injectors and the physical side of the weight.

            weighter = Weighter(
                injector,
                physical_distributions=[spectrum, direction, normalization])
            weighter = Weighter(
                [low_energy, high_energy], physical_distributions=flux)

        The injectors say how the events were generated. The physical side
        says what nature does. It is stated here and nowhere else, so the
        same events can be weighted again with another physical side.

        Args:
            injectors: The injector that generated the events, or a list of
                injectors.
            physical_distributions: The distributions of the primary particle
                in nature, for example the spectrum, the angular distribution
                and the normalization of a flux. Default: none. The weight
                then contains no flux.
            physical_interactions: ``{particle: models}`` for each particle
                type whose physical models differ from the models that
                generated it. The entry applies to the primary and to a
                secondary of that type. Default: the models of the injectors.
            event_factor: A function, or a list of functions, ``f(tree)``.
                Each multiplies the weight of the whole tree, for example by
                a ratio of two physical densities that are correlated between
                vertices. It must return a finite number that is not negative
                and must not change the tree.
            detector: The detector model for the weight. Default: the
                detector of the injectors.

        The primary type, the detector and the models that are not given are
        read from the injectors. If two injectors state different primary
        types, the weighter raises ConfigurationError. It does the same for
        different detectors or different models of one particle type, unless
        ``detector`` or ``physical_interactions`` says which to use.

        The configuration is fixed here; only ``event_factor`` can be set
        later. The older keywords give a DeprecationWarning:
        ``detector_model`` is ``detector``, ``primary_physical_distributions``
        is ``physical_distributions``, and ``primary_interactions`` and
        ``secondary_interactions`` are the entries of
        ``physical_interactions`` for the primary type and for each secondary
        type. ``primary_type`` must be the primary type of the injectors.
        ``secondary_physical_distributions`` has no newer name.
        """
        if not isinstance(injectors, (list, tuple)):
            injectors = [injectors]
        injectors = list(injectors)
        if not injectors or not all(
                isinstance(injector, (_Injector, _PyInjector)) for injector in injectors):
            raise TypeError("Weighter needs an Injector or a list of Injectors: "
                            "Weighter(injector, physical_distributions=[...]). "
                            "All arguments are given here, not set as attributes later; "
                            "see docs/injector_keyword_form.md in the SIREN repository.")
        engines = [injector.engine if isinstance(injector, _PyInjector) else injector
                   for injector in injectors]

        # 1. The older keywords that have a newer name.
        older = [name for name, value in (
            ("detector_model", detector_model),
            ("primary_type", primary_type),
            ("primary_interactions", primary_interactions),
            ("primary_physical_distributions", primary_physical_distributions),
            ("secondary_interactions", secondary_interactions),
            ("secondary_physical_distributions", secondary_physical_distributions),
        ) if value is not None]
        if older:
            warnings.warn(
                "{} of Weighter are older keywords; give detector=, "
                "physical_distributions= and physical_interactions=".format(", ".join(older)),
                DeprecationWarning, stacklevel=2)
        if detector_model is not None:
            if detector is not None:
                raise TypeError("Give detector= or detector_model=, not both")
            detector = detector_model
        if primary_physical_distributions is not None:
            if physical_distributions is not None:
                raise TypeError(
                    "Give physical_distributions= or primary_physical_distributions=, not both")
            physical_distributions = primary_physical_distributions
        if physical_interactions is not None and (
                primary_interactions is not None or secondary_interactions is not None):
            raise TypeError(
                "Give physical_interactions= or primary_interactions=/"
                "secondary_interactions=, not both")

        # 2. What the injectors state: the primary type, the models of the
        # primary and of each secondary type, and the detector. The first
        # injector gives each. `differing` collects the particle types for
        # which a later injector has other models.
        injected_type = engines[0].GetPrimaryProcess().primary_type
        primary_models = _models(engines[0].GetPrimaryProcess())
        secondary_models = {}
        differing = set()
        for engine in engines:
            process = engine.GetPrimaryProcess()
            if process.primary_type != injected_type:
                raise ConfigurationError(
                    "The injectors state different primary types. One weighter "
                    "has one primary type.")
            if not _same_models(_models(process), primary_models):
                differing.add(injected_type)
            for secondary_type, process in engine.GetSecondaryProcessMap().items():
                known = secondary_models.setdefault(secondary_type, _models(process))
                if not _same_models(_models(process), known):
                    differing.add(secondary_type)
            if detector is None:
                reference, other = engines[0].GetDetectorModel(), engine.GetDetectorModel()
                if other is not reference and not other == reference:
                    raise ConfigurationError(
                        "The injectors have different detector models. Give detector= "
                        "to say which detector the weight uses.")
        if detector is None:
            detector = engines[0].GetDetectorModel()

        # 3. The older keywords for the models, as entries of physical_interactions.
        if primary_type is not None and _particles.resolve(primary_type) != injected_type:
            raise ConfigurationError(
                "primary_type is {}, but the injectors generate {}".format(
                    _particles.resolve(primary_type).name, injected_type.name))
        if primary_interactions is not None or secondary_interactions is not None:
            physical_interactions = dict(secondary_interactions or {})
            if primary_interactions is not None:
                stated = physical_interactions.setdefault(injected_type, primary_interactions)
                if not _same_models(list(stated), list(primary_interactions)):
                    raise ConfigurationError(
                        "primary_interactions and secondary_interactions give different "
                        "models for {}. One list of models describes a particle "
                        "type.".format(injected_type.name))

        # 4. An entry of physical_interactions replaces the models of the
        # particle type it names, for the primary and for a secondary of that type.
        for particle, models in (physical_interactions or {}).items():
            named_type = _particles.resolve(particle)
            models = list(models) if isinstance(models, (list, tuple)) else [models]
            if not models or not all(isinstance(model, (CrossSection, Decay)) for model in models):
                raise TypeError(
                    "physical_interactions[{!r}] must be a Decay, a CrossSection or a "
                    "list of them that is not empty".format(particle))
            audit_overrides(models)
            if named_type != injected_type and named_type not in secondary_models:
                raise ConfigurationError(
                    "physical_interactions names {!r}, which is not a particle type of "
                    "the injectors".format(particle))
            if named_type == injected_type:
                primary_models = models
            if named_type in secondary_models:
                secondary_models[named_type] = models
            differing.discard(named_type)
        if differing:
            raise ConfigurationError(
                "The injectors state different interaction models for {}. "
                "Give physical_interactions={{particle: models}} to say which models "
                "the weight uses.".format(", ".join(sorted(ptype.name for ptype in differing))))

        self.__injectors = injectors
        self.__detector_model = detector
        self.__primary_type = injected_type
        self.__primary_interactions = primary_models
        self.__primary_physical_distributions = list(physical_distributions or [])
        self.__secondary_interactions = secondary_models
        self.__secondary_physical_distributions = dict(secondary_physical_distributions or {})
        self.__weighter = None  # the C++ weighter, built at the first use
        self.event_factor = event_factor

    def __setattr__(self, name, value):
        # A name that the class does not have would be stored and never read.
        # A subclass may have attributes of its own.
        if (type(self) is Weighter and not name.startswith("_")
                and not hasattr(Weighter, name)):
            raise AttributeError(
                "Weighter has no attribute {!r}. Its configuration is given to the "
                "constructor; only event_factor can be set later.".format(name))
        super().__setattr__(name, value)

    @property
    def event_factor(self) -> Optional[Callable[[InteractionTree], float]]:
        """One function or a list of functions that multiply the weight of a tree; ``None`` for none.

        siren.save and pickle keep a function or a callable object of an
        importable module; a lambda function cannot be kept. Shallow copies
        retain the callback; deep copies copy it with the remaining state,
        subject to the contained objects' copy support.
        """
        return self.__event_factor

    @event_factor.setter
    def event_factor(self, factor):
        if factor is None:
            factors = ()
        elif isinstance(factor, (list, tuple)):
            factors = tuple(factor)
        else:
            factors = (factor,)
        if not all(callable(f) for f in factors):
            raise TypeError("event_factor must be a function, a list of functions, or None")
        self.__event_factor = factor
        self.__event_factors = factors

    # The configuration, as given or as read from the injectors. Read only.
    @property
    def injectors(self):
        """The injectors, as a list."""
        return self.__injectors

    @property
    def detector(self):
        """The detector model of the weight."""
        return self.__detector_model

    @property
    def physical_distributions(self):
        """The distributions of the primary in nature: the flux. A tuple."""
        return tuple(self.__primary_physical_distributions)

    @property
    def physical_interactions(self):
        """The models of nature, as a read-only ``{particle type: models}``.

        It has an entry for each particle type of the injectors, also for the
        types that were not given to the constructor.
        """
        if not _same_models(self.__primary_interactions, self.__secondary_interactions.get(
                self.__primary_type, self.__primary_interactions)):
            raise ConfigurationError(
                "{} has other models as the primary than as a secondary; read "
                "primary_interactions and secondary_interactions".format(self.__primary_type.name))
        models = {**self.__secondary_interactions, self.__primary_type: self.__primary_interactions}
        return MappingProxyType({ptype: tuple(m) for ptype, m in models.items()})

    # The same configuration under the older names, and split by vertex.
    @property
    def detector_model(self):
        """The older name of detector."""
        return self.__detector_model

    @property
    def primary_type(self):
        """The particle type of the primary."""
        return self.__primary_type

    @property
    def primary_interactions(self):
        """The physical interaction models of the primary."""
        return self.__primary_interactions

    @property
    def primary_physical_distributions(self):
        """The older name of physical_distributions, as a list."""
        return self.__primary_physical_distributions

    @property
    def secondary_interactions(self):
        """The physical interaction models of each secondary type, as a dictionary."""
        return self.__secondary_interactions

    @property
    def secondary_physical_distributions(self):
        """Physical distributions of each secondary type, as a dictionary; normally empty."""
        return self.__secondary_physical_distributions

    def __call__(self, interaction_tree: InteractionTree) -> float:
        """
        Calculate the event weight, including ``event_factor`` when configured.

        Args:
            interaction_tree: The interaction tree to weight.

        Returns:
            float: The calculated event weight.
        """

        weight = _checked_weight(self.engine.EventWeight(interaction_tree),
                                 "base event weight")
        for function in self.__event_factors:
            factor = _checked_weight(function(interaction_tree), "event factor")
            weight = _checked_weight(weight * factor,
                                     "corrected event weight (base={!r}, event_factor={!r})",
                                     weight, factor)
        return weight

    def event_weight(self, interaction_tree: InteractionTree) -> float:
        """Alias for ``__call__``."""
        return self(interaction_tree)

    def interaction_probabilities(self, interaction_tree: InteractionTree, i_inj: int = 0) -> List[float]:
        """
        Per-vertex physical interaction probability for one chosen injector.

        Returns one value per interaction datum in ``interaction_tree`` (in tree
        order): the probability that the primary interacts within injector
        ``i_inj``'s injection bounds -- i.e. over the segment spanning that
        injector's PrimaryInjectionBounds (or SecondaryInjectionBounds for
        non-root vertices). This is the interaction-region segment only.

        It is DISJOINT from ``survival_probabilities`` (below): survival covers
        the pre-injection segment leading up to the injection region, while this
        covers the injection region itself. The two are NOT complementary
        probabilities of one another (they integrate the column density over
        different, non-overlapping segments), so do not expect them to sum to 1.

        Args:
            interaction_tree: The interaction tree to evaluate.
            i_inj: Index into this weighter's injector list (default 0).

        Returns:
            List[float]: One interaction probability per interaction datum.
        """
        if self.__weighter is None:
            self.__initialize_weighter()
        return list(self.__weighter.GetInteractionProbabilities(interaction_tree, i_inj))

    def survival_probabilities(self, interaction_tree: InteractionTree, i_inj: int = 0) -> List[float]:
        """
        Per-vertex survival probability over the pre-injection segment.

        Returns one value per interaction datum in ``interaction_tree`` (in tree
        order): the probability that the primary survives (does not interact)
        over the pre-injection segment, from ``primary_initial_position`` up to
        the near edge of injector ``i_inj``'s injection region (the first element
        of its PrimaryInjectionBounds / SecondaryInjectionBounds).

        The value is exp(-depth) for the interaction depth over that segment, so
        it is as accurate as the depth itself down to about 1e-308 instead of
        being rounded to zero. A negative or NaN depth, which comes from a
        negative or NaN decay width or cross section, raises ``RuntimeError``.

        A vertex weighted with ``PropagatedFromCreation()`` already carries this
        factor in its event weight; multiplying it in again would count the
        survival twice.

        This segment is DISJOINT from the one measured by
        ``interaction_probabilities``: survival covers everything before the
        injection region, the interaction probability covers the injection region
        itself. They are therefore not complementary probabilities and need not
        sum to 1.

        With the default mode, ``VertexWeightingMode.PropagatedFromCreation()``,
        the event weight already contains this factor.

        Args:
            interaction_tree: The interaction tree to evaluate.
            i_inj: Index into this weighter's injector list (default 0).

        Returns:
            List[float]: One survival probability per interaction datum.
        """
        if self.__weighter is None:
            self.__initialize_weighter()
        return list(self.__weighter.GetSurvivalProbabilities(interaction_tree, i_inj))

    def __getstate__(self):
        # A pickle stores a function or a callable object of an importable
        # module. Check each factor here, so that the error names event_factor.
        for factor in self.__event_factors:
            try:
                pickle.dumps(factor)
            except Exception as error:
                raise _errors.NotSerializableError(
                    "event_factor {!r} cannot be pickled ({}: {}). Define it with def "
                    "in an importable module.".format(factor, type(error).__name__, error),
                    offenders=["event_factor"]) from error
        engine = self.engine
        self._guard_serializable()
        return ("siren.Weighter", 1, {
            "engine": engine.__getstate__(),
            # The attributes of a subclass. The C++ weighter holds the rest.
            "python": {key: value for key, value in self.__dict__.items()
                       if not key.startswith("_Weighter__")},
            "event_factor": self.__event_factor,
        })

    def __setstate__(self, state):
        if isinstance(state, dict):
            self.__dict__.update(state)
            return
        tag, version, state = state
        if tag != "siren.Weighter" or version != 1:
            raise ValueError("Unsupported Weighter pickle state")
        self.__weighter = _Weighter.__new__(_Weighter)
        self.__weighter.__setstate__(state["engine"])
        self.__injectors = list(self.__weighter.GetInjectors())
        self._restore_engine_configuration()
        self.__dict__.update(state["python"])
        self.event_factor = state.get("event_factor")

    # copy.copy shares the C++ weighter and skips the save check.
    # copy.deepcopy goes through the pickle and has its limits.
    def __copy__(self):
        return copy_state(self)

    def _guard_serializable(self):
        """Raise NotSerializableError for what the pickle of a weighter cannot hold."""
        offenders = []
        for injector in self.__injectors:
            if isinstance(injector, _PyInjector):
                try:
                    injector._guard_serializable()
                except _errors.NotSerializableError as exc:
                    offenders.extend("injector: " + o for o in exc.offenders)
        offenders.extend(python_subclass_offenders(
            self.primary_interactions, self.primary_physical_distributions,
            self.secondary_interactions, self.secondary_physical_distributions))
        if offenders:
            raise _errors.NotSerializableError(
                "this weighter cannot be saved without silently changing "
                "physics on reload:\n  - " + "\n  - ".join(offenders),
                offenders=offenders)

    def _restore_engine_configuration(self):
        self.__detector_model = self.__weighter.GetDetectorModel()
        primary_process = self.__weighter.GetPrimaryPhysicalProcess()
        self.__primary_type = primary_process.primary_type
        self.__primary_interactions = list(
            primary_process.interactions.GetCrossSections()) + list(
            primary_process.interactions.GetDecays())
        self.__primary_physical_distributions = list(primary_process.distributions)
        self.__secondary_interactions = {}
        self.__secondary_physical_distributions = {}
        for secondary_process in self.__weighter.GetSecondaryPhysicalProcesses():
            stype = secondary_process.primary_type
            self.__secondary_interactions[stype] = list(
                secondary_process.interactions.GetCrossSections()) + list(
                secondary_process.interactions.GetDecays())
            self.__secondary_physical_distributions[stype] = list(
                secondary_process.distributions)

    def weight_all(self, events) -> "np.ndarray":
        """
        Calculate weights by calling ``self(event)`` for each event.

        Args:
            events: A list of InteractionTree objects.

        Returns:
            numpy.ndarray: The calculated event weights.

        Invalid results, including subclass corrections, raise
        WeightCalculationError with the event and its zero-based event_index.
        """
        weights = []
        for index, event in enumerate(events):
            try:
                weights.append(_checked_weight(self(event)))
            except _utilities.WeightCalculationError as exc:
                error = _utilities.WeightCalculationError(
                    "Event {}: {}".format(index, exc))
                error.event_index = index
                error.event = event
                raise error from exc
        return np.array(weights, dtype=float)

    @property
    def weight_unit(self) -> str:
        """
        The unit of the weights, written in m, GeV and sr, as text.

        ``"1"`` is a number of events and ``"m^2"`` an area. A unit such as
        ``"s^-1"`` from a flux per second is kept. After the unit, the text
        states the units in which SIREN takes the interaction models, "cross
        sections in cm^2, decay widths in GeV", and names each value that
        states no unit. ``engine.GetWeightUnit().unit`` is the unit alone.
        ``event_factor`` is not included.
        """
        return str(self.engine.GetWeightUnit())

    @property
    def engine(self) -> _Weighter:
        """The raw C++ weighter, excluding the Python ``event_factor``."""
        if self.__weighter is None:
            self.__initialize_weighter()
        return self.__weighter


    def __initialize_weighter(self):
        injectors = [
            injector.engine
            if isinstance(injector, _PyInjector) else injector
            for injector in self.__injectors
        ]

        primary_type = self.primary_type
        primary_interaction_collection = _interactions.InteractionCollection(
            primary_type, self.primary_interactions
        )
        primary_process = _injection.PhysicalProcess(
            primary_type, primary_interaction_collection
        )
        primary_process.distributions = self.primary_physical_distributions

        for injector in injectors:
            validate_creation_position(injector.GetPrimaryProcess(), is_primary=True)
            for process in injector.GetSecondaryProcessMap().values():
                validate_creation_position(process, is_primary=False)
            validate_reweighting_compatibility(
                injector.GetPrimaryProcess().distributions,
                self.primary_physical_distributions,
                compute_interaction_probability=(
                    injector.GetPrimaryProcess().weighting_mode
                    .compute_interaction_probability
                ),
                compute_position_probability=(
                    injector.GetPrimaryProcess().weighting_mode
                    .compute_position_probability
                ),
            )

        self.__weighter_primary_phys = primary_process

        secondary_interactions = self.secondary_interactions
        secondary_physical_distributions = self.secondary_physical_distributions
        # A secondary has no source of its own: its position and final state
        # are weighted from its parent and from the physical models.
        stated = sorted(t.name for t, d in secondary_physical_distributions.items() if d)
        if stated:
            warnings.warn(
                "secondary_physical_distributions is not empty for {}. The position "
                "and the final state of a secondary are already in the weight; each "
                "distribution in this list multiplies the weight of the vertex once "
                "more.".format(", ".join(stated)), RuntimeWarning, stacklevel=3)

        secondary_processes = []
        self.__weighter_secondary_phys = {}
        for secondary_type, sec_ints in secondary_interactions.items():
            secondary_interaction_collection = _interactions.InteractionCollection(
                secondary_type, sec_ints
            )
            secondary_process = _injection.PhysicalProcess(
                secondary_type, secondary_interaction_collection
            )
            if secondary_type in secondary_physical_distributions:
                secondary_process.distributions = secondary_physical_distributions[secondary_type]
            else:
                secondary_process.distributions = []
            secondary_processes.append(secondary_process)
            self.__weighter_secondary_phys[secondary_type] = secondary_process

        self.__weighter = _Weighter(
            injectors,
            self.detector_model,
            primary_process,
            secondary_processes,
        )

        # Warn about values without a stated unit.
        unit = self.__weighter.GetWeightUnit()
        if unit.unstated:
            warnings.warn(
                "No unit is stated for: {}. The unit of the weights without these "
                "is: {}. {}".format(", ".join(unit.unstated), unit.unit,
                                    _errors.UnstatedUnitWarning.explanation),
                _errors.UnstatedUnitWarning, stacklevel=3)
        for note in unit.notes:
            warnings.warn(
                "The unit of the weights is not the same for every event: {}.".format(note),
                _errors.UnstatedUnitWarning, stacklevel=3)

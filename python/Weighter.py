from . import utilities as _utilities
from . import math as _math
from . import dataclasses as _dataclasses
from . import geometry as _geometry
from . import detector as _detector
from . import interactions as _interactions
from . import distributions as _distributions
from . import injection as _injection
from . import Injector as _Injector_module
from . import particles as _particles
from .errors import ConfigurationError
from ._validation import (
    audit_overrides, is_python_subclass, validate_reweighting_compatibility,
    validate_creation_position)

from typing import Tuple, List, Dict, Optional, Union, Callable
from typing import TYPE_CHECKING
import warnings
import math
from numbers import Real

import numpy as np

if TYPE_CHECKING:
    import siren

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


def replace_models(physical_interactions, primary_type, primary_models, secondary_models):
    """Apply ``physical_interactions={particle: models}`` to the models of a weight.

    ``primary_models`` is the list of models of the primary, and
    ``secondary_models`` is a dictionary from secondary type to a list of
    models. An entry of ``physical_interactions`` replaces the models of the particle
    type it names, for the primary and for a secondary of that type.

    Returns the new models of the primary, the new dictionary of the
    secondaries, and the set of particle types that were named.
    """
    secondary_models = dict(secondary_models)
    named = set()
    for particle, models in physical_interactions.items():
        ptype = _particles.resolve(particle)
        models = list(models) if isinstance(models, (list, tuple)) else [models]
        if not models or not all(isinstance(model, (CrossSection, Decay)) for model in models):
            raise TypeError(
                "physical_interactions[{!r}] must be a Decay, a CrossSection or a "
                "list of them that is not empty".format(particle))
        audit_overrides(models)
        if ptype != primary_type and ptype not in secondary_models:
            raise ConfigurationError(
                "physical_interactions names {!r}, which is not a particle type of "
                "the injectors".format(particle))
        if ptype == primary_type:
            primary_models = models
        if ptype in secondary_models:
            secondary_models[ptype] = models
        named.add(ptype)
    return primary_models, secondary_models, named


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

    # Defaults for pickles written before event_factor existed.
    __event_factor = None
    __event_factors = ()

    def __init__(self, injectors=None, *,
                 physical_distributions=None, physical_interactions=None, event_factor=None,
                 detector_model: Optional[DetectorModel] = None,
                 primary_type: Optional[_dataclasses.ParticleType] = None,
                 primary_interactions: Optional[List[Union[CrossSection, Decay]]] = None,
                 primary_physical_distributions: Optional[List[_distributions.WeightableDistribution]] = None,
                 secondary_interactions: Optional[Dict[ParticleType, List[Union[CrossSection, Decay]]]] = None,
                 secondary_physical_distributions: Optional[Dict[ParticleType, List[_distributions.WeightableDistribution]]] = None):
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

        The detector model, the primary type and the models that are not
        given are read from the injectors. If two injectors state different
        primary types, or different models for one particle type, the
        weighter raises ConfigurationError. Give ``physical_interactions``
        for that particle type then.

        The older keywords state the same quantities separately for the
        primary and by secondary type: ``detector_model``, ``primary_type``,
        ``primary_interactions``, ``primary_physical_distributions``,
        ``secondary_interactions`` and ``secondary_physical_distributions``.
        ``physical_distributions`` is ``primary_physical_distributions``. One
        of the older keywords replaces the value read from the injectors,
        also when it is empty. A quantity given under both names raises
        TypeError.

        The lists that are read from the injectors are copied, so a later
        change of an injector does not change this weighter. A weighter made
        without injectors reads nothing. Set ``injectors`` and the other
        attributes before the first weight is calculated.
        """

        self.__injectors = None
        self.__weighter = None
        self.event_factor = event_factor

        if injectors is not None:
            if not isinstance(injectors, (list, tuple)):
                injectors = [injectors]
            self.injectors = list(injectors)

        if physical_distributions is not None:
            if primary_physical_distributions is not None:
                raise TypeError(
                    "Give physical_distributions= or primary_physical_distributions=, not both")
            primary_physical_distributions = list(physical_distributions)
        if physical_interactions is not None:
            if primary_interactions is not None or secondary_interactions is not None:
                raise TypeError(
                    "Give physical_interactions= or primary_interactions=/"
                    "secondary_interactions=, not both")
            if not injectors:
                raise TypeError(
                    "physical_interactions= needs the injectors, which name the particle types")

        # The injectors are read only if something is left to them. Reading
        # builds the engine of an injector that was made from Vertex objects.
        read = injectors and (physical_interactions is not None or any(argument is None for argument in (
            detector_model, primary_type, primary_interactions, secondary_interactions)))
        stated, differing = self._from_injectors() if read else ({}, [])

        if primary_type is None:
            primary_type = stated.get("primary_type")
            if ("type", None) in differing:
                raise ConfigurationError(
                    "The injectors state different primary types. One weighter "
                    "has one primary type.")
        secondaries_from_injectors = secondary_interactions is None
        if secondaries_from_injectors:
            secondary_interactions = stated.get("secondary_interactions", {})
        primary_from_injectors = primary_interactions is None
        if primary_from_injectors:
            primary_interactions = stated.get("primary_interactions", [])

        primary_interactions, secondary_interactions, named = replace_models(
            physical_interactions or {}, primary_type, primary_interactions,
            secondary_interactions)

        # A model list read from the injectors must be the same in all of them.
        unclear = [ptype for kind, ptype in differing if ptype not in named and (
            (kind == "primary" and primary_from_injectors)
            or (kind == "secondary" and secondaries_from_injectors))]
        if unclear:
            raise ConfigurationError(
                "The injectors state different interaction models for {}. "
                "Give physical_interactions={{particle: models}} to say which models "
                "the weight uses.".format(", ".join(sorted(set(ptype.name for ptype in unclear)))))

        if detector_model is None and ("detector", None) in differing:
            raise ConfigurationError(
                "The injectors have different detector models. Give detector_model= "
                "to say which detector the weight uses.")
        self.__detector_model = (
            detector_model if detector_model is not None else stated.get("detector_model"))
        self.__primary_type = primary_type
        self.__primary_interactions = primary_interactions
        self.__primary_physical_distributions = (
            primary_physical_distributions if primary_physical_distributions is not None else [])
        self.__secondary_interactions = secondary_interactions
        self.__secondary_physical_distributions = (
            secondary_physical_distributions if secondary_physical_distributions is not None else {})

    def _from_injectors(self):
        """What the injectors state about the particles: the detector, the
        primary type and the interaction models of each particle type.

        Returns ``(stated, differing)``. ``stated`` has the keys
        ``detector_model``, ``primary_type``, ``primary_interactions`` and
        ``secondary_interactions``, read from the first injector that has
        them. ``differing`` lists what a later injector states differently,
        as ``(kind, particle_type)``: kind ``"primary"`` or ``"secondary"``
        for the models of that particle type, or ``("type", None)`` and
        ``("detector", None)`` for the primary type and the detector.
        """
        def models(process):
            return (list(process.interactions.GetCrossSections())
                    + list(process.interactions.GetDecays()))

        def same(first, second):
            return len(first) == len(second) and all(
                any(model == other for other in second) for model in first)

        engines = [injector.engine if isinstance(injector, _PyInjector) else injector
                   for injector in self.__injectors]
        primary_process = engines[0].GetPrimaryProcess()
        stated = {
            "detector_model": engines[0].GetDetectorModel(),
            "primary_type": primary_process.primary_type,
            "primary_interactions": models(primary_process),
            "secondary_interactions": {},
        }
        differing = []
        for engine in engines:
            detector = engine.GetDetectorModel()
            if detector is not stated["detector_model"] and not detector == stated["detector_model"]:
                differing.append(("detector", None))
            primary_process = engine.GetPrimaryProcess()
            if primary_process.primary_type != stated["primary_type"]:
                differing.append(("type", None))
            elif not same(models(primary_process), stated["primary_interactions"]):
                differing.append(("primary", primary_process.primary_type))
            for ptype, process in engine.GetSecondaryProcessMap().items():
                known = stated["secondary_interactions"].setdefault(ptype, models(process))
                if not same(models(process), known):
                    differing.append(("secondary", ptype))
        return stated, differing

    @property
    def event_factor(self) -> Optional[Callable[[InteractionTree], float]]:
        """One function or a list of functions that multiply the weight of a tree; ``None`` for none.

        siren.save and pickle keep a function or a callable object of an
        importable module; a lambda function cannot be kept. The deprecated
        Weighter.save refuses any factor. Shallow copies retain the callback;
        deep copies copy it with the remaining state, subject to the contained
        objects' copy support.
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

    @property
    def injectors(self) -> List[_Injector]:
        """
        Get the list of injectors.

        Returns:
            List[_Injector]: The current list of injector objects.
        """
        return self.__injectors

    @injectors.setter
    def injectors(self, injectors: List[_Injector]):
        """
        Set the list of injectors.

        Args:
            injectors: A list of Injector objects.

        Raises:
            ValueError: If the weighter has already been initialized.
            TypeError: If the input is not a list of Injector objects.

        Note:
            A python Injector wrapper need not already have built its
            underlying engine -- it is unwrapped via its ``engine`` property
            (which builds it lazily) at weighter-initialize time.
        """

        if self.__weighter is not None:
            raise ValueError("Cannot set injectors after weighter has been initialized.")
        if not isinstance(injectors, list):
            raise TypeError("Injectors must be a list.")
        if not all(isinstance(injector, (_Injector, _PyInjector)) for injector in injectors):
            raise TypeError("All injectors must be of type Injector.")
        self.__injectors = injectors

    @property
    def built_from(self):
        """For each injector, the description of the Vertex objects it was
        built from (Injector.built_from), kept through a save and a load.
        None for an injector given as a C++ object."""
        if self.__injectors and any(isinstance(i, _PyInjector) for i in self.__injectors):
            return [i.built_from if isinstance(i, _PyInjector) else None
                    for i in self.__injectors]
        return getattr(self, "_Weighter__built_from", None)

    @property
    def detector_model(self) -> DetectorModel:
        """
        Get the detector model.

        Returns:
            DetectorModel: The current detector model.
        """
        return self.__detector_model

    @detector_model.setter
    def detector_model(self, detector_model: DetectorModel):
        """
        Set the detector model.

        Args:
            detector_model: The DetectorModel object to set.

        Raises:
            ValueError: If the weighter has already been initialized.
            TypeError: If the input is not a DetectorModel object.
        """

        if self.__weighter is not None:
            raise ValueError("Cannot set detector model after weighter has been initialized.")
        if not isinstance(detector_model, DetectorModel):
            raise TypeError("Detector model must be of type DetectorModel.")
        self.__detector_model = detector_model

    @property
    def primary_type(self) -> ParticleType:
        return self.__primary_type

    @primary_type.setter
    def primary_type(self, primary_type: ParticleType):
        if self.__weighter is not None:
            raise ValueError("Cannot set primary type after weighter has been initialized.")
        if not isinstance(primary_type, ParticleType):
            raise TypeError("Primary type must be of type ParticleType.")
        self.__primary_type = primary_type

    @property
    def primary_interactions(self) -> Dict[ParticleType, List[Union[CrossSection, Decay]]]:
        return self.__primary_interactions

    @primary_interactions.setter
    def primary_interactions(self, primary_interactions: List[Union[CrossSection, Decay]]):
        if self.__weighter is not None:
            raise ValueError("Cannot set primary interactions after weighter has been initialized.")
        if not isinstance(primary_interactions, list):
            raise TypeError("Primary interactions must be a list.")
        if not all(isinstance(interaction, (CrossSection, Decay)) for interaction in primary_interactions):
            raise TypeError("All interactions in primary interactions must be of type CrossSection or Decay.")
        self.__primary_interactions = primary_interactions

    @property
    def primary_physical_distributions(self) -> List[_distributions.WeightableDistribution]:
        return self.__primary_physical_distributions

    @primary_physical_distributions.setter
    def primary_physical_distributions(self, primary_physical_distributions: List[_distributions.WeightableDistribution]):
        if self.__weighter is not None:
            raise ValueError("Cannot set primary physical distributions after weighter has been initialized.")
        if not isinstance(primary_physical_distributions, list):
            raise TypeError("Primary physical distributions must be a list.")
        if not all(isinstance(distribution, _distributions.WeightableDistribution) for distribution in primary_physical_distributions):
            raise TypeError("All distributions in primary physical distributions must be of type WeightableDistribution.")
        self.__primary_physical_distributions = primary_physical_distributions

    @property
    def secondary_interactions(self) -> Dict[ParticleType, List[Union[CrossSection, Decay]]]:
        return self.__secondary_interactions

    @secondary_interactions.setter
    def secondary_interactions(self, secondary_interactions: Dict[ParticleType, List[Union[CrossSection, Decay]]]):
        if self.__weighter is not None:
            raise ValueError("Cannot set secondary interactions after weighter has been initialized.")
        if not isinstance(secondary_interactions, dict):
            raise TypeError("Secondary interactions must be a dictionary.")
        if not all(isinstance(particle_type, ParticleType) for particle_type in secondary_interactions.keys()):
            raise TypeError("All keys in secondary interactions must be of type ParticleType.")
        if not all(isinstance(interactions, list) for interactions in secondary_interactions.values()):
            raise TypeError("All values in secondary interactions must be lists.")
        if not all(isinstance(interaction, (CrossSection, Decay)) for interactions in secondary_interactions.values() for interaction in interactions):
            raise TypeError("All interactions in secondary interactions must be of type CrossSection or Decay.")
        self.__secondary_interactions = secondary_interactions

    @property
    def secondary_physical_distributions(self) -> Dict[ParticleType, List[_distributions.WeightableDistribution]]:
        return self.__secondary_physical_distributions

    @secondary_physical_distributions.setter
    def secondary_physical_distributions(self, secondary_physical_distributions: Dict[ParticleType, List[_distributions.WeightableDistribution]]):
        if self.__weighter is not None:
            raise ValueError("Cannot set secondary physical distributions after weighter has been initialized.")
        if not isinstance(secondary_physical_distributions, dict):
            raise TypeError("Secondary physical distributions must be a dictionary.")
        if not all(isinstance(particle_type, ParticleType) for particle_type in secondary_physical_distributions.keys()):
            raise TypeError("All keys in secondary physical distributions must be of type ParticleType.")
        if not all(isinstance(distributions, list) for distributions in secondary_physical_distributions.values()):
            raise TypeError("All values in secondary physical distributions must be lists.")
        if not all(isinstance(distribution, _distributions.WeightableDistribution) for distributions in secondary_physical_distributions.values() for distribution in distributions):
            raise TypeError("All distributions in secondary physical distributions must be of type WeightableDistribution.")
        self.__secondary_physical_distributions = secondary_physical_distributions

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

    def save(self, filename: str):
        """
        Serialize the weighter to ``<filename>.siren_weighter``.

        The file holds the physical processes and the injectors with their
        final-state proposals. A model or distribution written in Python, a
        stopping function of an injector, and ``event_factor`` cannot be
        stored; each raises ``NotSerializableError``.

        Args:
            filename: Base path; the ".siren_weighter" suffix is added.

        Deprecated: use siren.save(path, weighter).
        """
        from . import errors as _errors
        warnings.warn("Weighter.save is deprecated; use siren.save(path, weighter)",
                      DeprecationWarning, stacklevel=2)
        self._guard_event_factor_serializable()
        if self.__weighter is None:
            self.__initialize_weighter()
        # Building spec injectors resolves their models and expansion callbacks.
        self._guard_serializable(_errors)
        self.__weighter.SaveWeighter(filename)

    def _guard_event_factor_serializable(self):
        if self.event_factor is not None:
            from .errors import NotSerializableError
            raise NotSerializableError(
                "Weighter serialization does not support event_factor.",
                offenders=["event_factor"])

    def __getstate__(self):
        from . import errors
        from types import MemberDescriptorType
        slots = []
        for base in type(self).__mro__:
            for name, member in vars(base).items():
                if isinstance(member, MemberDescriptorType):
                    try:
                        slots.append((base, name, member.__get__(self, type(self))))
                    except AttributeError:
                        pass
        # A pickle stores a function or a callable object of an importable
        # module. Check each factor here, so that the error names event_factor.
        import pickle
        for factor in self.__event_factors:
            try:
                pickle.dumps(factor)
            except Exception as error:
                raise errors.NotSerializableError(
                    "event_factor {!r} cannot be pickled ({}: {}). Define it with def "
                    "in an importable module.".format(factor, type(error).__name__, error),
                    offenders=["event_factor"]) from error
        engine = None
        if self.__weighter is not None or self.__injectors is not None:
            engine = self.engine
            self._guard_serializable(errors, for_pickle=True)
        return ("siren.Weighter", 1, {
            "engine": engine.__getstate__() if engine is not None else None,
            "python": {key: value for key, value in self.__dict__.items()
                       if engine is None or not key.startswith("_Weighter__")},
            "slots": slots,
            "event_factor": self.__event_factor,
            "built_from": self.built_from,
        })

    def __setstate__(self, state):
        if isinstance(state, dict):
            self.__dict__.update(state)
            return
        if len(state) == 2:
            dictionary, slots = state
            self.__dict__.update(dictionary or {})
            for name, value in slots.items():
                setattr(self, name, value)
            return
        tag, version, state = state
        if tag != "siren.Weighter" or version != 1:
            raise ValueError("Unsupported Weighter pickle state")
        if state["engine"] is not None:
            Weighter.__init__(self)
            self.__weighter = _Weighter.__new__(_Weighter)
            self.__weighter.__setstate__(state["engine"])
            self.__injectors = list(self.__weighter.GetInjectors())
            self._restore_engine_configuration()
        self.__dict__.update(state["python"])
        for base, name, value in state.get("slots", []):
            vars(base)[name].__set__(self, value)
        self.event_factor = state.get("event_factor")
        self.__built_from = state.get("built_from")

    def __copy__(self):
        return self._copy_state()

    def __deepcopy__(self, memo):
        return self._copy_state(memo)

    def _copy_state(self, memo=None):
        """Copy in-memory state without invoking the weighter's pickle guard."""
        from ._copy import copy_state
        return copy_state(self, memo)

    def _guard_serializable(self, _errors, for_pickle=False):
        """Raise NotSerializableError for what a weighter file cannot hold.

        A pickle holds the event factors; a weighter file does not.
        """
        if not for_pickle:
            self._guard_event_factor_serializable()
        offenders = []
        for injector in (self.__injectors or []):
            if isinstance(injector, _PyInjector):
                try:
                    injector._guard_serializable(_errors)
                except _errors.NotSerializableError as exc:
                    offenders.extend("injector: " + o for o in exc.offenders)
        for interaction in self.primary_interactions:
            if is_python_subclass(interaction):
                offenders.append(
                    "primary interaction {!r} is a Python subclass (not "
                    "serializable)".format(type(interaction).__name__))
        for dist in self.primary_physical_distributions:
            if is_python_subclass(dist):
                offenders.append(
                    "primary distribution {!r} is a Python subclass (not "
                    "serializable)".format(type(dist).__name__))
        for stype, interactions in self.secondary_interactions.items():
            for interaction in interactions:
                if is_python_subclass(interaction):
                    offenders.append(
                        "secondary interaction {!r} for type {} is a Python "
                        "subclass (not serializable)".format(
                            type(interaction).__name__, str(stype)))
        for stype, dists in self.secondary_physical_distributions.items():
            for dist in dists:
                if is_python_subclass(dist):
                    offenders.append(
                        "secondary distribution {!r} for type {} is a Python "
                        "subclass (not serializable)".format(
                            type(dist).__name__, str(stype)))
        if offenders:
            raise _errors.NotSerializableError(
                "this weighter cannot be saved without silently changing "
                "physics on reload:\n  - " + "\n  - ".join(offenders),
                offenders=offenders)

    def load(self, filename: str):
        """
        Restore the weighter from ``<filename>.siren_weighter``.

        Constructs the underlying C++ weighter via its ``(injectors, filename)``
        constructor, which loads the detector model and physical processes from
        the file. The detector / interactions / distributions therefore do NOT
        need to be configured first (unlike a freshly built weighter). Only the
        injectors are used -- to bind the weighter to your live injection
        processes for the generation-probability cancellation; if they were not
        set, the injectors serialized in the file are used instead.

        Load with ``event_factor=None``; a factor can be attached after loading.

        Args:
            filename: Base path; the ".siren_weighter" suffix is added.

        Deprecated: use siren.load(path) on a file written by siren.save.
        """
        warnings.warn("Weighter.load is deprecated; use siren.load(path) on a file "
                      "written by siren.save", DeprecationWarning, stacklevel=2)
        self._guard_event_factor_serializable()
        if self.__injectors is not None:
            injectors = [injector.engine if isinstance(injector, _PyInjector) else injector
                         for injector in self.__injectors]
        else:
            injectors = []
        self.__weighter = _Weighter(injectors, filename)
        self.__injectors = list(self.__weighter.GetInjectors())
        self._restore_engine_configuration()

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
    def engine(self) -> _Weighter:
        """The raw C++ weighter, excluding the Python ``event_factor``."""
        if self.__weighter is None:
            self.__initialize_weighter()
        return self.__weighter


    def __initialize_weighter(self):
        if self.__injectors is None:
            raise ValueError("Injectors have not been set.")
        if self.__detector_model is None:
            raise ValueError("Detector model has not been set.")
        if self.__primary_type is None:
            raise ValueError("Primary type has not been set.")
        if len(self.__primary_interactions) == 0:
            raise ValueError("Primary interactions have not been set.")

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

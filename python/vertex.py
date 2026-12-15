"""Vertex: one chain node's interactions, distributions, and phase space.

A Vertex describes everything the engine needs to compile one
PrimaryInjectionProcess (root) or SecondaryInjectionProcess (non-root)
node: which particle it is, which Decay/CrossSection models drive it,
which injection distributions sample its free parameters, and which
proposals.Mixture samples its final state.
Vertex.compile() builds the engine process object; Vertex.as_vertex_spec()
builds the expand.VertexSpec consumed by expand.compile_expansion().

A Vertex holds strong references to every Python object it is handed
(models, distributions, mixtures) for the lifetime of the Vertex, so a
Python-subclassed trampoline (a DarkNews model, a custom distribution)
is not collected out from under the compiled C++ process, which only
holds it via a pybind trampoline pointer.
"""

from __future__ import annotations

from . import particles as _particles
from . import expand as _expand
from .errors import ConfigurationError

__all__ = ["Vertex"]


def _siren():
    import siren
    return siren


def _resolve_weighting_mode(weighting):
    """Resolve `weighting` to an engine VertexWeightingMode.

    Accepts an already-built VertexWeightingMode (from either
    siren.injection.VertexWeightingMode -- where it actually lives -- or
    the siren.Propagated / siren.PropagatedFromCreation / siren.Fixed
    shorthand),
    or None (defaults to PropagatedFromCreation()).
    """
    siren = _siren()
    if weighting is None:
        return siren.injection.VertexWeightingMode.PropagatedFromCreation()
    return weighting


def _as_list(interactions):
    if interactions is None:
        return []
    if isinstance(interactions, (list, tuple)):
        return list(interactions)
    return [interactions]


def _model_signatures(model):
    """GetPossibleSignatures() for a Decay or CrossSection model.

    Both bases expose the same method name; this just centralizes the
    call so Vertex.compile() does not care which base `model` derives
    from.
    """
    return list(model.GetPossibleSignatures())


def _as_mixture(final_state):
    """`final_state` as a proposals.Mixture; a single Proposal becomes a mixture of one."""
    from . import proposals as _proposals
    if isinstance(final_state, _proposals.Mixture):
        return final_state
    if isinstance(final_state, _proposals.Proposal):
        return _proposals.Mixture([(final_state.weight, final_state)])
    raise ConfigurationError(
        "Vertex(final_state=...): expected a proposals.Proposal or a "
        "proposals.Mixture, got {!r}".format(type(final_state).__name__))


def _compile_final_state_proposals(final_state, models, *, detector=None, particle=None,
                          primary_type=None, generated_decays=None):
    """Compile signatures, optionally scoped to a vertex's primary type.

    Only models advertising the same in-scope signature have ambiguous ownership.
    """
    mixture = _as_mixture(final_state)
    seen = {}
    for model in models:
        for sig in _model_signatures(model):
            if primary_type is not None and sig.primary_type != primary_type:
                continue
            if (generated_decays is not None
                    and sig.target_type == _siren().dataclasses.ParticleType.Decay
                    and sig not in generated_decays):
                continue
            if sig in seen:
                raise ConfigurationError(
                    "Vertex(particle={!r}): models {!r} and {!r} both "
                    "produce signature {}; a signature needs one model "
                    "to give it a final-state proposal".format(
                        sig.primary_type if particle is None else particle,
                        type(seen[sig]).__name__, type(model).__name__, sig))
            seen[sig] = model
    return {sig: mixture.compile(sig, detector=detector, models=[model])
            for sig, model in seen.items()}


def _resolve_generated_decays(decays, models, particle):
    if decays is None:
        return None
    siren = _siren()
    signatures = []
    for entry in _as_list(decays):
        if isinstance(entry, siren.interactions.Decay):
            selected = entry.GetPossibleSignaturesFromParent(particle)
            if not selected:
                raise ConfigurationError("generated_decays model has no signatures for this particle")
            signatures.extend(selected)
        elif isinstance(entry, siren.dataclasses.InteractionSignature):
            signatures.append(entry)
        else:
            raise ConfigurationError("generated_decays expects Decay models or InteractionSignatures")
    _unselected_decays(particle, models, signatures)
    return signatures


def _unselected_decays(particle, models, generated_decays):
    """The decay signatures of `models` for `particle` that `generated_decays` omits.

    generated_decays restricts the generated decays only; scattering signatures
    stay generated. The process holds one signature list, so the selection is
    stored as these omitted decays with process.SetSkippedSignatures.
    """
    siren = _siren()
    decays = []
    for model in models:
        if isinstance(model, siren.interactions.Decay):
            for signature in model.GetPossibleSignaturesFromParent(particle):
                if signature not in decays:
                    decays.append(signature)
    if len(generated_decays) == 0:
        raise ConfigurationError("generated_decays must be non-empty; use None for all decays")
    for i, signature in enumerate(generated_decays):
        if signature not in decays:
            raise ConfigurationError(
                "generated_decays contains a signature absent from this parent's decay models")
        if signature in generated_decays[:i]:
            raise ConfigurationError("generated_decays contains a duplicate signature")
    return [signature for signature in decays if signature not in generated_decays]


class Vertex:
    """One chain node: particle, interactions, distributions, phase space.

    Parameters
    ----------
    particle : str or ParticleType
        The particle this vertex is compiled for (the primary of the
        root vertex, or the secondary type of a non-root vertex).
    interactions : Decay/CrossSection or list thereof
        The interaction model(s) used to sample this vertex.
    generated_decays : Decay, InteractionSignature, or list thereof, optional
        Restrict generated decays to these signatures. Keep all competing
        decay models in `interactions` for propagation and physical weights.
        None selects all decays; an empty selection is invalid.
    distributions : list, optional
        PrimaryInjectionDistribution / SecondaryInjectionDistribution
        objects sampling this vertex's free parameters.
    position : optional
        Convenience vertex-position distribution, appended to
        `distributions` if given.
    physical_distributions : list, optional
        Physical distributions, for example the flux. The Weighter reads
        them; generation does not use them.
    physical_interactions : Decay/CrossSection or non-empty list/tuple, optional
        Physical model(s) for the Weighter. None means use `interactions`.
    final_state : proposals.Proposal or proposals.Mixture, optional
        How the final state is sampled, for every signature of
        `interactions`. None means the sampler of the model itself.
    weighting : VertexWeightingMode, optional
        Defaults to PropagatedFromCreation(). Accepts the engine enum value
        however it is exposed as siren.injection.VertexWeightingMode, or the
        siren.Propagated / siren.PropagatedFromCreation / siren.Fixed
        shorthand. PropagatedFromCreation() also
        charges the survival from the creation point to the entry of the
        injection bounds (see docs/decay_accounting.md).
    expand : list, optional
        Which daughters continue to a Vertex of their own: rules from
        expand.child() / expand.depth_below(). None means every daughter
        that has a secondary Vertex continues. An empty list means none.
    continue_if : callable, optional
        (tree, parent, i) -> bool predicate consulted by
        expand.compile_expansion().

    Everything after `interactions` is keyword-only. Field storage uses
    __slots__: assigning an unknown attribute raises AttributeError
    instead of silently creating a new one, so a typo'd field name (a
    common failure mode of a duck-typed config surface) is caught
    immediately rather than silently ignored.
    """

    __slots__ = (
        "particle",
        "_resolved_particle",
        "interactions",
        "_generated_decays",
        "distributions",
        "physical_distributions",
        "physical_interactions",
        "final_state",
        "weighting",
        "expand",
        "continue_if",
    )

    def __init__(self, particle, interactions, *, distributions=None,
                 position=None, physical_distributions=None, physical_interactions=None, final_state=None,
                 weighting=None, expand=None, continue_if=None, generated_decays=None):
        self.particle = particle
        self._resolved_particle = _particles.resolve(particle)
        self.interactions = _as_list(interactions)
        if not self.interactions:
            raise ConfigurationError(
                "Vertex(particle={!r}): interactions must be a Decay/"
                "CrossSection or a non-empty list thereof".format(particle))

        self.generated_decays = generated_decays

        dists = list(distributions) if distributions is not None else []
        if position is not None:
            dists.append(position)
        self.distributions = dists

        self.physical_distributions = (
            list(physical_distributions) if physical_distributions is not None else [])
        self.physical_interactions = (
            None if physical_interactions is None else _as_list(physical_interactions))
        if self.physical_interactions is not None:
            siren = _siren()
            if not self.physical_interactions or not all(
                isinstance(model, (siren.interactions.Decay, siren.interactions.CrossSection))
                for model in self.physical_interactions
            ):
                raise ConfigurationError(
                    "Vertex(particle={!r}): physical_interactions must be a Decay/"
                    "CrossSection or a non-empty list/tuple thereof; use None to "
                    "inherit interactions".format(particle))
        self.final_state = final_state
        self.weighting = weighting
        self.expand = None if expand is None else tuple(expand)
        self.continue_if = continue_if

    # ------------------------------------------------------------------ #
    #  Introspection                                                       #
    # ------------------------------------------------------------------ #

    @property
    def generated_decays(self):
        return self._generated_decays

    @generated_decays.setter
    def generated_decays(self, decays):
        self._generated_decays = _resolve_generated_decays(
            decays, self.interactions, self._resolved_particle)

    def _all_signatures(self):
        """(model, signature) pairs for every model's possible signatures."""
        pairs = []
        for model in self.interactions:
            for sig in _model_signatures(model):
                if sig.primary_type != self._resolved_particle:
                    continue
                if (self.generated_decays is not None
                        and sig.target_type == _siren().dataclasses.ParticleType.Decay
                        and sig not in self.generated_decays):
                    continue
                pairs.append((model, sig))
        return pairs

    def as_vertex_spec(self, secondary_particles=()):
        """Build the expand.VertexSpec for this Vertex.

        `secondary_particles` are the particle types that have a secondary
        Vertex. A Vertex without `expand` continues each of its daughters
        that is one of them.

        `secondary_types` is the union, across every signature this
        vertex's models can produce, of the secondary particle types --
        consulted only by expand._validation's "secondaries with no
        expansion declaration" check, not by compile_expansion itself.
        """
        seen = []
        for _model, sig in self._all_signatures():
            for t in sig.secondary_types:
                if t not in seen:
                    seen.append(t)
        expand = self.expand
        if expand is None:
            expand = tuple(_expand.child(t) for t in seen if t in secondary_particles)
        return _expand.VertexSpec(
            particle=self._resolved_particle,
            expand=expand,
            continue_if=self.continue_if,
            secondary_types=seen,
            secondary_signatures=tuple(tuple(sig.secondary_types)
                                       for _, sig in self._all_signatures()),
        )

    # ------------------------------------------------------------------ #
    #  Compilation                                                         #
    # ------------------------------------------------------------------ #

    def compile(self, *, is_primary, detector=None):
        """Compile this Vertex into an engine process.

        Returns a siren.injection.PrimaryInjectionProcess when
        `is_primary` is True, else a SecondaryInjectionProcess. Builds
        the InteractionCollection from `self.interactions`, assigns
        `self.distributions`, registers a phase space for every
        signature this vertex's models can produce (when `final_state`
        is not None), and sets `weighting_mode`.
        """
        siren = _siren()

        interaction_collection = siren.interactions.InteractionCollection(
            self._resolved_particle, self.interactions)

        if is_primary:
            process = siren.injection.PrimaryInjectionProcess(
                self._resolved_particle, interaction_collection)
        else:
            process = siren.injection.SecondaryInjectionProcess(
                self._resolved_particle, interaction_collection)

        if self.generated_decays is not None:
            process.SetSkippedSignatures(_unselected_decays(
                self._resolved_particle, self.interactions, self.generated_decays))

        process.distributions = self.distributions

        if self.final_state is not None:
            proposals = _compile_final_state_proposals(
                self.final_state, self.interactions,
                detector=detector, particle=self.particle,
                primary_type=self._resolved_particle,
                generated_decays=self.generated_decays)
            for sig, proposal in proposals.items():
                process.SetFinalStateProposal(sig, proposal)

        process.weighting_mode = _resolve_weighting_mode(self.weighting)
        from ._validation import validate_creation_position
        validate_creation_position(process, is_primary=is_primary)

        return process

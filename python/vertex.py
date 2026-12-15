"""Vertex: what happens to one particle type.

A Vertex names a particle type and states its interaction models, the
distributions that generate the interaction, the physical distributions used
for the weight, and how the final state is sampled. The Injector takes one
primary Vertex and any number of secondary Vertices. The Weighter reads the
same objects.

    primary = siren.Vertex(
        "N4", decay,
        distributions=[siren.dist.External("source.csv"),
                       siren.dist.BoundedPrimaryVertex(volume, 100)])

``Vertex.compile`` builds the C++ injection process of a Vertex.
"""

from . import dataclasses as _dataclasses
from . import expand as _expand
from . import injection as _injection
from . import interactions as _interactions
from . import particles as _particles
from . import proposals as _proposals
from ._validation import validate_creation_position
from .errors import ConfigurationError

__all__ = ["Vertex"]


def _as_list(value):
    """A single object, a list or a tuple, as a list. None gives an empty list."""
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def _decay_signatures(particle, models):
    """The decay signatures of `particle` in `models`, each once."""
    signatures = []
    for model in models:
        if isinstance(model, _interactions.Decay):
            for signature in model.GetPossibleSignaturesFromParent(particle):
                if signature not in signatures:
                    signatures.append(signature)
    return signatures


class Vertex:
    """One particle type: its interactions and how they are generated.

    Parameters
    ----------
    particle : str or ParticleType
        The particle type. It is the primary of the primary Vertex, or the
        daughter type that a secondary Vertex continues.
    interactions : Decay, CrossSection, or a list of them
        The models used to generate the interaction.
    distributions : list, optional
        The injection distributions, in the order they are sampled.
    position : optional
        A position distribution, added at the end of `distributions`.
    physical_distributions : list, optional
        Physical distributions, for example the flux. The Weighter reads
        them; generation does not use them.
    physical_interactions : Decay, CrossSection, or a list of them, optional
        The models for the weight. None means `interactions`.
    final_state : proposals.Proposal or proposals.Mixture, optional
        How the final state is sampled, for every signature of
        `interactions`. None means the sampler of the model itself.
    generated_decays : Decay, InteractionSignature, or a list of them, optional
        Generate only these decays. Keep all decay models of the particle in
        `interactions`: the lifetime and the weight use all of them. None
        generates every decay.
    weighting : VertexWeightingMode, optional
        siren.PropagatedFromCreation() (the default), siren.Propagated() or
        siren.Fixed(). The default also includes the survival from the
        creation point to the entry of the injection bounds (see
        docs/decay_accounting.md).
    expand : list, optional
        Which daughters continue to a Vertex of their own: rules from
        expand.child() and expand.depth_below(). None means every daughter
        that has a secondary Vertex. An empty list means none.
    continue_if : callable, optional
        continue_if(tree, parent, i) returns False to end daughter i in one
        event.

    All arguments after `interactions` are given by keyword. A Vertex accepts
    no other attributes, so a misspelled field name raises AttributeError.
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
                 position=None, physical_distributions=None,
                 physical_interactions=None, final_state=None, weighting=None,
                 expand=None, continue_if=None, generated_decays=None):
        self.particle = particle
        self._resolved_particle = _particles.resolve(particle)
        self.interactions = _as_list(interactions)
        if not self.interactions:
            raise ConfigurationError(
                "Vertex(particle={!r}): interactions must be a Decay/"
                "CrossSection or a non-empty list thereof".format(particle))
        self.generated_decays = generated_decays

        self.distributions = list(distributions) if distributions is not None else []
        if position is not None:
            self.distributions.append(position)

        self.physical_distributions = (
            list(physical_distributions) if physical_distributions is not None else [])
        self.physical_interactions = (
            None if physical_interactions is None else _as_list(physical_interactions))
        if self.physical_interactions is not None and (
                not self.physical_interactions or not all(
                    isinstance(model, (_interactions.Decay, _interactions.CrossSection))
                    for model in self.physical_interactions)):
            raise ConfigurationError(
                "Vertex(particle={!r}): physical_interactions must be a Decay/"
                "CrossSection or a non-empty list/tuple thereof; use None to "
                "inherit interactions".format(particle))

        self.final_state = final_state
        self.weighting = weighting
        self.expand = None if expand is None else tuple(expand)
        self.continue_if = continue_if

    @property
    def generated_decays(self):
        """The decay signatures that are generated, or None for all of them."""
        return self._generated_decays

    @generated_decays.setter
    def generated_decays(self, decays):
        if decays is None:
            self._generated_decays = None
            return
        # A Decay model stands for all its signatures of this particle.
        selected = []
        for entry in _as_list(decays):
            if isinstance(entry, _interactions.Decay):
                of_model = entry.GetPossibleSignaturesFromParent(self._resolved_particle)
                if not of_model:
                    raise ConfigurationError(
                        "generated_decays model has no signatures for this particle")
                selected.extend(of_model)
            elif isinstance(entry, _dataclasses.InteractionSignature):
                selected.append(entry)
            else:
                raise ConfigurationError(
                    "generated_decays expects Decay models or InteractionSignatures")
        if not selected:
            raise ConfigurationError(
                "generated_decays must be non-empty; use None for all decays")
        available = _decay_signatures(self._resolved_particle, self.interactions)
        for i, signature in enumerate(selected):
            if signature not in available:
                raise ConfigurationError(
                    "generated_decays contains a signature absent from this "
                    "parent's decay models")
            if signature in selected[:i]:
                raise ConfigurationError("generated_decays contains a duplicate signature")
        self._generated_decays = selected

    def _generated_signatures(self):
        """(model, signature) for each signature of this particle that is generated.

        A scattering signature is always generated. A decay signature is
        generated unless `generated_decays` leaves it out.
        """
        pairs = []
        for model in self.interactions:
            for signature in model.GetPossibleSignatures():
                if signature.primary_type != self._resolved_particle:
                    continue
                if (self.generated_decays is not None
                        and signature.target_type == _dataclasses.ParticleType.Decay
                        and signature not in self.generated_decays):
                    continue
                pairs.append((model, signature))
        return pairs

    def as_vertex_spec(self, secondary_particles=()):
        """The expand.VertexSpec of this Vertex, for expand.compile_expansion.

        `secondary_particles` are the particle types that have a secondary
        Vertex. Without `expand`, each daughter type among them continues.
        """
        signatures = [signature for _, signature in self._generated_signatures()]
        daughters = []
        for signature in signatures:
            for daughter in signature.secondary_types:
                if daughter not in daughters:
                    daughters.append(daughter)
        expand = self.expand
        if expand is None:
            expand = tuple(_expand.child(daughter) for daughter in daughters
                           if daughter in secondary_particles)
        return _expand.VertexSpec(
            particle=self._resolved_particle,
            expand=expand,
            continue_if=self.continue_if,
            secondary_types=daughters,
            secondary_signatures=tuple(
                tuple(signature.secondary_types) for signature in signatures),
        )

    def compile(self, *, is_primary, detector=None):
        """Build the C++ injection process of this Vertex.

        Returns a siren.injection.PrimaryInjectionProcess if `is_primary`,
        else a SecondaryInjectionProcess. `detector` is passed on to the
        final-state proposals.
        """
        particle = self._resolved_particle
        Process = (_injection.PrimaryInjectionProcess if is_primary
                   else _injection.SecondaryInjectionProcess)
        process = Process(
            particle, _interactions.InteractionCollection(particle, self.interactions))
        process.distributions = self.distributions

        # The process stores the selection as the decays that are not generated.
        if self.generated_decays is not None:
            process.SetSkippedSignatures([
                signature for signature in _decay_signatures(particle, self.interactions)
                if signature not in self.generated_decays])

        # One C++ proposal for each generated signature. proposals.physical()
        # needs the one model of the signature, so two models may not share one.
        if self.final_state is not None:
            final_state = self.final_state
            if isinstance(final_state, _proposals.Proposal):
                final_state = _proposals.Mixture([(final_state.weight, final_state)])
            if not isinstance(final_state, _proposals.Mixture):
                raise ConfigurationError(
                    "Vertex(final_state=...): expected a proposals.Proposal or a "
                    "proposals.Mixture, got {!r}".format(type(final_state).__name__))
            model_of = {}
            for model, signature in self._generated_signatures():
                if signature in model_of:
                    raise ConfigurationError(
                        "Vertex(particle={!r}): models {!r} and {!r} both "
                        "produce signature {}; a signature needs one model "
                        "to give it a final-state proposal".format(
                            self.particle, type(model_of[signature]).__name__,
                            type(model).__name__, signature))
                model_of[signature] = model
            for signature, model in model_of.items():
                process.SetFinalStateProposal(signature, final_state.compile(
                    signature, detector=detector, models=[model]))

        process.weighting_mode = (
            _injection.VertexWeightingMode.PropagatedFromCreation()
            if self.weighting is None else self.weighting)
        validate_creation_position(process, is_primary=is_primary)
        return process

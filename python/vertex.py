"""Vertex: what happens to one particle type.

A Vertex names a particle type and states how its interaction is generated:
the interaction models, the distributions that are sampled, and how the final
state is sampled. The Injector takes one primary Vertex and any number of
secondary Vertices. The physical side of the weight, for example the flux, is
given to the Weighter.

    primary = siren.Vertex(
        "N4", decay,
        distributions=[siren.distributions.PrimaryExternal("source.csv"),
                       siren.distributions.PrimaryBoundedVertex(volume, 100)],
        expand=[])

``Vertex.compile`` builds the C++ injection process of a Vertex.
"""

import warnings

from . import dataclasses as _dataclasses
from . import distributions as _distributions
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
        The models used to generate the interaction. The Weighter uses the
        same models for the weight unless it is given others.
    distributions : list, optional
        The injection distributions, in the order they are sampled. For the
        primary of a particle with a known mass, PrimaryMass is added at the
        start if no distribution gives the mass.
    final_state : proposal, mixture, or dict, optional
        How the final state is sampled. A proposals.Proposal or
        proposals.Mixture applies to every generated signature of
        `interactions`. A dictionary {model or signature: proposal} applies
        to the channels it names; a model stands for all its signatures. A
        channel that is not named, and every channel for None, uses the
        sampler of its model.
    generated_decays : Decay, InteractionSignature, or a list of them, optional
        Generate only these decays. Keep all decay models of the particle in
        `interactions`: the lifetime and the weight use all of them. None
        generates every decay.
    weighting : VertexWeightingMode, optional
        siren.injection.VertexWeightingMode.PropagatedFromCreation() (the default), siren.injection.VertexWeightingMode.Propagated() or
        siren.injection.VertexWeightingMode.Fixed(). It states how the source of the particles relates to
        the generated region, and so which position factors the weight
        contains. The default also includes the survival from the creation
        point to the entry of the injection bounds (see
        docs/decay_accounting.md).
    expand : list, optional
        Which daughters continue to a Vertex of their own: rules from
        expand.child() and expand.depth_below(). None means every daughter
        that has a secondary Vertex. An empty list means none.

    All arguments after `interactions` are given by keyword. A Vertex accepts
    no other attributes, so a misspelled field name raises AttributeError.
    """

    __slots__ = (
        "particle",
        "_resolved_particle",
        "interactions",
        "_generated_decays",
        "distributions",
        "final_state",
        "weighting",
        "expand",
    )

    def __init__(self, particle, interactions, *, distributions=None,
                 final_state=None, weighting=None, expand=None, generated_decays=None):
        self.particle = particle
        self._resolved_particle = _particles.resolve(particle)
        self.interactions = _as_list(interactions)
        if not self.interactions:
            raise TypeError(
                "Vertex(particle={!r}): interactions must be a Decay/"
                "CrossSection or a non-empty list thereof".format(particle))
        self.generated_decays = generated_decays

        self.distributions = list(distributions) if distributions is not None else []
        self.final_state = final_state
        self.weighting = weighting
        self.expand = None if expand is None else tuple(expand)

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
                raise TypeError(
                    "generated_decays expects Decay models or InteractionSignatures")
        if not selected:
            raise ValueError(
                "generated_decays must be non-empty; use None for all decays")
        available = _decay_signatures(self._resolved_particle, self.interactions)
        for i, signature in enumerate(selected):
            if signature not in available:
                raise ConfigurationError(
                    "generated_decays contains a signature absent from this "
                    "parent's decay models")
            if signature in selected[:i]:
                raise ValueError("generated_decays contains a duplicate signature")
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
        # The mass of the primary, if no distribution gives it. A mass from
        # particles.define is the user's number, so its use is stated.
        distributions = list(self.distributions)
        if is_primary and not any(
                _distributions.DistributionVariable.PrimaryMass in d.ProvidedVariables()
                for d in distributions if hasattr(d, "ProvidedVariables")):
            defined = [mass for name, mass in _particles._name_to_mass.items()
                       if _particles.resolve(name) == particle]
            try:
                mass = _particles.mass(particle)
            except ConfigurationError:
                mass = None
            if mass is not None:
                distributions.insert(0, _distributions.PrimaryMass(mass))
                if defined:
                    warnings.warn(
                        "Vertex({!r}): the primary mass {} GeV is taken from "
                        "particles.define; give PrimaryMass in distributions to "
                        "state it".format(self.particle, mass), UserWarning, stacklevel=3)

        process = Process(
            particle, _interactions.InteractionCollection(particle, self.interactions))
        process.distributions = distributions

        # The process stores the selection as the decays that are not generated.
        if self.generated_decays is not None:
            process.SetSkippedSignatures([
                signature for signature in _decay_signatures(particle, self.interactions)
                if signature not in self.generated_decays])

        # One C++ proposal for each generated signature that has one.
        # proposals.physical() needs the one model of the signature.
        if self.final_state is not None:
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

            if isinstance(self.final_state, dict):
                proposal_of = {}
                for key, proposal in self.final_state.items():
                    if isinstance(key, _dataclasses.InteractionSignature):
                        if key not in model_of:
                            raise ConfigurationError(
                                "Vertex(particle={!r}): final_state names signature {}, "
                                "which is not a generated channel of this Vertex"
                                .format(self.particle, key))
                        signatures = [key]
                    else:
                        signatures = [signature for signature, model in model_of.items()
                                      if model is key]
                        if not signatures:
                            raise ConfigurationError(
                                "Vertex(particle={!r}): final_state names the model {!r}, "
                                "which has no generated channel of this Vertex"
                                .format(self.particle, type(key).__name__))
                    for signature in signatures:
                        if signature in proposal_of:
                            raise ValueError(
                                "Vertex(particle={!r}): final_state names signature {} "
                                "twice".format(self.particle, signature))
                        proposal_of[signature] = proposal
            else:
                proposal_of = {signature: self.final_state for signature in model_of}

            for signature, proposal in proposal_of.items():
                if isinstance(proposal, _proposals.Proposal):
                    proposal = _proposals.Mixture([(proposal.weight, proposal)])
                if not isinstance(proposal, _proposals.Mixture):
                    raise TypeError(
                        "Vertex(final_state=...): expected a proposals.Proposal, a "
                        "proposals.Mixture or a dictionary of them, got {!r}"
                        .format(type(proposal).__name__))
                process.SetFinalStateProposal(signature, proposal._compile(
                    signature, detector=detector, models=[model_of[signature]]))

        process.weighting_mode = (
            _injection.VertexWeightingMode.PropagatedFromCreation()
            if self.weighting is None else self.weighting)
        validate_creation_position(process, is_primary=is_primary)
        return process

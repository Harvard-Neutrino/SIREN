"""Final-state proposals for a Vertex.

A proposal states how the final state of an interaction is sampled. The choice
does not change the physical result: each event weight holds the ratio of the
physical density to the density of the proposal. A good proposal lowers the
spread of the weights.

    Vertex(..., final_state=siren.proposals.isotropic())
    Vertex(..., final_state=0.3 * siren.proposals.isotropic()
                            + 0.7 * siren.proposals.physical())

A weighted sum is a mixture: each final state is drawn from one term, chosen
with a probability proportional to its coefficient.

The objects of this module are descriptions. The C++ proposal
(siren.injection.FinalStateProposal) needs the interaction signature and, for
physical(), the model. Both are known only when the injector is built, so the
C++ object is made then, once per signature.
"""

import math

from . import dataclasses as _dataclasses
from . import injection as _injection
from . import interactions as _interactions
from ._validation import build_template_record
from .errors import ConfigurationError, MeasureCompatibilityError

__all__ = ["Proposal", "Mixture", "isotropic", "physical"]


class Proposal:
    """One term of a mixture: a description of a C++ proposal and a coefficient.

    Args:
        build: build(signature, *, detector=None, models=None) returns the
            siren.injection.FinalStateProposal for one signature. `models`
            holds the interaction model of that signature.
        weight: the coefficient of this term in a sum.
        label: a short name for messages.
    """

    def __init__(self, build, weight=1.0, label="proposal"):
        self.build = build
        self.weight = float(weight)
        self.label = label

    def __rmul__(self, scalar):
        if not isinstance(scalar, (int, float)):
            return NotImplemented
        return Proposal(self.build, self.weight * float(scalar), self.label)

    __mul__ = __rmul__

    def __add__(self, other):
        if isinstance(other, Proposal):
            return Mixture([(self.weight, self), (other.weight, other)])
        if isinstance(other, Mixture):
            return Mixture([(self.weight, self)] + other._scaled_entries())
        return NotImplemented

    def describe(self):
        return self.label


class Mixture:
    """A weighted sum of proposals.

    The stored weights are normalized to sum to 1. The sum of the coefficients
    as written is kept as well, so that products and sums follow ordinary
    algebra: `0.3 * (0.5 * a + 0.5 * b) + 0.7 * c` gives a and b 0.15 each.
    An empty list, a negative weight and a weight that is not finite raise a
    ConfigurationError.
    """

    def __init__(self, entries):
        entries = list(entries)
        if not entries:
            raise ConfigurationError("Mixture: cannot construct from an empty list of proposals")
        for weight, proposal in entries:
            if not math.isfinite(weight):
                raise ConfigurationError(
                    "Mixture: non-finite weight {!r} for proposal {!r}".format(
                        weight, proposal.describe()))
            if weight < 0.0:
                raise ConfigurationError(
                    "Mixture: negative weight {!r} for proposal {!r}".format(
                        weight, proposal.describe()))
        total = sum(weight for weight, _ in entries)
        if not (math.isfinite(total) and total > 0.0):
            raise ConfigurationError(
                "Mixture: weights sum to {!r}, must be finite and positive".format(total))
        self._entries = [(weight / total, proposal) for weight, proposal in entries]
        self._scale = total

    def _scaled_entries(self):
        """The entries with their coefficients as written: (scale * weight, proposal)."""
        return [(self._scale * weight, proposal) for weight, proposal in self._entries]

    def __add__(self, other):
        if isinstance(other, Proposal):
            return Mixture(self._scaled_entries() + [(other.weight, other)])
        if isinstance(other, Mixture):
            return Mixture(self._scaled_entries() + other._scaled_entries())
        return NotImplemented

    def __rmul__(self, scalar):
        if not isinstance(scalar, (int, float)):
            return NotImplemented
        scaled = Mixture(list(self._entries))
        scaled._scale = self._scale * float(scalar)
        return scaled

    __mul__ = __rmul__

    def describe(self):
        return " + ".join(
            "{:.2f} * {}".format(weight, proposal.describe())
            for weight, proposal in self._entries)

    def compile(self, signature, *, detector=None, models=None):
        """Build the siren.injection.MixtureProposal for one signature.

        Raises MeasureCompatibilityError if the densities of the terms cannot
        be expressed in one common measure.
        """
        built = [proposal.build(signature, detector=detector, models=models)
                 for _, proposal in self._entries]
        weights = [weight for weight, _ in self._entries]
        return _injection.MixtureProposal(built, weights)

    def validate(self, signature=None, *, models=None):
        """Check the mixture without a detector and return the compiled mixture.

        Compiles the mixture, then converts a unit density from the measure of
        each term to the common measure at one made-up kinematic point. This
        finds measures that cannot be converted before any event is generated.
        Without a signature, a two-body decay N4 -> NuLight Gamma is used.
        """
        if signature is None:
            signature = _dataclasses.InteractionSignature()
            signature.primary_type = _dataclasses.ParticleType.N4
            signature.target_type = _dataclasses.ParticleType.Decay
            signature.secondary_types = [
                _dataclasses.ParticleType.NuLight, _dataclasses.ParticleType.Gamma]
        compiled = self.compile(signature, models=models)

        record = build_template_record(signature)
        topology = compiled.Topology()
        common_measure = compiled.Measure()
        solid_angle_lab = _dataclasses.PhaseSpaceMeasureType.SolidAngleLab
        for term in compiled.proposals:
            measure = term.Measure()
            if measure == common_measure:
                continue
            try:
                _injection.ConvertPhaseSpaceDensity(
                    1.0, measure, common_measure, topology, record)
            except MeasureCompatibilityError:
                # A laboratory solid angle converts only for a two-body decay.
                # For other topologies the missing conversion is expected.
                if topology != _dataclasses.PhaseSpaceTopology.Decay2Body and solid_angle_lab in (
                        measure.type, common_measure.type):
                    continue
                raise
        return compiled


def isotropic():
    """A two-body final state, uniform in solid angle in the rest frame."""
    def build(signature, *, detector=None, models=None):
        return _injection.Isotropic2BodyProposal()

    return Proposal(build, label="isotropic")


def physical():
    """The sampler of the interaction model itself.

    This is what a Vertex without `final_state` uses. Name it to give the
    model a share in a mixture.
    """
    def build(signature, *, detector=None, models=None):
        if not models or len(models) != 1:
            raise ConfigurationError(
                "physical(): needs the one interaction model of this signature, "
                "got {}; pass models=[model]".format(len(models or [])))
        model = models[0]
        if isinstance(model, _interactions.Decay):
            return _injection.PhysicalDecayProposal(model, signature)
        if isinstance(model, _interactions.CrossSection):
            return _injection.PhysicalCrossSectionProposal(model, signature)
        raise ConfigurationError(
            "physical(): model {!r} is neither a Decay nor a CrossSection".format(model))

    return Proposal(build, label="physical")

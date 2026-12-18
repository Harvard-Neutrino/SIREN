"""Proposals and mixtures: the coefficients, physical(), and the check of the measures.

The tests need no detector model and no data files.
"""

import math

import pytest

siren = pytest.importorskip("siren")
proposals = pytest.importorskip("siren.proposals")


# ------------------------------------------------------------------ #
#  Helpers                                                             #
# ------------------------------------------------------------------ #


def _scatter_signature():
    sig = siren.dataclasses.InteractionSignature()
    sig.primary_type = siren.particles.NuMu
    sig.target_type = siren.dataclasses.ParticleType.O16Nucleus
    sig.secondary_types = [siren.particles.NuMu, siren.dataclasses.ParticleType.O16Nucleus]
    return sig


# ------------------------------------------------------------------ #
#  Normalization by construction                                       #
# ------------------------------------------------------------------ #

class TestNormalization:

    def test_add_normalizes(self):
        mix = 0.3 * proposals.isotropic() + 0.7 * proposals.isotropic()
        weights = [w for w, _ in mix._entries]
        assert math.isclose(sum(weights), 1.0)
        assert math.isclose(weights[0], 0.3)
        assert math.isclose(weights[1], 0.7)

    def test_unnormalized_add_still_normalizes(self):
        mix = proposals.isotropic() * 3.0 + proposals.isotropic() * 1.0
        weights = [w for w, _ in mix._entries]
        assert math.isclose(sum(weights), 1.0)
        assert math.isclose(weights[0], 0.75)
        assert math.isclose(weights[1], 0.25)


    def test_mixture_plus_channel_renormalizes(self):
        mix = 0.5 * proposals.isotropic() + 0.5 * proposals.isotropic()
        mix2 = mix + proposals.isotropic()
        weights = [w for w, _ in mix2._entries]
        assert len(weights) == 3
        assert math.isclose(sum(weights), 1.0)

    def test_channel_plus_mixture_renormalizes(self):
        mix = 0.5 * proposals.isotropic() + 0.5 * proposals.isotropic()
        mix2 = proposals.isotropic() + mix
        weights = [w for w, _ in mix2._entries]
        assert len(weights) == 3
        assert math.isclose(sum(weights), 1.0)


    def test_empty_mixture_rejected(self):
        with pytest.raises(ValueError):
            proposals.Mixture([])

    def test_negative_weight_rejected(self):
        with pytest.raises(ValueError):
            proposals.Mixture([(-0.5, proposals.isotropic()),
                               (1.5, proposals.isotropic())])

    def test_nonfinite_weight_rejected(self):
        with pytest.raises(ValueError):
            proposals.Mixture([(float("nan"), proposals.isotropic())])
        with pytest.raises(ValueError):
            proposals.Mixture([(float("inf"), proposals.isotropic())])


# ------------------------------------------------------------------ #
#  physical() late binding                                             #
# ------------------------------------------------------------------ #

class TestPhysical:

    def test_physical_without_models_raises(self):
        sig = _scatter_signature()
        ch = proposals.physical()
        with pytest.raises(siren.utilities.ConfigurationError):
            ch.build(sig)

    def test_physical_with_multiple_models_raises(self):
        sig = _scatter_signature()
        xs = siren.interactions.DummyCrossSection()
        ch = proposals.physical()
        with pytest.raises(siren.utilities.ConfigurationError):
            ch.build(sig, models=[xs, xs])

    def test_physical_routes_cross_section(self):
        sig = _scatter_signature()
        xs = siren.interactions.DummyCrossSection()
        ch = proposals.physical()
        built = ch.build(sig, models=[xs])
        assert isinstance(built, siren.injection.PhysicalCrossSectionProposal)

    def test_physical_compiles_via_mixture(self):
        sig = _scatter_signature()
        xs = siren.interactions.DummyCrossSection()
        mix = proposals.Mixture([(1.0, proposals.physical())])
        mcps = mix._compile(sig, models=[xs])
        assert isinstance(mcps.proposals[0], siren.injection.PhysicalCrossSectionProposal)

    def test_physical_validates_via_mixture(self):
        sig = _scatter_signature()
        xs = siren.interactions.DummyCrossSection()
        mix = proposals.Mixture([(1.0, proposals.physical())])
        mcps = mix._validate(sig, models=[xs])
        assert isinstance(mcps.proposals[0], siren.injection.PhysicalCrossSectionProposal)


class TestCompositionScale:

    def test_scaled_mixture_composition_splits_shares(self):
        """p * mix_a + q * channel gives each sub-channel its share of the total."""
        composed = (0.3 * (0.5 * proposals.isotropic() + 0.5 * proposals.isotropic())
                    + 0.7 * proposals.isotropic())
        weights = [round(w, 6) for w, _ in composed._entries]
        assert weights == [0.15, 0.15, 0.7]

    def test_coefficient_of_a_sum_applies_to_each_term(self):
        """0.3 * (a + b) + 0.7 * c has the coefficients 0.3, 0.3 and 0.7 before normalization."""
        composed = (0.3 * (proposals.isotropic() + proposals.isotropic())
                    + 0.7 * proposals.isotropic())
        weights = [w for w, _ in composed._entries]
        assert weights == pytest.approx([0.3 / 1.3, 0.3 / 1.3, 0.7 / 1.3])

    def test_standalone_mixture_stays_normalized(self):
        """A scaled mixture used on its own is still normalized to sum 1."""
        mix = 0.3 * (0.5 * proposals.isotropic() + 0.5 * proposals.isotropic())
        assert math.isclose(sum(w for w, _ in mix._entries), 1.0)


class TestCoefficientsSumToOne:

    def test_coefficients_that_do_not_sum_to_one_are_refused(self):
        sig = _scatter_signature()
        xs = siren.interactions.DummyCrossSection()
        for proposal in (0.3 * proposals.physical() + 0.3 * proposals.physical(),
                         proposals.physical() + proposals.physical(),
                         proposals.Mixture([(0.5, proposals.physical())])):
            with pytest.raises(ValueError, match="must sum to 1"):
                proposal._compile(sig, models=[xs])

    def test_coefficients_that_sum_to_one_compile(self):
        sig = _scatter_signature()
        xs = siren.interactions.DummyCrossSection()
        mixture = 0.3 * proposals.physical() + 0.7 * proposals.physical()
        assert list(mixture._compile(sig, models=[xs]).weights) == pytest.approx([0.3, 0.7])

    def test_repr_shows_the_coefficients(self):
        assert repr(proposals.isotropic()) == "isotropic"
        assert repr(0.5 * proposals.isotropic()) == "0.5 * isotropic"
        assert repr(0.3 * proposals.isotropic() + 0.7 * proposals.physical()) == (
            "0.3 * isotropic + 0.7 * physical")

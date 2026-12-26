"""Vertex.compile() parity with hand-built processes.

All tests are data-free: no detector model, no data files. Anything that
genuinely needs one is skipped with pytest.skip.
"""

import gc
import math
import pickle
import weakref

import pytest

siren = pytest.importorskip("siren")
vertex = pytest.importorskip("siren.vertex")
proposals = pytest.importorskip("siren.proposals")

Vertex = vertex.Vertex


# ------------------------------------------------------------------ #
#  Helpers                                                             #
# ------------------------------------------------------------------ #

def _box_at(z, half=1.0):
    return siren.geometry.Box(
        siren.geometry.Placement(siren.math.Vector3D(0.0, 0.0, z)),
        2.0 * half, 2.0 * half, 2.0 * half)


def _dummy_xs():
    return siren.interactions.DummyCrossSection()


def _decay2body_signature():
    sig = siren.dataclasses.InteractionSignature()
    sig.primary_type = siren.particles.N4
    sig.target_type = siren.dataclasses.ParticleType.Decay
    sig.secondary_types = [siren.particles.NuLight, siren.particles.Gamma]
    return sig


class _KeepAliveCrossSection(siren.interactions.CrossSection):
    """Data-free Python-subclassed CrossSection, instrumented for gc checks."""

    alive_count = 0

    def __init__(self):
        siren.interactions.CrossSection.__init__(self)
        _KeepAliveCrossSection.alive_count += 1

    def __del__(self):
        _KeepAliveCrossSection.alive_count -= 1

    def __reduce__(self):
        # This test model has no parameters; reconstructing its type suffices.
        return type(self), ()

    def TotalCrossSection(self, *args, **kwargs):
        return 1.0

    def DifferentialCrossSection(self, *args):
        return 1.0

    def InteractionThreshold(self, *args):
        return 0.0

    def SampleFinalState(self, *args):
        pass

    def GetPossibleTargets(self):
        return [siren.particles.Nucleon]

    def GetPossibleTargetsFromPrimary(self, primary_type):
        return [siren.particles.Nucleon]

    def GetPossiblePrimaries(self):
        return [siren.particles.NuMu]

    def GetPossibleSignatures(self):
        sig = siren.dataclasses.InteractionSignature()
        sig.primary_type = siren.particles.NuMu
        sig.target_type = siren.particles.Nucleon
        sig.secondary_types = [siren.particles.NuMu, siren.particles.Nucleon]
        return [sig]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        return self.GetPossibleSignatures()

    def FinalStateProbability(self, *args):
        return 1.0

    def DensityVariables(self):
        return []

    def equal(self, other):
        return isinstance(other, _KeepAliveCrossSection)


# ------------------------------------------------------------------ #
#  Vertex.compile() parity with a hand-built process                   #
# ------------------------------------------------------------------ #

class TestVertexCompileParity:

    def test_primary_process_fields_match_hand_built(self):
        """Vertex.compile(is_primary=True) matches a hand-built PrimaryInjectionProcess."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        dists = [siren.distributions.PrimaryMass(0)]

        v = Vertex(sig.primary_type, xs, distributions=dists)
        proc = v.compile(is_primary=True)

        assert isinstance(proc, siren.injection.PrimaryInjectionProcess)
        assert proc.primary_type == sig.primary_type
        assert list(proc.interactions.GetCrossSections()) == [xs]
        assert list(proc.distributions) == dists

    def test_secondary_process_fields_match_hand_built(self):
        """Vertex.compile(is_primary=False) matches a hand-built SecondaryInjectionProcess."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        dists = [siren.distributions.SecondaryPhysicalVertexDistribution()]

        v = Vertex(sig.primary_type, xs, distributions=dists)
        proc = v.compile(is_primary=False)

        assert isinstance(proc, siren.injection.SecondaryInjectionProcess)
        assert proc.secondary_type == sig.primary_type
        assert list(proc.interactions.GetCrossSections()) == [xs]
        assert list(proc.distributions) == dists

    def test_kinematics_registers_phase_space_for_each_signature(self):
        """A phase space is registered for every signature the model can produce."""
        xs = _dummy_xs()
        sigs = xs.GetPossibleSignatures()
        v = Vertex(sigs[0].primary_type, xs, distributions=[],
                   final_state=proposals.isotropic())

        # A phase space is registered for each signature sharing this Vertex's
        # primary_type (InteractionCollection resolves by primary_type).
        matching = [s for s in sigs if s.primary_type == sigs[0].primary_type]
        proc = v.compile(is_primary=True)
        for sig in matching:
            assert proc.HasFinalStateProposal(sig)
            ps = proc.GetFinalStateProposal(sig)
            assert isinstance(ps, siren.injection.MixtureProposal)

    def test_no_kinematics_registers_no_phase_space(self):
        """final_state=None leaves the process with no registered phase space."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        v = Vertex(sig.primary_type, xs, distributions=[])
        proc = v.compile(is_primary=True)
        assert len(proc.GetFinalStateProposals()) == 0

    def test_colliding_signature_models_raise(self):
        """Two models producing the same signature is loud, not a silent drop.

        With kinematics set, each model registers its own phase space under the
        shared signature; the second would silently replace the first even
        though InteractionCollection still selects both.
        """
        xs_a = _dummy_xs()
        xs_b = _dummy_xs()
        # Both DummyCrossSection instances produce the identical signature.
        assert xs_a.GetPossibleSignatures()[0] == xs_b.GetPossibleSignatures()[0]
        v = Vertex(xs_a.GetPossibleSignatures()[0].primary_type,
                   [xs_a, xs_b], distributions=[],
                   final_state=proposals.isotropic())
        with pytest.raises(siren.utilities.ConfigurationError,
                           match="produce signature"):
            v.compile(is_primary=True)

    def test_position_is_not_an_argument(self):
        """distributions is the only list of a Vertex."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        pos = siren.distributions.PointSourcePositionDistribution(
            siren.math.Vector3D(0, 0, 0), 25.0)
        with pytest.raises(TypeError):
            Vertex(sig.primary_type, xs, distributions=[], position=pos)

    def test_known_mass_of_the_primary_is_added(self):
        """PrimaryMass is added at the start when no distribution gives the mass."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        rest = [siren.distributions.PowerLaw(2.0, 0.5, 5.0),
                siren.distributions.PrimaryNeutrinoHelicityDistribution(),
                siren.distributions.IsotropicDirection(),
                siren.distributions.PointSourcePositionDistribution(
                    siren.math.Vector3D(0, 0, 0), 25.0)]
        v = Vertex(sig.primary_type, xs, distributions=rest)
        proc = v.compile(is_primary=True)
        first = list(proc.distributions)[0]
        assert isinstance(first, siren.distributions.PrimaryMass)
        assert list(proc.distributions)[1:] == rest
        assert v.distributions == rest

    def test_mass_from_particles_define_gives_a_warning(self):
        siren.particles.define("VertexSpecHeavy", 9900015, 0.5)
        rest = [siren.distributions.Monoenergetic(2.0),
                siren.distributions.IsotropicDirection(),
                siren.distributions.PointSourcePositionDistribution(
                    siren.math.Vector3D(0, 0, 0), 10.0)]
        v = Vertex("VertexSpecHeavy", _dummy_xs(), distributions=rest)
        with pytest.warns(UserWarning, match="0.5 GeV is taken from particles.define"):
            proc = v.compile(is_primary=True)
        assert list(proc.distributions)[0] == siren.distributions.PrimaryMass(0.5)

    def test_final_state_dictionary_names_channels(self):
        """A key is a model (all its signatures) or one signature; others use the model."""
        decay = siren.interactions.HNLDipoleDecay(
            1.0, 1e-6, siren.interactions.HNLDipoleDecay.ChiralNature.Dirac)
        n4 = siren.particles.N4
        signatures = list(decay.GetPossibleSignaturesFromParent(n4))
        assert len(signatures) == 3

        by_model = Vertex(n4, decay, final_state={decay: proposals.isotropic()})
        assert set(by_model.compile(is_primary=False).GetFinalStateProposals()) == set(signatures)

        by_signature = Vertex(n4, decay, final_state={signatures[0]: proposals.isotropic()})
        assert list(by_signature.compile(is_primary=False).GetFinalStateProposals()) == [
            signatures[0]]

        twice = Vertex(n4, decay, final_state={
            decay: proposals.isotropic(), signatures[1]: proposals.isotropic()})
        with pytest.raises(ValueError, match="twice"):
            twice.compile(is_primary=False)

        other = _dummy_xs()
        foreign = Vertex(n4, decay, final_state={other: proposals.isotropic()})
        with pytest.raises(siren.errors.ConfigurationError, match="no generated channel"):
            foreign.compile(is_primary=False)
        foreign = Vertex(n4, decay, final_state={
            other.GetPossibleSignatures()[0]: proposals.isotropic()})
        with pytest.raises(siren.errors.ConfigurationError, match="not a generated channel"):
            foreign.compile(is_primary=False)

    def test_unknown_kwarg_raises_type_error(self):
        """A typo'd keyword argument is rejected, not silently ignored."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        with pytest.raises(TypeError):
            Vertex(sig.primary_type, xs, distirbutions=[])

    def test_unknown_attribute_assignment_raises_attribute_error(self):
        """__slots__ makes an unrecognized field name unrepresentable."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        v = Vertex(sig.primary_type, xs, distributions=[])
        with pytest.raises(AttributeError):
            v.distirbutions = []


# ------------------------------------------------------------------ #
#  Fixed weighting mode reaches the engine                             #
# ------------------------------------------------------------------ #

class TestWeightingMode:

    def test_fixed_weighting_mode_reaches_process(self):
        """weighting=Fixed() compiles to compute_interaction_probability=False."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        fixed = siren.injection.VertexWeightingMode.Fixed()

        v = Vertex(sig.primary_type, xs, distributions=[], weighting=fixed)
        proc = v.compile(is_primary=True)

        assert proc.weighting_mode.compute_interaction_probability == False
        assert proc.weighting_mode.compute_position_probability == False

    def test_default_weighting_mode_is_propagated_from_creation(self):
        """No weighting= given compiles to the PropagatedFromCreation() preset."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        v = Vertex(sig.primary_type, xs, distributions=[])
        proc = v.compile(is_primary=True)
        default = siren.injection.VertexWeightingMode.PropagatedFromCreation()
        assert proc.weighting_mode == default


# ------------------------------------------------------------------ #
#  Strong refs survive gc.collect()                                    #
# ------------------------------------------------------------------ #

class TestStrongRefs:

    def test_python_model_survives_gc_after_compile(self):
        """A Python-subclassed model outlives gc.collect() while its Vertex is alive."""
        def build():
            xs = _KeepAliveCrossSection()
            v = Vertex(siren.particles.NuMu, xs, distributions=[])
            proc = v.compile(is_primary=True)
            return v, proc

        before = _KeepAliveCrossSection.alive_count
        v, proc = build()
        gc.collect()

        assert _KeepAliveCrossSection.alive_count == before + 1
        # The compiled process must still be able to reach the model: this
        # is the load-bearing claim (the local `xs` in build() is long out
        # of scope, so only the Vertex's own strong ref keeps it callable).
        recovered = proc.interactions.GetCrossSections()[0]
        assert recovered.GetPossibleSignatures()[0].primary_type == siren.particles.NuMu
        assert v.interactions[0] is recovered

    def test_vertex_retains_models_and_distributions_after_compile(self):
        """The Vertex keeps its own strong refs to models/distributions/kinematics."""
        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        dists = [siren.distributions.PrimaryMass(0)]
        mix = proposals.isotropic()

        v = Vertex(sig.primary_type, xs, distributions=dists, final_state=mix)
        v.compile(is_primary=True)
        gc.collect()

        assert v.interactions == [xs]
        assert v.distributions == dists
        assert v.final_state is mix


# ------------------------------------------------------------------ #
#  as_vertex_spec()                                                    #
# ------------------------------------------------------------------ #

class TestVertexSpec:

    def test_as_vertex_spec_carries_particle_and_expand(self):
        """as_vertex_spec() exposes particle and expand for compile_expansion."""
        from siren import expand as expand_mod

        xs = _dummy_xs()
        sig = xs.GetPossibleSignatures()[0]
        rule = expand_mod.child("Nucleon")

        v = Vertex(sig.primary_type, xs, distributions=[], expand=(rule,))
        spec = v.as_vertex_spec()

        assert spec.particle == sig.primary_type
        assert spec.expand == (rule,)
        assert spec.secondary_signatures == (tuple(sig.secondary_types),)
        assert siren.particles.Nucleon in spec.secondary_signatures[0]

"""siren.DecayModel and siren.CrossSectionModel: signatures, samplers, equality,
and the check for missing methods when the injector is built.
"""

import math

import pytest

siren = pytest.importorskip("siren")

from siren.errors import ConfigurationError


P = siren.dataclasses.ParticleType


def _template_record(signature, energy=0.05, primary_mass=0.02):
    from siren import _validation
    rec = _validation.build_template_record(
        signature, primary_mass=primary_mass, energy=energy)
    rec.secondary_masses = [0.0 for _ in signature.secondary_types]
    return rec


def _template_csdr(signature, energy=0.05, primary_mass=0.02):
    # Keep the source record alive alongside the CSDR: the CSDR holds a
    # reference to it, so the record must outlive the CSDR.
    rec = _template_record(signature, energy=energy, primary_mass=primary_mass)
    csdr = siren.dataclasses.CrossSectionDistributionRecord(rec)
    return csdr, rec


# ------------------------------------------------------------------ #
#  A minimal 2-body decay on the default (SolidAngleRest) sampler      #
# ------------------------------------------------------------------ #

class IsoDecay(siren.DecayModel):
    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def sample(self, record, random):
        self.sample_isotropic(record, random)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return 1.0 / (4.0 * math.pi)

    def density_variables(self):
        return "cost"


def test_derived_signature_and_topology():
    m = IsoDecay()
    sigs = m.GetPossibleSignatures()
    assert len(sigs) == 1
    sig = sigs[0]
    assert sig.primary_type == P.N4
    assert sig.target_type == P.Decay
    assert list(sig.secondary_types) == [P.NuLight, P.Gamma]
    assert m.Topology() == siren.dataclasses.PhaseSpaceTopology.Decay2Body
    assert m.GetPossibleSignaturesFromParent(P.N4)
    assert m.GetPossibleSignaturesFromParent(P.EMinus) == []


def test_density_variables_normalized_to_list():
    assert IsoDecay().DensityVariables() == ["cost"]


class DeclaredAsAttributes(IsoDecay):
    partial_width = 2.0
    parent_width = 5.0
    density_variables = ("cos_theta", "phi")


class DeclaredAsMethods(IsoDecay):
    """The same values, computed from a parameter of the model."""

    def __init__(self, coupling):
        super().__init__()
        self.coupling = coupling

    def partial_width(self):
        return 2.0 * self.coupling**2

    def parent_width(self):
        return 5.0 * self.coupling**2

    def density_variables(self):
        return ["cos_theta", "phi"]


@pytest.mark.parametrize("model", [DeclaredAsAttributes(), DeclaredAsMethods(1.0)])
def test_a_declared_value_is_an_attribute_or_a_method(model):
    from siren import _validation
    _validation.audit_overrides([model])
    assert model.TotalDecayWidth(P.N4) == 2.0
    assert model.ParentDecayWidth(P.N4) == 5.0
    assert model.ParentDecayWidth(P.EMinus) == 0.0
    assert model.DensityVariables() == ["cos_theta", "phi"]
    # The declared parent width reaches the width accounting of the collection.
    assert siren.interactions.InteractionCollection(P.N4, [model]).ParentDecayWidth() == 5.0


def test_a_decay_model_declares_no_parent_width_by_default():
    assert IsoDecay().ParentDecayWidth(P.N4) == 0.0


def test_width_overload_pair_and_fsp():
    m = IsoDecay()
    assert m.TotalDecayWidth(P.N4) == 1.0
    assert m.TotalDecayWidth(P.EMinus) == 0.0
    assert m.TotalDecayWidthAllFinalStates(P.N4) == 1.0
    rec = _template_record(m.GetPossibleSignatures()[0])
    # FinalStateProbability = differential / total.
    assert m.FinalStateProbability(rec) == pytest.approx(1.0 / (4.0 * math.pi))


def test_isotropic_sampler_writes_secondaries():
    m = IsoDecay()
    csdr, _rec = _template_csdr(m.GetPossibleSignatures()[0])
    rng = siren.utilities.SIREN_random(1234)
    m.SampleFinalState(csdr, rng)
    secs = csdr.get_secondary_particle_records()
    assert len(secs) == 2
    # Both daughters got a nonzero four-momentum from the engine channel.
    for spr in secs:
        p = list(spr.four_momentum)
        assert any(abs(c) > 0 for c in p)


def test_recursion_canary_completes():
    """The explicit isotropic sampler samples the engine channel, never recursing back
    into SampleFinalState through PhysicalDecayProposal."""
    m = IsoDecay()
    sig = m.GetPossibleSignatures()[0]
    rng = siren.utilities.SIREN_random(7)
    for _ in range(500):
        csdr, _rec = _template_csdr(sig)
        m.SampleFinalState(csdr, rng)


# ------------------------------------------------------------------ #
#  A declared measure with no self-contained channel                  #
# ------------------------------------------------------------------ #

class LabDecayNoSampler(siren.DecayModel):
    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleLab()

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return 1.0 / (4.0 * math.pi)


def test_default_sampler_rejects_unsupported_measure():
    m = LabDecayNoSampler()
    csdr, _rec = _template_csdr(m.GetPossibleSignatures()[0])
    rng = siren.utilities.SIREN_random(3)
    with pytest.raises(ConfigurationError):
        m.SampleFinalState(csdr, rng)


class LabDecayWithSampler(siren.DecayModel):
    """A non-default measure with an explicit sample() override; the engine
    entry point SampleFinalState must reach the override."""

    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleLab()

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return 1.0 / (4.0 * math.pi)

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.sampled = False

    def sample(self, record, random):
        self.sampled = True
        secs = record.get_secondary_particle_records()
        for spr in secs:
            spr.four_momentum = [0.01, 0.0, 0.0, 0.01]
            spr.mass = 0.0


def test_sample_override_reached_through_engine_entry_point():
    m = LabDecayWithSampler()
    csdr, _rec = _template_csdr(m.GetPossibleSignatures()[0])
    rng = siren.utilities.SIREN_random(5)
    # SampleFinalState (the C++ virtual entry point) dispatches to sample().
    m.SampleFinalState(csdr, rng)
    assert m.sampled


def test_audit_accepts_overridden_sampler_for_unsupported_measure():
    from siren import _validation
    _validation.audit_overrides([LabDecayWithSampler()])


# ------------------------------------------------------------------ #
#  The keyword form of the Injector reaches sample_isotropic         #
# ------------------------------------------------------------------ #

class OverrideMassDecay(siren.DecayModel):
    """Daughter masses supplied by a SecondaryMasses override -- the route
    BSM daughters absent from the C++ mass map take (VectorPortal models);
    the sampler bridge must consult the override, not the map."""

    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def sample(self, record, random):
        self.sample_isotropic(record, random)

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        return 1.0 / (4.0 * math.pi)

    def SecondaryMasses(self, secondary_types):
        return [0.004, 0.002]


def _keyword_decay_injector(model, events=4, seed=101):
    """A keyword-form Injector (interactions only, no final-state proposal)
    around a models.py decay as the primary process. A bare vacuum detector
    suffices: decays need no material targets. Because no phase space is
    registered, GenerateEvent routes through SampleFinalStateFromModel, whose
    record arrives at SampleFinalState with unsized secondary storage."""
    return siren.injection.Injector(
        events=events,
        detector_model=siren.detector.DetectorModel(),
        seed=seed,
        primary_type=P.N4,
        primary_interactions=[model],
        primary_injection_distributions=[
            siren.distributions.PrimaryMass(0.02),
            siren.distributions.Monoenergetic(0.05),
            siren.distributions.FixedDirection(siren.math.Vector3D(0, 0, 1)),
            siren.distributions.PointSourcePositionDistribution(
                siren.math.Vector3D(0, 0, 0), 300.0),
        ],
    )


def test_keyword_form_reaches_sample_isotropic():
    """Exercises sample_isotropic through the keyword form of the
    Injector, whose SampleFinalState call arrives with unsized
    secondary storage; the sampler must size the record itself from the
    model's SecondaryMasses for the engine channel to accept it."""
    inj = _keyword_decay_injector(IsoDecay(), events=3)
    trees = list(inj.generate(on_shortfall="raise"))
    assert len(trees) == 3
    for tree in trees:
        (datum,) = list(tree.tree)
        rec = datum.record
        assert len(rec.secondary_momenta) == 2
        p_in = list(rec.primary_momentum)
        p_out = [sum(p[k] for p in rec.secondary_momenta) for k in range(4)]
        assert p_out == pytest.approx(p_in, abs=1e-9)


def test_keyword_form_uses_secondary_masses_override():
    """Daughter masses flow from the model's SecondaryMasses override through
    the sampler bridge into the finalized record (not from the mass map)."""
    inj = _keyword_decay_injector(OverrideMassDecay(), events=1)
    (tree,) = list(inj.generate(on_shortfall="raise"))
    (datum,) = list(tree.tree)
    rec = datum.record
    assert list(rec.secondary_masses) == pytest.approx([0.004, 0.002])
    for m, p in zip([0.004, 0.002], rec.secondary_momenta):
        m2 = p[0] ** 2 - p[1] ** 2 - p[2] ** 2 - p[3] ** 2
        assert m2 == pytest.approx(m * m, abs=1e-12)


def test_misspelt_hook_is_reported_when_the_model_is_checked():
    class Typo(siren.DecayModel):
        primary = "N4"
        secondaries = ("NuLight", "Gamma")
        measure = siren.Measure.SolidAngleRest()

        def partial_width(self):
            return 1.0

        def diferential_width(self, record):   # misspelt on purpose
            return 1.0

        def sample(self, record, random):
            self.sample_isotropic(record, random)

    from siren import _validation
    with pytest.raises(ConfigurationError, match="differential_width"):
        _validation.audit_overrides([Typo()])


# ------------------------------------------------------------------ #
#  Cross-section base                                                  #
# ------------------------------------------------------------------ #

class ElasticXS(siren.CrossSectionModel):
    primary = "NuMu"
    target = "PPlus"
    secondaries = ("NuMu", "PPlus")
    measure = siren.Measure.SolidAngleRest()

    def sample(self, record, random):
        raise NotImplementedError("This fixture only exercises metadata")

    def total_cross_section(self, record):
        return 1e-38

    def differential_cross_section(self, record):
        return 1e-38 / (4.0 * math.pi)

    def density_variables(self):
        return ["cost"]


def test_a_threshold_is_an_attribute_or_a_method():
    class ThresholdAsAttribute(ElasticXS):
        threshold = 0.3

    class ThresholdAsMethod(ElasticXS):
        def threshold(self):
            return 0.3

    record = _template_record(ElasticXS().GetPossibleSignatures()[0])
    assert ElasticXS().InteractionThreshold(record) == 0.0
    assert ThresholdAsAttribute().InteractionThreshold(record) == 0.3
    assert ThresholdAsMethod().InteractionThreshold(record) == 0.3
    assert ElasticXS().DensityVariables() == ["cost"]


def test_cross_section_signature_and_targets():
    m = ElasticXS()
    assert m.GetPossiblePrimaries() == [P.NuMu]
    assert m.GetPossibleTargets() == [P.PPlus]
    assert m.GetPossibleTargetsFromPrimary(P.NuMu) == [P.PPlus]
    assert m.GetPossibleTargetsFromPrimary(P.NuE) == []
    assert m.Topology() == siren.dataclasses.PhaseSpaceTopology.Scatter2to2
    sig = m.GetPossibleSignatures()[0]
    assert list(sig.secondary_types) == [P.NuMu, P.PPlus]


# ------------------------------------------------------------------ #
#  audit_overrides on a direct subclass with a misspelled method     #
# ------------------------------------------------------------------ #

class _MisspelledDecay(siren.interactions.Decay):
    """A direct pyDecay subclass that misspells DifferentialDecayWidth."""

    def __init__(self):
        siren.interactions.Decay.__init__(self)
        self._sig = siren.dataclasses.InteractionSignature()
        self._sig.primary_type = P.N4
        self._sig.target_type = P.Decay
        self._sig.secondary_types = [P.NuLight, P.Gamma]

    def equal(self, other):
        return self is other

    def GetPossibleSignatures(self):
        return [self._sig]

    def GetPossibleSignaturesFromParent(self, primary_type):
        return [self._sig]

    def TotalDecayWidth(self, arg):
        return 1.0

    def TotalDecayWidthAllFinalStates(self, arg):
        return 1.0

    # DifferentialDecayWidth intentionally MISSING (the silent pure-virtual case)

    def FinalStateProbability(self, record):
        return 1.0

    def DensityVariables(self):
        return ["cost"]

    def SampleFinalState(self, csdr, random):
        pass


def test_audit_overrides_catches_misspelled_method():
    from siren import _validation
    with pytest.raises(ConfigurationError):
        _validation.audit_overrides([_MisspelledDecay()])


def test_audit_overrides_passes_complete_model():
    from siren import _validation
    _validation.audit_overrides([IsoDecay()])
    _validation.audit_overrides([ElasticXS()])


def test_audit_flags_default_sampler_without_channel():
    from siren import _validation
    with pytest.raises(ConfigurationError):
        _validation.audit_overrides([LabDecayNoSampler()])


class _MissingTotalWidthDecay(siren.DecayModel):
    """Never overrides partial_width(); the version of the base class only raises
    NotImplementedError when the engine actually calls it, so audit_overrides
    must catch the omission earlier, at Injector build time."""

    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def differential_width(self, record):
        return 1.0 / (4.0 * math.pi)


def test_audit_flags_decay_missing_partial_width():
    from siren import _validation
    with pytest.raises(ConfigurationError):
        _validation.audit_overrides([_MissingTotalWidthDecay()])


@pytest.mark.parametrize("base,args", [
    (siren.distributions.PrimaryMass, (0,)),
    (siren.interactions.DummyCrossSection, ()),
])
@pytest.mark.parametrize("module", [__name__, "siren.models", "siren.distributions"])
def test_empty_python_subclass_is_not_a_cpp_type(base, args, module):
    from siren import _validation

    assert not _validation.is_python_subclass(base(*args))
    # Sharing the name of a C++ class or a siren module prefix does not make it one.
    subclass = type(base.__name__, (base,), {"__module__": module})
    assert _validation.is_python_subclass(subclass(*args))


def test_cross_section_topology_follows_the_number_of_daughters():
    topology = siren.dataclasses.PhaseSpaceTopology
    for daughters, expected in ((("NuMu", "PPlus"), topology.Scatter2to2),
                                (("NuMu", "PPlus", "Gamma"), topology.Scatter2to3),
                                (("NuMu", "PPlus", "Gamma", "Gamma"), topology.Unspecified)):
        model = type("Scatter", (ElasticXS,), {"secondaries": daughters})()
        assert model.Topology() == expected


def test_a_cross_section_without_target_is_refused_before_use():
    from siren import _validation
    model = ElasticXS()
    model.target = None
    with pytest.raises(siren.errors.ConfigurationError, match="must state target"):
        _validation.audit_overrides([model])

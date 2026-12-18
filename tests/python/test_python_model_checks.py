"""Python models: measure per signature, equality as seen from C++, and the check for a missing sampler."""

import math
import types

import pytest
import siren
from siren import _validation
from siren.errors import ConfigurationError
from test_python_models import _MisspelledDecay, _template_csdr
from test_vertex_spec import _KeepAliveCrossSection


@pytest.mark.parametrize("base", [
    siren.DecayModel, siren.CrossSectionModel,
])
@pytest.mark.parametrize("measure", [
    siren.Measure.Recursive2Body(2, 0, 1),
    siren.Measure.DalitzPair(1, 2, 0),
])
def test_selected_signature_preserves_declared_measure(base, measure):
    class Model(base):
        primary = "N4"
        target = "PPlus"
        secondaries = ("NuLight", "EMinus", "EPlus")

    model = Model()
    model.measure = measure
    signature = model.GetPossibleSignatures()[0]
    assert model.DensityVariables() == []
    assert model.MeasureForSignature(signature) == measure
    assert model.TopologyForSignature(signature) == model.Topology()
    # Unrelated signatures must not inherit this model's coordinate convention.
    signature.primary_type = siren.dataclasses.Particle.ParticleType.Gamma
    assert model.MeasureForSignature(signature) == siren.Measure.Unspecified()
    assert model.TopologyForSignature(signature) == siren.dataclasses.PhaseSpaceTopology.Unspecified


@pytest.mark.parametrize("base", [
    siren.DecayModel, siren.CrossSectionModel,
])
def test_advertised_additional_signatures_keep_declared_measure(base):
    # A subclass may advertise more channels than the convenience attributes
    # build; each keeps the declared measure and its own final-state arity.
    P = siren.dataclasses.Particle.ParticleType
    is_decay = issubclass(base, siren.interactions.Decay)

    class Model(base):
        primary = "N4"
        target = "PPlus"
        secondaries = ("NuLight", "EMinus", "EPlus")
        measure = siren.Measure.Recursive2Body(2, 0, 1)

        def GetPossibleSignatures(self):
            first = self._signature()
            second = siren.dataclasses.InteractionSignature()
            second.primary_type = first.primary_type
            second.target_type = first.target_type
            if is_decay:
                second.secondary_types = [P.NuLight, P.Gamma]
            else:
                second.target_type = P.Neutron
                second.secondary_types = list(first.secondary_types)
            return [first, second]

    model = Model()
    first, second = model.GetPossibleSignatures()
    assert second != first
    for signature in (first, second):
        assert model.MeasureForSignature(signature) == model.measure
    assert model.TopologyForSignature(first) == model.Topology()
    if is_decay:
        assert model.TopologyForSignature(second) == siren.dataclasses.PhaseSpaceTopology.Decay2Body
    else:
        assert model.TopologyForSignature(second) == siren.dataclasses.PhaseSpaceTopology.Scatter2to3
    second.primary_type = P.Gamma
    assert model.MeasureForSignature(second) == siren.Measure.Unspecified()
    assert model.TopologyForSignature(second) == siren.dataclasses.PhaseSpaceTopology.Unspecified


@pytest.mark.parametrize("base,root", [
    (siren.DecayModel, siren.interactions.Decay),
    (siren.CrossSectionModel, siren.interactions.CrossSection),
])
def test_equality_by_value_and_explicit_overrides_through_cpp(base, root):
    # The default compares the class and the instance attributes.
    a, b = base(), base()
    assert a.equal(b) and root.__eq__(a, b)
    a.mass = 0.1
    b.mass = 0.2
    assert not a.equal(b) and not root.__eq__(a, b)

    class Other(base):
        pass
    assert not base().equal(Other())

    class ByValue(base):
        def equal(self, other):
            return isinstance(other, ByValue) and self.value == other.value

    a, b = ByValue(), ByValue()
    a.value = b.value = 7
    assert root.__eq__(a, b)
    b.value = 8
    assert not root.__eq__(a, b)


def test_direct_decay_without_equal_is_rejected():
    methods = {name: value for name, value in vars(_MisspelledDecay).items()
               if name != "equal" and (not name.startswith("__") or name == "__init__")}
    methods["DifferentialDecayWidth"] = lambda self, record: 1.0
    RawDecay = type("RawDecay", (siren.interactions.Decay,), methods)
    with pytest.raises(ConfigurationError, match="required method 'equal'"):
        _validation.audit_overrides([RawDecay()])


@pytest.mark.parametrize("skew", [0.0, 0.8])
@pytest.mark.parametrize("base", [siren.DecayModel, siren.CrossSectionModel])
def test_a_measure_does_not_supply_a_sampler(base, skew):
    class MissingSampler(base):
        primary = "N4"
        target = "PPlus"
        secondaries = ("NuLight", "Gamma")
        measure = siren.Measure.SolidAngleRest()

        def partial_width(self):
            return 1.0

        def differential_width(self, record):
            return (1 + skew) / (4 * math.pi)

        def total_cross_section(self, record):
            return 1.0

        def differential_cross_section(self, record):
            return (1 + skew) / (4 * math.pi)

    model = MissingSampler()
    record, source = _template_csdr(model.GetPossibleSignatures()[0])
    expected = model.FinalStateProbability(source)
    with pytest.raises(ConfigurationError, match="implement sample"):
        _validation.audit_overrides([model])
    with pytest.raises(ConfigurationError, match="implement sample"):
        model.SampleFinalState(record, siren.utilities.SIREN_random(0))
    assert model.FinalStateProbability(source) == expected


def test_sample_final_state_override_is_accepted():
    class CppNameSampler(siren.DecayModel):
        primary = "N4"
        secondaries = ("NuLight", "Gamma")
        measure = siren.Measure.SolidAngleRest()

        def partial_width(self):
            return 1.0

        def differential_width(self, record):
            return 1.0 / (4 * math.pi)

        def SampleFinalState(self, record, random):
            self.sample_isotropic(record, random)

    model = CppNameSampler()
    _validation.audit_overrides([model])
    record, source = _template_csdr(model.GetPossibleSignatures()[0])
    model.SampleFinalState(record, siren.utilities.SIREN_random(0))
    record.finalize(source)
    assert source.secondary_momenta[0][0] > 0


def test_direct_cross_section_without_equal_is_rejected():
    methods = {name: value for name, value in vars(_KeepAliveCrossSection).items()
               if name != "equal" and not name.startswith("__")}
    RawXS = type("RawXS", (siren.interactions.CrossSection,), methods)
    with pytest.raises(ConfigurationError, match="required method 'equal'"):
        _validation.audit_overrides([RawXS()])


@pytest.mark.parametrize('cpp_base', [
    siren.interactions.DarkNewsDecay, siren.interactions.DarkNewsCrossSection,
])
def test_darknews_default_equality_is_symmetric_from_python_and_cpp(cpp_base):
    class Subclass(cpp_base):
        pass

    objects = [cpp_base(), cpp_base(), Subclass(), Subclass()]
    for left in objects:
        for right in objects:
            assert (left == right) == (left is right)
            assert cpp_base.__eq__(left, right) == (left is right)
            assert left.equal(right) == (left is right)
    # An equal() defined in Python must be used by the C++ comparison.
    class ByValue(Subclass):
        def equal(self, other):
            return isinstance(other, ByValue) and self.value == other.value

    left, right = ByValue(), ByValue()
    left.value = right.value = 7
    assert cpp_base.__eq__(left, right) and cpp_base.__eq__(right, left)
    right.value = 8
    assert not cpp_base.__eq__(left, right)


@pytest.mark.parametrize('base', [
    siren.DecayModel, siren.CrossSectionModel,
])
@pytest.mark.parametrize('entry', ['default', 'class', 'bound', 'lambda', 'cpp_name', 'noncallable'])
def test_sampler_audit_matches_runtime_method_resolution(base, entry):
    class Model(base):
        primary = 'N4'
        target = 'PPlus'
        secondaries = ('NuLight', 'Gamma')
        measure = siren.Measure.SolidAngleRest()

        def partial_width(self):
            return 1.0

        def differential_width(self, record):
            return 1 / (4*math.pi)

        def total_cross_section(self, record):
            return 1.0

        def differential_cross_section(self, record):
            return 1 / (4*math.pi)

    def sample(self, record, random):
        if isinstance(self, siren.interactions.Decay):
            self.sample_isotropic(record, random)
        else:
            for i, secondary in enumerate(record.get_secondary_particle_records()):
                secondary.mass = 0.0
                secondary.four_momentum = [0.01, 0, 0, 0.01 if i == 0 else -0.01]

    if entry == 'class':
        Model = type('ClassSampler', (Model,), {'sample': sample})
    model = Model()
    if entry == 'bound':
        model.sample = (model.sample_isotropic if isinstance(model, siren.interactions.Decay)
                        else types.MethodType(sample, model))
    elif entry == 'lambda':
        model.sample = lambda record, random: sample(model, record, random)
    elif entry == 'cpp_name':
        model.SampleFinalState = types.MethodType(sample, model)
    elif entry == 'noncallable':
        model.sample = None

    if entry in ('default', 'noncallable'):
        with pytest.raises(ConfigurationError, match='implement sample'):
            _validation.audit_overrides([model])
        return
    _validation.audit_overrides([model])
    record, source = _template_csdr(model.GetPossibleSignatures()[0])
    root = (siren.interactions.Decay if isinstance(model, siren.interactions.Decay)
            else siren.interactions.CrossSection)
    root.SampleFinalState(model, record, siren.utilities.SIREN_random(0))
    record.finalize(source)
    assert all(momentum[0] > 0 for momentum in source.secondary_momenta)


@pytest.mark.parametrize('masses,message', [
    ([0.0], 'returned 1 masses for 2 secondary types'),
    ([0.0, object()], 'must return numeric masses'),
])
def test_isotropic_mass_errors_name_the_model_and_hook(masses, message):
    class InvalidMasses(siren.DecayModel):
        primary = 'N4'
        secondaries = ('NuLight', 'Gamma')
        measure = siren.Measure.SolidAngleRest()

        def SecondaryMasses(self, types):
            return masses

    model = InvalidMasses()
    _, source = _template_csdr(model.GetPossibleSignatures()[0])
    source.secondary_masses = []
    record = siren.dataclasses.CrossSectionDistributionRecord(source)
    with pytest.raises(ConfigurationError, match='InvalidMasses.SecondaryMasses.*' + message):
        model.sample_isotropic(record, siren.utilities.SIREN_random(0))


def test_isotropic_mass_hook_retains_float_conversion():
    class ConvertibleMasses(siren.DecayModel):
        primary = 'N4'
        secondaries = ('NuLight', 'Gamma')
        measure = siren.Measure.SolidAngleRest()

        def SecondaryMasses(self, types):
            return ['0.003', '0.004']

    model = ConvertibleMasses()
    _, source = _template_csdr(model.GetPossibleSignatures()[0])
    source.secondary_masses = []
    record = siren.dataclasses.CrossSectionDistributionRecord(source)
    model.sample_isotropic(record, siren.utilities.SIREN_random(0))
    record.finalize(source)
    assert list(source.secondary_masses) == [0.003, 0.004]


class _Complete(siren.DecayModel):
    primary = "N4"
    secondaries = ("NuMu", "Gamma")
    measure = siren.Measure.SolidAngleRest()

    def partial_width(self):
        return 1e-16

    def differential_width(self, record):
        return 1e-16 / (4 * math.pi)

    def sample(self, record, random):
        self.sample_isotropic(record, random)


@pytest.mark.parametrize("old,new", [("parent", "primary"), ("daughters", "secondaries"),
                                     ("finals", "secondaries")])
def test_an_old_attribute_name_is_refused(old, new):
    model = _Complete()
    setattr(model, old, "N4")
    with pytest.raises(TypeError, match="%s is now %s" % (old, new)):
        _validation.audit_overrides([model])
    # The other routes run the same check: the Weighter and the closure test.
    with pytest.raises(TypeError, match="is now"):
        siren.closure.check_closure(model, siren.dataclasses.InteractionRecord())


@pytest.mark.parametrize("attribute", ["primary", "secondaries"])
def test_an_empty_primary_or_secondaries_is_refused(attribute):
    model = _Complete()
    setattr(model, attribute, None if attribute == "primary" else ())
    with pytest.raises(TypeError, match="must state primary and secondaries"):
        _validation.audit_overrides([model])

"""Whole-event physical factors and final Python weight validation."""

import copy
from fractions import Fraction
import math
import pickle

import numpy as np
import pytest

import siren
from siren import distributions as d, injection
from siren.errors import NotSerializableError, WeightCalculationError
from test_weighter_inheritance import _injector
from test_vertex_spec import _KeepAliveCrossSection


def _kinematic_factor(tree):
    first, last = tree.tree[0].record, tree.tree[-1].record
    return 1.0 + first.primary_momentum[0] / (1.0 + last.primary_momentum[0])


class _Factor:
    def __init__(self, value):
        self.value = value
        self.calls = []

    def __call__(self, tree):
        self.calls.append(tree)
        return self.value


class _SubclassWeighter(injection.Weighter):
    """A subclass that keeps attributes of its own."""


@pytest.fixture
def cascade():
    inj = _injector()
    trees = list(inj.generate(on_failure="raise", on_shortfall="raise"))
    assert all(len(tree.tree) == 2 for tree in trees)
    return inj, trees


@pytest.mark.parametrize("factor", [0.0, 1.0, 1.75])
def test_scalar_and_batch_physical_factor(cascade, factor):
    inj, trees = cascade
    base = injection.Weighter(inj).weight_all(trees)
    calls = _Factor(factor)
    weighted = injection.Weighter(inj, event_factor=calls)
    np.testing.assert_array_equal([weighted(t) for t in trees], base * factor)
    np.testing.assert_array_equal(weighted.weight_all(trees), base * factor)
    assert len(calls.calls) == 2 * len(trees)


@pytest.mark.parametrize("factor", [-1.0, float("nan"), float("inf")])
def test_invalid_factor_is_not_hidden_by_zero_physical_weight(cascade, factor):
    inj, trees = cascade
    weighted = injection.Weighter(
        inj, primary_physical_distributions=[d.NormalizationConstant(0)],
        event_factor=lambda tree: factor,
    )
    with pytest.raises(WeightCalculationError, match="event factor"):
        weighted(trees[0])






def test_a_list_of_factors_multiplies_the_weight_by_each(cascade):
    inj, trees = cascade
    base = injection.Weighter(inj).weight_all(trees)
    first, second = _Factor(2.0), _Factor(0.75)
    weighted = injection.Weighter(inj, event_factor=[first, second])
    np.testing.assert_array_equal(weighted.weight_all(trees), base * 1.5)
    assert weighted.event_factor == [first, second]
    assert len(first.calls) == len(second.calls) == len(trees)


@pytest.mark.parametrize("value", [2.0, {}, [lambda tree: 1.0, 2.0]])
def test_factor_configuration_requires_callables(value):
    inj = _injector(chain=False)
    with pytest.raises(TypeError, match="event_factor"):
        injection.Weighter(inj, event_factor=value)
    w = injection.Weighter(inj, event_factor=_kinematic_factor)
    with pytest.raises(TypeError, match="event_factor"):
        w.event_factor = value
    assert w.event_factor is _kinematic_factor














@pytest.mark.parametrize("value", [-1.0, float("nan"), float("inf"), -float("inf"), [1.0],
                                   pytest.param(Fraction(-1, 10**400), id="negative-underflow")])
def test_batch_validates_subclass_results_and_identifies_event(cascade, value):
    _, trees = cascade

    class CustomWeighter(injection.Weighter):
        def __init__(self):
            super().__init__(_injector(chain=False))
            self.calls = 0

        def __call__(self, tree):
            self.calls += 1
            return value if self.calls == 3 else 0.0

    w = CustomWeighter()
    with pytest.raises(WeightCalculationError, match="Event 2") as exc:
        w.weight_all(iter(trees))
    assert exc.value.event_index == 2
    assert exc.value.event is trees[2]
    assert w.calls == 3
    np.testing.assert_array_equal(w.weight_all([]), np.array([], dtype=float))






def test_a_pickle_holds_a_factor_of_an_importable_module():
    # Without secondaries the injector has no stopping function, which the
    # pickle of a weighter cannot hold.
    inj = _injector(chain=False)
    trees = list(inj.generate(on_shortfall="raise"))
    w = injection.Weighter(inj, event_factor=[_kinematic_factor, _Factor(2.0)])
    restored = pickle.loads(pickle.dumps(w))
    assert restored.event_factor[0] is _kinematic_factor
    assert restored.event_factor[1].value == 2.0
    np.testing.assert_allclose(restored.weight_all(trees), w.weight_all(trees), rtol=1e-12)


def test_a_pickle_cannot_hold_a_lambda_factor():
    w = injection.Weighter(_injector(chain=False), event_factor=lambda tree: 1.0)
    with pytest.raises(NotSerializableError, match="event_factor"):
        pickle.dumps(w)


@pytest.mark.parametrize("offender", ["expansion", "primary_interaction", "primary_distribution",
                                      "secondary_interaction", "secondary_distribution"])
def test_the_pickle_checks_lazy_injector_state_after_compilation(offender):
    class PythonMass(d.PrimaryMass):
        pass

    class PythonPosition(d.SecondaryPhysicalVertexDistribution):
        pass

    chain = offender == "expansion" or offender.startswith("secondary")
    inj = _injector(chain=chain)
    if offender == "expansion":
        # expand rules can be stored with a weighter. A stopping function cannot.
        expected = "stopping_condition function"
    else:
        vertex = inj.secondaries[0] if chain else inj.primary
        if offender.endswith("interaction"):
            vertex.interactions = [_KeepAliveCrossSection()]
            expected = "interaction.*Python subclass"
        else:
            vertex.distributions[0] = PythonPosition() if chain else PythonMass(0)
            expected = "distribution.*Python subclass"

    w = injection.Weighter(
        injectors=[inj], detector_model=inj.detector_model,
        primary_type=siren.particles.NuMu,
        primary_interactions=[siren.interactions.DummyCrossSection()],
        secondary_interactions={siren.particles.NuMu: [siren.interactions.DummyCrossSection()]}
        if chain else {})
    with pytest.raises(NotSerializableError, match=expected):
        pickle.dumps(w)


@pytest.mark.parametrize("factor", [_kinematic_factor, lambda tree: 1.0, _Factor(2.0)])
def test_shallow_copy_preserves_factor_weights_and_subclass_state(cascade, tmp_path, factor):
    inj, trees = cascade
    w = _SubclassWeighter(inj, event_factor=factor)
    w.marker = {"owner": w, "values": [1]}
    w.alias = w.marker["values"]
    expected = w.weight_all(trees)
    clone = copy.copy(w)

    assert type(clone) is type(w) and clone is not w
    assert clone.alias is clone.marker["values"]
    assert clone.engine is w.engine
    assert clone.marker is w.marker
    assert clone.event_factor is w.event_factor
    np.testing.assert_allclose(clone.weight_all(trees), expected, rtol=1e-12, atol=0)
    clone.event_factor = _Factor(0.0)
    np.testing.assert_array_equal(clone.weight_all(trees), np.zeros(len(trees)))
    np.testing.assert_allclose(w.weight_all(trees), expected, rtol=1e-12, atol=0)


@pytest.mark.parametrize("kind", ["function", "lambda", "instance"])
def test_deepcopy_preserves_callback_and_python_subclass_state(kind):
    # A deep copy goes through the pickle, which holds neither a stopping
    # function nor a lambda factor.
    inj = _injector(chain=False)
    trees = list(inj.generate(on_shortfall="raise"))
    factor = {"function": _kinematic_factor, "lambda": lambda tree: 1.0,
              "instance": _Factor(2.0)}[kind]
    w = _SubclassWeighter(inj, event_factor=factor)
    w.marker = {"owner": w, "values": [1]}
    w.alias = w.marker["values"]
    if kind == "lambda":
        with pytest.raises(NotSerializableError, match="event_factor"):
            copy.deepcopy(w)
        return
    clone = copy.deepcopy(w)

    assert type(clone) is type(w) and clone is not w
    assert clone.engine is not w.engine
    np.testing.assert_allclose(clone.weight_all(trees), w.weight_all(trees), rtol=1e-12)
    assert clone.marker is not w.marker
    assert clone.marker["owner"] is clone
    assert clone.alias is clone.marker["values"]
    clone.alias.append(2)
    assert w.alias == [1]
    assert clone.event_factor(trees[0]) == factor(trees[0])
    if kind == "instance":
        assert clone.event_factor is not factor
        clone.event_factor.value = 0.0
        assert factor.value == 2.0
    else:
        assert clone.event_factor is factor


def test_pickle_without_factor_and_pre_factor_state_remain_supported():
    restored = pickle.loads(pickle.dumps(injection.Weighter(_injector(chain=False))))
    assert restored.event_factor is None
    del restored.__dict__["_Weighter__event_factor"]
    restored = pickle.loads(pickle.dumps(restored))
    assert restored.event_factor is None


def test_pickle_preserves_the_attributes_of_a_subclass():
    w = _SubclassWeighter(_injector(chain=False))
    w.marker = "subclass state"
    restored = pickle.loads(pickle.dumps(w))
    assert restored.marker == w.marker and restored.event_factor is None

"""siren.expand rules and the check that every secondary Vertex can be reached."""

import pytest
import pickle

siren = pytest.importorskip("siren")

from siren import dataclasses as dc
from siren.expand import child, depth_below, compile_expansion, VertexSpec
from siren._validation import validate_expansion_wiring
from siren.errors import ConfigurationError

PT = dc.ParticleType


def _make_record(primary_type, secondary_types):
    rec = dc.InteractionRecord()
    rec.signature.primary_type = primary_type
    rec.signature.target_type = PT.Decay
    rec.signature.secondary_types = list(secondary_types)
    rec.secondary_masses = [0.0 for _ in secondary_types]
    rec.secondary_momenta = [[0, 0, 0, 0] for _ in secondary_types]
    rec.secondary_helicities = [0 for _ in secondary_types]
    return rec


def _tree_with_root(primary_type, secondary_types):
    """Build a real InteractionTree with one root datum via add_entry."""
    tree = dc.InteractionTree()
    rec = _make_record(primary_type, secondary_types)
    parent = tree.add_entry(rec, None)
    return tree, parent


def test_listed_daughter_expands_unlisted_terminates():
    """A daughter named in expand continues; an unlisted daughter prunes."""
    tree, parent = _tree_with_root(PT.N4, [PT.NuLight, PT.Gamma])
    vertices = [
        VertexSpec(particle=PT.N4, expand=(child("NuLight"),)),
    ]
    stopping_condition = compile_expansion(vertices)

    assert stopping_condition(tree, parent, 0) is False
    assert stopping_condition(tree, parent, 1) is True
    assert isinstance(stopping_condition, siren.injection.SecondaryExpansion)
    restored = pickle.loads(pickle.dumps(stopping_condition))
    assert restored(tree, parent, 0) is False
    assert restored(tree, parent, 1) is True


def test_child_index_restricts_match():
    """child(index=0) expands only the secondary at position 0."""
    tree, parent = _tree_with_root(PT.NuLight, [PT.NuLight, PT.NuLight])
    vertices = [
        VertexSpec(
            particle=PT.NuLight,
            expand=(child("NuLight", index=0),),
        ),
    ]
    stopping_condition = compile_expansion(vertices)

    assert stopping_condition(tree, parent, 0) is False
    assert stopping_condition(tree, parent, 1) is True


def test_depth_below_expands_while_shallow():
    """depth_below(n) expands while parent depth < n, prunes at depth >= n."""
    tree, shallow_parent = _tree_with_root(PT.N4, [PT.NuLight])
    assert shallow_parent.depth(tree) == 0

    grandchild_rec = _make_record(PT.NuLight, [PT.NuLight])
    deep_parent = tree.add_entry(grandchild_rec, shallow_parent)
    assert deep_parent.depth(tree) == 1

    vertices = [
        VertexSpec(particle=PT.N4, expand=(depth_below(1),)),
        VertexSpec(particle=PT.NuLight, expand=(depth_below(1),)),
    ]
    stopping_condition = compile_expansion(vertices)

    assert stopping_condition(tree, shallow_parent, 0) is False
    assert stopping_condition(tree, deep_parent, 0) is True


def test_stopping_condition_can_end_a_matched_child():
    """With expand, a stopping condition still ends a daughter that a rule continues."""
    from siren.expand import ExpansionWithStoppingCondition
    tree, parent = _tree_with_root(PT.N4, [PT.NuLight])
    vertices = [VertexSpec(particle=PT.N4, expand=(child("NuLight"),))]
    rules = compile_expansion(vertices)
    assert rules(tree, parent, 0) is False
    combined = ExpansionWithStoppingCondition(rules, lambda tree, parent, i: True)
    assert combined(tree, parent, 0) is True
    combined = ExpansionWithStoppingCondition(rules, lambda tree, parent, i: False)
    assert combined(tree, parent, 0) is False


def test_unregistered_parent_type_prunes():
    """A parent whose primary_type has no registered vertex always prunes."""
    tree, parent = _tree_with_root(PT.MuMinus, [PT.NuLight])
    vertices = [
        VertexSpec(particle=PT.N4, expand=(child("NuLight"),)),
    ]
    stopping_condition = compile_expansion(vertices)

    assert stopping_condition(tree, parent, 0) is True


def test_wiring_error_unregistered_child_target():
    """expand names a particle with no registered Vertex -> ConfigurationError."""
    vertices = [
        VertexSpec(particle=PT.N4, expand=(child("NuLight"),)),
    ]
    with pytest.raises(ConfigurationError):
        validate_expansion_wiring(vertices)


def test_wiring_error_unreachable_vertex():
    """A registered Vertex named by no expand list -> ConfigurationError."""
    vertices = [
        VertexSpec(particle=PT.N4, expand=()),
        VertexSpec(particle=PT.NuLight, expand=()),
    ]
    with pytest.raises(ConfigurationError):
        validate_expansion_wiring(vertices)


def test_empty_expansion_terminates_daughters():
    vertices = [
        VertexSpec(
            particle=PT.N4,
            expand=(),
            secondary_types=[PT.NuLight, PT.Gamma],
        ),
    ]
    validate_expansion_wiring(vertices)
    tree, parent = _tree_with_root(PT.N4, [PT.NuLight, PT.Gamma])
    stop = compile_expansion(vertices)
    assert all(stop(tree, parent, i) for i in range(2))


@pytest.mark.parametrize('rule', [child('unknown'), depth_below(2.5), depth_below(float('inf')),
    depth_below(2**40), depth_below(float('nan')), depth_below(-1), child('EMinus', 2**1000),
    child('EMinus', 0.5), child('EMinus', float('inf'))])
def test_archivable_rules_match_the_python_callback(rule):
    tree, parent = _tree_with_root(PT.N4, [PT.EMinus, PT.unknown])
    archivable = compile_expansion([VertexSpec(PT.N4, (rule,))])
    callback = compile_expansion([VertexSpec(PT.N4, (rule,), lambda *args: True)])
    assert archivable == pickle.loads(pickle.dumps(archivable))
    for depth in range(5):
        assert [archivable(tree, parent, i) for i in range(2)] == [callback(tree, parent, i) for i in range(2)]
        parent = tree.add_entry(_make_record(PT.N4, [PT.EMinus, PT.unknown]), parent)

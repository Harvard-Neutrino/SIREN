"""A stopping condition set on the C++ injector, and what files and pickles keep of it."""
import pickle
import pytest
import siren
from test_injector_api import _chain_injector, _depth_ge_1

def _rules():
    pt = siren.particles.NuMu
    Rule = siren.injection.SecondaryExpansion.Rule
    return siren.injection.SecondaryExpansion([Rule(pt, child=pt, max_parent_depth=1)])


def test_none_resets_built_injector_to_primary_only():
    inj = _chain_injector()
    assert all(len(t.tree) == 2 for t in list(inj.generate(on_shortfall="raise")))
    inj.engine.SetStoppingCondition(None)
    assert inj.stopping_condition is None
    inj.reset(events=3)
    assert [len(t.tree) for t in inj.generate(on_shortfall="raise")] == [1, 1, 1]


def test_expansion_rules_discard_previous_callback_and_injector_tracks_clear():
    inj = _chain_injector()
    inj._build()
    calls = []
    inj.engine.SetStoppingCondition(lambda *args: calls.append(args) or False)
    inj.engine.SetSecondaryExpansion(_rules())
    assert inj.stopping_condition == _rules()
    assert all(len(t.tree) == 2 for t in list(inj.generate(on_shortfall="raise")))
    inj.engine.SetSecondaryExpansion(None)
    assert inj.stopping_condition is None
    inj.reset(events=3)
    assert [len(t.tree) for t in inj.generate(on_shortfall="raise")] == [1, 1, 1]
    assert not calls
    assert pickle.loads(pickle.dumps(inj)).stopping_condition is None


@pytest.mark.parametrize("archived_rules", [False, True])
def test_raw_v2_load_replaces_control_policy(tmp_path, archived_rules):
    saved = _chain_injector()
    saved._build()
    saved.engine.SetSecondaryExpansion(_rules() if archived_rules else None)
    path = str(tmp_path / "policy")
    saved.engine.SaveInjector(path)
    inj = _chain_injector()
    inj._build()
    calls = []
    inj.engine.SetStoppingCondition(lambda *args: calls.append(args) or False)
    inj.engine.LoadInjector(path)
    assert inj.stopping_condition == (_rules() if archived_rules else None)
    assert all(len(t.tree) == (2 if archived_rules else 1)
               for t in list(inj.generate(on_shortfall="raise")))
    assert not calls


def test_callback_set_on_the_cpp_injector_is_visible_and_blocks_the_pickle():
    inj = _chain_injector()
    inj._build()
    inj.engine.SetSecondaryExpansion(_rules())
    inj.engine.SetStoppingCondition(_depth_ge_1)
    assert not isinstance(inj.stopping_condition, siren.injection.SecondaryExpansion)
    with pytest.raises(siren.errors.NotSerializableError, match="stopping condition"):
        pickle.dumps(inj)
    assert all(len(t.tree) == 2 for t in list(inj.generate(on_shortfall="raise")))

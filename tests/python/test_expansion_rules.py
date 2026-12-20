"""Which daughters continue: the default, expand rules, Vertices that cannot be reached, pickles."""
import pickle

import pytest
import siren

from siren._validation import validate_expansion_wiring
from siren.expand import VertexSpec, child, depth_below
from test_injector_api import _distributions, _load_ccm_detector


def _declared_chain(*, terminal_rules, stopping_condition=None,
                    primary_rules=(depth_below(2),)):
    particle = siren.particles.NuMu
    primary = siren.Vertex(
        particle, siren.interactions.DummyCrossSection(),
        distributions=_distributions(25.0), expand=primary_rules,
    )
    secondary = siren.Vertex(
        particle, siren.interactions.DummyCrossSection(),
        distributions=[siren.distributions.SecondaryPhysicalVertexDistribution()],
        expand=terminal_rules,
    )
    return siren.injection.Injector(
        events=3, detector=_load_ccm_detector(), seed=7,
        primary=primary, secondaries=[secondary], max_attempts=8000,
        stopping_condition=stopping_condition,
    )


def _end_below_the_primary(tree, parent, i):
    """End every daughter of a secondary vertex."""
    return parent.depth(tree) >= 1


@pytest.mark.parametrize("round_trip", ["live", "pickle", "archive"])
def test_repeated_particle_uses_secondary_expansion_policy(round_trip, tmp_path):
    injector = _declared_chain(terminal_rules=(depth_below(0),))
    if round_trip == "pickle":
        injector = pickle.loads(pickle.dumps(injector))
    elif round_trip == "archive":
        path = str(tmp_path / "separate-policies")
        injector.save(path)
        injector = siren.injection.Injector.load(path)
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2, 2]


def test_stopping_condition_ends_daughters_that_expand_continues():
    injector = _declared_chain(
        terminal_rules=(depth_below(2),), stopping_condition=_end_below_the_primary)
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2, 2]


def test_empty_expansion_marks_reachable_terminal_vertex():
    injector = _declared_chain(terminal_rules=())
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2, 2]


def test_vertex_without_expand_continues_a_daughter_that_has_a_vertex():
    injector = _declared_chain(primary_rules=None, terminal_rules=())
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2, 2]


def test_default_expansion_that_never_ends_is_rejected():
    # The secondary NuMu scatters to a NuMu, which would scatter again.
    injector = _declared_chain(primary_rules=None, terminal_rules=None)
    with pytest.raises(siren.errors.ConfigurationError, match="without end"):
        injector.engine


def test_explicit_expansion_that_never_ends_is_rejected():
    # The secondary NuMu names its own daughter type.
    injector = _declared_chain(terminal_rules=(child("NuMu"),))
    with pytest.raises(siren.errors.ConfigurationError, match="without end"):
        injector.engine


def test_cycle_of_two_secondary_vertices_is_rejected():
    # The secondary NuE continues NuMu and the secondary NuMu continues NuE.
    # A Vertex without expand reaches this check with child() rules for each
    # daughter that has a Vertex, so the same check covers mixed cycles.
    from siren._validation import check_expansion_ends
    numu, nue = siren.particles.NuMu, siren.particles.NuE
    specs = [VertexSpec(particle=numu, expand=(child("NuE"),)),
             VertexSpec(particle=nue, expand=(child("NuMu"),)),
             VertexSpec(particle=numu, expand=(child("NuE"),))]
    with pytest.raises(siren.errors.ConfigurationError, match="without end"):
        check_expansion_ends(specs)
    specs[2] = VertexSpec(particle=numu, expand=(depth_below(4),))
    check_expansion_ends(specs)


def test_stopping_condition_cannot_continue_what_expand_ends():
    injector = _declared_chain(
        terminal_rules=(), stopping_condition=lambda tree, parent, i: False)
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2, 2]

    injector = _declared_chain(
        terminal_rules=(), stopping_condition=lambda tree, parent, i: True)
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [1, 1, 1]


def test_empty_expansion_on_the_primary_leaves_the_secondary_unreachable():
    injector = _declared_chain(primary_rules=(), terminal_rules=())
    with pytest.raises(siren.errors.ConfigurationError, match="unreachable"):
        injector.engine


def test_named_expansion_requires_an_advertised_daughter():
    pt = siren.particles
    vertices = [
        VertexSpec(pt.NuMu, (child(pt.N4),), [pt.NuMu, pt.Nucleon]),
        VertexSpec(pt.N4, (), [pt.NuLight, pt.Gamma]),
    ]
    with pytest.raises(siren.errors.ConfigurationError, match="daughter|produce"):
        validate_expansion_wiring(vertices)


def test_secondary_cycle_must_be_reachable_from_primary():
    pt = siren.particles
    vertices = [
        VertexSpec(pt.N4, (), [pt.NuLight, pt.Gamma]),
        VertexSpec(pt.NuLight, (child(pt.Gamma),), [pt.Gamma]),
        VertexSpec(pt.Gamma, (child(pt.NuLight),), [pt.NuLight]),
    ]
    with pytest.raises(siren.errors.ConfigurationError, match="unreachable"):
        validate_expansion_wiring(vertices)


def test_picklable_stopping_condition_with_expand_survives_injector_pickle():
    injector = _declared_chain(
        terminal_rules=(depth_below(2),), stopping_condition=_end_below_the_primary)
    restored = pickle.loads(pickle.dumps(injector))
    assert [len(tree.tree) for tree in list(restored.generate(on_shortfall="raise"))] == [2, 2, 2]


@pytest.mark.parametrize("bad", ["NuMu", object()])
def test_invalid_rule_is_rejected(bad):
    vertex = VertexSpec(siren.particles.NuMu, (bad,))
    with pytest.raises(TypeError, match="rules"):
        validate_expansion_wiring([vertex])
    with pytest.raises(TypeError, match="rules"):
        siren.expand.compile_expansion([vertex])


@pytest.mark.parametrize("rules", [
    (child(siren.particles.NuMu),),
    (depth_below(1),),
])
def test_orphaned_primary_expansion_is_rejected(rules):
    injector = _declared_chain(terminal_rules=())
    with pytest.raises(siren.errors.ConfigurationError, match="registered"):
        siren.injection.Injector(
            events=1, detector=injector.detector_model,
            primary=siren.Vertex(
                siren.particles.NuMu, siren.interactions.DummyCrossSection(),
                distributions=_distributions(25.0), expand=rules),
        ).engine


@pytest.mark.parametrize("index", [1, 100, 0.5])
def test_child_index_must_reach_the_declared_secondary(index):
    pt = siren.particles
    vertices = [
        VertexSpec(pt.N4, (child(pt.NuLight, index=index),),
                   [pt.NuLight, pt.Gamma], ((pt.NuLight, pt.Gamma),)),
        VertexSpec(pt.NuLight, (), [pt.Gamma]),
    ]
    with pytest.raises(siren.errors.ConfigurationError, match="unreachable"):
        validate_expansion_wiring(vertices)

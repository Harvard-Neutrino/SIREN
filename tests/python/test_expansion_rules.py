"""Which daughters continue: the default, expand rules, Vertices that cannot be reached, pickles."""
import pickle

import pytest
import siren

from siren.expand import VertexSpec, check_expansion, child, depth_below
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


@pytest.mark.parametrize("round_trip", ["live", "pickle", "file"])
def test_repeated_particle_uses_secondary_expansion_policy(round_trip, tmp_path):
    injector = _declared_chain(terminal_rules=(depth_below(0),))
    if round_trip == "pickle":
        injector = pickle.loads(pickle.dumps(injector))
    elif round_trip == "file":
        siren.save(tmp_path / "separate-policies.siren", injector)
        injector = siren.load(tmp_path / "separate-policies.siren")
    trees = list(injector.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2, 2]


def test_expand_rules_and_a_stopping_condition_are_not_accepted_together():
    injector = _declared_chain(
        terminal_rules=(depth_below(2),), stopping_condition=_end_below_the_primary)
    with pytest.raises(siren.errors.ConfigurationError, match="not both"):
        injector.engine


def test_a_stopping_condition_decides_alone_without_expand_rules():
    injector = _declared_chain(
        primary_rules=None, terminal_rules=None, stopping_condition=_end_below_the_primary)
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


def test_named_d_meson_is_followed_through_energy_losses_to_its_decay():
    # The energy loss of a D0 gives a D0 again; only the decay ends the chain.
    d0 = siren.particles.D0

    def vertex(distributions):
        return siren.Vertex(
            "D0",
            [siren.interactions.DMesonELoss(),
             siren.interactions.CharmMesonDecay(primary_type=d0)],
            distributions=distributions, expand=[child("D0")])

    injector = siren.Injector(
        attempts=200, seed=5, detector=siren.load_detector("IceCube"),
        primary=vertex([
            siren.distributions.PrimaryMass(1.86484),
            siren.distributions.Monoenergetic(1e6),
            siren.distributions.IsotropicDirection(),
            siren.distributions.PointSourcePositionDistribution(
                siren.math.Vector3D(0, 0, 0), 1000.0)]),
        secondaries=[vertex([siren.distributions.SecondaryPhysicalVertex()])])
    lengths = []
    for tree in injector.generate():
        ends = [d0 not in node.record.signature.secondary_types for node in tree.tree]
        assert ends == [False] * (len(ends) - 1) + [True]
        lengths.append(len(ends))
    assert len(lengths) > 100
    assert max(lengths) > 2


def test_cycle_of_two_secondary_vertices_must_be_named_on_both():
    # The secondary NuE continues NuMu and the secondary NuMu continues NuE.
    numu, nue = siren.particles.NuMu, siren.particles.NuE

    def specs(numu_rules, **numu_options):
        return [VertexSpec(numu, (child("NuE"),), ((nue,),)),
                VertexSpec(nue, (child("NuMu"),), ((numu,),)),
                VertexSpec(numu, numu_rules, ((nue,),), **numu_options)]

    with pytest.raises(siren.errors.ConfigurationError, match="without end"):
        check_expansion(specs((child("NuE"),), expand_given=False))
    check_expansion(specs((child("NuE"),)))
    check_expansion(specs((depth_below(4),)))


def test_empty_expansion_on_the_primary_leaves_the_secondary_unreachable():
    injector = _declared_chain(primary_rules=(), terminal_rules=())
    with pytest.raises(siren.errors.ConfigurationError, match="unreachable"):
        injector.engine


def test_named_expansion_requires_an_advertised_daughter():
    pt = siren.particles
    vertices = [
        VertexSpec(pt.NuMu, (child(pt.N4),), ((pt.NuMu, pt.Nucleon),)),
        VertexSpec(pt.N4, (), ((pt.NuLight, pt.Gamma),)),
    ]
    with pytest.raises(siren.errors.ConfigurationError, match="daughter|produce"):
        check_expansion(vertices)


def test_secondary_cycle_must_be_reachable_from_primary():
    pt = siren.particles
    vertices = [
        VertexSpec(pt.N4, (), ((pt.NuLight, pt.Gamma),)),
        VertexSpec(pt.NuLight, (child(pt.Gamma),), ((pt.Gamma,),)),
        VertexSpec(pt.Gamma, (child(pt.NuLight),), ((pt.NuLight,),)),
    ]
    with pytest.raises(siren.errors.ConfigurationError, match="unreachable"):
        check_expansion(vertices)


def test_a_picklable_stopping_condition_survives_the_pickle_of_the_injector():
    injector = _declared_chain(
        primary_rules=None, terminal_rules=None, stopping_condition=_end_below_the_primary)
    restored = pickle.loads(pickle.dumps(injector))
    assert [len(tree.tree) for tree in list(restored.generate(on_shortfall="raise"))] == [2, 2, 2]


@pytest.mark.parametrize("bad", ["NuMu", object()])
def test_invalid_rule_is_rejected(bad):
    vertex = VertexSpec(siren.particles.NuMu, (bad,), ())
    with pytest.raises(TypeError, match="rules"):
        check_expansion([vertex])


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


@pytest.mark.parametrize("index", [1, 100])
def test_child_index_must_reach_the_declared_secondary(index):
    pt = siren.particles
    vertices = [
        VertexSpec(pt.N4, (child(pt.NuLight, index=index),), ((pt.NuLight, pt.Gamma),)),
        VertexSpec(pt.NuLight, (), ((pt.Gamma,),)),
    ]
    with pytest.raises(siren.errors.ConfigurationError, match="unreachable"):
        check_expansion(vertices)

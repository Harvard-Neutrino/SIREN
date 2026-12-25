"""Injector and Weighter configuration: a run over several generate() calls,
arguments that exclude each other, pickles and files."""
import itertools
import pickle
from types import SimpleNamespace

import numpy as np
import pytest
import siren

from siren import distributions as d, injection as inj
from siren._validation import validate_ordering
from test_injector_api import (
    _working_injector, _forced_failure_injector, _chain_injector, _distributions,
)
from test_weighter_inheritance import _injector


def test_a_run_in_two_loops_weights_as_a_run_in_one():
    split, single = _working_injector(events=10), _working_injector(events=10)
    a = list(itertools.islice(split.generate(on_shortfall="raise"), 5))
    assert not split.progress.finished
    a += list(split.generate(on_shortfall="raise"))
    b = list(single.generate(on_shortfall="raise"))
    assert split.progress == single.progress
    np.testing.assert_array_equal(
        inj.Weighter(split).weight_all(a), inj.Weighter(single).weight_all(b))


@pytest.mark.parametrize("round_trip", ["live", "pickle", "file"])
def test_plan_and_progress_survive_a_round_trip(round_trip, tmp_path):
    generator = _working_injector(events=5)
    list(itertools.islice(generator.generate(on_shortfall="raise"), 2))
    attempts = generator.progress.attempts
    if round_trip == "pickle":
        generator = pickle.loads(pickle.dumps(generator))
    elif round_trip == "file":
        siren.save(tmp_path / "count.siren", generator)
        generator = siren.load(tmp_path / "count.siren")
    assert (generator.plan.attempts, generator.plan.events) == (None, 5)
    assert (generator.progress.attempts, generator.progress.events) == (attempts, 2)
    assert len(list(generator.generate(on_shortfall="raise"))) == 3
    assert generator.progress.finished


def test_default_limit_of_attempts_fits_the_attempt_counter():
    generator = _forced_failure_injector(events=4_294_968)
    assert generator.plan.max_attempts == 2**32 - 1


@pytest.mark.parametrize("position", [
    d.FixedTargetPositionDistribution,
    d.PrimaryPhysicalVertexDistribution,
    d.PrimaryBoundedVertexDistribution,
])
def test_transport_position_requires_mass_and_energy_before_sampling(position):
    dv = d.DistributionVariable
    source = SimpleNamespace(
        RequiredVariables=lambda: set(),
        ProvidedVariables=lambda: {dv.InitialPosition, dv.PrimaryDirection},
    )
    with pytest.raises(siren.errors.ConfigurationError, match="PrimaryEnergy|PrimaryMass"):
        validate_ordering([source, position(), d.PrimaryMass(1), d.Monoenergetic(2)])


@pytest.mark.parametrize("name", [
    "seed", "detector_model", "primary_type", "primary_interactions",
    "primary_injection_distributions", "secondary_interactions",
    "secondary_injection_distributions", "stopping_condition"])
def test_the_configuration_of_an_injector_is_read_only(name):
    generator = _chain_injector()
    with pytest.raises(AttributeError):
        setattr(generator, name, getattr(generator, name))


def test_a_failed_build_leaves_the_injector_unbuilt():
    numu = siren.particles.NuMu
    # The primary lacks its energy, direction and position. Its expand rule
    # is compiled before that is found.
    primary = siren.Vertex(numu, siren.interactions.DummyCrossSection(),
                           distributions=[d.PrimaryMass(0)],
                           expand=[siren.expand.depth_below(1)])
    secondary = siren.Vertex(numu, siren.interactions.DummyCrossSection(),
                             distributions=[d.SecondaryPhysicalVertexDistribution()],
                             expand=[])
    generator = inj.Injector(detector=_injector(chain=False).detector_model,
                             primary=primary, secondaries=[secondary], events=2, seed=3)
    for attempt in range(2):
        with pytest.raises(siren.errors.ConfigurationError, match="PrimaryEnergy"):
            generator.engine
        assert generator.stopping_condition is None
    primary.distributions = _distributions(25.0)
    trees = list(generator.generate(on_shortfall="raise"))
    assert [len(tree.tree) for tree in trees] == [2, 2]
    assert isinstance(generator.stopping_condition, siren.injection.SecondaryExpansion)


def test_vertex_injector_rejects_process_keywords():
    reference = _injector(chain=False)
    with pytest.raises(TypeError, match="both Vertex objects and process keywords"):
        inj.Injector(events=2, detector=reference.detector_model,
                     primary=reference.primary,
                     primary_interactions=reference.primary.interactions)


def test_weighter_rejects_unknown_arguments():
    generator = _working_injector()
    with pytest.raises(TypeError):
        inj.Weighter(generator, typo_physical=[])


@pytest.mark.parametrize("secondary", [False, True])
def test_pool_rejects_full_weighting_mode_mismatch(secondary):
    first, second = _chain_injector(), _chain_injector()
    process = (second.engine.GetSecondaryProcessMap()[siren.particles.NuMu]
               if secondary else second.engine.GetPrimaryProcess())
    process.weighting_mode = siren.injection.VertexWeightingMode.Fixed()
    with pytest.raises(siren.errors.ConfigurationError, match="mode"):
        inj.Weighter([first, second]).engine


def test_sum_of_three_proposals_keeps_the_written_coefficients():
    a, b, c = [siren.proposals.isotropic() for _ in range(3)]
    signature = siren.dataclasses.InteractionSignature()
    signature.primary_type = siren.dataclasses.ParticleType.N4
    signature.target_type = siren.dataclasses.ParticleType.Decay
    signature.secondary_types = [siren.dataclasses.ParticleType.NuLight,
                                 siren.dataclasses.ParticleType.Gamma]
    mixture = (0.2 * a + 0.3 * b + 0.5 * c)._compile(signature)
    assert list(mixture.weights) == pytest.approx([0.2, 0.3, 0.5])


def test_weighter_pickle_retains_declared_physical_target():
    generator = _injector(chain=False)
    trees = list(generator.generate(on_shortfall="raise"))
    weighter = inj.Weighter(generator)
    restored = pickle.loads(pickle.dumps(weighter))
    np.testing.assert_array_equal(restored.weight_all(trees), weighter.weight_all(trees))


@pytest.mark.parametrize("positional_list", [False, True])
def test_weighter_rejects_two_injector_arguments(positional_list):
    first, second = _working_injector(), _working_injector()
    with pytest.raises(TypeError, match="multiple values for argument 'injectors'"):
        inj.Weighter([first] if positional_list else first, injectors=[second])


def test_injector_pickle_retains_the_plan():
    generator = _forced_failure_injector(events=1, max_attempts=3)
    restored = pickle.loads(pickle.dumps(generator))
    with pytest.raises(siren.errors.InjectionShortfall) as exc:
        list(restored.generate(on_shortfall="raise"))
    assert exc.value.report.attempts == 3




def test_weighter_pickle_written_by_main_loads_with_its_user_attribute():
    from pathlib import Path
    import base64
    encoded = (Path(__file__).parent / "fixtures" /
               "weighter-pickle-from-main.b64").read_text()
    restored = pickle.loads(base64.b64decode(encoded))
    assert restored.native == "user metadata"
    assert restored.injectors is None

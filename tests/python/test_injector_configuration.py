"""Injector and Weighter configuration: counts over several generate() calls,
arguments that exclude each other, pickles and files."""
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


def test_batches_share_attempt_denominator():
    split, single = _working_injector(events=5), _working_injector(events=5)
    a = split.generate(events=5, on_shortfall="raise")
    first_attempts = split.injection_attempts
    a += split.generate(events=5, on_shortfall="raise")
    b = single.generate(events=10, on_shortfall="raise")
    assert split.injection_attempts >= first_attempts + 5
    assert split.injection_attempts == single.injection_attempts
    np.testing.assert_array_equal(
        inj.Weighter(split).weight_all(a), inj.Weighter(single).weight_all(b))


@pytest.mark.parametrize("round_trip", ["live", "pickle", "archive"])
def test_configured_count_survives_retry_budget(round_trip, tmp_path):
    generator = _working_injector(events=5)
    generator.generate(events=2, on_shortfall="raise")
    if round_trip == "pickle":
        generator = pickle.loads(pickle.dumps(generator))
    elif round_trip == "archive":
        path = str(tmp_path / "count")
        generator.save(path)
        generator = inj.Injector.load(path)
    assert generator.number_of_events == 5
    assert len(generator) == 5
    # An archive keeps the count but not whether it meant attempts or events.
    assert len(generator.generate(events=5, on_shortfall="raise")) == 5
    assert generator.injection_attempts >= 7


def test_default_retry_budget_cannot_overflow_the_attempt_counter():
    generator = _forced_failure_injector(events=1)
    with pytest.raises(siren.errors.InjectionShortfall, match="min_efficiency") as exc:
        generator.generate(events=4_294_968, on_shortfall="raise", min_efficiency=0.5)
    assert exc.value.report.attempts == 50


def test_zero_efficiency_stops_at_warmup():
    generator = _forced_failure_injector(events=100, max_attempts=1000)
    with pytest.raises(siren.errors.InjectionShortfall, match="min_efficiency") as exc:
        generator.generate(on_shortfall="raise", min_efficiency=0.5)
    assert exc.value.report.attempts == 50
    assert exc.value.report.successes == 0
    assert generator.number_of_events == 100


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
    with pytest.raises(ValueError, match="PrimaryEnergy|PrimaryMass"):
        validate_ordering([source, position(), d.PrimaryMass(1), d.Monoenergetic(2)])


@pytest.mark.parametrize("secondary", [False, True])
def test_built_injector_refuses_distribution_replacement(secondary):
    generator = _chain_injector() if secondary else _working_injector()
    generator.engine
    with pytest.raises(siren.errors.ConfigurationError, match="built|initializ"):
        if secondary:
            generator.secondary_injection_distributions = {
                siren.particles.NuMu: [d.SecondaryPhysicalVertexDistribution()]}
        else:
            generator.primary_injection_distributions = (
                generator.primary_injection_distributions)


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
    process.weighting_mode = siren.Fixed()
    with pytest.raises(siren.errors.ConfigurationError, match="mode"):
        inj.Weighter(first, second).engine


def test_sum_of_three_proposals_keeps_the_written_coefficients():
    a, b, c = [siren.proposals.isotropic() for _ in range(3)]
    mixture = (0.2 * a + 0.3 * b + 0.5 * c).validate()
    assert list(mixture.weights) == pytest.approx([0.2, 0.3, 0.5])


def _injector_with_two_proposals():
    particle = siren.particles.NuMu
    return inj.Injector(
        events=1, detector=siren.detector.DetectorModel(), seed=1,
        primary=siren.Vertex(
            particle, siren.interactions.DummyCrossSection(),
            distributions=_distributions(0.0),
            final_state=0.5 * siren.proposals.isotropic() + 0.5 * siren.proposals.isotropic()))


def test_findings_of_the_mixture_check_are_warnings(monkeypatch):
    monkeypatch.setattr(siren.injection, "ProbeMixtureDensities",
                        lambda *args: ["term 0 is zero where term 1 samples"])
    with pytest.warns(RuntimeWarning, match="term 0 is zero"):
        _injector_with_two_proposals().engine


def test_errors_of_the_mixture_check_are_not_hidden(monkeypatch):
    def fail(*args):
        raise ValueError("no solution for these masses")
    monkeypatch.setattr(siren.injection, "ProbeMixtureDensities", fail)
    with pytest.raises(ValueError, match="no solution"):
        _injector_with_two_proposals().engine


def test_weighter_pickle_retains_declared_physical_target():
    generator = _injector(chain=False)
    trees = generator.generate(events=3, on_shortfall="raise")
    weighter = inj.Weighter(generator)
    restored = pickle.loads(pickle.dumps(weighter))
    np.testing.assert_array_equal(restored.weight_all(trees), weighter.weight_all(trees))


def test_instance_load_replaces_configuration(tmp_path):
    source = _working_injector(events=7)
    source.generate(events=2, on_shortfall="raise")
    filename = str(tmp_path / "instance-load")
    source.save(filename)
    target = _working_injector(events=3)
    target.engine
    assert target.load(filename) is target
    assert target.number_of_events == 7
    assert target.injection_attempts == source.injection_attempts


def test_count_is_stable_inside_progress_callback():
    generator = _working_injector(events=5)
    observed = []
    generator.generate(events=2, progress=lambda *args: observed.append(generator.number_of_events))
    assert observed == [5, 5]


@pytest.mark.parametrize("positional_list", [False, True])
def test_weighter_rejects_two_injector_arguments(positional_list):
    first, second = _working_injector(), _working_injector()
    with pytest.raises(TypeError, match="positional.*injectors"):
        inj.Weighter([first] if positional_list else first, injectors=[second])


def test_injector_pickle_retains_retry_policy():
    generator = _forced_failure_injector(events=1, max_attempts=3)
    restored = pickle.loads(pickle.dumps(generator))
    with pytest.raises(siren.errors.InjectionShortfall) as exc:
        restored.generate(on_shortfall="raise")
    assert exc.value.report.attempts == 3


def test_injector_accepts_the_three_field_pickle_state_of_main():
    generator = _working_injector(events=3)
    state = generator.__getstate__()[:3]
    restored = inj.Injector.__new__(inj.Injector)
    restored.__setstate__(state)
    assert restored.number_of_events == 3
    with pytest.raises(TypeError, match="attempts=N.*events=N"):
        restored.generate(on_shortfall="raise")
    assert len(restored.generate(events=3, on_shortfall="raise")) == 3


def test_weighter_pickle_written_by_main_loads_with_its_user_attribute():
    from pathlib import Path
    import base64
    encoded = (Path(__file__).parent / "fixtures" /
               "weighter-pickle-from-main.b64").read_text()
    restored = pickle.loads(base64.b64decode(encoded))
    assert restored.native == "user metadata"
    assert restored.injectors is None

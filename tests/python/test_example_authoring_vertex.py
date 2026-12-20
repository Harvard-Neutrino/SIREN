"""The asymmetric-decay example runs, and its sampler follows its density."""

import importlib.util
import math
from pathlib import Path

import siren
from siren._validation import build_template_record

EXAMPLE = Path(__file__).parents[2] / "resources" / "examples" / "authoring_vertex.py"


def _example():
    spec = importlib.util.spec_from_file_location("authoring_vertex", EXAMPLE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_summed_weight_is_the_analytic_decay_probability():
    # The source holds one N4, so every event has the same weight: the sum is
    # exact up to rounding, for any number of events.
    example = _example()
    probability = example.main(events=20)
    length = example.DECAY_LENGTH
    expected = math.exp(-example.NEAR / length) * -math.expm1(-(example.FAR - example.NEAR) / length)
    assert math.isclose(probability, expected, rel_tol=2e-12)


def test_sampler_follows_the_differential_width():
    example = _example()
    model = example.AsymmetricDecay()
    record = build_template_record(
        model.GetPossibleSignatures()[0], primary_mass=example.MASS,
        energy=math.hypot(example.MASS, example.MOMENTUM))
    record.secondary_masses = [0.0, 0.0]
    report = siren.closure.check_closure(model, record, samples=20000, seed=7)
    assert report.ok, str(report)

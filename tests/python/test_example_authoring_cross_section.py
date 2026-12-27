"""The asymmetric-scattering example runs, and its sampler follows its density."""

import importlib.util
import math
from pathlib import Path

import siren
from siren.math import Vector3D

EXAMPLE = Path(__file__).parents[2] / "resources" / "examples" / "authoring_cross_section.py"


def _example():
    spec = importlib.util.spec_from_file_location("authoring_cross_section", EXAMPLE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_summed_weight_is_the_analytic_interaction_probability():
    # One neutrino source, so every event has the same weight and the sum is exact.
    example = _example()
    probability = example.main(events=20)
    protons_per_cm3 = example.hydrogen_detector().GetParticleDensity(
        siren.detector.DetectorPosition(Vector3D(0, 0, example.NEAR)),
        siren.dataclasses.ParticleType.PPlus)
    length = 1.0 / (protons_per_cm3 * example.CROSS_SECTION * 100.0)  # m
    expected = math.exp(-example.NEAR / length) * -math.expm1(-(example.FAR - example.NEAR) / length)
    assert math.isclose(probability, expected, rel_tol=1e-9)


def test_sampler_follows_the_differential_cross_section():
    example = _example()
    model = example.AsymmetricScattering()
    proton_mass = siren.particles.mass("PPlus")
    record = siren.dataclasses.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = 0.0
    record.primary_momentum = [example.ENERGY, 0, 0, example.ENERGY]
    record.target_mass = proton_mass
    record.secondary_masses = [0.0, proton_mass]
    report = siren.closure.check_closure(model, record, samples=20000, seed=7)
    assert report.ok, str(report)

"""Counters of the injector: attempts = events + failures."""
import pytest

from siren import dataclasses, detector, distributions, geometry, injection, interactions, utilities
from siren.math import Vector3D

ATTEMPT_LIMIT = 200


class Origin(distributions.VertexPositionDistribution):
    """Starts every primary at the origin; the vertex comes from another distribution."""

    def ProvidedVariables(self):
        return {distributions.DistributionVariable.InitialPosition}

    def SamplePosition(self, random, detector_model, interactions, record):
        return Vector3D(0, 0, 0), Vector3D(0, 0, 0)

    def InjectionBounds(self, detector_model, interactions, record):
        return Vector3D(0, 0, 0), Vector3D(0, 0, 0)


def isotropic_injector():
    """A 1 GeV HNL of energy 2 GeV, emitted isotropically from the origin, then decays.

    The decay vertex must lie in a sphere that covers 10% of the solid angle,
    so about 90% of the attempts fail.
    """
    parent = dataclasses.Particle.ParticleType.N4
    decay = interactions.HNLDipoleDecay(1., 1e-6, interactions.HNLDipoleDecay.ChiralNature.Dirac)
    # Radius 3 m at 5 m: the cone to the sphere has cos(theta) = 0.8.
    sphere = geometry.Sphere(geometry.Placement(Vector3D(0, 0, 5)), 3, 0)
    process = injection.PrimaryInjectionProcess()
    process.primary_type = parent
    process.interactions = interactions.InteractionCollection(parent, [decay])
    process.distributions = [
        distributions.PrimaryMass(1.), distributions.Monoenergetic(2.),
        distributions.PrimaryNeutrinoHelicityDistribution(),
        distributions.IsotropicDirection(), Origin(),
        distributions.PrimaryBoundedVertexDistribution(sphere, 20.),
    ]
    return injection._Injector(
        ATTEMPT_LIMIT, detector.DetectorModel(), process, utilities.SIREN_random(17))


def test_attempts_are_events_plus_failures():
    injector = isotropic_injector()
    trees = []
    while injector:
        trees.append(injector.GenerateEvent())

    # The loop stops at the attempt limit, whatever the number of failures.
    assert injector.Attempts() == injector.AttemptLimit() == len(trees) == ATTEMPT_LIMIT
    assert injector.Events() == sum(len(tree.tree) > 0 for tree in trees)
    assert injector.Failures() == sum(len(tree.tree) == 0 for tree in trees)
    assert injector.Attempts() == injector.Events() + injector.Failures()
    # Expected acceptance 0.1: 20 events, standard deviation 4.2.
    assert 5 <= injector.Events() <= 40

    with pytest.raises(RuntimeError, match="maximum number of injection attempts"):
        injector.GenerateEvent()


def test_reset_counters_allows_new_attempts():
    injector = isotropic_injector()
    while injector:
        injector.GenerateEvent()
    injector.ResetCounters()
    assert (injector.Attempts(), injector.Events(), injector.Failures()) == (0, 0, 0)
    assert injector.AttemptLimit() == ATTEMPT_LIMIT
    assert injector


def test_deprecated_names_return_the_same_counters():
    injector = isotropic_injector()
    for _ in range(50):
        injector.GenerateEvent()
    assert injector.InjectionAttempts() == injector.Attempts()
    assert injector.InjectedEvents() == injector.Events()
    assert injector.FailedEvents() == injector.Failures()
    assert injector.EventsToInject() == injector.AttemptLimit() == len(injector)

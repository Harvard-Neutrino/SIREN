"""The progress of a run of the C++ injector: attempts = events + failures."""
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

    # The loop stops at the planned attempts, whatever the number of failures.
    progress = injector.Progress()
    assert progress.attempts == injector.Plan().AttemptLimit() == len(trees) == ATTEMPT_LIMIT
    assert progress.events == sum(len(tree.tree) > 0 for tree in trees)
    assert progress.failures == sum(len(tree.tree) == 0 for tree in trees)
    assert progress.attempts == progress.events + progress.failures
    # Expected acceptance 0.1: 20 events, standard deviation 4.2.
    assert 5 <= progress.events <= 40

    with pytest.raises(RuntimeError, match="the run is complete"):
        injector.GenerateEvent()


def test_reset_allows_new_attempts():
    injector = isotropic_injector()
    while injector:
        injector.GenerateEvent()
    with pytest.warns(RuntimeWarning, match="neither saved nor weighted"):
        injector.Reset(injection.RunPlan.Attempts(ATTEMPT_LIMIT))
    progress = injector.Progress()
    assert (progress.attempts, progress.events, progress.failures) == (0, 0, 0)
    assert injector.Plan().AttemptLimit() == ATTEMPT_LIMIT
    assert injector.RunIndex() == 1
    assert injector


def test_names_of_main_return_the_progress():
    injector = isotropic_injector()
    for _ in range(50):
        injector.GenerateEvent()
    progress = injector.Progress()
    assert injector.InjectionAttempts() == progress.attempts
    assert injector.InjectedEvents() == progress.events
    assert injector.FailedEvents() == progress.failures
    assert injector.EventsToInject() == injector.Plan().AttemptLimit()

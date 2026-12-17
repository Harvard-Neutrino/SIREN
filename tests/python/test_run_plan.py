"""The plan of a run in the C++ injector, and the divisor of the weight.

An injector runs either a fixed number of attempts, or attempts until a number
of events exists. The weight of an event divides by the total attempts of its
run: the planned number for a plan of attempts, and the number made by a
complete plan of events. Each tree carries the run number of the injector, so
that a weighter refuses a tree of a run that was reset.
"""

import pickle
import warnings

import pytest
import siren
from siren import dataclasses as dc, distributions as dist, injection as inj
from siren import interactions as xs, utilities
from siren.math import Vector3D

P = dc.Particle.ParticleType


def make_injector(plan, seed=3):
    """An N4 of fixed energy that decays to NuMu Gamma near a point source."""
    signature = dc.InteractionSignature()
    signature.primary_type = P.N4
    signature.target_type = P.Decay
    signature.secondary_types = [P.NuMu, P.Gamma]
    model = xs.IsotropicTwoBodyDecay(signature, 1e-16, 1e-16)
    collection = xs.InteractionCollection(P.N4, [model])
    detector = siren.detector.DetectorModel()
    process = inj.PrimaryInjectionProcess(P.N4, collection)
    process.distributions = [
        dist.PrimaryMass(1.0),
        dist.Monoenergetic(2.0),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.PointSourcePositionDistribution(Vector3D(), 10.0),
    ]
    injector = inj._Injector(plan, detector, process, utilities.SIREN_random(seed))
    weighter = inj._Weighter([injector], detector, inj.PhysicalProcess(P.N4, collection))
    return injector, weighter


def test_plan_of_attempts_divides_by_the_planned_number():
    injector, weighter = make_injector(8)
    assert injector.Plan() == inj.RunPlan.Attempts(8)
    assert injector.TotalAttempts() == 8
    event = injector.GenerateEvent()
    early = weighter.EventWeight(event)
    while not injector.Finished():
        injector.GenerateEvent()
    assert weighter.EventWeight(event) == early
    assert injector.Progress().attempts == 8
    with pytest.raises(RuntimeError, match="run is complete"):
        injector.GenerateEvent()


def test_plan_of_events_is_weighted_only_when_complete():
    injector, weighter = make_injector(inj.RunPlan.Events(3, 10))
    event = injector.GenerateEvent()
    with pytest.raises(RuntimeError, match="not complete"):
        injector.TotalAttempts()
    with pytest.raises(RuntimeError, match="not complete"):
        weighter.EventWeight(event)
    while not injector.Finished():
        injector.GenerateEvent()
    assert injector.Progress().events == 3
    assert injector.TotalAttempts() == injector.Progress().attempts
    assert weighter.EventWeight(event) > 0


@pytest.mark.parametrize("events, max_attempts", [(0, 5), (5, 4)])
def test_plan_of_events_needs_a_limit_at_least_as_large(events, max_attempts):
    with pytest.raises(ValueError, match="0 < events <= max_attempts"):
        inj.RunPlan.Events(events, max_attempts)


def test_trees_carry_the_run_number():
    first, _ = make_injector(4)
    second, _ = make_injector(4)
    assert first.RunID() != 0
    assert first.RunID() != second.RunID()
    tree = first.GenerateEvent()
    assert (tree.header.run_id, tree.header.run_index) == (first.RunID(), 0)


def test_reset_starts_a_new_run_and_warns_when_the_run_is_lost():
    injector, weighter = make_injector(4)
    injector.GenerateEvent()
    with pytest.warns(RuntimeWarning, match="neither saved nor weighted"):
        injector.Reset(inj.RunPlan.Events(2, 6))
    assert injector.RunIndex() == 1
    assert injector.Plan() == inj.RunPlan.Events(2, 6)
    assert injector.Progress().attempts == 0

    # A run that was weighted is recorded, so the next reset is silent.
    trees = []
    while not injector.Finished():
        trees.append(injector.GenerateEvent())
    weighter.EventWeight(next(tree for tree in trees if len(tree.tree) > 0))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        injector.Reset(4)
        injector.Reset(4)  # no attempt was made in the run that ends


def test_weighter_refuses_a_tree_of_an_earlier_run():
    injector, weighter = make_injector(4)
    tree = injector.GenerateEvent()
    weighter.EventWeight(tree)
    injector.Reset(4)
    with pytest.raises(RuntimeError, match="comes from run 0 of injector 0"):
        weighter.EventWeight(tree)

    # A tree of another injector, or one that no injector made, is accepted.
    other, _ = make_injector(4, seed=5)
    foreign = other.GenerateEvent()
    assert weighter.EventWeight(foreign) > 0
    foreign.header.run_id = 0
    assert weighter.EventWeight(foreign) > 0


def test_saving_records_the_run(tmp_path):
    injector, _ = make_injector(inj.RunPlan.Events(2, 9))
    injector.GenerateEvent()
    path = str(tmp_path / "run.injector")
    injector.SaveInjector(path)
    assert injector.RunRecorded()
    loaded = inj._Injector(1, path, utilities.SIREN_random(1))
    copied = pickle.loads(pickle.dumps(injector))
    for restored in (loaded, copied):
        assert restored.Plan() == injector.Plan()
        assert restored.Progress().attempts == injector.Progress().attempts
        assert (restored.RunID(), restored.RunIndex()) == (injector.RunID(), injector.RunIndex())


def test_header_round_trips_through_pickle():
    injector, _ = make_injector(2)
    tree = injector.GenerateEvent()
    copied = pickle.loads(pickle.dumps(tree))
    assert copied.header.run_id == tree.header.run_id
    assert copied.header.run_index == tree.header.run_index

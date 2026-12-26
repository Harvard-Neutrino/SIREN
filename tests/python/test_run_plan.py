"""The plan of a run in the C++ injector, and the divisor of the weight."""

import copy
import math
import pickle
import statistics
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
    with pytest.warns(inj.UnfinishedRunWarning, match="as if all 8 attempts had been made"):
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


def test_saving_keeps_the_run_and_records_a_known_divisor(tmp_path):
    injector, _ = make_injector(inj.RunPlan.Events(2, 9))
    injector.GenerateEvent()
    path = str(tmp_path / "run.injector")
    injector.SaveInjector(path)
    # The divisor of a plan of events is not known before it is complete.
    assert not injector.RunRecorded()
    loaded = inj._Injector(1, path, utilities.SIREN_random(1))
    pickled = pickle.loads(pickle.dumps(injector))
    for restored in (loaded, pickled):
        assert restored.Plan() == injector.Plan()
        assert restored.Progress().attempts == injector.Progress().attempts
        assert (restored.RunID(), restored.RunIndex()) == (injector.RunID(), injector.RunIndex())
    while not injector.Finished():
        injector.GenerateEvent()
    injector.SaveInjector(path)
    assert injector.RunRecorded()


def test_saving_an_unfinished_plan_of_attempts_warns_once(tmp_path):
    injector, weighter = make_injector(4)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        injector.SaveInjector(str(tmp_path / "before.injector"))  # a configuration
    tree = injector.GenerateEvent()
    with pytest.warns(inj.UnfinishedRunWarning, match="has made 1"):
        pickle.dumps(injector)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        injector.SaveInjector(str(tmp_path / "again.injector"))
        weighter.EventWeight(tree)
    injector.Reset(4)
    injector.GenerateEvent()
    with pytest.warns(inj.UnfinishedRunWarning):
        pickle.dumps(weighter)


def test_a_copy_is_a_new_injector_and_a_load_the_same(tmp_path):
    injector, weighter = make_injector(4)
    tree = injector.GenerateEvent()
    for copied in (copy.copy(injector), copy.deepcopy(injector)):
        assert copied.RunID() != injector.RunID()
        assert copied.RunIndex() == 0
        assert copied.Plan() == injector.Plan()
        assert copied.Progress().attempts == injector.Progress().attempts
    path = str(tmp_path / "run.injector")
    with pytest.warns(inj.UnfinishedRunWarning):
        injector.SaveInjector(path)
    loaded = inj._Injector(1, path, utilities.SIREN_random(1))
    assert loaded.RunID() == injector.RunID()

    # A reset or a copy starts a separate run.
    detector = injector.GetDetectorModel()
    physical = weighter.GetPrimaryPhysicalProcess()
    loaded_weighter = inj._Weighter([loaded], detector, physical)
    assert loaded_weighter.EventWeight(tree) == weighter.EventWeight(tree)
    deep = copy.deepcopy(injector)
    deep_weighter = inj._Weighter([deep], detector, physical)
    loaded.Reset(4)
    with pytest.raises(RuntimeError, match="comes from run 0 of injector 0"):
        loaded_weighter.EventWeight(tree)
    assert deep_weighter.EventWeight(tree) == weighter.EventWeight(tree)


def test_a_copy_of_the_python_injector_is_a_new_injector():
    injector, _ = make_injector(4)
    wrapper = inj.Injector.__new__(inj.Injector)
    wrapper.__setstate__((3, None, injector.__getstate__()))
    for copied in (copy.copy(wrapper), copy.deepcopy(wrapper)):
        assert copied._Injector__injector.RunID() != injector.RunID()
        assert copied.number_of_events == 4


def test_a_plan_of_events_overestimates_the_rate_by_about_one_over_n(tmp_path):
    """A plan of n events stops at the n-th event, so n/N overestimates the
    event probability p per attempt by (1-p)/n to first order; (n-1)/(N-1)
    has no bias.
    """
    materials = tmp_path / "materials.dat"
    densities = tmp_path / "densities.dat"
    materials.write_text("NUCLEONS 1\n%d 1\n" % int(P.Nucleon))
    # The outer sphere of zero density replaces the default universe, whose
    # vacuum has targets: a ray that misses the inner sphere then fails.
    densities.write_text(
        "object sphere 0 0 0 0 0 0 100 empty NUCLEONS constant 0.0\n"
        "object sphere 0 0 0 0 0 0 1 active NUCLEONS constant 1.0\n"
        "detector 0 0 0\n"
    )
    detector = siren.detector.DetectorModel()
    detector.LoadMaterialModel(str(materials))
    detector.LoadDetectorModel(str(densities))
    # An isotropic source at distance d from a sphere of radius R hits it with
    # probability p = (1 - sqrt(1 - (R/d)^2)) / 2; here R = 1, d = 1.1, p = 0.292.
    d = 1.1
    expected_p = (1 - math.sqrt(1 - 1 / d**2)) / 2
    collection = xs.InteractionCollection(P.NuMu, [xs.DummyCrossSection()])
    process = inj.PrimaryInjectionProcess(P.NuMu, collection)
    process.distributions = [
        dist.PrimaryMass(0.0),
        dist.Monoenergetic(10.0),
        dist.IsotropicDirection(),
        dist.PointSourcePositionDistribution(Vector3D(0, 0, -d), 10.0),
    ]
    n, runs = 3, 3000
    injector = inj._Injector(inj.RunPlan.Events(n, 1000), detector, process, utilities.SIREN_random(1))
    biased, unbiased, attempts = [], [], 0
    for _ in range(runs):
        while not injector.Finished():
            injector.GenerateEvent()
        total = injector.TotalAttempts()
        assert total == injector.Progress().attempts  # failed attempts count
        attempts += total
        biased.append(n / total)
        unbiased.append((n - 1) / (total - 1))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            injector.Reset(inj.RunPlan.Events(n, 1000))
    p = n * runs / attempts
    # The number of attempts for n * runs events is negative binomial.
    assert abs(p - expected_p) < 4 * p * math.sqrt((1 - p) / (n * runs))
    error = statistics.stdev(unbiased) / math.sqrt(runs)
    assert abs(statistics.mean(unbiased) - p) < 4 * error
    assert statistics.mean(biased) / p - 1 > 0.5 * (1 - p) / n


def test_header_round_trips_through_pickle():
    injector, _ = make_injector(2)
    tree = injector.GenerateEvent()
    copied = pickle.loads(pickle.dumps(tree))
    assert copied.header.run_id == tree.header.run_id
    assert copied.header.run_index == tree.header.run_index


def test_workers_are_weighted_by_one_weighter_of_all_their_injectors():
    """The recipe of docs/weighting.md for worker processes."""
    attempts = 50
    base, weighter = make_injector(attempts)
    detector, physical = base.GetDetectorModel(), weighter.GetPrimaryPhysicalProcess()
    workers = [pickle.loads(pickle.dumps(base)) for _ in range(2)]
    trees = []
    for seed, worker in enumerate(workers):
        worker.SetRandom(utilities.SIREN_random(seed + 1))
        trees += [worker.GenerateEvent() for _ in range(attempts)]

    # The reference: one injector that makes all attempts itself.
    single, _ = make_injector(2 * attempts)
    reference_trees = [single.GenerateEvent() for _ in range(2 * attempts)]
    reference = inj._Weighter([single], detector, physical)
    expected = sum(reference.EventWeight(tree) for tree in reference_trees)

    pooled = inj._Weighter(workers, detector, physical)
    assert sum(pooled.EventWeight(tree) for tree in trees) == pytest.approx(expected, rel=1e-12)
    one = inj._Weighter([workers[0]], detector, physical)
    assert sum(one.EventWeight(tree) for tree in trees) == pytest.approx(2 * expected, rel=1e-12)


def test_copies_and_pickles_keep_the_secondary_expansion():
    from siren.expand import child, compile_expansion, VertexSpec
    injector, _ = make_injector(4)
    rules = compile_expansion([VertexSpec(particle=P.N4, expand=(child("NuLight"),), secondary_signatures=())])
    injector.SetSecondaryExpansion(rules)
    wrapper = inj.Injector.__new__(inj.Injector)
    wrapper.__setstate__((3, None, injector.__getstate__()))
    copies = [copy.copy(injector), copy.deepcopy(injector),
              copy.copy(wrapper)._Injector__injector, copy.deepcopy(wrapper)._Injector__injector]
    for copied in copies:
        assert copied.GetSecondaryExpansion() is not None
        assert not copied.HasStoppingCondition()
        assert copied.RunID() != injector.RunID()
    restored = pickle.loads(pickle.dumps(wrapper))
    assert restored._Injector__injector.RunID() == injector.RunID()
    assert restored._Injector__injector.GetSecondaryExpansion() is not None

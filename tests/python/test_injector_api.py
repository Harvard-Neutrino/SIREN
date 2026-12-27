"""The Python Injector: the plan of a run, generate(), the shortfall policy,
reset, and what save refuses.

Data-free where possible; anything needing detector data files skips cleanly.
"""

import os
import pickle
import itertools
import warnings

import pytest

import siren
from siren import dataclasses as dc
from siren import injection
from siren import interactions
from siren import distributions
from siren import detector
from siren import math as smath
from siren import utilities
from siren import _util

_NuMu = dc.Particle.ParticleType.NuMu


def _skip_unless_ccm_data():
    try:
        det_dir = _util.get_detector_model_path("CCM")
    except ValueError as e:
        pytest.skip("CCM detector model path unavailable: {}".format(e))
    missing = [p for p in (os.path.join(det_dir, "materials.dat"),
                           os.path.join(det_dir, "densities.dat"))
               if not os.path.exists(p)]
    if missing:
        pytest.skip("CCM detector data missing: " + ", ".join(missing))
    return det_dir


def _load_ccm_detector():
    dm = detector.DetectorModel()
    det_dir = _util.get_detector_model_path("CCM")
    dm.LoadMaterialModel(os.path.join(det_dir, "materials.dat"))
    dm.LoadDetectorModel(os.path.join(det_dir, "densities.dat"))
    return dm


def _distributions(max_distance):
    return [
        distributions.PrimaryMass(0),
        distributions.PowerLaw(2.0, 0.5, 5.0),
        distributions.PrimaryNeutrinoHelicityDistribution(),
        distributions.IsotropicDirection(),
        distributions.PointSourcePositionDistribution(
            smath.Vector3D(0, 0, 0), max_distance),
    ]


def _working_injector(events=5, seed=11, max_distance=25.0, max_attempts=None):
    _skip_unless_ccm_data()
    dm = _load_ccm_detector()
    inj = injection.Injector(
        detector=dm,
        primary=None,
        events=events,
        seed=seed,
        primary_type=_NuMu,
        primary_interactions=[interactions.DummyCrossSection()],
        primary_injection_distributions=_distributions(max_distance),
        max_attempts=max_attempts,
    )
    return inj


def _forced_failure_injector(events=5, seed=11, max_attempts=None):
    # A bare detector plus max_distance=0 makes every path miss its target,
    # so every attempt fails with NoTargetsOnPath -- no data files needed.
    dm = detector.DetectorModel()
    inj = injection.Injector(
        detector=dm,
        events=events,
        seed=seed,
        primary_type=_NuMu,
        primary_interactions=[interactions.DummyCrossSection()],
        primary_injection_distributions=_distributions(0.0),
        max_attempts=max_attempts,
    )
    return inj


def test_failed_vertex_build_can_be_retried_after_correction():
    dists = _distributions(0.0)
    energy = dists.pop(1)
    primary = siren.Vertex(
        _NuMu, interactions.DummyCrossSection(), distributions=dists,
        expand=(siren.expand.depth_below(1),),
    )
    secondary = siren.Vertex(
        _NuMu, interactions.DummyCrossSection(),
        distributions=[distributions.SecondaryPhysicalVertexDistribution()],
        expand=(siren.expand.depth_below(1),),
    )
    generator = injection.Injector(
        events=2, detector=detector.DetectorModel(),
        primary=primary, secondaries=[secondary], seed=11,
    )
    with pytest.raises(siren.errors.ConfigurationError, match="PrimaryEnergy"):
        generator.engine
    primary.distributions.insert(1, energy)
    assert len(generator.engine.GetSecondaryProcessMap()) == 1


def _depth_ge_1(tree, datum, i):
    """Expand one chain level. Defined at module scope so pickle can carry it
    by reference (a lambda would not survive the pickle state tuple)."""
    return datum.depth(tree) >= 1


def _chain_injector(events=20, seed=7, max_attempts=8000):
    """A NuMu -> NuMu chain (DummyCrossSection at both vertices) whose stopping
    condition expands one secondary level, mirroring the raw _build_chain in
    test_density_breakdown. Uses CCM detector data; skips cleanly without it."""
    _skip_unless_ccm_data()
    dm = _load_ccm_detector()
    return injection.Injector(
        detector=dm,
        events=events,
        seed=seed,
        primary_type=_NuMu,
        primary_interactions=[interactions.DummyCrossSection()],
        primary_injection_distributions=_distributions(25.0),
        secondary_interactions={_NuMu: [interactions.DummyCrossSection()]},
        secondary_injection_distributions={
            _NuMu: [distributions.SecondaryPhysicalVertexDistribution()]},
        stopping_condition=_depth_ge_1,
        max_attempts=max_attempts,
    )


# ------------------------------------------------------------------ #
#  generate() gives the events of the plan                            #
# ------------------------------------------------------------------ #

def test_generate_counts_successes_not_attempts():
    """A plan of N events gives exactly N non-empty trees."""
    inj = _working_injector(events=10)
    trees = list(inj.generate(on_shortfall="raise"))
    assert len(trees) == 10
    assert all(len(t.tree) > 0 for t in trees)


def test_generate_makes_no_attempt_until_a_loop_asks():
    """generate() is a generator; a second call continues the same run."""
    inj = _working_injector(events=4)
    events = inj.generate()
    assert inj.progress.attempts == 0
    next(events)
    assert inj.progress.events == 1
    rest = list(inj.generate())
    assert len(rest) == 3
    assert inj.progress.finished


# ------------------------------------------------------------------ #
#  on_shortfall triple                                                #
# ------------------------------------------------------------------ #

def test_on_shortfall_raise():
    """A shortfall with on_shortfall='raise' raises InjectionShortfall."""
    inj = _forced_failure_injector(events=3, max_attempts=20)
    with pytest.raises(siren.errors.InjectionShortfall) as exc:
        list(inj.generate(on_shortfall="raise"))
    assert exc.value.report is not None
    assert exc.value.report.successes == 0
    assert inj.progress.finished


def test_on_shortfall_warn():
    """A shortfall with on_shortfall='warn' warns when the loop ends."""
    inj = _forced_failure_injector(events=3, max_attempts=20)
    with pytest.warns(siren.errors.InjectionShortfallWarning) as record:
        trees = list(inj.generate(on_shortfall="warn"))
    assert len(trees) == 0
    assert record[0].message.report.attempts == 20


def test_a_partial_shortfall_warns_after_the_last_event():
    """2 of 3 events in 4 attempts: both events arrive, then the warning."""
    inj = _chain_injector(events=3, max_attempts=4, seed=4)
    loop = inj.generate()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        events = [next(loop), next(loop)]
    with pytest.warns(siren.errors.InjectionShortfallWarning) as record:
        assert list(loop) == []
    assert len(events) == 2
    assert record[0].message.report.successes == 2
    assert (inj.progress.attempts, inj.progress.events, inj.progress.finished) == (4, 2, True)


def test_a_loop_that_stops_early_continues_with_a_second_call():
    inj = _working_injector(events=5)
    first = list(itertools.islice(inj.generate(), 2))
    assert inj.progress.events == 2 and not inj.progress.finished
    rest = list(inj.generate())
    assert len(first) + len(rest) == 5
    assert inj.progress.finished


def test_on_shortfall_ignore():
    """A shortfall with on_shortfall='ignore' is silent."""
    inj = _forced_failure_injector(events=3, max_attempts=20)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        trees = list(inj.generate(on_shortfall="ignore"))
    assert len(trees) == 0


def test_generate_checks_its_options_when_called():
    inj = _forced_failure_injector(events=3, max_attempts=20)
    with pytest.raises(ValueError, match="on_failure"):
        inj.generate(on_failure="retry")
    with pytest.raises(ValueError, match="on_shortfall"):
        inj.generate(on_shortfall="stop")


# ------------------------------------------------------------------ #
#  reset / reuse                                                      #
# ------------------------------------------------------------------ #

def test_reset_starts_a_new_run_with_a_new_plan():
    """reset(events=N) starts a new run; the unweighted run gives a warning."""
    inj = _working_injector(events=5)
    first = list(inj.generate(on_shortfall="raise"))
    assert len(first) == 5
    with pytest.raises(TypeError, match="attempts=N or events=N"):
        inj.reset()
    with pytest.warns(RuntimeWarning, match="neither saved nor weighted"):
        inj.reset(events=3)
    assert (inj.progress.attempts, inj.progress.events, inj.progress.finished) == (0, 0, False)
    assert inj.plan.events == 3
    second = list(inj.generate(on_shortfall="raise"))
    assert len(second) == 3
    assert {tree.header.run_index for tree in first} == {0}
    assert {tree.header.run_index for tree in second} == {1}


def _primary_momenta(injector):
    return [tuple(tree.tree[0].record.primary_momentum)
            for tree in injector.generate(on_shortfall="raise")]


@pytest.mark.filterwarnings("ignore:.*neither saved nor weighted:RuntimeWarning")
def test_reset_with_a_seed_starts_the_random_numbers_from_that_seed():
    inj = _working_injector(events=5)
    first_seed = inj.seed
    first = _primary_momenta(inj)

    # Without a seed the stream continues, so the events are new.
    inj.reset(events=5)
    assert inj.seed == first_seed
    assert _primary_momenta(inj) != first

    # The first seed gives the first run again; another seed gives other events.
    inj.reset(events=5, seed=first_seed)
    assert _primary_momenta(inj) == first
    inj.reset(events=5, seed=first_seed + 1)
    assert inj.seed == first_seed + 1
    assert _primary_momenta(inj) != first

    # An invalid seed raises before the run ends.
    with pytest.raises(TypeError):
        inj.reset(events=5, seed="two")
    assert (inj.seed, inj.progress.events) == (first_seed + 1, 5)


def test_reset_with_a_seed_before_the_build():
    inj = _working_injector(events=5)
    inj.reset(events=4, seed=901)
    assert inj.seed == 901
    momenta = _primary_momenta(inj)
    assert len(momenta) == 4
    inj.reset(events=4, seed=901)
    assert _primary_momenta(inj) == momenta


# ------------------------------------------------------------------ #
#  Removed members                                                    #
# ------------------------------------------------------------------ #

def test_removed_members_are_gone():
    """The injector counts only through plan and progress, has no describe(),
    and is not a sequence of attempts."""
    inj = _forced_failure_injector(events=2, max_attempts=4)
    for name in ("events", "failures", "injection_attempts", "describe"):
        assert not hasattr(inj, name)
    with pytest.raises(TypeError):
        iter(inj)
    with pytest.raises(TypeError):
        len(inj)


# ------------------------------------------------------------------ #
#  What a saved injector holds                                        #
# ------------------------------------------------------------------ #

def test_save_on_fixed_mode_succeeds(tmp_path):
    """A saved injector keeps a Fixed weighting mode with its process."""
    _skip_unless_ccm_data()
    dm = _load_ccm_detector()
    inj = injection.Injector(
        detector=dm, attempts=2, seed=1,
        primary=siren.Vertex(
            _NuMu, interactions.DummyCrossSection(),
            distributions=_distributions(25.0),
            weighting=injection.VertexWeightingMode.Fixed()),
    )
    siren.save(tmp_path / "inj.siren", inj)
    loaded = siren.load(tmp_path / "inj.siren")
    assert loaded.engine.GetPrimaryProcess().weighting_mode == (
        injection.VertexWeightingMode.Fixed())


def test_report_is_rendered_after_failures():
    """report() renders an attrition table with a dominant reason."""
    inj = _forced_failure_injector(events=3, max_attempts=10)
    list(inj.generate(on_shortfall="ignore"))
    report = inj.report()
    text = str(report)
    assert "InjectionReport" in text
    assert report.dominant() is not None
    assert report.dominant().reason_name == "NoTargetsOnPath"


# ------------------------------------------------------------------ #
#  Secondary trampoline serialization guard                           #
# ------------------------------------------------------------------ #

class _PySecondaryCrossSection(interactions.CrossSection):
    """Data-free Python-subclassed CrossSection (a non-serializable trampoline)."""

    def __init__(self):
        interactions.CrossSection.__init__(self)

    def TotalCrossSection(self, *args, **kwargs):
        return 1.0

    def DifferentialCrossSection(self, *args):
        return 1.0

    def InteractionThreshold(self, *args):
        return 0.0

    def SampleFinalState(self, *args):
        pass

    def GetPossibleTargets(self):
        return [siren.particles.Nucleon]

    def GetPossibleTargetsFromPrimary(self, primary_type):
        return [siren.particles.Nucleon]

    def GetPossiblePrimaries(self):
        return [_NuMu]

    def GetPossibleSignatures(self):
        sig = dc.InteractionSignature()
        sig.primary_type = _NuMu
        sig.target_type = siren.particles.Nucleon
        sig.secondary_types = [_NuMu, siren.particles.Nucleon]
        return [sig]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        return self.GetPossibleSignatures()

    def FinalStateProbability(self, *args):
        return 1.0

    def DensityVariables(self):
        return []

    def equal(self, other):
        return isinstance(other, _PySecondaryCrossSection)


def test_save_secondary_trampoline_raises_not_serializable(tmp_path):
    """siren.save refuses a secondary interaction model written in Python.

    A bare detector suffices: the check reads the secondary models of the
    Python Injector before the C++ injector is archived.
    """
    dm = detector.DetectorModel()
    inj = injection.Injector(
        detector=dm,
        attempts=2,
        seed=1,
        primary_type=_NuMu,
        primary_interactions=[interactions.DummyCrossSection()],
        primary_injection_distributions=_distributions(0.0),
        secondary_interactions={_NuMu: [_PySecondaryCrossSection()]},
        secondary_injection_distributions={
            _NuMu: [distributions.SecondaryPhysicalVertexDistribution()]},
        stopping_condition=lambda datum, i: True,
    )
    inj._build()
    with pytest.raises(siren.errors.NotSerializableError) as exc:
        siren.save(tmp_path / "inj.siren", inj)
    assert any("secondary" in o for o in exc.value.offenders)
    assert list(tmp_path.iterdir()) == []


def test_save_stopping_condition_raises_not_serializable(tmp_path):
    """siren.save refuses a stopping condition that a pickle cannot store."""
    dm = detector.DetectorModel()
    inj = injection.Injector(
        detector=dm,
        attempts=2,
        seed=1,
        primary_type=_NuMu,
        primary_interactions=[interactions.DummyCrossSection()],
        primary_injection_distributions=_distributions(0.0),
        stopping_condition=lambda datum, i: True,
    )
    inj._build()
    with pytest.raises(siren.errors.NotSerializableError) as exc:
        siren.save(tmp_path / "inj.siren", inj)
    assert any("stopping condition" in o for o in exc.value.offenders)


# ------------------------------------------------------------------ #
#  Duplicate secondary Vertex particle type                           #
# ------------------------------------------------------------------ #

def test_duplicate_secondary_vertex_type_raises():
    """Two secondary vertices resolving to the same particle type is loud.

    Both would otherwise silently overwrite each other's interactions and
    distributions in the by-type maps.
    """
    from siren.vertex import Vertex

    pxs = interactions.DummyCrossSection()
    psig = pxs.GetPossibleSignatures()[0]
    primary = Vertex(psig.primary_type, pxs,
                     distributions=_distributions(0.0))

    def _sec():
        xs = interactions.DummyCrossSection()
        sig = xs.GetPossibleSignatures()[0]
        return Vertex(
            sig.primary_type, xs,
            distributions=[distributions.SecondaryPhysicalVertexDistribution()])

    va, vb = _sec(), _sec()
    # Both resolve to DummyCrossSection's signature primary type.
    assert va._resolved_particle == vb._resolved_particle

    inj = injection.Injector(
        detector=detector.DetectorModel(),
        primary=primary,
        secondaries=(va, vb),
        events=2,
        seed=1,
    )
    with pytest.raises(siren.errors.ConfigurationError, match="same particle type"):
        inj._build()


# ------------------------------------------------------------------ #
#  Keyword form without a stopping condition                           #
# ------------------------------------------------------------------ #

def test_keyword_secondaries_without_stopping_condition_continue_no_daughter(tmp_path):
    """Without a stopping condition the daughters end at the primary vertex;
    a warning says so."""
    from test_creation_survival import make_injector_and_weighter, P
    raw, _ = make_injector_and_weighter(tmp_path, 5., True)
    process = raw.GetPrimaryProcess()
    decays = list(process.interactions.GetDecays())
    with pytest.warns(RuntimeWarning, match="No daughter continues"):
        inj = injection.Injector(
            detector_model=raw.GetDetectorModel(),
            attempts=20,
            seed=1,
            primary_type=P.N4,
            primary_interactions=decays,
            primary_injection_distributions=list(process.distributions),
            secondary_interactions={P.NuMu: [interactions.DummyCrossSection()]},
            secondary_injection_distributions={
                P.NuMu: [distributions.SecondaryPhysicalVertexDistribution()]},
        )
    trees = list(inj.generate())
    assert trees
    assert all(len(tree.tree) == 1 for tree in trees)


# ------------------------------------------------------------------ #
#  Pickle round-trip: usable engine, RNG install, guard, stopping cond #
# ------------------------------------------------------------------ #

def test_pickle_roundtrip_installs_rng_data_free():
    """generate() after a pickle round-trip must not dereference a null RNG.

    Data-free: every attempt of a bare-detector, zero-distance injector still
    draws its primary variables from the RNG before missing its target, so a
    missing RNG install would crash here. It returns zero events, not a crash.
    """
    inj = _forced_failure_injector(events=3, seed=11, max_attempts=20)
    restored = pickle.loads(pickle.dumps(inj))
    trees = list(restored.generate(on_shortfall="ignore"))
    assert trees == []


def test_pickle_roundtrip_plain_injector_generates():
    """A plain injector round-trips to a usable engine: the restored injector
    resumes the saved RNG stream and generate() produces events instead of
    segfaulting on a null RNG."""
    inj = _working_injector(events=5, seed=11)
    restored = pickle.loads(pickle.dumps(inj))
    trees = list(restored.generate(on_shortfall="raise"))
    assert len(trees) == 5
    assert all(len(t.tree) > 0 for t in trees)


def test_pickle_roundtrip_resumes_the_rng_stream():
    """The pickled injector carries its RNG engine state, so the unpickled
    injector RESUMES the generation stream where the original left off rather
    than restarting from the seed."""
    inj = _working_injector(events=5, seed=11)
    inj._build()
    engine = inj.engine.GetRandom()
    for _ in range(15):
        engine.Uniform(0.0, 1.0)
    blob = pickle.dumps(inj)
    continuation = [engine.Uniform(0.0, 1.0) for _ in range(6)]

    restored = pickle.loads(blob)
    resumed = [restored.engine.GetRandom().Uniform(0.0, 1.0) for _ in range(6)]
    assert resumed == continuation
    # Not a restart-from-seed: seed 11 from the start differs from the resume.
    restart = [utilities.SIREN_random(11).Uniform(0.0, 1.0) for _ in range(6)]
    assert resumed != restart


def test_pickle_roundtrip_preserves_stopping_condition_on_engine():
    """A chain's stopping condition survives the round-trip and re-attaches to
    the engine, so secondaries are expanded (some tree has depth >= 1). Without
    the re-attach the engine default prunes every secondary and all trees
    collapse to a single vertex."""
    reference = _chain_injector(seed=7)
    ref_trees = list(reference.generate(on_shortfall="ignore"))
    if not any(len(t.tree) >= 2 for t in ref_trees):
        pytest.skip("chain fixture produced no multi-vertex events to pin")

    inj = _chain_injector(seed=7)
    restored = pickle.loads(pickle.dumps(inj))
    trees = list(restored.generate(on_shortfall="ignore"))
    assert any(len(t.tree) >= 2 for t in trees)


def test_pickle_roundtrips_phase_space_map():
    """Pickle keeps the final-state proposals as seen from Python and from C++."""
    inj = _forced_failure_injector(events=2, seed=1)
    inj._build()
    xs = interactions.DummyCrossSection()
    sig = xs.GetPossibleSignatures()[0]
    mc = injection.MixtureProposal([injection.Isotropic2BodyProposal()])
    inj.engine.GetPrimaryProcess().SetFinalStateProposal(sig, mc)

    restored = pickle.loads(pickle.dumps(inj))
    restored_mc = restored.engine.GetPrimaryProcess().GetFinalStateProposals()[sig]
    assert list(restored_mc.weights) == [1.0]


def test_pickle_allows_stopping_condition():
    """A stopping condition is not a pickle offender (the state tuple carries
    it), so pickling an injector whose only save()-offender is a stopping
    condition succeeds and the condition round-trips."""
    inj = injection.Injector(
        detector=detector.DetectorModel(),
        attempts=2,
        seed=1,
        primary_type=_NuMu,
        primary_interactions=[interactions.DummyCrossSection()],
        primary_injection_distributions=_distributions(0.0),
        stopping_condition=_depth_ge_1,
    )
    inj._build()
    blob = pickle.dumps(inj)   # must not raise
    restored = pickle.loads(blob)
    assert restored.stopping_condition is _depth_ge_1


def test_plan_of_attempts_makes_exactly_that_many_attempts():
    def build(**plan):
        return injection.Injector(
            detector=detector.DetectorModel(), seed=11, primary_type=_NuMu,
            primary_interactions=[interactions.DummyCrossSection()],
            primary_injection_distributions=_distributions(0.0), **plan)

    inj = build(attempts=7)
    assert list(inj.generate()) == []
    assert (inj.progress.attempts, inj.progress.events, inj.progress.finished) == (7, 0, True)
    assert inj.progress.failures == 7
    assert (inj.plan.attempts, inj.plan.events, inj.plan.max_attempts) == (7, None, None)
    # The plan and the progress are the objects of the C++ injector.
    assert inj.plan == injection.RunPlan.Attempts(7)
    assert inj.progress == inj.engine.Progress()
    assert repr(inj.progress) == "RunProgress(attempts=7, events=0, failures=7, finished=True)"
    assert inj.total_attempts == 7
    with pytest.raises(RuntimeError, match="the run is complete"):
        inj.generate_event()

    inj = _working_injector(events=3)
    inj.reset(attempts=6)
    trees = list(inj.generate())
    assert inj.progress.attempts == 6
    assert len(trees) == inj.progress.events
    assert all(len(tree.tree) > 0 for tree in trees)


def test_plan_of_events_divides_by_the_attempts_made():
    inj = _forced_failure_injector(events=3, max_attempts=20)
    assert (inj.plan.attempts, inj.plan.events, inj.plan.max_attempts) == (None, 3, 20)
    assert inj.plan == injection.RunPlan.Events(3, 20)
    with pytest.raises(RuntimeError, match="not complete"):
        inj.total_attempts
    list(inj.generate(on_shortfall="ignore"))
    assert inj.total_attempts == 20


def test_generate_takes_no_count():
    inj = _working_injector(events=3)
    with pytest.raises(TypeError):
        inj.generate(3)
    with pytest.raises(TypeError):
        inj.generate(attempts=3)


def test_the_plan_is_checked_in_the_constructor():
    def build(**plan):
        vertex = siren.Vertex(_NuMu, interactions.DummyCrossSection(),
                              distributions=_distributions(0.0))
        return injection.Injector(
            detector=detector.DetectorModel(), primary=vertex, seed=11, **plan)

    with pytest.raises(TypeError, match="not both"):
        build(attempts=4, events=4)
    with pytest.raises(TypeError, match="max_attempts applies only with events=N"):
        build(attempts=4, max_attempts=5)
    with pytest.raises(ValueError, match="attempts must be a positive integer"):
        build(attempts=0)
    with pytest.raises(ValueError, match="events must be a positive integer"):
        build(events=-1)
    with pytest.raises(TypeError, match="attempts must be a positive integer, got str"):
        build(attempts="10")
    with pytest.raises(TypeError, match="events must be a positive integer, got float"):
        build(events=10.0)
    with pytest.raises(ValueError, match="max_attempts must be at least events"):
        build(events=5, max_attempts=4)
    assert build(events=5).plan.max_attempts == 5000
    with pytest.raises(TypeError, match="needs the plan of its run"):
        build()


def test_the_older_names_work_with_a_warning():
    def build(**plan):
        return injection.Injector(
            detector=detector.DetectorModel(), seed=11, primary_type=_NuMu,
            primary_interactions=[interactions.DummyCrossSection()],
            primary_injection_distributions=_distributions(0.0), **plan)

    with pytest.warns(DeprecationWarning, match="number_of_events"):
        inj = build(number_of_events=4)
    assert inj.plan.attempts == 4
    with pytest.warns(DeprecationWarning, match="primary_type, primary_interactions, "
                      "primary_injection_distributions of Injector are older keywords"):
        build(attempts=4)
    # An empty constructor was the form of earlier scripts; the error names the page.
    for arguments in ({}, dict(detector=detector.DetectorModel(), attempts=4)):
        with pytest.raises(TypeError, match="needs the primary.*injector_keyword_form.md"):
            injection.Injector(**arguments)

    with pytest.warns(DeprecationWarning, match="number_of_events"):
        inj = build(number_of_events=3)
    list(inj.generate())
    with pytest.warns(DeprecationWarning, match="progress.events"):
        assert inj.injected_events == 0
    with pytest.warns(DeprecationWarning, match="number_of_events"):
        assert inj.number_of_events == 3
    with pytest.raises(TypeError, match="not number_of_events as well"):
        build(number_of_events=4, attempts=4)


def test_on_failure_raise_counts_a_secondary_that_finds_no_target():
    # In CCM a few percent of secondary NuMu leave without a target; they are counted.
    primary = siren.Vertex(
        _NuMu, interactions.DummyCrossSection(), distributions=_distributions(25.0),
        expand=(siren.expand.depth_below(1),))
    secondary = siren.Vertex(
        _NuMu, interactions.DummyCrossSection(),
        distributions=[distributions.SecondaryPhysicalVertexDistribution()], expand=())
    inj = injection.Injector(
        events=50, detector=_load_ccm_detector(), seed=7,
        primary=primary, secondaries=[secondary], max_attempts=8000)
    trees = list(inj.generate(on_failure="raise"))
    assert len(trees) == 50
    rows = [(row.reason_name, row.depth) for row in inj.report().by_vertex]
    assert inj.engine.Progress().failures > 0
    assert set(rows) == {("NoTargetsOnPath", 1)}
    assert inj.report().by_vertex[0].particle == "daughter of NuMu"


def test_on_failure_raise_stops_at_a_failure_that_is_not_a_miss(monkeypatch):
    # Every attempt misses; the miss count and report are replaced to give a
    # KinematicallyForbidden failure, which no simple model gives.
    from types import SimpleNamespace
    inj = _forced_failure_injector(events=3, max_attempts=10)
    row = SimpleNamespace(
        reason=utilities.FailureReason.KinematicallyForbidden,
        reason_name="KinematicallyForbidden", depth=0, particle="NuMu",
        exemplar="no channel is open", count=1)
    report = SimpleNamespace(by_vertex=[row])
    monkeypatch.setattr(inj, "report", lambda: report)
    monkeypatch.setattr(inj, "_geometry_misses", lambda: 0)
    with pytest.raises(siren.errors.GenerationFailure,
                       match="KinematicallyForbidden at depth 0, particle NuMu") as failure:
        list(inj.generate(on_failure="raise"))
    assert failure.value.report is report
    assert inj.engine.Progress().attempts == 1


def test_weighter_refuses_injectors_with_different_detectors():
    ccm = _working_injector()
    bare = _forced_failure_injector()
    with pytest.raises(siren.errors.ConfigurationError, match="different detector models"):
        injection.Weighter([ccm, bare])
    injection.Weighter([ccm, bare], detector_model=ccm.engine.GetDetectorModel())
    # Two loads of one detector are equal, as in the injectors of worker processes.
    other = _working_injector(seed=12)
    assert other.engine.GetDetectorModel() is not ccm.engine.GetDetectorModel()
    injection.Weighter([ccm, other])


def test_a_shortfall_is_reported_once():
    inj = _forced_failure_injector(events=3, max_attempts=10)
    with pytest.warns(siren.errors.InjectionShortfallWarning):
        assert list(inj.generate()) == []
    # The second call says only that the run is complete.
    with pytest.warns(RuntimeWarning) as caught:
        assert list(inj.generate()) == []
    assert ["complete" in str(w.message) for w in caught] == [True]


def test_attributes_have_the_names_of_the_constructor_and_cannot_be_set():
    flux = distributions.PowerLaw(2, 1.0, 10.0)
    model = interactions.DummyCrossSection()
    inj = siren.Injector(
        detector=siren.load_detector("CCM"), attempts=3, seed=11,
        primary=siren.Vertex("NuMu", interactions.DummyCrossSection(),
                             distributions=_distributions(0.0)))
    weighter = siren.Weighter(inj, physical_distributions=[flux],
                              physical_interactions={"NuMu": model})
    assert weighter.detector == inj.detector
    assert weighter.physical_distributions == (flux,)
    assert dict(weighter.physical_interactions) == {_NuMu: (model,)}
    with pytest.raises(TypeError):
        weighter.physical_interactions[_NuMu] = []

    for owner, names in ((inj, ("detector", "attempts", "events", "primry")),
                         (weighter, ("detector", "physical_distributions",
                                     "physical_interactions", "event_factors"))):
        for name in names:
            with pytest.raises(AttributeError):
                setattr(owner, name, None)
    with pytest.raises(AttributeError):
        inj.attempts

    class Named(siren.Weighter):
        pass

    named = Named(inj)
    named.label = "own attribute of a subclass"
    with pytest.raises(AttributeError):
        named.physical_distributions = []


def test_generate_after_a_complete_run_warns():
    inj = siren.Injector(
        detector=detector.DetectorModel(), attempts=3, seed=11,
        primary=siren.Vertex("NuMu", interactions.DummyCrossSection(),
                             distributions=_distributions(0.0)))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        list(inj.generate())
    with pytest.warns(RuntimeWarning, match="the run of this injector is complete"):
        assert list(inj.generate()) == []
    inj.reset(attempts=2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        list(inj.generate())
    assert inj.progress.attempts == 2


def test_empty_is_an_attribute_of_a_tree():
    assert dc.InteractionTree().empty is True

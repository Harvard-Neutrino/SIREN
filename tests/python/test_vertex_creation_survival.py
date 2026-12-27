"""Survival from the creation point for injectors built from a Vertex."""

import math
import pickle

import pytest
import siren
from siren import distributions as dist, injection as inj
from test_creation_survival import make_injector_and_weighter


def vertex_injector(tmp_path, *, volume=False, selected=True):
    raw, _ = make_injector_and_weighter(tmp_path, 5.0, True, branch=0.2, selected=selected, volume=volume)
    process = raw.GetPrimaryProcess()
    vertex = siren.Vertex(
        process.primary_type,
        list(process.interactions.GetDecays()),
        generated_decays=process.GetGeneratedSignatures(),
        distributions=list(process.distributions),
        weighting=siren.PropagatedFromCreation(),
    )
    return inj.Injector(
        events=8, detector=raw.GetDetectorModel(), primary=vertex, seed=31
    )


def test_selected_external_source_survives_archive_and_pickle(tmp_path):
    generator = vertex_injector(tmp_path)
    events = list(generator.generate(on_failure="raise"))
    weights = inj.Weighter(generator)
    expected = 0.2 * -math.expm1(-1.0) * math.exp(-5.0) / 8
    for event in events:
        assert list(event.tree[0].record.primary_initial_position) == [0, 0, 0]
        assert weights(event) == pytest.approx(expected, rel=2e-12, abs=0)

    siren.save(tmp_path / "source-origin.siren", generator)
    loaded = siren.load(tmp_path / "source-origin.siren")
    copied = pickle.loads(pickle.dumps(generator))
    for restored in (loaded, copied):
        assert restored.engine.GetPrimaryProcess().weighting_mode.survival_from_creation
        weighter = inj.Weighter(restored)
        for event in events:
            assert weighter(event) == pytest.approx(expected, rel=2e-12, abs=0)
    generator.reset(events=8)
    next_original = list(generator.generate(on_failure="raise"))
    assert len(next_original) == 8
    for restored in (loaded, copied):
        restored.reset(events=8)
        next_restored = list(restored.generate(on_failure="raise"))
        assert [list(e.tree[0].record.interaction_vertex) for e in next_restored] == [
            list(e.tree[0].record.interaction_vertex) for e in next_original
        ]


@pytest.mark.parametrize("form", ["vertex", "keywords", "cpp_weighter"])
def test_lost_external_origin_is_rejected_in_every_form(tmp_path, form):
    raw, _ = make_injector_and_weighter(tmp_path, 5.0, True, volume=True)
    process = raw.GetPrimaryProcess()
    with pytest.raises(siren.errors.ConfigurationError, match="creation point"):
        if form == "vertex":
            vertex_injector(tmp_path, volume=True).engine
        elif form == "keywords":
            inj.Injector(
                events=8,
                detector=raw.GetDetectorModel(),
                primary_type=process.primary_type,
                primary_interactions=list(process.interactions.GetDecays()),
                primary_injection_distributions=list(process.distributions),
            ).engine
        else:
            inj.Weighter(raw).engine


def test_each_position_sampler_states_whether_it_sets_the_creation_point():
    variable = dist.DistributionVariable.InitialPosition
    cylinder = siren.geometry.Cylinder(1.0, 0.0, 2.0)
    sphere = siren.geometry.Sphere(1.0, 0.0)
    sets_it = [
        dist.CylinderVolumePositionDistribution(cylinder),
        dist.SphereVolumePositionDistribution(sphere),
        dist.ColumnDepthPositionDistribution(1.0, 1.0, dist.LeptonDepthFunction()),
        dist.RangePositionDistribution(),
        dist.DecayRangePositionDistribution(),
        dist.PointSourcePositionDistribution(),
        dist.FixedTargetPositionDistribution(),
    ]
    keeps_it = [dist.PrimaryBoundedVertexDistribution(), dist.PrimaryPhysicalVertexDistribution()]
    for sampler in sets_it:
        assert variable in sampler.ProvidedVariables(), type(sampler).__name__
    for sampler in keeps_it:
        assert variable not in sampler.ProvidedVariables(), type(sampler).__name__
        assert variable in sampler.RequiredVariables(), type(sampler).__name__


def test_a_second_origin_is_refused_without_creation_survival(tmp_path):
    # The volume sampler would replace the origin of the file in every mode.
    generator = vertex_injector(tmp_path, volume=True)
    generator.primary.weighting = siren.Propagated()
    with pytest.raises(siren.errors.ConfigurationError, match="InitialPosition.*already been set"):
        generator.engine


def test_point_source_is_accepted(tmp_path):
    # The point source records its source as the creation point.
    generator = vertex_injector(tmp_path)
    generator.primary.distributions = [
        dist.PrimaryMass(1.0),
        dist.Monoenergetic(math.sqrt(10)),
        dist.FixedDirection([0, 0, 1]),
        dist.PointSourcePositionDistribution([0, 0, -1e9], 1e10),
    ]
    assert generator.engine.GetPrimaryProcess().weighting_mode.survival_from_creation


def test_secondary_replacement_is_transactional(tmp_path):
    generator = vertex_injector(tmp_path).engine
    primary = generator.GetPrimaryProcess()
    valid = inj.SecondaryInjectionProcess(primary.primary_type, primary.interactions)
    valid.distributions = [dist.SecondaryPhysicalVertexDistribution()]
    generator.SetSecondaryProcesses([valid])
    bad = inj.SecondaryInjectionProcess(siren.particles.NuMu, primary.interactions)
    with pytest.raises(RuntimeError):
        generator.SetSecondaryProcesses([valid, bad])
    assert list(generator.GetSecondaryProcessMap()) == [primary.primary_type]
    with pytest.raises(RuntimeError, match="Duplicate"):
        generator.SetSecondaryProcesses([valid, valid])
    assert list(generator.GetSecondaryProcessMap()) == [primary.primary_type]


@pytest.mark.parametrize("source_kind", ["custom", "late_csv", "early_csv"])
def test_creation_survival_uses_the_recorded_origin_before_vertex(tmp_path, source_kind):
    class ClippedOrigin(dist.VertexPositionDistribution):
        def ProvidedVariables(self):
            return {dist.DistributionVariable.InitialPosition}

        def Sample(self, random, model, interactions, record):
            record.initial_position = [0., 0., 9.]

    generator = vertex_injector(tmp_path)
    bounded = generator.primary.distributions[-1]
    direction = dist.FixedDirection([0., 0., 1.])
    path = tmp_path / "origin.csv"
    path.write_text("x0,y0,z0\n0,0,0\n")
    origin = (ClippedOrigin() if source_kind == "custom"
              else dist.PrimaryExternalDistribution(str(path)))
    positions = [bounded, origin] if source_kind == "late_csv" else [origin, bounded]
    generator.primary.distributions = [
        dist.PrimaryMass(1.), dist.Monoenergetic(math.sqrt(10.)), direction, *positions
    ]
    if source_kind == "late_csv":
        with pytest.raises(siren.errors.ConfigurationError,
                           match="requires variables.*InitialPosition"):
            generator.engine
    else:
        # The bounded sampler keeps the origin of the CSV or of the custom sampler.
        row = list(generator.generate(on_failure="raise"))[0].tree[0].record
        expected = [0., 0., 9.] if source_kind == "custom" else [0., 0., 0.]
        assert row.primary_initial_position == expected

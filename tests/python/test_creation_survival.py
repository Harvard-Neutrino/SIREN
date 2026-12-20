"""Exponential survival from the creation point, checked against closed forms."""

import math
import pickle
import warnings

import pytest
import siren
from siren import dataclasses as dc, distributions as dist, injection as inj
from siren import interactions as xs, utilities
from siren.math import Vector3D

P = dc.Particle.ParticleType
HBARC = utilities.Constants.hbarc  # GeV m


def two_body_decay(daughters, partial_width, parent_width):
    signature = dc.InteractionSignature()
    signature.primary_type = P.N4
    signature.target_type = P.Decay
    signature.secondary_types = daughters
    return xs.IsotropicTwoBodyDecay(signature, partial_width, parent_width)


# The parent is created at z = z0 (default 0) with p / m = 3. The vertices lie
# in a sphere of radius 1 m centred at z = 11 m: 10 m from z = 0 to the entry
# and 2 m inside. The decay length is 10 m / upstream_depth, so the depth is
# upstream_depth before the sphere and 0.2 upstream_depth across it.
def make_injector_and_weighter(tmp_path, upstream_depth, from_creation, z0=0.0, branch=1.0,
                               n=8, volume=False, selected=False):
    width = upstream_depth / 10.0 * 3.0 * HBARC
    model = two_body_decay([P.NuMu, P.Gamma], branch * width, width)
    models = [model]
    if selected:
        models.append(two_body_decay([P.NuE, P.Gamma], 0.3 * width, width))
    collection = xs.InteractionCollection(P.N4, models)
    detector = siren.detector.DetectorModel()
    path = tmp_path / "source.csv"
    path.write_text(f"E,px,py,pz,x0,y0,z0,m\n{math.sqrt(10)},0,0,3,0,0,{z0},1\n")
    sphere = siren.geometry.Sphere(
        siren.geometry.Placement(Vector3D(0, 0, 11)), 1.0, 0.0
    )
    process = inj.PrimaryInjectionProcess(P.N4, collection)
    if selected:
        process.SetGeneratedSignatures(model.GetPossibleSignatures())
    process.distributions = [
        dist.PrimaryExternalDistribution(str(path)),
        (dist.SphereVolumePositionDistribution(sphere) if volume else
         dist.PrimaryBoundedVertexDistribution(sphere, 100.0)),
    ]
    mode = (
        inj.VertexWeightingMode.PropagatedFromCreation()
        if from_creation
        else inj.VertexWeightingMode.Propagated()
    )
    process.weighting_mode = mode
    physical = inj.PhysicalProcess(P.N4, collection)
    generator = inj._Injector(n, detector, process, utilities.SIREN_random(31))
    return generator, inj._Weighter([generator], detector, physical)


@pytest.mark.parametrize("upstream_depth", [0.5, 5.0, 50.0, 300.0, 700.0])
@pytest.mark.parametrize("branch", [1.0, 1e-6])
def test_weight_contains_survival_from_creation(tmp_path, upstream_depth, branch):
    generator, weighter = make_injector_and_weighter(tmp_path, upstream_depth, True, branch=branch)
    plain, conditional = make_injector_and_weighter(tmp_path, upstream_depth, False, branch=branch)
    events = [generator.GenerateEvent() for _ in range(8)]
    other = [plain.GenerateEvent() for _ in range(8)]
    assert all(len(e.tree) == 1 for e in events + other)
    inside = -math.expm1(-0.2 * upstream_depth)
    survival = math.exp(-upstream_depth)
    for a, b in zip(events, other):
        assert list(a.tree[0].record.interaction_vertex) == list(
            b.tree[0].record.interaction_vertex
        )
        expected = branch * inside / 8
        assert conditional.EventWeight(b) == pytest.approx(expected, rel=2e-12, abs=0)
        if upstream_depth == 700.0 and branch == 1e-6:
            # The weight, about 1e-311, is below the smallest double.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", inj.WeightUnderflowWarning)
                assert weighter.EventWeight(a) == 0.0
            continue
        weight = weighter.EventWeight(a)
        assert weight == pytest.approx(expected * survival, rel=1e-11, abs=0)
        breakdown = weighter.EventWeightWithBreakdown(a)
        assert breakdown.total == weight
        assert breakdown.vertices[0].survival_from_creation == pytest.approx(
            survival, rel=1e-11, abs=0
        )
        assert conditional.EventWeightWithBreakdown(b).vertices[0].survival_from_creation is None


def test_creation_inside_volume_has_no_upstream_survival(tmp_path):
    generator, weighter = make_injector_and_weighter(tmp_path, 20.0, True, z0=11.0)
    plain, conditional = make_injector_and_weighter(tmp_path, 20.0, False, z0=11.0)
    events = [generator.GenerateEvent() for _ in range(8)]
    other = [plain.GenerateEvent() for _ in range(8)]
    assert [weighter.EventWeight(e) for e in events] == [
        conditional.EventWeight(e) for e in other
    ]


@pytest.mark.parametrize("secondary", [False, True])
def test_each_process_uses_its_own_creation_point(secondary):
    model = two_body_decay([P.NuMu, P.Gamma], 3 * HBARC, 3 * HBARC)
    collection = xs.InteractionCollection(P.N4, [model])
    physical = inj.PhysicalProcess(P.N4, collection)
    process_type = (
        inj.SecondaryInjectionProcess if secondary else inj.PrimaryInjectionProcess
    )
    weighter_type = (
        inj.SecondaryProcessWeighter if secondary else inj.PrimaryProcessWeighter
    )
    process = process_type(P.N4, collection)
    process.weighting_mode = inj.VertexWeightingMode.PropagatedFromCreation()
    weighter = weighter_type(physical, process, siren.detector.DetectorModel())
    record = dc.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = 1.0
    record.primary_momentum = [math.sqrt(10), 0, 0, 3]
    record.secondary_masses = [0.0, 0.0]
    record.secondary_momenta = [[0.0] * 4 for _ in range(2)]
    record.secondary_helicities = [0.0, 0.0]
    record.primary_initial_position = [0, 0, 7]
    record.interaction_vertex = [0, 0, 10.3]
    bounds = (Vector3D(0, 0, 10), Vector3D(0, 0, 12))
    assert weighter.PhysicalProbability(bounds, record) == pytest.approx(
        math.exp(-3.3) / (4 * math.pi), rel=2e-12, abs=0
    )


def test_disabled_creation_survival_skips_underflowing_upstream_path(tmp_path):
    generator, weighter = make_injector_and_weighter(tmp_path, 800.0, False, n=1)
    event = generator.GenerateEvent()
    assert len(event.tree) == 1

    # The survival over the upstream path, exp(-800), underflows. Propagated()
    # does not evaluate it, so the same record still has a valid weight.
    scalar = weighter.EventWeight(event)
    assert scalar == pytest.approx(-math.expm1(-160.0))
    breakdown = weighter.EventWeightWithBreakdown(event)
    assert breakdown.total == scalar
    assert breakdown.vertices[0].survival_from_creation is None

    generator.GetPrimaryProcess().weighting_mode = (
        inj.VertexWeightingMode.PropagatedFromCreation()
    )
    with pytest.warns(inj.WeightUnderflowWarning, match="below the smallest double"):
        assert weighter.EventWeight(event) == 0.0


def test_survival_underflow_gives_weight_zero_and_one_warning(tmp_path):
    generator, weighter = make_injector_and_weighter(tmp_path, 800.0, True, n=1)
    event = generator.GenerateEvent()
    assert len(event.tree) == 1
    # exp(-800) is below the smallest double.
    with pytest.warns(inj.WeightUnderflowWarning, match="below the smallest double") as record:
        assert weighter.EventWeight(event) == 0.0
    assert len(record) == 1
    # The breakdown shows survival 0 and weight 0; the other factors stay finite.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        breakdown = weighter.EventWeightWithBreakdown(event)
        assert weighter.EventWeight(event) == 0.0
    assert breakdown.total == 0.0
    vertex = breakdown.vertices[0]
    assert vertex.survival_from_creation == 0.0
    assert vertex.survival_underflow
    assert vertex.physical == 0.0
    assert math.isfinite(vertex.generation) and vertex.generation > 0
    assert math.isfinite(vertex.interaction_prob) and math.isfinite(vertex.position_prob)
    assert any("smallest double" in flag for flag in vertex.flags)


def test_each_weighter_warns_once_about_a_survival_underflow(tmp_path):
    generator, weighter = make_injector_and_weighter(tmp_path, 800.0, True, n=1)
    event = generator.GenerateEvent()
    second = inj._Weighter([generator], weighter.GetDetectorModel(),
                           weighter.GetPrimaryPhysicalProcess())
    for w in (weighter, second):
        with pytest.warns(inj.WeightUnderflowWarning) as record:
            w.EventWeight(event)
            w.EventWeight(event)
        assert len(record) == 1


def test_weight_below_the_smallest_double_gives_weight_zero(tmp_path):
    # exp(-700) is about 1e-304, a normal double, but with a branching
    # fraction of 1e-5 the physical density is about 4e-309. The inverse weight
    # attempts * generation / physical is then above the largest double.
    generator, weighter = make_injector_and_weighter(tmp_path, 700.0, True, n=1, branch=1e-5)
    event = generator.GenerateEvent()
    with pytest.warns(inj.WeightUnderflowWarning) as record:
        breakdown = weighter.EventWeightWithBreakdown(event)
        assert weighter.EventWeight(event) == 0.0
    assert len(record) == 1
    assert breakdown.total == 0.0
    vertex = breakdown.vertices[0]
    assert not vertex.survival_underflow
    assert vertex.survival_from_creation == pytest.approx(math.exp(-700.0), rel=1e-6)
    assert 0.0 < vertex.physical < 2.2250738585072014e-308
    assert math.isfinite(vertex.generation) and vertex.generation > 0
    assert any("weight below the smallest double" in flag for flag in vertex.flags)


def test_mode_fields_are_read_only():
    # process.weighting_mode returns a copy; the presets are the way to set a mode.
    mode = inj.VertexWeightingMode.Fixed()
    with pytest.raises(AttributeError):
        mode.survival_from_creation = True
    assert mode == inj.VertexWeightingMode.Fixed()


def test_mode_is_set_on_the_injection_process():
    physical = inj.PhysicalProcess()
    with pytest.raises(AttributeError):
        physical.weighting_mode = inj.VertexWeightingMode.Fixed()
    assert not hasattr(physical, "weighting_mode")


def test_pooled_injectors_must_state_the_same_mode():
    model = two_body_decay([P.NuMu, P.Gamma], 0.1e-16, 1e-16)
    collection = xs.InteractionCollection(P.N4, [model])
    detector = siren.detector.DetectorModel()

    def injector(primary_mode, secondary_mode):
        process = inj.PrimaryInjectionProcess(P.N4, collection)
        process.weighting_mode = primary_mode
        process.distributions = [
            dist.PrimaryMass(1.0),
            dist.Monoenergetic(2.0),
            dist.FixedDirection(Vector3D(0, 0, 1)),
            dist.PointSourcePositionDistribution(Vector3D(), 10.0),
        ]
        secondary = inj.SecondaryInjectionProcess(P.N4, collection)
        secondary.weighting_mode = secondary_mode
        secondary.distributions = [dist.SecondaryPhysicalVertexDistribution()]
        return inj._Injector(8, detector, process, [secondary], utilities.SIREN_random(3))

    def weighter(*injectors):
        return inj._Weighter(list(injectors), detector, inj.PhysicalProcess(P.N4, collection),
                             [inj.PhysicalProcess(P.N4, collection)])

    default, fixed = inj.VertexWeightingMode.PropagatedFromCreation(), inj.VertexWeightingMode.Fixed()
    weighter(injector(default, fixed), injector(default, fixed))
    with pytest.raises(utilities.ConfigurationError, match="different weighting modes for the primary"):
        weighter(injector(default, fixed), injector(fixed, fixed))
    with pytest.raises(utilities.ConfigurationError, match="different weighting modes for"):
        weighter(injector(default, fixed), injector(default, default))


def test_mode_survives_archive_and_pickle(tmp_path, record_state):
    model = two_body_decay([P.NuMu, P.Gamma], 0.1e-16, 1e-16)
    collection = xs.InteractionCollection(P.N4, [model])
    detector = siren.detector.DetectorModel()
    process = inj.PrimaryInjectionProcess(P.N4, collection)
    process.weighting_mode = inj.VertexWeightingMode.PropagatedFromCreation()
    process.distributions = [
        dist.PrimaryMass(1.0),
        dist.Monoenergetic(2.0),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.PointSourcePositionDistribution(Vector3D(), 10.0),
    ]
    generator = inj._Injector(8, detector, process, utilities.SIREN_random(3))
    physical = inj.PhysicalProcess(P.N4, collection)
    weighter = inj._Weighter([generator], detector, physical)
    generator.GenerateEvent()
    path = str(tmp_path / "survival.injector")
    generator.SaveInjector(path)
    loaded = inj._Injector(8, path, utilities.SIREN_random(1))
    copied = pickle.loads(pickle.dumps(generator))
    weight_path = str(tmp_path / "survival")
    weighter.SaveWeighter(weight_path)
    restored = inj._Weighter([], weight_path)
    for _ in range(4):
        event = generator.GenerateEvent()
        assert (
            record_state(event)
            == record_state(loaded.GenerateEvent())
            == record_state(copied.GenerateEvent())
        )
        # The saved injector holds the plan of 8 attempts, the divisor of both.
        assert restored.EventWeight(event) == pytest.approx(
            weighter.EventWeight(event), rel=2e-12, abs=0)
    assert loaded.GetPrimaryProcess().weighting_mode.survival_from_creation
    assert restored.GetInjectors()[0].GetPrimaryProcess().weighting_mode.survival_from_creation


@pytest.mark.parametrize("upstream_depth", [0.5, 50.0])
@pytest.mark.parametrize("from_creation", [False, True])
def test_generated_signature_uses_full_lifetime(tmp_path, upstream_depth, from_creation):
    generator, weighter = make_injector_and_weighter(
        tmp_path, upstream_depth, from_creation, branch=0.2, n=32, selected=True)
    events = [generator.GenerateEvent() for _ in range(32)]
    expected = 0.2 * -math.expm1(-0.2 * upstream_depth) / 32
    if from_creation:
        expected *= math.exp(-upstream_depth)
    for event in events:
        assert list(event.tree[0].record.signature.secondary_types) == [P.NuMu, P.Gamma]
        assert weighter.EventWeight(event) == pytest.approx(expected, rel=1e-11, abs=0)
        assert weighter.EventWeightWithBreakdown(event).total == weighter.EventWeight(event)


@pytest.mark.parametrize("from_creation", [False, True])
def test_injection_process_controls_creation_survival(tmp_path, from_creation):
    # The weighter reads the mode from the injection process.
    generator, weighter = make_injector_and_weighter(tmp_path, 5.0, True)
    generator.GetPrimaryProcess().weighting_mode = (
        inj.VertexWeightingMode.PropagatedFromCreation() if from_creation
        else inj.VertexWeightingMode.Propagated())
    events = [generator.GenerateEvent() for _ in range(8)]
    expected = -math.expm1(-1.0) / 8 * (math.exp(-5.0) if from_creation else 1.0)
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(expected, rel=1e-11, abs=0)


def test_volume_sampler_replaces_creation_with_bounds_entry(tmp_path):
    generator, weighter = make_injector_and_weighter(tmp_path, 50.0, True, volume=True)
    plain, conditional = make_injector_and_weighter(tmp_path, 50.0, False, volume=True)
    events = [generator.GenerateEvent() for _ in range(8)]
    other = [plain.GenerateEvent() for _ in range(8)]
    for event, reference in zip(events, other):
        record = event.tree[0].record
        assert list(record.primary_initial_position) != [0.0, 0.0, 0.0]
        assert weighter.EventWeightWithBreakdown(event).vertices[0].survival_from_creation == pytest.approx(1.0)
        assert weighter.EventWeight(event) == pytest.approx(conditional.EventWeight(reference), rel=1e-12, abs=0)


def make_point_source_weighter(tmp_path, source_z, decay_length):
    """Returns an injector and its weighter for a parent from a point source.

    The parent has p / m = 3 and moves along +z from z = source_z. The detector
    model is one sphere of radius 1 m at the origin.
    """
    materials = tmp_path / "materials.dat"
    densities = tmp_path / "densities.dat"
    materials.write_text("ARGON 1\n1000180400 1\n")
    densities.write_text(
        "object sphere 0 0 0 0 0 0 1 active ARGON constant 1.4\ndetector 0 0 0\n"
    )
    detector = siren.detector.DetectorModel()
    detector.LoadMaterialModel(str(materials))
    detector.LoadDetectorModel(str(densities))
    width = 3.0 * HBARC / decay_length
    collection = xs.InteractionCollection(
        P.N4, [two_body_decay([P.NuMu, P.Gamma], width, width)])
    process = inj.PrimaryInjectionProcess(P.N4, collection)
    process.weighting_mode = inj.VertexWeightingMode.PropagatedFromCreation()
    process.distributions = [
        dist.PrimaryMass(1.0),
        dist.Monoenergetic(math.sqrt(10)),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.PointSourcePositionDistribution(Vector3D(0, 0, source_z), 100.0),
    ]
    generator = inj._Injector(8, detector, process, utilities.SIREN_random(17))
    return generator, inj._Weighter([generator], detector, inj.PhysicalProcess(P.N4, collection))


def weight_in_mode(generator, weighter, event, mode):
    """Return the event weight, with the weighting mode of the injection process set to `mode`."""
    generator.GetPrimaryProcess().weighting_mode = mode
    return weighter.EventWeight(event)


def test_point_source_outside_the_model_records_its_origin(tmp_path):
    # The source is 5 m before the sphere; the decay length is 4 m. The path
    # outside the sphere has no cross section, only the decay.
    distance_outside, decay_length = 5.0, 4.0
    generator, weighter = make_point_source_weighter(
        tmp_path, -1.0 - distance_outside, decay_length)
    survival = math.exp(-distance_outside / decay_length)
    for _ in range(8):
        event = generator.GenerateEvent()
        assert list(event.tree[0].record.primary_initial_position) == [0.0, 0.0, -6.0]
        propagated = weight_in_mode(generator, weighter, event, inj.VertexWeightingMode.Propagated())
        from_creation = weight_in_mode(
            generator, weighter, event, inj.VertexWeightingMode.PropagatedFromCreation())
        assert from_creation / propagated == pytest.approx(survival, rel=1e-12, abs=0)
        assert list(weighter.GetSurvivalProbabilities(event)) == pytest.approx(
            [survival], rel=1e-12, abs=0)


def test_point_source_inside_the_model_has_no_survival_factor(tmp_path):
    generator, weighter = make_point_source_weighter(tmp_path, -0.5, 4.0)
    for _ in range(8):
        event = generator.GenerateEvent()
        assert list(event.tree[0].record.primary_initial_position) == [0.0, 0.0, -0.5]
        assert weight_in_mode(
            generator, weighter, event, inj.VertexWeightingMode.PropagatedFromCreation()
        ) == weight_in_mode(generator, weighter, event, inj.VertexWeightingMode.Propagated())


def test_secondary_created_upstream_of_fiducial_volume_by_default():
    # A 1 GeV muon neutrino starts at the origin along +z in a uniform argon
    # sphere of radius 100 m and scatters within 5 m. The outgoing neutrino
    # keeps its direction and scatters again in a fiducial sphere of radius 2 m
    # centred at z = 20 m. Between the first vertex and the fiducial sphere,
    # at distance d, the outgoing neutrino survives with exp(-d / L).
    NuMu, Nucleon = P.NuMu, P.Nucleon
    interaction_length = 10.0  # m, interaction length L of the second scatter
    detector = siren.detector.DetectorModel()
    materials = detector.Materials
    materials.AddMaterial("ARGON", {1000180400: 1.0})
    detector.Materials = materials
    sector = siren.detector.DetectorSector()
    sector.name = "argon"
    sector.level = 0
    sector.material_id = materials.GetMaterialId("ARGON")
    sector.geo = siren.geometry.Sphere(siren.geometry.Placement(Vector3D()), 100.0, 0.0)
    sector.density = siren.detector.ConstantDensityDistribution(1.4)  # g/cm^3
    detector.AddSector(sector)
    nucleons = detector.GetParticleDensity(
        siren.detector.DetectorPosition(Vector3D()), Nucleon)  # 1/cm^3
    first_sigma = 1.0 / (nucleons * 5.0 * 100.0)  # cm^2, depth 1 over 5 m
    second_sigma = 1.0 / (nucleons * interaction_length * 100.0)  # cm^2

    first = xs.InteractionCollection(NuMu, [xs.TrivialCrossSection(first_sigma, [NuMu], [Nucleon])])
    second = xs.InteractionCollection(NuMu, [xs.TrivialCrossSection(second_sigma, [NuMu], [Nucleon])])
    source = inj.PrimaryInjectionProcess(NuMu, first)
    source.distributions = [
        dist.PrimaryMass(0),
        dist.Monoenergetic(1.0),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.PointSourcePositionDistribution(Vector3D(), 5.0),
    ]
    fiducial = siren.geometry.Sphere(siren.geometry.Placement(Vector3D(0, 0, 20)), 2.0, 0.0)
    second_injection = inj.SecondaryInjectionProcess(NuMu, second)
    second_injection.distributions = [dist.SecondaryBoundedVertexDistribution(fiducial)]
    injector = inj._Injector(8, detector, source, [second_injection], utilities.SIREN_random(9))
    injector.SetStoppingCondition(lambda tree, datum, i: datum.depth(tree) >= 1)

    primary = inj.PhysicalProcess(NuMu, first)
    primary.distributions = source.distributions[:-1]
    weighter = inj._Weighter([injector], detector, primary, [inj.PhysicalProcess(NuMu, second)])
    assert second_injection.weighting_mode == inj.VertexWeightingMode.PropagatedFromCreation()
    for _ in range(8):
        event = injector.GenerateEvent()
        assert len(event.tree) == 2
        first_vertex_z = event.tree[0].record.interaction_vertex[2]
        distance = 18.0 - first_vertex_z  # to the entry of the fiducial sphere
        survival = weighter.EventWeightWithBreakdown(event).vertices[1].survival_from_creation
        assert survival == pytest.approx(math.exp(-distance / interaction_length), rel=1e-9, abs=0)

    # Propagated() would omit that survival probability, so it is refused on
    # a secondary. Fixed() is accepted. The primary accepts all three modes.
    def new_weighter():
        return inj._Weighter([injector], detector, primary, [inj.PhysicalProcess(NuMu, second)])

    second_injection.weighting_mode = inj.VertexWeightingMode.Propagated()
    with pytest.raises(utilities.ConfigurationError, match="secondary injection process"):
        new_weighter()
    second_injection.weighting_mode = inj.VertexWeightingMode.Fixed()
    source.weighting_mode = inj.VertexWeightingMode.Propagated()
    new_weighter()

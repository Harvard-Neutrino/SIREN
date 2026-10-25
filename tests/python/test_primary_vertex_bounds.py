import pytest

from siren import dataclasses, detector, distributions, injection, interactions, utilities
from siren.math import Vector3D


class VertexWithoutBounds(distributions.PrimaryInjectionDistribution):
    def ProvidedVariables(self):
        return {distributions.DistributionVariable.InteractionVertex}


class PositionProvider(distributions.VertexPositionDistribution):
    def __init__(self, variable, x):
        super().__init__()
        self.variable = variable
        self.x = x

    def ProvidedVariables(self):
        return {self.variable}

    def InjectionBounds(self, detector_model, model, record):
        return Vector3D(self.x, 0, 0), Vector3D(self.x, 0, 1)


def injector(positions):
    parent = dataclasses.Particle.ParticleType.N4
    decay = interactions.HNLDipoleDecay(1., 1e-6, interactions.HNLDipoleDecay.ChiralNature.Dirac)
    process = injection.PrimaryInjectionProcess()
    process.primary_type = parent
    process.interactions = interactions.InteractionCollection(parent, [decay])
    process.weighting_mode = injection.VertexWeightingMode.Fixed()
    process.distributions = [
        distributions.PrimaryMass(1.), distributions.Monoenergetic(2.),
        distributions.PrimaryNeutrinoHelicityDistribution(),
        distributions.FixedDirection(Vector3D(1, 0, 0)), *positions,
    ]
    return injection._Injector(4, detector.DetectorModel(), process, utilities.SIREN_random(17))


@pytest.mark.parametrize("invalid_first", [False, True])
@pytest.mark.parametrize("variable", [
    distributions.DistributionVariable.InitialPosition,
    distributions.DistributionVariable.InteractionVertex,
])
def test_vertex_setter_requires_bounds_even_with_another_provider(variable, invalid_first):
    positions = [PositionProvider(variable, 29.), VertexWithoutBounds()]
    if invalid_first:
        positions.reverse()
    with pytest.raises(utilities.AddProcessFailure, match="VertexWithoutBounds.*injection bounds"):
        injector(positions)


def test_explicit_vertex_overrides_origin_and_the_last_explicit_setter_wins():
    variables = distributions.DistributionVariable
    origin = PositionProvider(variables.InitialPosition, 29.)
    first = PositionProvider(variables.InteractionVertex, 41.)
    last = PositionProvider(variables.InteractionVertex, 97.)
    for positions, x in [([origin], 29.), ([first, last, origin], 97.), ([last, origin, first], 41.)]:
        lo, hi = injector(positions).PrimaryInjectionBounds(dataclasses.InteractionRecord())
        assert (lo.GetX(), hi.GetX()) == (x, x)


def test_external_csv_vertex_supplies_point_bounds_after_archive(tmp_path):
    path = tmp_path / "vertices.csv"
    path.write_text("x0,y0,z0,x,y,z\n29,0,0,97,0,0\n")
    table = distributions.PrimaryExternalDistribution(str(path))
    generator = injector([table])
    physical = injection.PhysicalProcess()
    process = generator.GetPrimaryProcess()
    physical.primary_type = process.primary_type
    physical.interactions = process.interactions
    physical.weighting_mode = injection.VertexWeightingMode.Propagated()
    with pytest.raises(utilities.ConfigurationError, match="Fixed weighting"):
        injection._Weighter([generator], generator.GetDetectorModel(), physical)
    physical.weighting_mode = injection.VertexWeightingMode.Fixed()
    injection._Weighter([generator], generator.GetDetectorModel(), physical)

    archive = str(tmp_path / "external.injector")
    generator.SaveInjector(archive)
    restored = injection._Injector(1, archive, utilities.SIREN_random(99))
    for engine in (generator, restored):
        row = engine.GenerateEvent().tree[0].record
        assert row.primary_initial_position == [29., 0., 0.]
        assert row.interaction_vertex == [97., 0., 0.]
        lo, hi = engine.PrimaryInjectionBounds(row)
        assert (lo.GetX(), hi.GetX()) == (97., 97.)

    copy = distributions.PrimaryExternalDistribution(str(path))
    model = generator.GetDetectorModel()
    assert table.AreEquivalent(model, process.interactions, copy, model, process.interactions)
    assert not table.AreEquivalent(model, process.interactions, copy, model,
                                   interactions.InteractionCollection())

    sampler = PositionProvider(distributions.DistributionVariable.InteractionVertex, 18.)
    lo, hi = injector([table, sampler]).PrimaryInjectionBounds(dataclasses.InteractionRecord())
    assert (lo.GetX(), hi.GetX()) == (18., 18.)


def test_origin_only_csv_requires_a_separate_vertex_sampler(tmp_path):
    path = tmp_path / "origins.csv"
    path.write_text("x0,y0,z0\n29,0,0\n")
    origin = distributions.PrimaryExternalDistribution(str(path))
    with pytest.raises(utilities.ConfigurationError, match="separate vertex sampler"):
        injector([origin])
    vertex = PositionProvider(distributions.DistributionVariable.InteractionVertex, 97.)
    for positions in ([origin, vertex], [vertex, origin]):
        lo, hi = injector(positions).PrimaryInjectionBounds(dataclasses.InteractionRecord())
        assert (lo.GetX(), hi.GetX()) == (97., 97.)


class OriginAndLength(distributions.VertexPositionDistribution):
    def ProvidedVariables(self):
        return {distributions.DistributionVariable.InitialPosition}

    def Sample(self, random, model, interactions, record):
        record.initial_position = [1., 0., 0.]
        record.length = 2.

    def InjectionBounds(self, model, interactions, record):
        x, y, z = record.primary_initial_position
        return Vector3D(x, y, z), Vector3D(x + 4., y, z)


@pytest.mark.parametrize("csv_last, expected_origin", [(True, 3.), (False, 1.)])
def test_origin_csv_and_implicit_vertex_keep_sampler_bounds(tmp_path, csv_last, expected_origin):
    path = tmp_path / "origin.csv"
    path.write_text("x0,y0,z0\n3,0,0\n")
    origin = distributions.PrimaryExternalDistribution(str(path))
    path = tmp_path / "parameters.csv"
    path.write_text("tag\n12\n")
    parameters = distributions.PrimaryExternalDistribution(str(path))
    sampler = OriginAndLength()
    positions = [sampler, origin] if csv_last else [origin, sampler]
    engine = injector([*positions, parameters])
    row = engine.GenerateEvent().tree[0].record
    assert row.primary_initial_position == [expected_origin, 0., 0.]
    assert row.interaction_vertex == [expected_origin + 2., 0., 0.]
    lo, hi = engine.PrimaryInjectionBounds(row)
    assert (lo.GetX(), hi.GetX()) == (expected_origin, expected_origin + 4.)

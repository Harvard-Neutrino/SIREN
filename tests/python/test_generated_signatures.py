"""The generated signatures change generation only; the weight keeps the physical probabilities."""

import math
import pickle

import pytest
import siren
from siren import dataclasses as dc, distributions as dist, injection as inj
from siren import interactions as xs, utilities
from siren.math import Vector3D

P = dc.Particle.ParticleType


def two_body_decay(daughters, partial_width, parent_width):
    signature = dc.InteractionSignature()
    signature.primary_type = P.N4
    signature.target_type = P.Decay
    signature.secondary_types = daughters
    return xs.IsotropicTwoBodyDecay(signature, partial_width, parent_width)


def make_injector_and_weighter(models, selected=None, n=32, energy=2.0, mixture=False):
    detector = siren.detector.DetectorModel()
    collection = xs.InteractionCollection(P.N4, models)
    process = inj.PrimaryInjectionProcess(P.N4, collection)
    process.SetGeneratedSignatures(selected)
    process.weighting_mode = inj.VertexWeightingMode.Fixed()
    process.distributions = [
        dist.PrimaryMass(1.0),
        dist.Monoenergetic(energy),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
    ]
    if mixture:
        for model in models:
            signature = model.GetPossibleSignatures()[0]
            process.SetFinalStateProposal(
                signature,
                inj.MixtureProposal(
                    [
                        inj.PhysicalDecayProposal(model, signature),
                        inj.Isotropic2BodyProposal(),
                    ],
                    [0.3, 0.7],
                ),
            )
    generator = inj._Injector(n, detector, process, utilities.SIREN_random(752))
    physical = inj.PhysicalProcess(P.N4, collection)
    physical.weighting_mode = inj.VertexWeightingMode.Fixed()
    physical.distributions = process.distributions
    return generator, inj._Weighter([generator], detector, physical), collection


@pytest.mark.parametrize("energy", [1.0, 2.0])
@pytest.mark.parametrize("width", [1e-16, 1e-280])
@pytest.mark.parametrize("mixture", [False, True])
def test_generated_signature_keeps_parent_lifetime_and_branch(energy, width, mixture):
    a = two_body_decay([P.NuMu, P.Gamma], 0.2 * width, width)
    b = two_body_decay([P.NuE, P.Gamma], 0.3 * width, width)
    signature = a.GetPossibleSignatures()[0]
    generator, weighter, collection = make_injector_and_weighter(
        [a, b], [signature], energy=energy, mixture=mixture
    )
    events = [generator.GenerateEvent() for _ in range(32)]
    assert generator.InjectionAttempts() == 32
    for event in events:
        assert len(event.tree) == 1
        record = event.tree[0].record
        assert record.signature == signature
        assert collection.TotalDecayWidthAllFinalStates(record) == width
        assert inj.SignatureProbability(
            generator.GetDetectorModel(), collection, record
        ) == pytest.approx(0.2, rel=2e-12, abs=0)
        assert weighter.EventWeight(event) == pytest.approx(0.2 / 32, rel=2e-12, abs=0)
        assert weighter.EventWeightWithBreakdown(event).total == weighter.EventWeight(
            event
        )


def test_signature_not_generated_has_zero_generation_probability():
    a = two_body_decay([P.NuMu, P.Gamma], 0.2e-16, 1e-16)
    b = two_body_decay([P.NuE, P.Gamma], 0.3e-16, 1e-16)
    generator, weighter, _ = make_injector_and_weighter([a, b], a.GetPossibleSignatures(), n=8)
    process_weighter = inj.PrimaryProcessWeighter(
        weighter.GetPrimaryPhysicalProcess(),
        generator.GetPrimaryProcess(),
        generator.GetDetectorModel(),
    )
    for _ in range(8):
        record = generator.GenerateEvent().tree[0].record
        record.signature = b.GetPossibleSignatures()[0]
        datum = dc.InteractionTreeDatum(record)
        assert process_weighter.GenerationProbability(datum) == 0.0


def test_unrestricted_generation_conditions_on_all_modeled_signatures():
    a = two_body_decay([P.NuMu, P.Gamma], 0.2e-16, 1e-16)
    b = two_body_decay([P.NuE, P.Gamma], 0.3e-16, 1e-16)
    generator, weighter, _ = make_injector_and_weighter([a, b], n=256)
    events = [generator.GenerateEvent() for _ in range(256)]
    seen = {tuple(event.tree[0].record.signature.secondary_types) for event in events}
    assert len(seen) == 2
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(0.5 / 256, rel=2e-12, abs=0)


def test_setter_keeps_previous_lists_after_error():
    model = two_body_decay([P.NuMu, P.Gamma], 1e-16, 1e-16)
    signature = model.GetPossibleSignatures()[0]
    generator, _, _ = make_injector_and_weighter([model], [signature])
    process = generator.GetPrimaryProcess()
    foreign = two_body_decay([P.NuE, P.Gamma], 1e-16, 1e-16).GetPossibleSignatures()[0]
    errors = ["empty", "twice", "belongs to no interaction model"]
    for invalid, error in zip(([], [signature, signature], [foreign]), errors):
        with pytest.raises(utilities.ConfigurationError, match=error):
            process.SetGeneratedSignatures(invalid)
        assert process.GetGeneratedSignatures() == [signature]
    errors = ["twice", "belongs to no interaction model", "leave nothing to generate"]
    for invalid, error in zip(([signature, signature], [foreign], [signature]), errors):
        with pytest.raises(utilities.ConfigurationError, match=error):
            process.SetSkippedSignatures(invalid)
        assert process.GetSkippedSignatures() == []
        assert process.GetGeneratedSignatures() == [signature]
    process.SetGeneratedSignatures(None)
    assert process.GetGeneratedSignatures() is None
    assert process.GeneratesSignature(signature)


def test_skipped_signature_is_not_generated_and_weight_keeps_branch():
    a = two_body_decay([P.NuMu, P.Gamma], 0.2e-16, 1e-16)
    b = two_body_decay([P.NuE, P.Gamma], 0.3e-16, 1e-16)
    c = two_body_decay([P.NuTau, P.Gamma], 0.1e-16, 1e-16)
    sig = [m.GetPossibleSignatures()[0] for m in (a, b, c)]
    generator, weighter, _ = make_injector_and_weighter([a, b, c], n=256)
    process = generator.GetPrimaryProcess()
    process.SetSkippedSignatures([sig[1]])
    assert [process.GeneratesSignature(s) for s in sig] == [True, False, True]
    events = [generator.GenerateEvent() for _ in range(256)]
    seen = {tuple(e.tree[0].record.signature.secondary_types) for e in events}
    assert seen == {(P.NuMu, P.Gamma), (P.NuTau, P.Gamma)}
    # The two generated branches together carry 0.3 of the parent width.
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(0.3 / 256, rel=2e-12, abs=0)
    assert sum(weighter.EventWeight(e) for e in events) == pytest.approx(0.3, rel=1e-10)

    # Only one list is in force: the generated list empties the skipped list.
    with pytest.warns(UserWarning, match="discards the skipped signatures"):
        process.SetGeneratedSignatures([sig[0]])
    assert process.GetSkippedSignatures() == []
    assert [process.GeneratesSignature(s) for s in sig] == [True, False, False]
    generator.ResetInjectedEvents()
    events = [generator.GenerateEvent() for _ in range(8)]
    for event in events:
        assert event.tree[0].record.signature == sig[0]
        assert weighter.EventWeight(event) == pytest.approx(0.2 / 8, rel=2e-12, abs=0)

    # The skipped list unsets the generated list.
    with pytest.warns(UserWarning, match="discards the generated signatures"):
        process.SetSkippedSignatures([sig[2]])
    assert process.GetGeneratedSignatures() is None
    assert [process.GeneratesSignature(s) for s in sig] == [True, True, False]


def test_generated_signatures_apply_to_scattering(tmp_path):
    # A parent that can scatter on argon or decay. Skipping the decay makes
    # every event a scatter; the weight keeps the physical share of scattering.
    materials = tmp_path / "materials.dat"
    densities = tmp_path / "densities.dat"
    materials.write_text("ARGON 1\n1000180400 1\n")
    densities.write_text(
        "object sphere 0 0 0 0 0 0 100 active ARGON constant 1.4\ndetector 0 0 0\n"
    )
    detector = siren.detector.DetectorModel()
    detector.LoadMaterialModel(str(materials))
    detector.LoadDetectorModel(str(densities))
    argon = P.Ar40Nucleus
    sigma = 1e-24  # cm^2
    width = 1e-16  # GeV
    mass, energy = 1.0, 2.0
    scatter = xs.TrivialCrossSection(sigma, [P.N4], [argon])
    decay = two_body_decay([P.NuMu, P.Gamma], width, width)
    collection = xs.InteractionCollection(P.N4, [scatter], [decay])
    process = inj.PrimaryInjectionProcess(P.N4, collection)
    process.weighting_mode = inj.VertexWeightingMode.Fixed()
    process.distributions = [
        dist.PrimaryMass(mass),
        dist.Monoenergetic(energy),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(Vector3D(0, 0, 1)),
        dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
    ]
    process.SetSkippedSignatures(decay.GetPossibleSignatures())
    physical = inj.PhysicalProcess(P.N4, collection)
    physical.weighting_mode = process.weighting_mode
    physical.distributions = process.distributions
    generator = inj._Injector(16, detector, process, utilities.SIREN_random(5))
    weighter = inj._Weighter([generator], detector, physical)
    events = [generator.GenerateEvent() for _ in range(16)]

    density = detector.GetParticleDensity(
        siren.detector.DetectorPosition(Vector3D()), argon)  # 1/cm^3
    scatter_density = density * sigma  # 1/cm
    momentum = math.sqrt(energy**2 - mass**2)
    hbarc_cm = utilities.Constants.hbarc / utilities.Constants.cm  # GeV cm
    decay_density = width * mass / momentum / hbarc_cm  # 1/cm
    expected = scatter_density / (scatter_density + decay_density) / 16
    for event in events:
        assert event.tree[0].record.signature.target_type == argon
        assert weighter.EventWeight(event) == pytest.approx(expected, rel=1e-9, abs=0)


def test_physical_collection_is_not_changed_by_the_generated_signatures():
    a = two_body_decay([P.NuMu, P.Gamma], 0.2e-16, 1e-16)
    b = two_body_decay([P.NuE, P.Gamma], 0.3e-16, 1e-16)
    generator, _, collection = make_injector_and_weighter([a, b], a.GetPossibleSignatures())
    assert collection == xs.InteractionCollection(P.N4, [a, b])


def test_generated_signatures_survive_archive_and_pickle(tmp_path, record_state):
    a = two_body_decay([P.NuMu, P.Gamma], 0.2e-16, 1e-16)
    b = two_body_decay([P.NuE, P.Gamma], 0.3e-16, 1e-16)
    signature = a.GetPossibleSignatures()[0]
    generator, weighter, _ = make_injector_and_weighter([a, b], [signature], mixture=True)
    for _ in range(3):
        generator.GenerateEvent()
    path = str(tmp_path / "selected.injector")
    generator.SaveInjector(path)
    restored = inj._Injector(32, path, utilities.SIREN_random(1))
    copied = pickle.loads(pickle.dumps(generator))
    weights_path = str(tmp_path / "selected")
    weighter.SaveWeighter(weights_path)
    loaded_weighter = inj._Weighter([], weights_path)
    for _ in range(4):
        original = generator.GenerateEvent()
        assert (
            record_state(original)
            == record_state(restored.GenerateEvent())
            == record_state(copied.GenerateEvent())
        )
        assert loaded_weighter.EventWeight(original) == pytest.approx(
            0.2 / 3, rel=2e-12, abs=0
        )
    assert restored.GetPrimaryProcess().GetGeneratedSignatures() == [signature]
    assert copied.GetPrimaryProcess().GetGeneratedSignatures() == [signature]


class WidthOverride(xs.Decay):
    def __init__(self, model, partial=None, modeled=None, parent=0.0):
        super().__init__()
        self.model, self.partial, self.modeled, self.parent = (
            model,
            partial,
            modeled,
            parent,
        )

    def TotalDecayWidth(self, record):
        return (
            self.model.TotalDecayWidth(record) if self.partial is None else self.partial
        )

    def TotalDecayWidthAllFinalStates(self, record):
        return (
            self.model.TotalDecayWidthAllFinalStates(record)
            if self.modeled is None
            else self.modeled
        )

    def ParentDecayWidth(self, record):
        return self.parent

    def GetPossibleSignatures(self):
        return self.model.GetPossibleSignatures()

    def GetPossibleSignaturesFromParent(self, parent):
        return self.model.GetPossibleSignaturesFromParent(parent)

    def SecondaryMasses(self, types):
        return self.model.SecondaryMasses(types)

    def MeasureForSignature(self, signature):
        return self.model.MeasureForSignature(signature)

    def TopologyForSignature(self, signature):
        return self.model.TopologyForSignature(signature)

    def FinalStateProbability(self, record):
        return self.model.FinalStateProbability(record)

    def DifferentialDecayWidth(self, record):
        return self.TotalDecayWidth(record) * self.FinalStateProbability(record)

    def SampleFinalState(self, record, random):
        return self.model.SampleFinalState(record, random)

    def DensityVariables(self):
        return self.model.DensityVariables()

    def equal(self, other):
        return self is other


@pytest.mark.parametrize("bad", [-1.0, math.inf, math.nan])
@pytest.mark.parametrize("field", ["partial", "modeled"])
@pytest.mark.parametrize("selected", [False, True])
def test_invalid_width_is_visible_even_for_a_signature_not_generated(bad, field, selected):
    a = two_body_decay([P.NuMu, P.Gamma], 0.2e-16, 1e-16)
    b = WidthOverride(two_body_decay([P.NuE, P.Gamma], 0.3e-16, 1e-16), **{field: bad})
    selected_model = b if selected else a
    generator, _, _ = make_injector_and_weighter([a, b], selected_model.GetPossibleSignatures())
    with pytest.raises(utilities.ConfigurationError, match="is negative or not finite"):
        generator.GenerateEvent()


def test_one_declared_parent_width_sets_lifetime_for_all_models():
    a = WidthOverride(two_body_decay([P.NuMu, P.Gamma], 0.1e-16, 1e-16), parent=1e-16)
    b = WidthOverride(two_body_decay([P.NuE, P.Gamma], 0.9e-16, 1e-16))
    generator, weighter, collection = make_injector_and_weighter([a, b], a.GetPossibleSignatures())
    events = [generator.GenerateEvent() for _ in range(32)]
    assert collection.ParentDecayWidth(events[0].tree[0].record) == 1e-16
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(0.1 / 32, rel=2e-12, abs=0)


def test_darknews_subclass_keeps_its_declared_parent_width():
    class RareDecay(xs.DarkNewsDecay):
        def ParentDecayWidth(self, record):
            return 1e-16

        def TotalDecayWidthAllFinalStates(self, record):
            return 0.1e-16

    model = RareDecay()
    collection = xs.InteractionCollection(P.N4, [model])
    record = dc.InteractionRecord()
    record.signature.primary_type = P.N4
    assert collection.ParentDecayWidth(record) == 1e-16
    assert collection.TotalDecayWidthAllFinalStates(record) == 1e-16


def test_total_width_not_evaluated_without_parent_width():
    # A moving parent, fixed vertex weighting and no declared parent width:
    # nothing needs the total width of the parent.
    class TotalWidthForbidden(WidthOverride):
        def TotalDecayWidthAllFinalStates(self, record):
            raise AssertionError("The total width was evaluated")

    model = TotalWidthForbidden(two_body_decay([P.NuMu, P.Gamma], 1e-16, 1e-16))
    generator, weighter, _ = make_injector_and_weighter([model])
    events = [generator.GenerateEvent() for _ in range(32)]
    for event in events:
        assert weighter.EventWeight(event) == pytest.approx(1 / 32, rel=2e-12, abs=0)

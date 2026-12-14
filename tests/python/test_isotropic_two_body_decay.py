"""IsotropicTwoBodyDecay: widths, density, defaults and the weight it gives."""

import math
import pickle

import pytest
import siren

ParticleType = siren.dataclasses.Particle.ParticleType
PI0_MASS = siren.dataclasses.GetParticleMass(ParticleType.Pi0)  # GeV
PI0_MOMENTUM = 0.2  # GeV, momentum of the moving pi0 in these tests
HBARC = siren.utilities.Constants.hbarc  # GeV m
PER_CM_TO_PER_M = 100.0


def pi0_decay(partial_width=2e-9, parent_width=8e-9):
    signature = siren.dataclasses.InteractionSignature()
    signature.primary_type = ParticleType.Pi0
    signature.target_type = ParticleType.Decay
    signature.secondary_types = [ParticleType.Gamma] * 2
    return siren.interactions.IsotropicTwoBodyDecay(signature, partial_width, parent_width)


def make_record(model, momentum=PI0_MOMENTUM):
    r = siren.dataclasses.InteractionRecord()
    r.signature = model.GetPossibleSignatures()[0]
    r.primary_mass = PI0_MASS
    r.primary_momentum = [math.hypot(r.primary_mass, momentum), 0, 0, momentum]
    r.secondary_masses = model.SecondaryMasses(r.signature.secondary_types)
    r.secondary_momenta = [[0.0] * 4 for _ in r.secondary_masses]
    r.secondary_helicities = [0.0] * len(r.secondary_masses)
    return r


def make_process_weighter(collection, propagated, detector=None):
    """Weighter of one primary pi0 process, with the same vertex mode on both sides."""
    physical = siren.injection.PhysicalProcess(ParticleType.Pi0, collection)
    injection = siren.injection.PrimaryInjectionProcess(ParticleType.Pi0, collection)
    mode = (
        siren.injection.VertexWeightingMode.Propagated()
        if propagated
        else siren.injection.VertexWeightingMode.Fixed()
    )
    physical.weighting_mode = mode
    injection.weighting_mode = mode
    return siren.injection.PrimaryProcessWeighter(
        physical, injection, detector or siren.detector.DetectorModel()
    )


def test_density_widths_sample_and_pickle():
    model = pi0_decay()
    restored = pickle.loads(pickle.dumps(model))
    assert model == restored
    assert model != pi0_decay(1e-9)
    record = make_record(model, momentum=0.0)
    physical = siren.injection.PhysicalDecayProposal(restored, record.signature)
    physical.Sample(siren.utilities.SIREN_random(44), None, record)
    assert record.secondary_momenta[0][0] == pytest.approx(record.primary_mass / 2)
    assert physical.Density(None, record) == pytest.approx(1 / (4 * math.pi))
    assert restored.TotalDecayWidth(record) == 2e-9
    assert restored.TotalDecayWidthAllFinalStates(record) == 2e-9
    assert restored.ParentDecayWidth(ParticleType.Pi0) == 8e-9
    assert restored.ParentDecayWidth(ParticleType.PiPlus) == 0
    assert restored.DifferentialDecayWidth(record) == pytest.approx(
        2e-9 / (4 * math.pi)
    )
    record.signature.primary_type = ParticleType.NuMu
    assert restored.TotalDecayWidth(record) == 0
    assert restored.FinalStateProbability(record) == 0


@pytest.mark.parametrize("energy_offset,accepted", [(1e-3, False), (1e-6, True)])
def test_parent_off_its_mass_shell(energy_offset, accepted):
    # The parent energy may differ from sqrt(m^2 + p^2) by a relative 2e-5,
    # so that energies read from a file with rounding still count as on shell.
    model = pi0_decay()
    record = make_record(model)
    record.primary_momentum = [
        record.primary_momentum[0] * (1 + energy_offset), 0, 0, PI0_MOMENTUM]
    proposal = siren.injection.PhysicalDecayProposal(model, record.signature)
    if accepted:
        assert model.FinalStateProbability(record) == pytest.approx(1 / (4 * math.pi))
        proposal.Sample(siren.utilities.SIREN_random(5), None, record)
    else:
        assert model.FinalStateProbability(record) == 0
        with pytest.raises(siren.utilities.InjectionFailure, match="mass shell"):
            proposal.Sample(siren.utilities.SIREN_random(5), None, record)


@pytest.mark.parametrize(
    "partial_width,parent_width", [(0.0, 1.0), (-1.0, 2.0), (2.0, 1.0), (1.0, math.inf)]
)
def test_invalid_widths_rejected(partial_width, parent_width):
    with pytest.raises(siren.utilities.ConfigurationError, match="width"):
        pi0_decay(partial_width, parent_width)


def test_defaults_and_explicit_masses_and_helicities():
    signature = siren.dataclasses.InteractionSignature()
    signature.primary_type = ParticleType.PiPlus
    signature.target_type = ParticleType.Decay
    signature.secondary_types = [ParticleType.MuPlus, ParticleType.NuMu]
    record = siren.dataclasses.InteractionRecord()
    record.signature = signature

    # Without a parent width the model declares none, and the widths add.
    model = siren.interactions.IsotropicTwoBodyDecay(signature, 2e-17)
    assert model.ParentDecayWidth(ParticleType.PiPlus) == 0
    assert model.SecondaryMasses(signature.secondary_types) == [
        siren.dataclasses.GetParticleMass(ParticleType.MuPlus), 0.0]
    assert model.SecondaryHelicities(record) == [0.0, 0.0]
    collection = siren.interactions.InteractionCollection(ParticleType.PiPlus, [model])
    assert collection.TotalDecayWidthAllFinalStates(record) == 2e-17

    explicit = siren.interactions.IsotropicTwoBodyDecay(
        signature, 2e-17, masses=[0.1, 0.0], helicities=[-0.5, -0.5])
    assert explicit.SecondaryMasses(signature.secondary_types) == [0.1, 0.0]
    assert explicit.SecondaryHelicities(record) == [-0.5, -0.5]
    assert explicit != model
    restored = pickle.loads(pickle.dumps(explicit))
    assert restored == explicit
    assert restored.SecondaryHelicities(record) == [-0.5, -0.5]

    for bad in ({"masses": [0.1]}, {"helicities": [0.0] * 3}, {"masses": [-1.0, 0.0]},
                {"parent_width": 0.0}):
        with pytest.raises(siren.utilities.ConfigurationError):
            siren.interactions.IsotropicTwoBodyDecay(signature, 2e-17, **bad)
    signature.secondary_types = [ParticleType.MuPlus, ParticleType.NuMu, ParticleType.Gamma]
    with pytest.raises(siren.utilities.ConfigurationError, match="two daughters"):
        siren.interactions.IsotropicTwoBodyDecay(signature, 2e-17)


@pytest.mark.parametrize("branch", [1e-6, 0.1, 1.0])
@pytest.mark.parametrize("propagated", [False, True])
def test_branching_and_lifetime_are_separate(branch, propagated):
    # The exponential flight integral, computed here by hand, with the angular density 1/4pi.
    width = 1e-16
    model = pi0_decay(branch * width, width)
    r = make_record(model)
    collection = siren.interactions.InteractionCollection(ParticleType.Pi0, [model])
    weighter = make_process_weighter(collection, propagated)
    bounds = (siren.math.Vector3D(0, 0, 0), siren.math.Vector3D(0, 0, 2))
    r.interaction_vertex = [0, 0, 0.3]
    length = PI0_MOMENTUM / r.primary_mass * HBARC / width  # m
    assert collection.TotalDecayWidthAllFinalStates(r) == width
    assert collection.TotalDecayLengthAllFinalStates(r) == pytest.approx(
        length, rel=1e-9
    )
    expected = branch / (4 * math.pi)
    if propagated:
        expected *= math.exp(-0.3 / length) / length
    assert weighter.PhysicalProbability(bounds, r) == pytest.approx(
        expected, rel=1e-8, abs=0
    )


def test_shared_parent_width_once_and_too_large_modeled_widths():
    a = pi0_decay(0.7e-16, 1e-16)
    sig = a.GetPossibleSignatures()[0]
    sig.secondary_types = [ParticleType.EMinus, ParticleType.EPlus]
    b = siren.interactions.IsotropicTwoBodyDecay(sig, 0.3e-16, 1e-16)
    collection = siren.interactions.InteractionCollection(ParticleType.Pi0, [a, b])
    r = make_record(a)
    assert collection.TotalDecayWidthAllFinalStates(r) == 1e-16
    single = siren.interactions.InteractionCollection(
        ParticleType.Pi0, [pi0_decay(1e-16, 1e-16)]
    )
    assert collection.TotalDecayLengthAllFinalStates(
        r
    ) == single.TotalDecayLengthAllFinalStates(r)
    bad = siren.interactions.InteractionCollection(ParticleType.Pi0, [a, a])
    with pytest.raises(siren.utilities.ConfigurationError, match="exceed the declared parent width"):
        bad.CheckDecayWidths(r)


def test_different_parent_widths_rejected_when_collection_is_built():
    # The widths are exact in binary, so the error message prints them as written here.
    models = [pi0_decay(0.125, 0.25), pi0_decay(0.125, 0.5)]
    with pytest.raises(siren.utilities.ConfigurationError) as error:
        siren.interactions.InteractionCollection(ParticleType.Pi0, models)
    assert "different parent widths" in str(error.value)
    assert "0.25 GeV" in str(error.value)
    assert "0.5 GeV" in str(error.value)


@pytest.mark.parametrize("propagated", [False, True])
def test_omitted_decay_width_with_material_competition(tmp_path, propagated):
    # Scattering and decay interaction densities, both in 1/m, computed here by hand.
    materials = tmp_path / "materials.dat"
    densities = tmp_path / "densities.dat"
    materials.write_text("ARGON 1\n1000180400 1\n")
    densities.write_text(
        "object sphere 0 0 0 0 0 0 100 active ARGON constant 1.4\ndetector 0 0 0\n"
    )
    detector = siren.detector.DetectorModel()
    detector.LoadMaterialModel(str(materials))
    detector.LoadDetectorModel(str(densities))
    model = pi0_decay(0.1e-16, 1e-16)
    r = make_record(model)
    r.interaction_vertex = [0, 0, 0.3]
    argon = ParticleType.Ar40Nucleus
    sigma = 1e-24  # cm^2
    scattering = siren.interactions.TrivialCrossSection(sigma, [ParticleType.Pi0], [argon])
    collection = siren.interactions.InteractionCollection(
        ParticleType.Pi0, [scattering], [model]
    )
    weighter = make_process_weighter(collection, propagated, detector)
    argon_density = detector.GetParticleDensity(
        siren.detector.DetectorPosition(siren.math.Vector3D()), argon
    )  # 1/cm^3
    decay_density = 1e-16 * r.primary_mass / PI0_MOMENTUM / HBARC
    total_density = PER_CM_TO_PER_M * argon_density * sigma + decay_density
    expected = 0.1 * decay_density / total_density / (4 * math.pi)
    if propagated:
        expected *= total_density * math.exp(-0.3 * total_density)
    assert weighter.PhysicalProbability(
        (siren.math.Vector3D(), siren.math.Vector3D(0, 0, 2)), r
    ) == pytest.approx(expected, rel=1e-10, abs=0)


def test_stationary_fixed_rare_decay_retains_branch():
    model = pi0_decay(0.1e-16, 1e-16)
    r = make_record(model, 0.0)
    collection = siren.interactions.InteractionCollection(ParticleType.Pi0, [model])
    weighter = make_process_weighter(collection, propagated=False)
    assert weighter.PhysicalProbability(
        (siren.math.Vector3D(), siren.math.Vector3D(0, 0, 2)), r
    ) == pytest.approx(0.1 / (4 * math.pi))

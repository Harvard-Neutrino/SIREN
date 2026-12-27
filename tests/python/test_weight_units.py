"""Stated units: densities, normalizations, models and the unit of the weight."""

import math
import re
import warnings

import pytest

import siren
from siren import distributions as d, interactions
from siren.errors import ConfigurationError, UnstatedUnitWarning
from siren.math import Vector3D
from test_injector_api import _load_ccm_detector

PT = siren.dataclasses.ParticleType


# ---- A normalization with a stated unit ----

def test_normalization_constant_keeps_the_stated_unit():
    assert d.NormalizationConstant(2.0, unit="m^-2").normalization_unit == "m^-2"
    assert d.NormalizationConstant(2.0, "s^-1 m^-2").normalization_unit == "m^-2 s^-1"
    assert d.NormalizationConstant(2.0, unit="1").normalization_unit == "1"
    assert d.NormalizationConstant(2.0).normalization_unit == ""


def test_the_value_is_not_converted():
    assert d.NormalizationConstant(2.0, unit="m^-2").normalization == 2.0


@pytest.mark.parametrize("unit, use, factor", [
    ("cm^-2", "m^-2", "1 cm^-2 = 10000 m^-2"),
    ("cm^-2 s^-1", "m^-2 s^-1", "1 cm^-2 s^-1 = 10000 m^-2 s^-1"),
    ("km^-2", "m^-2", "1 km^-2 = 1e-06 m^-2"),
    ("MeV^-1 m^-2", "m^-2 GeV^-1", "= 1000 m^-2 GeV^-1"),
])
def test_another_unit_is_refused_with_the_unit_to_use(unit, use, factor):
    with pytest.raises(ConfigurationError) as error:
        d.NormalizationConstant(2.0, unit=unit)
    message = str(error.value)
    assert "Give the value in " + use in message
    assert factor in message


@pytest.mark.parametrize("unit", ["", "1/m^2", "m^x", "m^-2.5", "Gev^-1", "M^-2"])
def test_text_that_is_not_a_unit_is_refused(unit):
    with pytest.raises(ConfigurationError, match="cannot be read"):
        d.NormalizationConstant(2.0, unit=unit)


def test_the_unit_can_be_stated_after_construction():
    spectrum = d.PowerLaw(2.0, 0.5, 5.0)
    spectrum.normalization = 3.0
    assert spectrum.normalization_unit == ""
    spectrum.normalization_unit = "m^-2 POT^-1"
    assert spectrum.normalization_unit == "m^-2 POT^-1"
    with pytest.raises(ConfigurationError, match="Give the value in m\\^-2"):
        spectrum.normalization_unit = "cm^-2"
    assert spectrum.normalization_unit == "m^-2 POT^-1"


# ---- The density unit of the built-in distributions ----

@pytest.mark.parametrize("make, unit", [
    (lambda: d.PowerLaw(2.0, 1.0, 10.0), "GeV^-1"),
    (lambda: d.PowerLaw(2.0, 3.0, 3.0), "1"),
    (lambda: d.Monoenergetic(1.0), "1"),
    (lambda: d.TabulatedFluxDistribution([1.0, 2.0, 3.0], [1.0, 1.0, 1.0], True), "GeV^-1"),
    (lambda: d.IsotropicDirection(), "sr^-1"),
    (lambda: d.Cone(Vector3D(0, 0, 1), 0.1), "sr^-1"),
    (lambda: d.FixedDirection(Vector3D(0, 0, 1)), "1"),
    (lambda: d.PrimaryMass(0), "1"),
    (lambda: d.PrimaryNeutrinoHelicityDistribution(), "1"),
    (lambda: d.NormalizationConstant(1.0), "1"),
    (lambda: d.PointSourcePositionDistribution(Vector3D(0, 0, 0), 25.0), "m^-1"),
    (lambda: d.ColumnDepthPositionDistribution(600.0, 600.0, d.LeptonDepthFunction()), "m^-3"),
    (lambda: d.SecondaryPhysicalVertexDistribution(), "m^-1"),
    (lambda: d.SecondaryBoundedVertexDistribution(), "m^-1"),
])
def test_built_in_distributions_state_their_density_unit(make, unit):
    assert make().density_unit == unit


# ---- The unit of the weight ----

class _FlatEnergy(d.PrimaryEnergyDistribution):
    """Uniform between 0.5 and 5 GeV. States no unit."""

    def __init__(self):
        d.PrimaryEnergyDistribution.__init__(self)

    def SampleEnergy(self, rand, detector_model, interactions, record):
        return rand.Uniform(0.5, 5.0)

    def GenerationProbability(self, detector_model, interactions, record):
        return 1.0 / 4.5 if 0.5 <= record.primary_momentum[0] <= 5.0 else 0.0


class _FlatEnergyPerGeV(_FlatEnergy):
    density_unit = "GeV^-1"


class _FlatEnergyPerMeV(_FlatEnergy):
    density_unit = "MeV^-1"


def test_a_python_distribution_states_its_unit_as_a_class_attribute():
    assert _FlatEnergy().density_unit == ""
    assert _FlatEnergyPerGeV().density_unit == "GeV^-1"

    class Inherits(_FlatEnergyPerGeV):
        pass

    assert Inherits().density_unit == "GeV^-1"


def _injector():
    """Muon neutrinos from a point, generated in energy, direction and path length."""
    primary = siren.Vertex(
        PT.NuMu, interactions.DummyCrossSection(),
        distributions=[
            d.PrimaryMass(0),
            d.PowerLaw(2.0, 0.5, 5.0),
            d.PrimaryNeutrinoHelicityDistribution(),
            d.IsotropicDirection(),
            d.PointSourcePositionDistribution(Vector3D(0, 0, 0), 25.0),
        ])
    return siren.Injector(
        detector=_load_ccm_detector(), primary=primary,
        events=3, max_attempts=5000, seed=71)


def _flux(*more):
    """A normalized spectrum and direction, as objects of their own."""
    return [d.PowerLaw(2.0, 0.5, 5.0), d.IsotropicDirection(), *more]


# weight_unit states this after the unit of the weight.
_MODEL_UNITS = "; cross sections in cm^2, decay widths in GeV"


def _unit_without_warning(weighter):
    """The unit at the start of weight_unit, which must give no warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", UnstatedUnitWarning)
        text = weighter.weight_unit
    assert text.endswith(_MODEL_UNITS)
    return text[:-len(_MODEL_UNITS)]


def test_without_a_flux_the_generated_variables_remain():
    # Position along the path cancels; energy and solid angle do not.
    assert _unit_without_warning(siren.Weighter(_injector())) == "GeV sr"


def test_a_normalized_flux_cancels_the_generated_variables():
    weighter = siren.Weighter(_injector(), physical_distributions=_flux())
    assert _unit_without_warning(weighter) == "1"


def test_the_unit_of_the_normalization_goes_to_the_weight():
    flux = _flux(d.NormalizationConstant(3.0, unit="m^-2 s^-1"))
    weighter = siren.Weighter(_injector(), physical_distributions=flux)
    assert _unit_without_warning(weighter) == "m^-2 s^-1"


def test_a_normalization_without_a_unit_warns_and_is_named():
    weighter = siren.Weighter(
        _injector(), physical_distributions=_flux(d.NormalizationConstant(3.0)))
    with pytest.warns(UnstatedUnitWarning, match="the normalization of NormalizationConstant"):
        unit = weighter.weight_unit
    assert unit == ("1" + _MODEL_UNITS
                    + "; no unit is stated for the normalization of NormalizationConstant")
    tree = list(weighter.injectors[0].generate(on_shortfall="raise"))[0]
    lines = str(weighter.engine.EventWeightWithBreakdown(tree)).splitlines()
    assert lines[3] == "No unit is stated for: the normalization of NormalizationConstant"


def test_a_python_distribution_without_a_unit_warns_and_is_named():
    weighter = siren.Weighter(
        _injector(), physical_distributions=[_FlatEnergy(), d.IsotropicDirection()])
    with pytest.warns(UnstatedUnitWarning, match="_FlatEnergy"):
        unit = weighter.weight_unit
    assert unit == "GeV" + _MODEL_UNITS + "; no unit is stated for _FlatEnergy"


def test_a_python_distribution_can_state_its_unit():
    weighter = siren.Weighter(
        _injector(), physical_distributions=[_FlatEnergyPerGeV(), d.IsotropicDirection()])
    assert _unit_without_warning(weighter) == "1"


def test_a_python_distribution_in_another_unit_is_refused():
    weighter = siren.Weighter(
        _injector(), physical_distributions=[_FlatEnergyPerMeV(), d.IsotropicDirection()])
    with pytest.raises(ConfigurationError) as error:
        weighter.weight_unit
    message = str(error.value)
    assert "_FlatEnergyPerMeV" in message
    assert "Give the value in GeV^-1" in message
    assert "1 MeV^-1 = 1000 GeV^-1" in message


def test_the_weights_do_not_depend_on_the_stated_unit():
    injector = _injector()
    trees = list(injector.generate(on_shortfall="raise"))
    stated = siren.Weighter(
        injector, physical_distributions=_flux(d.NormalizationConstant(3.0, unit="m^-2")))
    with pytest.warns(UnstatedUnitWarning):
        unstated = siren.Weighter(
            injector, physical_distributions=_flux(d.NormalizationConstant(3.0))).weight_all(trees)
    assert list(stated.weight_all(trees)) == list(unstated)


def test_the_breakdown_prints_the_units():
    injector = _injector()
    trees = list(injector.generate(on_shortfall="raise"))
    weighter = siren.Weighter(
        injector, physical_distributions=_flux(d.NormalizationConstant(3.0, unit="m^-2")))
    breakdown = weighter.engine.EventWeightWithBreakdown(trees[0])
    assert breakdown.unit.unit == "m^-2"
    assert breakdown.unit.unstated == [] and breakdown.unit.notes == []
    lines = str(breakdown).splitlines()
    assert lines[1] == "Unit of the weight: m^-2"
    assert lines[2] == "Units of the models: cross sections in cm^2, decay widths in GeV"

    def unit_of(name):
        return [line.split()[-1] for line in lines if line.strip().startswith(name)]

    assert unit_of("PowerLaw") == ["[GeV^-1]", "[GeV^-1]"]
    assert unit_of("IsotropicDirection") == ["[sr^-1]", "[sr^-1]"]
    assert unit_of("PointSourcePositionDistribution") == ["[m^-1]"]
    assert unit_of("normalization of the physical distributions") == ["[m^-2]"]
    assert "not stated" not in str(breakdown)


def test_the_breakdown_marks_a_unit_that_is_not_stated():
    injector = _injector()
    trees = list(injector.generate(on_shortfall="raise"))
    weighter = siren.Weighter(
        injector, physical_distributions=_flux(d.NormalizationConstant(3.0)))
    with pytest.warns(UnstatedUnitWarning):
        text = str(weighter.engine.EventWeightWithBreakdown(trees[0]))
    [line] = [line for line in text.splitlines()
              if line.strip().startswith("normalization of the physical distributions")]
    assert line.endswith("[unit not stated]")


def test_the_stated_unit_is_kept_in_a_saved_weighter(tmp_path):
    injector = _injector()
    list(injector.generate(on_shortfall="raise"))
    weighter = siren.Weighter(
        injector, physical_distributions=_flux(d.NormalizationConstant(3.0, unit="m^-2 s^-1")))
    path = tmp_path / "weighter.siren"
    siren.save(path, weighter)
    assert _unit_without_warning(siren.load(path)) == "m^-2 s^-1"


# ---- The injector ----

def _injector_generating(spectrum):
    """The injector above with `spectrum` as its generation spectrum."""
    primary = siren.Vertex(
        PT.NuMu, interactions.DummyCrossSection(),
        distributions=[
            d.PrimaryMass(0),
            spectrum,
            d.PrimaryNeutrinoHelicityDistribution(),
            d.IsotropicDirection(),
            d.PointSourcePositionDistribution(Vector3D(0, 0, 0), 25.0),
        ])
    return siren.Injector(
        detector=_load_ccm_detector(), primary=primary,
        events=3, max_attempts=5000, seed=72)


def test_an_injector_with_stated_units_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error", UnstatedUnitWarning)
        assert _injector_generating(_FlatEnergyPerGeV()).engine.UnstatedUnits() == []


def test_an_injector_warns_about_a_generation_density_without_a_unit():
    injector = _injector_generating(_FlatEnergy())
    with pytest.warns(UnstatedUnitWarning, match="No unit is stated for: _FlatEnergy"):
        engine = injector.engine
    assert engine.UnstatedUnits() == ["_FlatEnergy"]


def test_an_injector_refuses_a_generation_density_in_another_unit():
    injector = _injector_generating(_FlatEnergyPerMeV())
    with pytest.raises(ConfigurationError, match="Give the value in GeV\\^-1"):
        injector.engine


# ---- Cross sections and decay widths ----

class _Scattering(siren.CrossSectionModel):
    """Muon neutrino on a proton, isotropic. States no unit."""
    primary = "NuMu"
    target = "PPlus"
    secondaries = ("NuMu", "PPlus")
    measure = siren.Measure.SolidAngleRest()

    def total_cross_section(self, record):
        return 1e-38

    def differential_cross_section(self, record):
        return 1e-38 / (4.0 * math.pi)

    def sample(self, record, random):
        raise NotImplementedError("the tests of the units do not generate with this model")


class _ScatteringWithUnits(_Scattering):
    cross_section_unit = "cm^2"
    differential_cross_section_unit = "cm^2 sr^-1"


class _Decay(siren.DecayModel):
    """N4 to a photon and a light neutrino, isotropic. States no unit."""
    primary = "N4"
    secondaries = ("Gamma", "NuLight")
    measure = siren.Measure.SolidAngleRest()

    def partial_width(self):
        return 1e-16

    def differential_width(self, record):
        return 1e-16 / (4.0 * math.pi)

    def sample(self, record, random):
        self.sample_isotropic(record, random)


class _DecayWithUnits(_Decay):
    width_unit = "GeV"
    differential_width_unit = "GeV sr^-1"


def _n4_to_photon():
    signature = siren.dataclasses.InteractionSignature()
    signature.primary_type = PT.N4
    signature.target_type = PT.Decay
    signature.secondary_types = [PT.Gamma, PT.NuLight]
    return signature


def test_the_models_of_siren_state_cm2_and_gev():
    scattering = interactions.DummyCrossSection()
    assert scattering.cross_section_unit == "cm^2"
    # DummyCrossSection declares no measure, so its variables are not known.
    assert scattering.DifferentialCrossSectionUnit(scattering.GetPossibleSignatures()[0]) == "cm^2"

    decay = interactions.IsotropicTwoBodyDecay(_n4_to_photon(), 1e-16)
    assert decay.width_unit == "GeV"
    assert decay.DifferentialWidthUnit(_n4_to_photon()) == "GeV sr^-1"


def test_a_python_model_states_its_units_as_class_attributes():
    assert _Scattering().cross_section_unit == ""
    assert _ScatteringWithUnits().cross_section_unit == "cm^2"
    signature = _Scattering().GetPossibleSignatures()[0]
    assert _Scattering().DifferentialCrossSectionUnit(signature) == ""
    assert _ScatteringWithUnits().DifferentialCrossSectionUnit(signature) == "cm^2 sr^-1"

    assert _Decay().width_unit == ""
    assert _DecayWithUnits().width_unit == "GeV"
    assert _Decay().DifferentialWidthUnit(_n4_to_photon()) == ""
    assert _DecayWithUnits().DifferentialWidthUnit(_n4_to_photon()) == "GeV sr^-1"


def test_a_model_is_named_by_its_class():
    assert interactions.DummyCrossSection().Name() == "DummyCrossSection"
    assert interactions.IsotropicTwoBodyDecay(_n4_to_photon(), 1e-16).Name() == "IsotropicTwoBodyDecay"
    assert _Scattering().Name() == "_Scattering"
    assert _DecayWithUnits().Name() == "_DecayWithUnits"


def _injector_scattering_with(model):
    """The injector above with `model` as the cross section of the neutrino."""
    primary = siren.Vertex(
        PT.NuMu, model,
        distributions=[
            d.PrimaryMass(0),
            d.PowerLaw(2.0, 0.5, 5.0),
            d.IsotropicDirection(),
            d.PointSourcePositionDistribution(Vector3D(0, 0, 0), 25.0),
        ])
    return siren.Injector(
        detector=_load_ccm_detector(), primary=primary,
        events=3, max_attempts=5000, seed=73)


def _injector_decaying_with(model):
    """N4 of 3 GeV from a point, decaying within 25 m with `model`."""
    primary = siren.Vertex(
        "N4", model,
        distributions=[
            d.PrimaryMass(1.0),
            d.Monoenergetic(3.0),
            d.FixedDirection(Vector3D(0, 0, 1)),
            d.PointSourcePositionDistribution(Vector3D(0, 0, 0), 25.0),
        ])
    return siren.Injector(
        detector=_load_ccm_detector(), primary=primary,
        events=3, max_attempts=5000, seed=74)


@pytest.mark.parametrize("make, model, names", [
    (_injector_scattering_with, _Scattering,
     ["the cross section of NuMu (_Scattering)",
      "the differential cross section of NuMu (_Scattering)"]),
    (_injector_decaying_with, _Decay,
     ["the decay width of N4 (_Decay)",
      "the differential decay width of N4 (_Decay)"]),
])
def test_a_model_without_units_warns_in_the_injector_and_the_weighter(make, model, names):
    listed = ", ".join(names)
    injector = make(model())
    with pytest.warns(UnstatedUnitWarning, match=re.escape("No unit is stated for: " + listed)):
        engine = injector.engine
    assert engine.UnstatedUnits() == names

    weighter = siren.Weighter(injector)
    with pytest.warns(UnstatedUnitWarning, match=re.escape(listed)):
        unit = weighter.engine.GetWeightUnit()
    assert unit.unstated == names
    assert str(unit) == unit.unit + _MODEL_UNITS + "; no unit is stated for " + listed


def test_the_total_and_the_differential_unit_are_stated_separately():
    class OnlyTotal(_Scattering):
        cross_section_unit = "cm^2"

    class OnlyDifferential(_Decay):
        differential_width_unit = "GeV sr^-1"

    with pytest.warns(UnstatedUnitWarning):
        scattering = _injector_scattering_with(OnlyTotal()).engine
    assert scattering.UnstatedUnits() == ["the differential cross section of NuMu (OnlyTotal)"]
    with pytest.warns(UnstatedUnitWarning):
        decay = _injector_decaying_with(OnlyDifferential()).engine
    assert decay.UnstatedUnits() == ["the decay width of N4 (OnlyDifferential)"]


@pytest.mark.parametrize("make, model", [
    (_injector_scattering_with, _ScatteringWithUnits),
    (_injector_decaying_with, _DecayWithUnits),
])
def test_a_model_with_stated_units_does_not_warn(make, model):
    with warnings.catch_warnings():
        warnings.simplefilter("error", UnstatedUnitWarning)
        injector = make(model())
        assert injector.engine.UnstatedUnits() == []
        assert siren.Weighter(injector).engine.GetWeightUnit().unstated == []


@pytest.mark.parametrize("make, base, attribute, unit, expected", [
    (_injector_scattering_with, _ScatteringWithUnits, "cross_section_unit", "m^2",
     ["The cross section of NuMu (Model)", "Give the value in cm^2 ", "1 m^2 = 10000 cm^2."]),
    (_injector_scattering_with, _ScatteringWithUnits, "cross_section_unit", "GeV^-2",
     ["The cross section of NuMu (Model)", "Give the value in cm^2 "]),
    (_injector_decaying_with, _DecayWithUnits, "width_unit", "MeV",
     ["The decay width of N4 (Model)", "Give the value in GeV ", "1 MeV = 0.001 GeV."]),
    # The differential unit is the unit of the total per unit of the measure.
    (_injector_scattering_with, _ScatteringWithUnits, "differential_cross_section_unit", "m^2 sr^-1",
     ["The differential cross section of NuMu (Model)", "Give the value in cm^2 sr^-1 ",
      "1 m^2 sr^-1 = 10000 cm^2 sr^-1."]),
    (_injector_scattering_with, _ScatteringWithUnits, "differential_cross_section_unit", "cm^2",
     ["The differential cross section of NuMu (Model)", "Give the value in cm^2 sr^-1 "]),
    (_injector_scattering_with, _ScatteringWithUnits, "differential_cross_section_unit", "cm^2 GeV^-2",
     ["Give the value in cm^2 sr^-1 "]),
    (_injector_decaying_with, _DecayWithUnits, "differential_width_unit", "MeV sr^-1",
     ["The differential decay width of N4 (Model)", "Give the value in GeV sr^-1 ",
      "1 MeV sr^-1 = 0.001 GeV sr^-1."]),
    (_injector_decaying_with, _DecayWithUnits, "differential_width_unit", "GeV",
     ["Give the value in GeV sr^-1 "]),
])
def test_a_model_in_another_unit_is_refused(make, base, attribute, unit, expected):
    Model = type("Model", (base,), {attribute: unit})
    injector = make(Model())
    with pytest.raises(ConfigurationError) as error:
        injector.engine
    for text in expected:
        assert text in str(error.value)


@pytest.mark.parametrize("measure, unit", [
    (siren.Measure.SolidAngleRest(), "cm^2 sr^-1"),
    (siren.Measure.CosThetaRest(), "cm^2"),
    (siren.Measure.Q2(), "cm^2 GeV^-2"),
    (siren.Measure.Q2Phi(), "cm^2 GeV^-2 rad^-1"),
])
def test_the_differential_unit_follows_the_measure(measure, unit):
    Stated = type("Stated", (_ScatteringWithUnits,),
                  {"measure": measure, "differential_cross_section_unit": unit})
    assert _injector_scattering_with(Stated()).engine.UnstatedUnits() == []

    PerMeV2 = type("PerMeV2", (_ScatteringWithUnits,),
                   {"measure": measure, "differential_cross_section_unit": "cm^2 MeV^-2"})
    with pytest.raises(ConfigurationError, match=re.escape("Give the value in " + unit + " ")):
        _injector_scattering_with(PerMeV2()).engine


def test_a_model_without_a_measure_states_a_differential_unit_in_the_units_of_siren():
    # SIREN does not know the variables of this model. It checks only that
    # the stated unit is cm^2 times units it works in.
    PerGeV = type("PerGeV", (_ScatteringWithUnits,),
                  {"measure": None, "differential_cross_section_unit": "cm^2 GeV^-1"})
    assert _injector_scattering_with(PerGeV()).engine.UnstatedUnits() == []

    PerMeV = type("PerMeV", (_ScatteringWithUnits,),
                  {"measure": None, "differential_cross_section_unit": "cm^2 MeV^-1"})
    with pytest.raises(ConfigurationError) as error:
        _injector_scattering_with(PerMeV()).engine
    assert "Give the value in cm^2 GeV^-1 " in str(error.value)
    assert "1 cm^2 MeV^-1 = 1000 cm^2 GeV^-1." in str(error.value)

"""The Weighter states the physical side and reads the rest from its injectors."""

import gc
import weakref

import numpy as np
import pytest

import siren
from siren import distributions as d, injection, interactions
from siren.errors import ConfigurationError, NotSerializableError
from test_injector_api import _distributions, _load_ccm_detector, _depth_ge_1
from test_vertex_spec import _KeepAliveCrossSection

PT = siren.dataclasses.ParticleType


def _injector(*, chain=True, model=None):
    """A NuMu primary and, with `chain`, a NuMu secondary. Each has one model."""
    primary = siren.Vertex(
        PT.NuMu, model or interactions.DummyCrossSection(),
        distributions=_distributions(25.0))
    secondary = siren.Vertex(
        PT.NuMu, model or interactions.DummyCrossSection(),
        distributions=[d.SecondaryPhysicalVertexDistribution()])
    return injection.Injector(
        detector=_load_ccm_detector(), primary=primary,
        secondaries=[secondary] if chain else [],
        stopping_condition=_depth_ge_1 if chain else None,
        events=5, max_attempts=5000, seed=71)


def test_the_two_arguments_match_the_older_keywords():
    inj = _injector()
    flux = [d.NormalizationConstant(0.2)]
    model = interactions.DummyCrossSection()
    short = injection.Weighter(inj, physical_distributions=flux, physical_interactions={"NuMu": model})
    explicit = injection.Weighter(
        inj, primary_physical_distributions=flux,
        primary_interactions=[model], secondary_interactions={PT.NuMu: [model]})
    without_flux = injection.Weighter(inj, physical_interactions={PT.NuMu: [model]})
    trees = list(inj.generate(on_shortfall="raise", on_failure="raise"))
    assert all(len(tree.tree) == 2 for tree in trees)
    expected = explicit.weight_all(trees)
    assert np.all(expected > 0)
    np.testing.assert_array_equal(short.weight_all(trees), expected)
    np.testing.assert_allclose(expected / without_flux.weight_all(trees), 0.2, rtol=1e-12, atol=0)
    # The entry for NuMu applies to the primary and to the secondary of that type.
    assert short.engine.GetPrimaryPhysicalProcess().interactions.GetCrossSections()[0] is model
    assert short.engine.GetSecondaryPhysicalProcesses()[0].interactions.GetCrossSections()[0] is model
    # Generation keeps its own models.
    assert inj.engine.GetPrimaryProcess().interactions.GetCrossSections()[0] is inj.primary.interactions[0]


def test_without_arguments_the_weight_uses_the_generating_models_and_no_flux():
    inj = _injector()
    w = injection.Weighter(inj)
    assert w.primary_interactions[0] is inj.primary.interactions[0]
    assert w.secondary_interactions[PT.NuMu][0] is inj.secondaries[0].interactions[0]
    assert w.primary_physical_distributions == []
    assert w.secondary_physical_distributions == {}


def test_older_keywords_are_read_as_the_newer_arguments_with_a_warning():
    # The primary and the secondary of this injector are both NuMu.
    inj = _injector()
    model = interactions.DummyCrossSection()
    flux = d.NormalizationConstant(0.2, unit="m^-2")
    with pytest.warns(DeprecationWarning, match="primary_type, primary_interactions, "
                      "primary_physical_distributions of Weighter are older keywords"):
        w = injection.Weighter(
            inj, primary_type=PT.NuMu, primary_interactions=[model],
            primary_physical_distributions=[flux])
    assert w.primary_physical_distributions == [flux]
    assert w.secondary_physical_distributions == {}
    assert w.primary_interactions[0] is model
    assert w.secondary_interactions[PT.NuMu][0] is model

    with pytest.warns(DeprecationWarning, match="detector_model"):
        w = injection.Weighter(inj, detector_model=inj.detector_model)
    assert w.detector_model is inj.detector_model
    with pytest.warns(DeprecationWarning), \
            pytest.raises(ConfigurationError, match="the injectors generate NuMu"):
        injection.Weighter(inj, primary_type=PT.NuE)
    with pytest.warns(DeprecationWarning), \
            pytest.raises(TypeError, match="detector= or detector_model=, not both"):
        injection.Weighter(inj, detector=inj.detector_model, detector_model=inj.detector_model)


@pytest.mark.parametrize("raw", [False, True])
def test_keyword_and_cpp_injectors_give_their_generating_models(raw):
    spec = _injector(chain=False)
    inj = injection.Injector(
        detector=spec.detector_model, events=5,
        primary_type=PT.NuMu, primary_interactions=spec.primary.interactions,
        primary_injection_distributions=spec.primary.distributions)
    w = injection.Weighter(inj.engine if raw else inj)
    assert w.primary_interactions[0] is spec.primary.interactions[0]
    assert w.primary_physical_distributions == []
    assert w.secondary_physical_distributions == {}


def test_injectors_are_one_injector_or_one_list():
    inj = _injector(chain=False)
    assert injection.Weighter(inj).injectors == [inj]
    assert injection.Weighter([inj]).injectors == [inj]
    assert injection.Weighter(injectors=[inj]).injectors == [inj]
    with pytest.raises(TypeError):
        injection.Weighter(inj, inj)


def test_a_quantity_given_under_both_names_is_refused():
    inj = _injector(chain=False)
    with pytest.raises(TypeError, match="physical_distributions= or primary_physical_distributions="):
        injection.Weighter(inj, physical_distributions=[], primary_physical_distributions=[])
    with pytest.raises(TypeError, match="physical_interactions= or primary_interactions="):
        injection.Weighter(inj, physical_interactions={}, primary_interactions=inj.primary.interactions)
    with pytest.raises(TypeError, match="physical_interactions= or primary_interactions="):
        injection.Weighter(inj, physical_interactions={}, secondary_interactions={})


def test_physical_interactions_must_name_a_particle_of_the_injectors_and_give_models():
    inj = _injector(chain=False)
    with pytest.raises(ConfigurationError, match="not a particle type of the injectors"):
        injection.Weighter(inj, physical_interactions={"NuE": interactions.DummyCrossSection()})
    with pytest.raises(TypeError, match="must be a Decay, a CrossSection"):
        injection.Weighter(inj, physical_interactions={"NuMu": []})
    with pytest.raises(TypeError, match="needs an Injector or a list.*injector_keyword_form.md"):
        injection.Weighter()
    with pytest.raises(TypeError, match="needs an Injector or a list of Injectors"):
        injection.Weighter(None, physical_interactions={"NuMu": interactions.DummyCrossSection()})


def test_a_vertex_takes_no_physical_side():
    with pytest.raises(TypeError, match="physical_distributions"):
        siren.Vertex(PT.NuMu, interactions.DummyCrossSection(), physical_distributions=[])
    with pytest.raises(TypeError, match="physical_interactions"):
        siren.Vertex(PT.NuMu, interactions.DummyCrossSection(),
                     physical_interactions=interactions.DummyCrossSection())


def test_injectors_that_share_their_models_pool_without_further_arguments():
    model = interactions.DummyCrossSection()
    first, second = _injector(model=model), _injector(model=model)
    w = injection.Weighter([first, second], physical_distributions=[d.NormalizationConstant(0.2)])
    assert w.primary_interactions[0] is model
    assert w.secondary_interactions[PT.NuMu][0] is model


class _OtherCrossSection(_KeepAliveCrossSection):
    """A model that is not equal to a DummyCrossSection."""

    def equal(self, other):
        return self is other


def test_injectors_with_different_models_need_physical_interactions():
    first, second = _injector(), _injector(model=_OtherCrossSection())
    with pytest.raises(ConfigurationError, match="different interaction models for NuMu"):
        injection.Weighter([first, second])
    # The order of the injectors does not select the physics.
    with pytest.raises(ConfigurationError, match="different interaction models for NuMu"):
        injection.Weighter([second, first])
    chosen = first.primary.interactions[0]
    w = injection.Weighter([first, second], physical_interactions={"NuMu": chosen})
    assert w.primary_interactions[0] is chosen
    assert w.secondary_interactions[PT.NuMu][0] is chosen


def test_injectors_with_different_primary_types_are_refused():
    first = _injector(chain=False)
    other = injection.Injector(
        detector=first.detector_model, events=5,
        primary=siren.Vertex(PT.NuE, interactions.DummyCrossSection(),
                             distributions=_distributions(25.0)))
    with pytest.raises(ConfigurationError, match="different primary types"):
        injection.Weighter([first, other])


def test_weighter_keeps_its_own_lists_and_keeps_python_models_alive():
    inj = _injector()
    model = _KeepAliveCrossSection()
    ref = weakref.ref(model)
    flux = [d.NormalizationConstant(0.2)]
    w = injection.Weighter(inj, physical_distributions=flux, physical_interactions={"NuMu": [model]})
    flux.clear()
    inj.primary.interactions.clear()
    del model
    gc.collect()
    assert w.primary_interactions[0] is ref()
    assert w.secondary_interactions[PT.NuMu][0] is ref()
    assert ref().TotalCrossSection(None) == 1.0
    assert len(w.primary_physical_distributions) == 1
    with pytest.raises(NotSerializableError, match="Python subclass"):
        w._guard_serializable()


def test_an_injector_made_from_vertices_can_be_saved(tmp_path):
    inj = _injector(chain=False)
    siren.save(tmp_path / "injector.siren", inj)
    assert (tmp_path / "injector.siren").exists()


def test_a_saved_weighter_keeps_the_physical_side(tmp_path):
    inj = _injector(chain=False)
    trees = list(inj.generate(on_shortfall="raise", on_failure="raise"))
    w = injection.Weighter(inj, physical_distributions=[d.NormalizationConstant(0.2)])
    expected = w.weight_all(trees)
    siren.save(tmp_path / "weighter.siren", w)
    restored = siren.load(tmp_path / "weighter.siren")
    np.testing.assert_allclose(restored.weight_all(trees), expected, rtol=1e-12, atol=0)
    assert len(restored.primary_physical_distributions) == 1


def test_physical_distributions_of_a_secondary_give_a_warning():
    inj = _injector()
    weighter = injection.Weighter(
        inj, secondary_physical_distributions={PT.NuMu: [d.NormalizationConstant(2.0)]})
    with pytest.warns(RuntimeWarning, match="secondary_physical_distributions is not empty for NuMu"):
        weighter.engine

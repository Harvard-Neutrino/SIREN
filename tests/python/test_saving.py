"""siren.save and siren.load: the round trip, the header, and the warnings."""

import os
import pickle
import sys

import numpy as np
import pytest

import siren
from siren import saving
from siren.errors import NotSerializableError
from test_weighter_inheritance import _injector


def _factor(tree):
    """An event factor of an importable module."""
    return 2.0


@pytest.fixture
def run():
    injector = _injector(chain=False)
    trees = list(injector.generate(on_shortfall="raise"))
    weighter = siren.Weighter(injector, event_factor=_factor)
    return injector, weighter, trees


def test_round_trip_keeps_the_weights(tmp_path, run):
    injector, weighter, trees = run
    path = tmp_path / "run.siren"
    siren.save(path, {"injector": injector, "weighter": weighter})
    loaded = siren.load(path)
    assert set(loaded) == {"injector", "weighter"}
    assert loaded["weighter"].event_factor is _factor
    np.testing.assert_allclose(loaded["weighter"].weight_all(trees),
                               weighter.weight_all(trees), rtol=1e-12)
    assert sorted(os.listdir(tmp_path)) == ["run.siren"]


P = siren.particles


@pytest.mark.parametrize("particle, model, flux", [
    ("D0", lambda: siren.interactions.DMesonELoss(), None),
    ("D0", lambda: siren.interactions.CharmMesonDecay(primary_type=P.D0), None),
    ("D0", lambda: siren.interactions.CharmMesonDecay3Body(P.D0), None),
    ("NuE", lambda: siren.interactions.TrivialCrossSection(1e-38, [P.NuE], [P.HNucleus]), None),
    ("NuE", lambda: siren.interactions.DummyCrossSection(),
     lambda: [siren.distributions.PiDARNuEDistribution(), siren.distributions.IsotropicDirection()]),
    ("NuE", lambda: siren.interactions.DummyCrossSection(),
     lambda: [siren.distributions.Tabulated2DFluxDistribution(
         [1.0, 1.0, 2.0, 2.0], [-1.0, 1.0, -1.0, 1.0], [1.0, 1.0, 1.0, 1.0])]),
], ids=["energy loss", "D decay", "three-body D decay", "trivial", "pion decay flux", "flux table"])
def test_an_injector_with_this_model_gives_the_same_events_after_a_load(
        tmp_path, particle, model, flux):
    d = siren.distributions
    # The energy and the direction.
    beam = flux() if flux else [d.PowerLaw(1, 10.0, 100.0), d.IsotropicDirection()]
    injector = siren.Injector(
        attempts=20, seed=3, detector=siren.load_detector("CCM"),
        primary=siren.Vertex(particle, model(), distributions=[
            d.PrimaryMass(siren.particles.mass(particle)), *beam,
            d.PointSourcePositionDistribution(siren.math.Vector3D(0, 0, 0), 25.0)]))
    injector.engine
    siren.save(tmp_path / "injector", injector)
    loaded = siren.load(tmp_path / "injector")

    def events(run):
        return [(list(tree.tree[0].record.primary_momentum),
                 list(tree.tree[0].record.interaction_vertex)) for tree in run.generate()]

    expected = events(injector)
    assert len(expected) > 0
    assert events(loaded) == expected


def test_header_records_the_class_and_the_versions(tmp_path, run):
    _, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, weighter)
    with open(path, "rb") as stream:
        assert stream.readline() == b"SIREN-SAVE 1\n"
    header = siren.load(path, header_only=True)
    assert header["object"] == "siren.Weighter.Weighter"
    assert header["siren"] == siren.__version__
    assert header["python"] and header["numpy"]


def test_an_existing_file_needs_overwrite(tmp_path):
    path = tmp_path / "run.siren"
    siren.save(path, [1, 2])
    with pytest.raises(FileExistsError):
        siren.save(path, [3])
    siren.save(path, (3,), overwrite=True)
    assert siren.load(path) == (3,)


def test_a_lambda_event_factor_is_refused(tmp_path):
    weighter = siren.Weighter(_injector(chain=False), event_factor=lambda tree: 1.0)
    with pytest.raises(NotSerializableError, match="event_factor"):
        siren.save(tmp_path / "run.siren", weighter)
    assert os.listdir(tmp_path) == []


def test_a_factor_of_the_run_script_gives_a_warning(tmp_path, monkeypatch):
    def factor(tree):
        return 1.0
    factor.__module__ = "__main__"
    factor.__qualname__ = "script_factor"
    monkeypatch.setattr(sys.modules["__main__"], "script_factor", factor, raising=False)
    with pytest.warns(UserWarning, match="run script"):
        siren.save(tmp_path / "run.siren", siren.Weighter(_injector(chain=False), event_factor=factor))


def test_load_warns_for_another_version(tmp_path, run, monkeypatch):
    _, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, weighter)
    monkeypatch.setattr(saving, "_package_version", lambda name: "0.0.1")
    with pytest.warns(UserWarning, match="SIREN.*0.0.1"):
        siren.load(path)


class _RunsOnLoad:
    """A pickle of this class calls _mark when it is unpickled."""
    def __reduce__(self):
        return (_mark, ())


_unpickled = []


def _mark():
    _unpickled.append(True)


def test_a_file_of_another_kind_is_refused_before_unpickling(tmp_path):
    path = tmp_path / "other.pkl"
    path.write_bytes(pickle.dumps(_RunsOnLoad()))
    for header_only in (False, True):
        with pytest.raises(ValueError, match="not written by siren.save"):
            siren.load(path, header_only=header_only)
    assert _unpickled == []


def test_the_header_names_the_classes_of_a_dictionary(tmp_path, run):
    injector, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, {"injector": injector, "weighter": weighter})
    header = siren.load(path, header_only=True)
    assert header["object"] == {"injector": "siren.Injector.Injector",
                                "weighter": "siren.Weighter.Weighter"}




def test_cpp_state_is_raw_bytes_and_hex_text_still_loads(run):
    injector, weighter, trees = run
    [state] = weighter.engine.__getstate__()
    assert isinstance(state, bytes)
    # Pickles of released versions hold the same archive as hexadecimal text.
    from siren.injection import _Weighter
    restored = _Weighter.__new__(_Weighter)
    restored.__setstate__((state.hex(),))
    assert restored.EventWeight(trees[0]) == weighter.engine.EventWeight(trees[0])


def test_the_header_holds_the_run_of_each_injector(tmp_path, run):
    injector, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, {"weighter": weighter})
    [record] = siren.load(path, header_only=True)["runs"]
    assert record["where"] == "weighter.injectors[0]"
    assert int(record["run_id"], 16) == injector.engine.RunID()
    assert record["run_index"] == injector.engine.RunIndex()
    assert record["plan"] == {"events": injector.plan.events,
                              "max_attempts": injector.plan.max_attempts}
    assert record["progress"]["finished"] is True
    assert record["total_attempts"] == injector.total_attempts
    # A plan of events that has not started has no divisor yet.
    fresh = _injector(chain=False)
    siren.save(tmp_path / "fresh.siren", fresh)
    [record] = siren.load(tmp_path / "fresh.siren", header_only=True)["runs"]
    assert record["where"] == "object" and record["total_attempts"] is None


@pytest.mark.parametrize("damage", ["truncate", "flip"])
def test_a_damaged_file_is_refused_before_unpickling(tmp_path, run, damage):
    _, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, weighter)
    data = bytearray(path.read_bytes())
    if damage == "truncate":
        del data[-100:]
    else:
        data[-100] ^= 0x01
    path.write_bytes(bytes(data))
    assert siren.load(path, header_only=True)["pickle_bytes"] > 0
    with pytest.raises(ValueError, match="damaged"):
        siren.load(path)




@pytest.mark.xfail(strict=True, raises=NotSerializableError,
                   reason="the C++ trampoline classes of Python models are not registered "
                          "with cereal (https://github.com/Harvard-Neutrino/SIREN/issues/278)")
def test_an_injector_with_a_python_model_survives_save_and_load(tmp_path):
    from test_python_models import ElasticXS
    injector = _injector(chain=False, model=ElasticXS())
    path = tmp_path / "python-model.siren"
    siren.save(path, injector)
    loaded = siren.load(path)
    [model] = loaded.engine.GetPrimaryProcess().interactions.GetCrossSections()
    assert isinstance(model, ElasticXS)
    assert model.differential_cross_section(None) == ElasticXS().differential_cross_section(None)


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


def test_header_records_versions_and_the_python_code(tmp_path, run):
    _, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, weighter)
    with open(path, "rb") as stream:
        assert stream.readline() == b"SIREN-SAVE 1\n"
    header = siren.load(path, header_only=True)
    assert header["object"] == "siren.Weighter.Weighter"
    assert header["siren"] == siren.__version__
    assert header["python"] and header["numpy"]
    [record] = header["python_code"]
    assert record["name"] == "test_saving._factor"
    assert record["source"].startswith("def _factor(tree):")
    assert len(record["source_sha256"]) == len(record["file_sha256"]) == 64
    assert record["source_path"].endswith("test_saving.py")
    assert "git_commit" in record and "git_uncommitted" in record


def test_an_existing_file_needs_overwrite(tmp_path):
    path = tmp_path / "run.siren"
    siren.save(path, [1, 2])
    with pytest.raises(FileExistsError):
        siren.save(path, [3])
    siren.save(path, (3,), overwrite=True)
    assert siren.load(path) == (3,)


def test_a_lambda_event_factor_is_refused(tmp_path):
    weighter = siren.Weighter(event_factor=lambda tree: 1.0)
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
        siren.save(tmp_path / "run.siren", siren.Weighter(event_factor=factor))


def test_load_warns_for_another_version_and_a_changed_source(tmp_path, run, monkeypatch):
    _, weighter, _ = run
    path = tmp_path / "run.siren"
    siren.save(path, weighter)
    monkeypatch.setattr(saving, "_package_version", lambda name: "0.0.1")
    monkeypatch.setattr(saving, "_source_text", lambda module, name: "def _factor(tree): return 3.0\n")
    with pytest.warns(UserWarning) as caught:
        siren.load(path)
    messages = [str(w.message) for w in caught]
    assert any("SIREN" in m and "0.0.1" in m for m in messages)
    assert any("source of test_saving._factor differs" in m for m in messages)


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


def test_the_older_methods_are_deprecated(tmp_path, run):
    injector, _, _ = run
    with pytest.warns(DeprecationWarning, match="siren.save"):
        injector.save(str(tmp_path / "injector"))
    with pytest.warns(DeprecationWarning, match="siren.load"):
        siren.Injector.load(str(tmp_path / "injector"))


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


def test_the_header_describes_the_vertex_objects_of_each_injector(tmp_path, run):
    injector, weighter, _ = run
    [description] = injector.built_from
    assert description["particle"].endswith("NuMu")
    assert description["interactions"] == ["siren.interactions.DummyCrossSection"]
    siren.save(tmp_path / "w.siren", weighter)
    [record] = siren.load(tmp_path / "w.siren", header_only=True)["runs"]
    assert record["built_from"] == injector.built_from
    # It is kept through a load, and written again by the next save.
    siren.save(tmp_path / "again.siren", siren.load(tmp_path / "w.siren"))
    [record] = siren.load(tmp_path / "again.siren", header_only=True)["runs"]
    assert record["built_from"] == injector.built_from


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


def test_the_description_tells_weighting_modes_apart():
    from siren.Injector import _describe_vertex
    mode = siren.injection.VertexWeightingMode
    texts = [_describe_vertex(siren.Vertex(
        siren.particles.NuMu, siren.interactions.DummyCrossSection(), weighting=weighting))["weighting"]
        for weighting in (mode.Fixed(), mode.Propagated(), mode.PropagatedFromCreation())]
    assert len(set(texts)) == 3
    assert "survival_from_creation=True" in texts[2]

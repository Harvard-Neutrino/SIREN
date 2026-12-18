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
    header = saving.read_header(path)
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


def test_a_file_of_another_kind_is_refused(tmp_path):
    path = tmp_path / "other.pkl"
    path.write_bytes(pickle.dumps({"a": 1}))
    with pytest.raises(ValueError, match="siren.save"):
        siren.load(path)


def test_the_older_methods_are_deprecated(tmp_path, run):
    injector, _, _ = run
    with pytest.warns(DeprecationWarning, match="siren.save"):
        injector.save(str(tmp_path / "injector"))
    with pytest.warns(DeprecationWarning, match="siren.load"):
        siren.Injector.load(str(tmp_path / "injector"))

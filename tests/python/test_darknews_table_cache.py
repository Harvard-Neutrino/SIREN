"""Decay tables reload from the directory they were saved in."""
import pickle
from types import SimpleNamespace

import pytest
import siren

pytest.importorskip("DarkNews")


def resource():
    return siren._util.import_resource("processes", "DarkNewsTables")


# The saved integral (decay_norm) is found in the decay's own subdirectory,
# not in a subdirectory joined twice. The case has a TheoryModel because saved
# objects are matched to their model (saved_model.model_parameters).
@pytest.mark.parametrize("preference", ["table", "pickle"])
def test_decay_loader_uses_one_subdirectory(tmp_path, preference):
    module = resource()
    key = ("N4", "nu", "photon")
    directory = tmp_path / "Decay_N4_nu_photon"
    directory.mkdir()
    case = SimpleNamespace(marker=17, TheoryModel=SimpleNamespace(m4=0.1))
    decay = module.PyDarkNewsDecay(case)
    decay.decay_norm = {"diff_decay_rate_0": 0.25}
    decay.save_to_table(directory)
    with (directory / "dec_object.pkl").open("wb") as stream:
        pickle.dump(decay, stream)
    restored = module.attempt_to_load_decay(
        SimpleNamespace(dec_cases={key: case}), key, str(tmp_path), [preference])
    assert restored.decay_norm == {"diff_decay_rate_0": 0.25}
    assert not (directory / directory.name).exists()

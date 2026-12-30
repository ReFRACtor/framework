"""The script that renames spec_index to sensor_index."""
import importlib.util
import os

import pytest

SCRIPT = os.path.join(os.path.dirname(__file__), "../../script/rename_spec_index.py")


@pytest.fixture(scope="module")
def rename():
    if not os.path.exists(SCRIPT):
        pytest.skip("needs the source tree")
    spec = importlib.util.spec_from_file_location("rename_spec_index", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.rename


# Origin: FD8 (DR29 (a))
@pytest.mark.parametrize("old, new", [
    ("int spec_index, int Spec_index, SPEC_INDEX", "int sensor_index, int Sensor_index, SENSOR_INDEX"),
    ("spec_index_ alt_spec_index_cache bad_spec_index", "sensor_index_ alt_sensor_index_cache bad_sensor_index"),
    ("respec_index spec_indexes spec_ind", "respec_index spec_indexes spec_ind"),
    # Archives keep the name
    ("FP_NVP(a) & FP_NVP(spec_index)", 'FP_NVP(a) & FP_NVP2("spec_index", sensor_index)'),
    ("FP_NVP_(spec_index)", 'FP_NVP2("spec_index", sensor_index_)'),
])
def test_rename(rename, old, new):
    assert rename(old) == new
    assert rename(new) == new

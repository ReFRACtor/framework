import copy
import pickle

import numpy as np
import pytest
import refractor.framework as rf


# Origin: review pass 1 of 2026-12, batch 6: a missing key gave None, and the
# AttributeError had no text
def test_generic_object_map_missing_key():
    m = rf.GenericObjectMap()
    m["pressure"] = rf.PressureSigma(np.zeros(2), np.array([0.5, 1.0]), 10.0)
    assert "pressure" in m
    assert m["pressure"].surface_pressure_value == 10.0
    assert m.pressure.surface_pressure_value == 10.0
    with pytest.raises(KeyError, match="temperature"):
        m["temperature"]
    with pytest.raises(AttributeError, match="temperature"):
        m.temperature  # noqa: B018
    assert not hasattr(m, "temperature")
    for other in (pickle.loads(pickle.dumps(m)), copy.deepcopy(m)):
        assert other.pressure.surface_pressure_value == 10.0

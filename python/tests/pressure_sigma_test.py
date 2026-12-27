# Bad input to PressureSigma's constructor.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7: coefficient arrays of different sizes, wrong type, rank 2
def test_coefficient_arrays_wrong():
    with pytest.raises(RuntimeError, match="A and B need to be the same size"):
        rf.PressureSigma([0, 0, 0], [0.3, 0.6], 10)
    for a, b in ((["a"], [1.0]), (np.zeros((2, 2)), np.zeros((2, 2))), (None, None)):
        with pytest.raises(TypeError):
            rf.PressureSigma(a, b, 10)


# Origin: plan FT7: a grid that is not increasing is refused (a negative
# surface pressure makes it decrease), but only when the grid is made
def test_grid_must_increase():
    with pytest.raises(RuntimeError, match="pressure is smaller"):
        rf.PressureSigma([0, 0, 0], [1.0, 0.6, 0.3], 10).pressure_grid()
    with pytest.raises(RuntimeError, match="pressure is smaller"):
        rf.PressureSigma([0, 0], [0.5, 1.0], -10.0).pressure_grid()


# Origin: plan FT7: empty and one level grids, and a zero surface pressure,
# are accepted
def test_degenerate_grids_accepted():
    assert rf.PressureSigma([], [], 10.0).pressure_grid().value.value.shape == (0,)
    assert list(rf.PressureSigma([0], [1.0], 10.0).pressure_grid().value.value) == [10.0]
    assert list(rf.PressureSigma([0, 0], [0.5, 1.0], 0.0).pressure_grid().value.value) == [0.0, 0.0]


# Origin: plan FT7, bug 102: a NaN surface pressure (or NaN
# coefficient) was accepted and the pressure grid was NaN: the increasing-grid
# check compares with "<", which is false for NaN. Changed F0 step 9 (fixed):
# a strict xfail before; infinities and the decreasing grid added.
@pytest.mark.parametrize("ctor", ["rf.PressureSigma([0, 0], [0.5, 1.0], float('nan')).pressure_grid()",
                                  "rf.PressureSigma([0, 0], [np.nan, 1.0], 10.0).pressure_grid()",
                                  "rf.PressureSigma([np.nan, 0], [0.5, 1.0], 10.0).pressure_grid()",
                                  "rf.PressureSigma([0, 0], [0.5, 1.0], float('inf')).pressure_grid()",
                                  "rf.PressureSigma([0], [1.0], float('nan')).pressure_grid()",
                                  ("rf.PressureSigma([0, 0], [1.0, 0.5], float('nan'), "
                                   "rf.Pressure.PREFER_DECREASING_PRESSURE).pressure_grid()")])
def test_nan_is_refused(ctor):
    with pytest.raises(RuntimeError, match="is not finite"):
        eval(ctor, {"rf": rf, "np": np})


# A NaN surface pressure doesn't reach the pressure through the state vector,
# which refuses it.
# Origin: F0 step 9, bug 102; triage T20
def test_nan_from_the_state_vector_is_refused():
    p = rf.PressureSigma([0, 0], [0.5, 1.0], 10.0)
    sv = rf.StateVector()
    sv.add_observer(p)
    with pytest.raises(RuntimeError, match="not a finite number"):
        sv.update_state([float("nan")])
    assert p.surface_pressure_value == 10.0

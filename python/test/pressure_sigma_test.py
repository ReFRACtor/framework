# Bad input to PressureSigma's constructor.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7, bug 102: a NaN surface pressure (or NaN
# coefficient) was accepted and the pressure grid was NaN: the increasing-grid
# check compares with "<", which is false for NaN. Changed F0 step 9 (fixed):
# a strict xfail before; infinities and the decreasing grid added.
@pytest.mark.parametrize("ctor", ["rf.PressureSigma([0, 0], [0.5, 1.0], float('nan')).pressure_grid()",
                                  "rf.PressureSigma([0, 0], [np.nan, 1.0], 10.0).pressure_grid()",
                                  "rf.PressureSigma([np.nan, 0], [0.5, 1.0], 10.0).pressure_grid()",
                                  "rf.PressureSigma([0, 0], [0.5, 1.0], float('inf')).pressure_grid()",
                                  "rf.PressureSigma([0], [1.0], float('nan')).pressure_grid()",
                                  "rf.PressureSigma([0, 0], [1.0, 0.5], float('nan'), "
                                  "rf.Pressure.PREFER_DECREASING_PRESSURE).pressure_grid()"])
def test_nan_is_refused(ctor):
    with pytest.raises(RuntimeError, match="is not finite"):
        eval(ctor, {"rf": rf, "np": np})


# Origin: F0 step 9, bug 102: a NaN surface pressure set through the state
# vector is refused when the grid is made
def test_nan_from_the_state_vector_is_refused():
    p = rf.PressureSigma([0, 0], [0.5, 1.0], 10.0)
    sv = rf.StateVector()
    sv.add_observer(p)
    sv.update_state([float("nan")])
    with pytest.raises(RuntimeError, match="Pressure at level 0 is not finite"):
        p.pressure_grid()

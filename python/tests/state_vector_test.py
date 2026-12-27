# Bad input to StateVector: sizes that don't agree, wrong types, NaN.
# (None for an observer, bug 33, is in none_argument_test.py.)

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7: an update whose covariance isn't the size of the state
def test_update_covariance_of_another_size():
    sv = rf.StateVector()
    with pytest.raises(RuntimeError, match="X and Cov need to be the same size"):
        sv.update_state(np.array([1.0]), np.zeros((3, 3)))


# Origin: plan FT7: wrong types and ranks are refused by the wrapper
@pytest.mark.parametrize("x", ["abc", np.zeros((2, 2)), None])
def test_update_wrong_type(x):
    with pytest.raises(TypeError):
        rf.StateVector().update_state(x)


# Origin: plan FT7: an observer must be an Observer; a StateVector isn't one
def test_add_observer_wrong_type():
    sv = rf.StateVector()
    with pytest.raises(TypeError):
        sv.add_observer(5)
    with pytest.raises(TypeError):
        sv.remove_observer(rf.StateVector())


# Origin: plan FT7: a state vector with no observers keeps whatever it is
# given, NaN included (nothing checks that a state is finite)
def test_update_with_no_observers_accepts_anything():
    sv = rf.StateVector()
    sv.update_state(np.array([np.nan, 1.0]))
    assert np.isnan(sv.state[0]) and sv.state[1] == 1.0
    assert sv.state_covariance.shape in ((0, 0), (2, 2))


# Origin: plan FT7: a state vector from a configuration refuses an update
# that is too short, naming the sizes
def test_update_too_short(lambertian_objects):
    sv = lambertian_objects.state_vector
    with pytest.raises(RuntimeError, match="not the expected size"):
        sv.update_state(np.zeros(3))
    with pytest.raises(RuntimeError, match="X and Cov need to be the same size"):
        sv.update_state(sv.state, np.eye(5))


# Origin: plan FT7: NaN in an update goes to the components (here the
# surface pressure becomes NaN). Changed F0 step 9 (bug 102): no longer
# without an error: an observer that makes the pressure grid during the
# notification raises (PressureSigma refuses a level that isn't finite), so
# update_state raises, as does asking for the pressure; a finite update
# afterwards puts things right
@require_serialize
def test_update_with_nan_reaches_the_components(lambertian_objects):
    sv = lambertian_objects.state_vector
    old = np.array(sv.state)
    with pytest.raises(RuntimeError, match="Pressure at level 0 is not finite"):
        sv.update_state(np.full(len(sv.state), np.nan))
    with pytest.raises(RuntimeError, match="Pressure at level 0 is not finite"):
        _ = lambertian_objects.pressure.surface_pressure_value
    sv.update_state(old)
    assert np.all(np.isfinite(lambertian_objects.pressure.pressure_grid().value.value))

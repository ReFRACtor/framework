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


# A state that isn't finite is refused, also with no observers (until F1 a
# state vector without them kept it).
# Origin: plan FT7; triage T20
def test_update_with_no_observers_refuses_nan():
    sv = rf.StateVector()
    with pytest.raises(RuntimeError, match="the new value of element 0 .*not a finite number"):
        sv.update_state(np.array([np.nan, 1.0]))
    assert len(sv.state) == 0


# Origin: plan FT7: a state vector from a configuration refuses an update
# that is too short, naming the sizes
def test_update_too_short(lambertian_objects):
    sv = lambertian_objects.state_vector
    with pytest.raises(RuntimeError, match="not the expected size"):
        sv.update_state(np.zeros(3))
    with pytest.raises(RuntimeError, match="X and Cov need to be the same size"):
        sv.update_state(sv.state, np.eye(5))


# NaN in an update is refused before any component is told: each keeps its
# state (bug 102: the pressure raised in the middle of the notification, and
# what came before it had the NaN).
# Origin: plan FT7; F0 step 9, bug 102; triage T20
@require_serialize
def test_update_with_nan_changes_nothing(lambertian_objects):
    sv = lambertian_objects.state_vector
    old = np.array(sv.state)
    p = lambertian_objects.pressure.surface_pressure_value
    with pytest.raises(RuntimeError, match="the new value of element 0 .*The state is unchanged"):
        sv.update_state(np.full(len(sv.state), np.nan))
    assert np.array_equal(sv.state, old)
    assert lambertian_objects.pressure.surface_pressure_value == p
    assert np.all(np.isfinite(lambertian_objects.pressure.pressure_grid().value.value))


def _pressure(psurf=1e5):
    return rf.PressureSigma(np.array([0.0, 0.0]), np.array([0.1, 1.0]), psurf)


# Origin: FD1 (DR21): what muses did by writing observer_claimed_size around
# add_observer, and the update_state(sv.state) after it
def test_attach_gives_state_and_derivatives():
    sv = rf.StateVector()
    sv.observer_claimed_size = 3
    sv.update_state(np.array([1.0, 9e4, 8e4]))
    p, p2 = _pressure(), _pressure()
    sv.attach(p2, 2)
    sv.attach(p, 1)
    assert sv.observer_claimed_size == 3
    assert sv.blocks == [("surface_pressure", 1, 1), ("surface_pressure", 2, 1)]
    assert p.coefficient.value == pytest.approx([9e4])
    assert p.coefficient.jacobian == pytest.approx(np.array([[0, 1.0, 0]]))
    assert p2.coefficient.jacobian == pytest.approx(np.array([[0, 0, 1.0]]))
    with pytest.raises(RuntimeError, match="elements 0 to 0 are used by no object"):
        sv.check_blocks()
    with pytest.raises(RuntimeError, match="surface_pressure is attached at 1 already, not at 0"):
        sv.attach(p, 0)


# Origin: FD1 (DR21), the check that is only made when asked for
def test_find_unattached_state(lambertian_objects):
    atm = lambertian_objects.forward_model.find_subobject_of_type(rf.AtmosphereStandard)
    assert atm.find_unattached_state() == []
    p = atm.pressure
    lambertian_objects.state_vector.remove_observer(p)
    assert [x.sub_state_identifier for x in atm.find_unattached_state()] == [p.sub_state_identifier]

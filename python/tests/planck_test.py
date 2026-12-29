import numpy as np
import pytest
import refractor.framework as rf


# The version with a gradient took it by a reference that Python can't give.
# Origin: review pass 1, A20
def test_planck_with_gradient():
    t = 280.0
    r = rf.planck(1000.0, t, np.array([1.0, 0.0]))
    assert r.value == pytest.approx(rf.planck(1000.0, t))
    fd = (rf.planck(1000.0, t + 1e-3) - rf.planck(1000.0, t - 1e-3)) / 2e-3
    assert r.gradient[0] == pytest.approx(fd, rel=1e-6)
    assert r.gradient[1] == 0


# Origin: review pass 1, A20
def test_planck_zero_temperature():
    with pytest.raises(RuntimeError):
        rf.planck(1000.0, 0.0)

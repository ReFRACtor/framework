import numpy as np
import pytest
import refractor.framework as rf


# A number divided by an AutoDerivativeDouble (Python 3 calls
# __rtruediv__), with its gradient.
# Origin: F0 step 9, bug 25
def test_number_divided_by_auto_derivative():
    x = rf.AutoDerivativeDouble(2.0, np.array([1.0, 3.0]))
    r = 1.0 / x
    assert r.value == pytest.approx(0.5)
    # d(1/x) = -dx / x^2
    assert list(r.gradient) == pytest.approx([-0.25, -0.75])
    r = 3 / x
    assert r.value == pytest.approx(1.5)
    assert list(r.gradient) == pytest.approx([-0.75, -2.25])
    # the forward division as before
    assert (x / 4.0).value == pytest.approx(0.5)
    assert (x / x).value == pytest.approx(1.0)

# Tests of the snapshot helper, python/tests/test_support/snapshot.py.
from test_support import *
from test_support.snapshot import (update_mode, _write, _read,
                                   covariance_scale)
import numpy as np
import pytest


# Origin: plan FT9 step 2. The committed snapshots of an array, a scalar
# and a string compare equal, and within the tolerance when perturbed.
def test_snapshot_matches(snapshot):
    a = np.array([[1, 2, 3], [4, 5, 6.5e-3]])
    snapshot("array", a)
    snapshot("scalar", 3.25)
    snapshot("text", "line one\nline two\n")
    if not update_mode():
        snapshot("array", a * (1 + 1e-12))


# Origin: plan FT9 step 2. A changed value, shape, string, NaN and a
# missing file fail; the file format round-trips.
@pytest.mark.skipif(update_mode(), reason="REFRACTOR_UPDATE_SNAPSHOTS is set: the checks write")
def test_snapshot_detects_changes(tmp_path):
    # compared with the snapshots test_snapshot_matches made
    def snapshot(name, value, tol=1e-10):
        check_snapshot("snapshot_support_test", "test_snapshot_matches", name, value, tol)
    a = np.array([[1, 2, 3], [4, 5, 6.5e-3]])
    b = a.copy()
    b[0, 2] += 1e-6
    with pytest.raises(pytest.fail.Exception):
        snapshot("array", b)
    snapshot("array", b, tol=1e-6)
    with pytest.raises(AssertionError):
        snapshot("array", a.reshape(3, 2))
    b = a.copy()
    b[1, 0] = np.nan
    with pytest.raises(pytest.fail.Exception):
        snapshot("array", b)
    with pytest.raises(AssertionError):
        snapshot("text", "line one\n")
    with pytest.raises(pytest.fail.Exception):
        snapshot("no_such_snapshot", 1.0)
    f = str(tmp_path / "x.txt")
    c = np.array([[np.nan, np.inf, -1.5e-300]])
    _write(f, c)
    d = _read(f)
    assert d.shape == (1, 3) and np.isnan(d[0, 0]) and d[0, 1] == np.inf and d[0, 2] == -1.5e-300


# Origin: review pass 1, T1 and V1(T). A Jacobian's small columns are compared
# to the same relative tolerance as its largest, a column that was zero must
# stay zero, and a state, a gradient and a covariance take the scale given.
def test_snapshot_scales(snapshot):
    # the albedo, an aerosol, the CO2 (none in this band), the pressure
    jac = np.array([[1.5e25, 2e19, 0, -8e13], [-3e25, 1e18, 0, 2e13]])
    # CO2, the surface pressure, an element that is only rounding noise
    x = np.array([4e-4, 96000.0, 5.8e-20])
    sigma = np.array([1.5e-6, 400.0, 0.1])
    cov = np.array([[2.25e-12, 3e-4], [3e-4, 1.6e5]])
    snapshot("jacobian", jac)
    snapshot("state", x, tol=1e-6, scale=sigma)
    snapshot("covariance", cov, tol=1e-6, scale=covariance_scale(cov))
    if update_mode():
        return

    def fails(*args, **kwargs):
        with pytest.raises(pytest.fail.Exception):
            snapshot(*args, **kwargs)
    fails("jacobian", jac * [1, 1, 1, -1], tol=1e-8)
    fails("jacobian", jac * [[1, 1, 1, 1], [1, 1.01, 1, 1]], tol=1e-8)
    fails("jacobian", jac + [[0, 0, 1e-3, 0], [0, 0, 0, 0]], tol=1e-8)
    snapshot("jacobian", jac + [[0, 0, 0, 0], [0, 1e11, 0, 0]], tol=1e-8)
    snapshot("state", x * [0, 1, 1], tol=1e-6)  # why the scale is needed
    fails("state", x * [0, 1, 1], tol=1e-6, scale=sigma)
    snapshot("state", x * [1, 1, -50], tol=1e-6, scale=sigma)
    for c in (cov * [[1.001, 1], [1, 1]], cov * [[1, 1.001], [1, 1]]):
        fails("covariance", c, tol=1e-6, scale=covariance_scale(c))
    with pytest.raises(AssertionError):
        snapshot("state", x, tol=1e-6, scale=sigma * np.inf)


# Origin: review pass 1, T4. A file that lost lines, has too many or has a
# line that isn't a number is an error.
@pytest.mark.parametrize("content,message", [
    ("shape 2 2\n", "has 0 values"),
    ("shape 2 2\n1\n2\n3\n", "has 3 values"),
    ("shape 2\n1\n2\n3\n", "has 3 values"),
    ("shape 2\n1\n6oops\n", "6oops"),
    ("shape 2 x\n1\n2\n", "'x'"),
    ("shape -1\n1\n", "bad shape"),
])
def test_snapshot_damaged_file(tmp_path, content, message):
    f = tmp_path / "x.txt"
    f.write_text(content)
    with pytest.raises(ValueError, match=message):
        _read(str(f))

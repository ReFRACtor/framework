# Tests of the snapshot helper, python/tests/test_support/snapshot.py.
from test_support import *
from test_support.snapshot import update_mode, _write, _read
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

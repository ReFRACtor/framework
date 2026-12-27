# Snapshot ("did this change") checks for the python tests: the python twin
# of lib/Support/snapshot_test_support.h (plan FT9), same file format and
# rules. A value computed today is written once to a committed file and
# every later run compares with it; it says the value hasn't changed, not
# that it's right.
#
#   def test_radiance(snapshot):
#       ...
#       snapshot("radiance", rad.spectral_range.data)
#       snapshot("jacobian", jac, tol=1e-8)
#
# The file is test/unit/data/expected/snapshot/python/<module>/<test>/<name>.txt.
# With REFRACTOR_UPDATE_SNAPSHOTS set the check writes the file instead of
# comparing; review the diff and commit it. A missing file fails with that
# hint. Numbers: |a - e| <= tol * max(|e|) (default 1e-10), shapes exactly,
# NaN only matches NaN; strings exactly. Make the values with the reduced
# ABSCO tables (the default configuration); a value that is wrong today
# because of a known bug gets a comment naming the bug-list row.
import os
import re

import numpy as np
import pytest

_snapshot_dir = os.path.realpath(os.path.join(
    os.path.dirname(__file__), "../../../test/unit/data/expected/snapshot/python"))


def update_mode():
    return "REFRACTOR_UPDATE_SNAPSHOTS" in os.environ


def _file_name(module, test, name):
    test = re.sub(r"[^\w.-]", "_", test)
    return os.path.join(_snapshot_dir, module, test, name + ".txt")


def _write(fname, value):
    os.makedirs(os.path.dirname(fname), exist_ok=True)
    with open(fname, "w") as f:
        if isinstance(value, str):
            f.write("string\n" + value)
        else:
            a = np.asarray(value, dtype=float)
            f.write("shape" + "".join(f" {e}" for e in a.shape) + "\n")
            for v in a.ravel():
                f.write(repr(float(v)) + "\n")


def _read(fname):
    with open(fname) as f:
        kind = f.readline()
        if kind == "string\n":
            return f.read()
        w = kind.split()
        if not w or w[0] != "shape":
            raise ValueError(f"snapshot file {fname} doesn't start with 'shape' or 'string'")
        shape = tuple(int(e) for e in w[1:])
        data = [float(line) for line in f if line.strip()]
        return np.array(data, dtype=float).reshape(shape)


def check_snapshot(module, test, name, value, tol=1e-10):
    fname = _file_name(module, test, name)
    if update_mode():
        _write(fname, value)
        return
    if not os.path.exists(fname):
        pytest.fail(f"no snapshot file {fname} (run with REFRACTOR_UPDATE_SNAPSHOTS=1 "
                    "to write it, then review and commit it)")
    exp = _read(fname)
    if isinstance(exp, str) or isinstance(value, str):
        assert isinstance(exp, str) and isinstance(value, str), \
            f"snapshot {name}: string against number array"
        assert value == exp, f"snapshot {name} changed"
        return
    got = np.asarray(value, dtype=float)
    assert got.shape == exp.shape, f"snapshot {name} changed shape: {exp.shape} to {got.shape}"
    fin = exp[np.isfinite(exp)]
    allowed = tol * (np.max(np.abs(fin)) if fin.size else 0) + np.finfo(float).tiny
    same_nan = np.isnan(exp) & np.isnan(got)
    same_inf = np.isinf(exp) & (exp == got)
    close = np.isfinite(exp) & np.isfinite(got) & (np.abs(got - exp) <= allowed)
    bad = ~(same_nan | same_inf | close)
    if bad.any():
        i = int(np.flatnonzero(bad.ravel())[0])
        pytest.fail(f"snapshot {name} changed at flat index {i}: expected "
                    f"{exp.ravel()[i]!r}, got {got.ravel()[i]!r} (allowed {allowed:g})")


@pytest.fixture
def snapshot(request):
    """check_snapshot bound to the running test: snapshot(name, value, tol=1e-10)."""
    module = os.path.splitext(os.path.basename(request.node.fspath))[0]
    test = request.node.name

    def check(name, value, tol=1e-10):
        check_snapshot(module, test, name, value, tol)
    return check

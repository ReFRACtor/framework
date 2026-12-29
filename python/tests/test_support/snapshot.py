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
# hint. Numbers: |a - e| <= tol * scale (default 1e-10), shapes exactly,
# NaN only matches NaN; strings exactly. The scale is the largest |e| of the
# array for rank 0 and 1, of each column of the last axis for rank 2 and more
# (the state vector elements of a Jacobian differ by ten and more orders of
# magnitude; a column that is zero must stay zero). Where that doesn't
# describe the elements give scale=, an array that broadcasts to the value's
# shape: the a priori sigma for a state, 1 / sigma for a gradient, the
# variance itself for a variance, covariance_scale(c) for a covariance.
# Make the values with the reduced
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
        if any(e < 0 for e in shape):
            raise ValueError(f"snapshot file {fname} has a bad shape: {shape}")
        data = np.array([float(line) for line in f if line.strip()])
        if data.size != np.prod(shape, dtype=int):
            raise ValueError(f"snapshot file {fname} has {data.size} values, its "
                             f"shape {shape} needs {np.prod(shape, dtype=int)}")
        return data.reshape(shape)


def covariance_scale(cov):
    """sqrt(C_ii C_jj), the scale of the element (i, j) of a covariance."""
    sigma = np.sqrt(np.diag(cov))
    return np.outer(sigma, sigma)


def _default_scale(exp):
    a = np.where(np.isfinite(exp), np.abs(exp), 0)
    if a.size == 0:
        return a
    if a.ndim < 2:
        return np.max(a)
    return np.max(a, axis=tuple(range(a.ndim - 1)))


def check_snapshot(module, test, name, value, tol=1e-10, scale=None):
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
    if scale is None:
        scale = _default_scale(exp)
    else:
        scale = np.asarray(scale, dtype=float)
        assert np.all(np.isfinite(scale)) and np.all(scale >= 0), \
            f"snapshot {name}: the scale isn't finite and not negative"
    allowed = np.broadcast_to(tol * scale + np.finfo(float).tiny, exp.shape)
    same_nan = np.isnan(exp) & np.isnan(got)
    same_inf = np.isinf(exp) & (exp == got)
    close = np.isfinite(exp) & np.isfinite(got) & (np.abs(got - exp) <= allowed)
    bad = ~(same_nan | same_inf | close)
    if bad.any():
        i = int(np.flatnonzero(bad.ravel())[0])
        pytest.fail(f"snapshot {name} changed at flat index {i}: expected "
                    f"{exp.ravel()[i]!r}, got {got.ravel()[i]!r} (allowed {allowed.ravel()[i]:g})")


@pytest.fixture
def snapshot(request):
    """check_snapshot bound to the running test: snapshot(name, value, tol=1e-10,
    scale=None)."""
    module = os.path.splitext(os.path.basename(request.node.fspath))[0]
    test = request.node.name

    def check(name, value, tol=1e-10, scale=None):
        check_snapshot(module, test, name, value, tol, scale)
    return check

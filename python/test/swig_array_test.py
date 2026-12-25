# Arrays across the SWIG boundary (plan FT3(g)): the numpy <-> blitz::Array
# typemaps of lib/swig_rules/include/swig_array.i and swig_array_inc.i.
#
# What the typemaps do (read from the .i files and checked below):
#   in:  np.asarray(obj, dtype) of the element type (a copy if the dtype
#        differs, none otherwise), then a blitz::Array on the numpy data with
#        its strides. Then the wrapped function copies or keeps a reference.
#   out: a numpy array on the blitz data, read-only for a value or a const
#        reference (the writable typemap for a non-const reference is used by
#        no wrapped function), with the blitz::Array kept as its base.
#
# The wrapped functions that take and return an array of each element type
# and rank are the setter/getter pairs of the LIDORT and VLIDORT interface
# structures: bool 1-2, int 1-2, double 1-6 (REPS). float 1-4 is in
# ArrayWithUnit_float_N; short, ushort, uint, char, uchar and the ranks 7 and
# 8 have typemaps but no wrapped function that uses them (UNUSED below).
# ArrayAd and ArrayWithUnit are tested below; blitz::Array<AutoDerivative, N>
# has no numpy typemap at all.
import gc
import os
import subprocess
import sys
import textwrap
import warnings

import numpy as np
import pytest
from refractor import framework as rf
from test_support import *
from test_support.crash_support import assert_crashed, skip_unless_blitz_checks, skip_under_asan


AD = {d: getattr(rf, f"ArrayAd_double_{d}") for d in (1, 2, 3, 4)}


# np.asarray(a) is the object array of AutoDerivative.
# Origin: plan FT3(g), F0 step 9, bug 67
@pytest.mark.parametrize("dim", [1, 2, 3])
def test_array_ad_as_numpy_object_array(dim):
    a = AD[dim](np.arange(2.0 ** dim).reshape((2,) * dim), np.ones((2,) * dim + (1,)))
    arr = np.asarray(a)
    assert arr.dtype == object and arr.shape == (2,) * dim
    assert arr.flat[-1].value == 2.0 ** dim - 1


# An index outside the array, negative or too large, raises IndexError
# for each rank, when reading and when writing. In a subprocess: before the
# check a Debug build aborted on Blitz's range check.
# Origin: plan FT3(g), F0 step 9, bug 16
def test_array_ad_index_out_of_range_raises():
    r = subprocess.run([sys.executable, "-c", textwrap.dedent("""
        import numpy as np
        import refractor.framework as rf
        ad = rf.AutoDerivativeDouble(1.0)
        res = []
        for dim in (1, 2, 3, 4):
            a = getattr(rf, f"ArrayAd_double_{dim}")(np.zeros((2,) * dim), np.ones((2,) * dim + (1,)))
            for bad in (-1, 2):
                for k in range(dim):
                    idx = [0] * dim
                    idx[k] = bad
                    for what in ("read", "write"):
                        try:
                            if what == "read":
                                a.read(*idx)
                            else:
                                a.write(*idx, ad)
                            res.append(f"{dim} {idx} {what}: no error")
                        except IndexError:
                            pass
            # through [] as well
            for bad in (-1, 2):
                try:
                    a[(bad,) + (0,) * (dim - 1) if dim > 1 else bad]
                    res.append(f"{dim} [{bad}]: no error")
                except IndexError:
                    pass
        # the last valid index works
        a = rf.ArrayAd_double_2(np.arange(4.0).reshape(2, 2), np.ones((2, 2, 1)))
        assert a[1, 1].value == 3.0
        a[1, 1] = ad
        assert a[1, 1].value == 1.0
        print("|".join(res) if res else "ok")
        """)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    assert r.stdout.strip() == "ok"


# The first axes of the jacobian must be the shape of the value; an empty
# jacobian (no variables) is accepted whatever its leading shape.
# Origin: plan FT3(g), F0 step 9, bug 17
def test_array_ad_jacobian_of_the_wrong_shape_is_rejected():
    with pytest.raises(RuntimeError, match="Jacobian"):
        rf.ArrayAd_double_1(np.arange(3.0), np.zeros((4, 2)))
    with pytest.raises(RuntimeError, match="Jacobian"):
        rf.ArrayAd_double_2(np.zeros((2, 3)), np.zeros((2, 4, 1)))
    with pytest.raises(RuntimeError, match="Jacobian"):
        rf.ArrayAd_double_3(np.zeros((2, 3, 4)), np.zeros((2, 3, 5, 1)))
    a = rf.ArrayAd_double_1(np.arange(3.0), np.zeros((3, 0)))
    assert a.is_constant and a.number_variable == 0
    a = rf.ArrayAd_double_1(np.arange(3.0), np.zeros((0, 0)))
    assert a.is_constant and list(a.value) == [0.0, 1.0, 2.0]
    a = rf.ArrayAd_double_2(np.zeros((2, 3)), np.ones((2, 3, 2)))
    assert a.number_variable == 2


# An array passed by value has its own typemap, which set the TypeError but
# then went on with a null numpy object (a crash for input numpy can't
# convert). StateMappingScale's constructor has no overload, so no typecheck
# runs before the typemap.
# Origin: plan F0 step 10
def test_wrong_input_to_an_array_by_value_is_a_type_error():
    for bad in ("not an array", [1.0, "x"], np.zeros((2, 2)), np.array(1.0), object()):
        with pytest.raises(TypeError, match="expecting type  Array<double,1>"):
            rf.StateMappingScale(1.0, bad)
    # and the next call works
    assert np.array_equal(rf.StateMappingScale(1.0, [2.0, 3.0]).scalee, [2.0, 3.0])

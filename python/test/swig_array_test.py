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

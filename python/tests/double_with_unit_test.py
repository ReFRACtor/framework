# Bad input to Unit, DoubleWithUnit and ArrayWithUnit: a clear exception is
# the right answer; what each does is recorded here.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7: a unit string that doesn't parse names the string
@pytest.mark.parametrize("text", ["foo_bar", "", "blah"])
def test_unit_parse_error_names_the_string(text):
    with pytest.raises(RuntimeError, match="Parsing of unit string"):
        rf.Unit(text)


# Origin: plan FT7: Unit takes a string only
@pytest.mark.parametrize("arg", [5, None, 2.5])
def test_unit_wrong_type(arg):
    with pytest.raises(TypeError):
        rf.Unit(arg)


# Origin: plan FT7
def test_double_with_unit_bad_arguments():
    with pytest.raises(RuntimeError, match="Parsing of unit string"):
        rf.DoubleWithUnit(1.0, "blah")
    with pytest.raises(TypeError):
        rf.DoubleWithUnit("x", "m")


# Origin: plan FT7: units that can't be converted into each other
def test_double_with_unit_incommensurate_units():
    with pytest.raises(RuntimeError, match="not commensurate"):
        rf.DoubleWithUnit(1, "m").convert("s")
    with pytest.raises(RuntimeError, match="not commensurate"):
        rf.DoubleWithUnit(1, "m") + rf.DoubleWithUnit(1, "s")


# Origin: plan FT7: NaN is not refused, it passes through a conversion
def test_double_with_unit_nan_passes_through():
    v = rf.DoubleWithUnit(float("nan"), "m").convert("km").value
    assert np.isnan(v)


# Origin: plan FT7
def test_array_with_unit_bad_arguments():
    with pytest.raises(RuntimeError, match="Parsing of unit string"):
        rf.ArrayWithUnit_double_1(np.arange(3.0), "blah")
    # rank 2 data for a rank 1 object, rank 1 for a rank 2 object
    with pytest.raises(TypeError):
        rf.ArrayWithUnit_double_1(np.zeros((2, 2)), "m")
    with pytest.raises(TypeError):
        rf.ArrayWithUnit_double_2(np.zeros(3), "m")
    with pytest.raises(TypeError):
        rf.ArrayWithUnit_double_1(["a"], "m")
    with pytest.raises(TypeError):
        rf.ArrayWithUnit_double_1(None, "m")


# Origin: plan FT7: an empty array is accepted and an integer array is
# converted; NaN passes through a conversion
def test_array_with_unit_empty_integer_and_nan():
    assert rf.ArrayWithUnit_double_1(np.zeros(0), "m").value.shape == (0,)
    assert list(rf.ArrayWithUnit_double_1(np.arange(3), "m").value) == [0.0, 1.0, 2.0]
    v = rf.ArrayWithUnit_double_1(np.array([np.nan]), "m").convert("km").value
    assert np.isnan(v[0])

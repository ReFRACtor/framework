from fractions import Fraction

import pytest
import refractor.framework as rf


# A number divided by a Unit (Python 3 calls __rtruediv__).
# Origin: F0 step 9, bug 25
def test_number_divided_by_unit():
    u = 2.0 / rf.Unit("m")
    assert u == rf.Unit("m^-1") * 2.0
    assert (1 / rf.Unit("s")) == rf.Unit("s^-1")
    assert rf.Unit("m") / rf.Unit("s") == rf.Unit("m / s")


# Origin: F0 step 9, bug 25
def test_unit_divided_by_something_else_is_a_type_error():
    with pytest.raises(TypeError):
        rf.Unit("m") / "s"


# A class with == and no hash can't be in a set or be a dictionary's key.
# Origin: review pass 1, S27
def test_unit_hash():
    assert len({rf.Unit("m"), rf.Unit("m"), rf.Unit("s")}) == 2
    assert {rf.Unit("m s^-1"): 1}[rf.Unit("m / s")] == 1


# The powers of the base units were an opaque pointer to a C++ object.
# Origin: plan F3, 2026-12-31
def test_unit_base_unit_powers():
    p = rf.Unit("m^2 s^-1").base_unit_powers
    assert isinstance(p, tuple)
    assert p == (2, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0)
    assert all(isinstance(v, Fraction) for v in p)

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

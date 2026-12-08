# We don't normally need to test all the python interface to our C++ classes.
# We already test the C++ classes in our C++ unit tests, and the interface
# is automatically generated.
#
# However we have these tests in place to check the underlying functionality
# of SWIG (so for example, test that directors are handled correctly.

from test_support import *
import os

def test_second_class():
    '''Test is a second class. This makes sure the module initialization etc.
    get handled correctly for multiple classes.'''
    assert rf.conversion(rf.Unit("m"), rf.Unit("cm")) == 100.0
    u = rf.Unit("m")
    assert u.conversion_to_si == approx(1.0)
    assert u.name == "m"
    # Not working yet
    #print u.base_unit_powers

def test_header_only_class():
    '''Test handling of a class with a .h but not a .cc file. This is 
    mainly a test of the Makefile, SWIG doesn't really act any differently
    for .h vs .h and .cc files'''
    t = rf.FpException("My exception")
    assert t.what().startswith("My exception")

def test_class_using_another():
    '''Test that import is working properly when a class uses another one. 
    We also test that the python operators (e.g., __mul__) get handled
    correctly.'''
    d = rf.DoubleWithUnit(10, "m")
    d2 = d.convert("cm")
    assert d2.value == approx(10 * 100.0)
    d2.value = 4
    d2.units = rf.Unit("m")
    assert d2.convert("m").value == approx(4.0)
    d2 = d2.convert("cm")
    d3 = d + d2
    assert d3.convert("m").value == approx(14.0)
    d3 = d - d2
    assert d3.convert("m").value == approx(6.0)
    d3 = d / d2
    assert d3.convert("dimensionless").value == approx(10.0 / 4)
    d3 = d * d2
    assert d3.convert("m^2").value == approx(40.0)

def test_passing_numpy_array():
    '''Test that passes a numpy array to a function'''
    a = np.array([[1, 2],[3,4],[5,6]])
    t = rf.ArrayWithUnit_double_2(a, "m")
    assert t.value == approx(a)
    b = np.array([[10, 20],[3,4],[55,66]])
    t.value = b
    assert t.value == approx(b)
    t = rf.ArrayWithUnit_double_2(a[0:2,:], "m")
    assert t.value == approx(np.array([[1,2],[3,4]]))
    t = rf.ArrayWithUnit_double_2(a[0::2,:], "m")
    assert t.value == approx(np.array([[1,2],[5,6]]))
    t = rf.ArrayWithUnit_double_1(a[0:2,1], "m")
    assert t.value == approx(np.array([2,4]))

from test_support import *
import refractor.framework as rf
from test_support.creator_support import creator, param, np, pytest


# Origin: plan FT5 (A16), then F0 step 9a (bug 202, the maintainer's ruling
# 2026-12-10): ParamError was a BaseException, so "except Exception" missed it.
# It is an Exception now, and an ordinary handler catches a parameter error.
def test_param_error_is_an_exception():
    assert issubclass(param.ParamError, Exception)
    with pytest.raises(Exception) as e:
        param.Scalar().evaluate(None)
    assert isinstance(e.value, param.ParamError)


# Origin: plan FT5 (A16): required, default and None
def test_config_param_required_default_and_none():
    s = param.Scalar()
    assert s.required and s.default is None
    # a default makes it not required, whatever "required" says
    s = param.Scalar(default=3, required=True)
    assert not s.required and s.default == 3
    s = param.Scalar(required=False)
    # None is not checked for a parameter that is not required
    assert s.evaluate(None) is None
    # but it is for a required one
    with pytest.raises(param.ParamError):
        param.Scalar().evaluate(None)
    # a callable is called with the keyword arguments, then checked
    assert param.Scalar().evaluate(lambda **kw: kw["a"], a=5) == 5
    with pytest.raises(param.ParamError):
        param.Scalar().evaluate(lambda **kw: [1])
    with pytest.raises(NotImplementedError):
        param.ConfigParam().check_type(1)


# Origin: plan FT5 (A16)
def test_any_and_none_value():
    param.AnyValue().check_type(object())
    param.NoneValue().check_type(None)
    with pytest.raises(param.ParamError):
        param.NoneValue().check_type(0)


# Origin: plan FT5 (A16): Choice takes a value of any of its types; its
# arguments must be parameter types
def test_choice():
    c = param.Choice(param.Scalar(int), param.NoneValue(), param.Array(dims=1))
    for ok in (1, None, np.zeros(2)):
        c.check_type(ok)
    for bad in (1.5, np.zeros((2, 2)), "x"):
        with pytest.raises(param.ParamError, match="any of the parameter"):
            c.check_type(bad)
    with pytest.raises(param.ParamError, match="instance of ConfigParam"):
        param.Choice(int)
    # a Choice with a default does not need a value
    assert param.Choice(param.Scalar(), default=1).required is False
    assert str(c) == "Choice([Scalar(dtype=int), NoneValue(), Array(dims=1)])"


# Origin: plan FT5 (A16)
def test_scalar():
    param.Scalar().check_type(1)
    param.Scalar().check_type("s")
    param.Scalar(float).check_type(1.0)
    param.Scalar(bool).check_type(True)
    # a numpy scalar is a scalar
    param.Scalar().check_type(np.float64(1.0))
    for bad in ([1], np.zeros(2), None):
        with pytest.raises(param.ParamError, match="not a scalar"):
            param.Scalar().check_type(bad)
    with pytest.raises(param.ParamError, match="does not match expected"):
        param.Scalar(float).check_type(1)
    # an int is not a float: this is how the creators' parameters of type
    # float refuse an integer
    with pytest.raises(param.ParamError):
        param.Scalar(float).check_type(True)
    assert str(param.Scalar()) == "Scalar()"
    assert str(param.Scalar(str)) == "Scalar(dtype=str)"


# Origin: plan FT5 (A16)
def test_array():
    param.Array().check_type(np.zeros(3))
    param.Array(dims=2).check_type(np.zeros((2, 2)))
    with pytest.raises(param.ParamError, match="not a numpy array"):
        param.Array().check_type([1])
    with pytest.raises(param.ParamError, match="Number of dimensions"):
        param.Array(dims=2).check_type(np.zeros(3))
    assert str(param.Array()) == "Array()"
    assert str(param.Array(dims=1)) == "Array(dims=1)"


# Origin: plan FT5 (A16). F0 step 9, bug 52: param.py Array.check_type
# (and ArrayWithUnit.check_type) tested "isinstance(value.dtype,
# self.dtype)", a numpy dtype instance against a type such as np.float64 or
# float, which is never true, so the dtype argument refused every array.
def test_array_dtype():
    awu = rf.ArrayWithUnit_double_1(np.zeros(3), "m")
    for dtype in (np.float64, float, np.floating):
        param.Array(dtype=dtype).check_type(np.zeros(3))
        param.ArrayWithUnit(dtype=dtype).check_type(awu)
    param.Array(dtype=np.integer).check_type(np.zeros(3, dtype=np.int32))
    param.Array(dtype=bool).check_type(np.zeros(3, dtype=bool))
    # and an array of another type is still refused
    with pytest.raises(param.ParamError, match="does not match"):
        param.Array(dtype=np.float64).check_type(np.zeros(3, dtype=int))
    with pytest.raises(param.ParamError, match="does not match"):
        param.Array(dtype=np.integer).check_type(np.zeros(3))
    with pytest.raises(param.ParamError, match="does not match"):
        param.ArrayWithUnit(dtype=np.integer).check_type(awu)


# Origin: plan FT5 (A16)
def test_array_with_unit():
    awu1 = rf.ArrayWithUnit_double_1(np.zeros(3), "m")
    awu2 = rf.ArrayWithUnit_double_2(np.zeros((2, 2)), "m")
    param.ArrayWithUnit().check_type(awu1)
    param.ArrayWithUnit().check_type(awu2)
    param.ArrayWithUnit(dims=1).check_type(awu1)
    with pytest.raises(param.ParamError, match="Number of dimensions"):
        param.ArrayWithUnit(dims=1).check_type(awu2)
    with pytest.raises(param.ParamError, match="not an ArrayWithUnit"):
        param.ArrayWithUnit().check_type(np.zeros(3))
    with pytest.raises(param.ParamError, match="not an ArrayWithUnit"):
        param.ArrayWithUnit().check_type(rf.DoubleWithUnit(1.0, "m"))
    assert str(param.ArrayWithUnit(dims=1)) == "ArrayWithUnit(dims=1)"


# Origin: plan FT5 (A16)
def test_double_with_unit():
    param.DoubleWithUnit().check_type(rf.DoubleWithUnit(1.0, "m"))
    with pytest.raises(param.ParamError, match="Expected an instance"):
        param.DoubleWithUnit().check_type(1.0)
    assert str(param.DoubleWithUnit()) == "DoubleWithUnit(DoubleWithUnit)"


# Origin: plan FT5 (A16)
def test_iterable():
    param.Iterable().check_type([1])
    param.Iterable().check_type(np.zeros(2))
    param.Iterable().check_type("abc")
    param.Iterable(int).check_type([1, 2])
    with pytest.raises(param.ParamError, match="Expected an iterable"):
        param.Iterable().check_type(5)
    with pytest.raises(param.ParamError, match="index 1 of iterable"):
        param.Iterable(int).check_type([1, "a"])
    # the element type must be a type
    with pytest.raises(param.ParamError, match="type object"):
        param.Iterable("int")
    assert str(param.Iterable()) == "Iterable()"
    assert str(param.Iterable(int)) == "Iterable(int)"


# Origin: plan FT5 (A16)
def test_instance_of_and_dict():
    param.InstanceOf(rf.Pressure).check_type(rf.PressureSigma(
        np.zeros(2), np.array([0.5, 1.0]), 1000.0))
    with pytest.raises(param.ParamError, match="Expected an instance"):
        param.InstanceOf(rf.Pressure).check_type(1)
    param.Dict().check_type({})
    with pytest.raises(param.ParamError):
        param.Dict().check_type([])
    assert str(param.InstanceOf(rf.Pressure)) == "InstanceOf(Pressure)"
    assert str(param.Dict()) == "Dict()"


# Origin: plan FT5 (A16)
def test_object_vector():
    param.ObjectVector().check_type(rf.vector_double())
    param.ObjectVector("double").check_type(rf.vector_double())
    # a list stands in for a vector
    param.ObjectVector().check_type([1, 2])
    param.ObjectVector("double").check_type([])
    with pytest.raises(param.ParamError, match="not a C\\+\\+ vector"):
        param.ObjectVector("string").check_type(rf.vector_double())
    with pytest.raises(param.ParamError):
        param.ObjectVector().check_type(5)
    assert str(param.ObjectVector("altitude")) == "ObjectVector(altitude)"

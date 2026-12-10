from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_as_vector_string():
    v = creator.util.as_vector_string(["a", b"b", "c"])
    assert isinstance(v, rf.vector_string)
    assert list(v) == ["a", "b", "c"]
    assert len(creator.util.as_vector_string([])) == 0
    with pytest.raises(TypeError, match="incompatible"):
        creator.util.as_vector_string(["a", 5])


# Origin: plan FT5 (A15): the u and l conversions of the formatter
def test_extended_formatter():
    f = creator.util.ExtendedFormatter()
    assert f.format("{gas!u}_{gas!l}", gas="O2") == "O2_o2"
    assert f.format("{gas!u}", gas="h2o") == "H2O"
    assert f.format("{a}{b}", a=1, b="x") == "1x"


# Origin: plan FT5 (A15). F0 step 9, bug 53: util.py
# ExtendedFormatter.convert_field called super().convert_field(...) for the
# standard conversions but threw the result away and returned value, so !s,
# !r and !a did nothing.
def test_extended_formatter_standard_conversions():
    f = creator.util.ExtendedFormatter()
    assert f.format("{x!r}", x="a") == "'a'"
    assert f.format("{x!s:.2}", x=1.5) == "1."
    assert f.format("{x!a}", x="\u00e9") == "'\\xe9'"
    with pytest.raises(ValueError, match="conversion"):
        f.format("{x!q}", x="a")


# Origin: plan FT5 (A15): ObjectCapture makes a creator that returns the
# last object of the type that another creator made
def test_object_capture(lam):
    Capture = creator.util.ObjectCapture(rf.Pressure)
    c = Capture({})
    assert c.create() is None
    maker = make(creator.atmosphere.PressureSigma, surface_pressure=1000.0,
                 a_coeff=np.zeros(3), b_coeff=np.array([0.0, 0.5, 1.0]))
    made = maker()
    assert c() is made
    # a new class each call: one capture does not see another's type
    other = creator.util.ObjectCapture(rf.Temperature)({})
    assert other.create() is None


# Origin: plan FT5 (A15): RetrievalComponents is an ordered dict
def test_retrieval_components_type():
    rc = creator.types.RetrievalComponents([("b", 1), ("a", 2)])
    assert list(rc.keys()) == ["b", "a"]
    from collections import OrderedDict
    assert isinstance(rc, OrderedDict)

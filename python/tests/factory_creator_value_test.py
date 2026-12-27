from test_support import *
from test_support.creator_support import *


# Origin: plan FT5 (A15)
def test_array_with_unit_creator_each_rank():
    for shape, cls in (((3,), rf.ArrayWithUnit_double_1),
                       ((2, 3), rf.ArrayWithUnit_double_2),
                       ((2, 2, 3), rf.ArrayWithUnit_double_3)):
        a = build(creator.value.ArrayWithUnit, value=np.ones(shape),
                  units="m")
        assert isinstance(a, cls)
        assert a.units.name == "m"
        assert a.value.shape == shape


# Origin: plan FT5 (A15, A16): a value that is not an array is a ParamError
def test_array_with_unit_creator_bad_input():
    with pytest.raises(param.ParamError):
        build(creator.value.ArrayWithUnit, value=[1.0, 2.0], units="m")
    # Four dimensions are not an ArrayWithUnit rank
    with pytest.raises(param.ParamError):
        build(creator.value.ArrayWithUnit, value=np.ones((1, 1, 1, 1)),
              units="m")


# Origin: plan FT5 (A15)
def test_load_values_from_hdf():
    pytest.importorskip("netCDF4")
    fname = os.path.join(example_config_dir, "example_covariance.h5")
    v = build(creator.value.LoadValuesFromHDF, filename=fname)
    assert isinstance(v, dict)
    assert "surface_pressure" in v
    assert np.asarray(v["surface_pressure"]).ndim == 2


# Origin: plan FT5 (A15)
def test_named_common_value():
    # The name is a parameter; the value is looked up by that name, here
    # in the common store
    v = build(creator.value.NamedCommonValue, store={"wanted": 5},
              name="wanted")
    assert v == 5
    v = build(creator.value.NamedCommonValue, name="wanted", wanted="x")
    assert v == "x"

from test_support import *
from test_support.creator_support import *

aerosol_file = "${abs_top_srcdir}/input/common/input/l2_aerosol_combined.h5"


# Origin: plan FT5 (A15)
def test_aerosol_shape_gaussian(lam):
    s = build(creator.aerosol.AerosolShapeGaussian, pressure=lam["pressure"],
              shape_params=np.array([-4.38203, 1.0, 0.2]),
              create_args={"aerosol_name": "kahn_2b"})
    assert isinstance(s, rf.AerosolShapeGaussian)
    assert isinstance(s, rf.AerosolExtinction)
    assert s.aerosol_name == "kahn_2b"
    # log retrieval is the default: the first state element is the log of
    # the total optical depth
    assert s.coefficient.value[0] == approx(-4.38203)


# Origin: plan FT5 (A15, A16): the aerosol name is passed down by
# AerosolOptical, a creator used alone has none
def test_aerosol_shape_gaussian_needs_name(lam):
    with pytest.raises(param.ParamError):
        build(creator.aerosol.AerosolShapeGaussian, pressure=lam["pressure"],
              shape_params=np.array([-4.38203, 1.0, 0.2]))


# Origin: plan FT5 (A15)
def test_aerosol_shape_gaussian_linear(lam):
    s = build(creator.aerosol.AerosolShapeGaussian, pressure=lam["pressure"],
              shape_params=np.array([0.02, 1.0, 0.2]), log_retrieval=False,
              create_args={"aerosol_name": "x"})
    assert s.coefficient.value[0] == approx(0.02)


# Origin: plan FT5 (A15)
@pytest.mark.parametrize("kw,mapping_cls", [
    ({}, rf.StateMappingLinear),
    ({"log_retrieval": True}, rf.StateMappingLog),
    ({"log_retrieval": False}, rf.StateMappingLinear),
    ({"mapping": rf.StateMappingLog()}, rf.StateMappingLog)])
def test_aerosol_profile_extinction(lam, kw, mapping_cls):
    n = lam["pressure"].max_number_level
    e = build(creator.aerosol.AerosolProfileExtinction,
              pressure=lam["pressure"],
              extinction_profile=np.full(n, 0.01),
              create_args={"aerosol_name": "ice"}, **kw)
    assert isinstance(e, rf.AerosolExtinctionLevel)
    assert e.aerosol_name == "ice"
    assert isinstance(e.state_mapping, mapping_cls)


# Origin: plan FT5 (A16): log_retrieval and mapping are exclusive
def test_aerosol_profile_extinction_ambiguous(lam):
    n = lam["pressure"].max_number_level
    with pytest.raises(param.ParamError, match="ambiguous"):
        build(creator.aerosol.AerosolProfileExtinction,
              pressure=lam["pressure"], extinction_profile=np.full(n, 0.01),
              log_retrieval=True, mapping=rf.StateMappingLog())


# Origin: plan FT5 (A15)
def test_aerosol_property_hdf(lam):
    p = build(creator.aerosol.AerosolPropertyHdf, pressure=lam["pressure"],
              filename=aerosol_file, create_args={"aerosol_name": "kahn_2b"})
    assert isinstance(p, rf.AerosolPropertyHdf)
    # An explicit prop_name replaces the aerosol name
    p2 = build(creator.aerosol.AerosolPropertyHdf, pressure=lam["pressure"],
               filename=aerosol_file, prop_name="wc_008",
               create_args={"aerosol_name": "water"})
    assert isinstance(p2, rf.AerosolPropertyHdf)


# Origin: plan FT5 (A15)
def test_aerosol_definition(lam):
    ext = rf.AerosolShapeGaussian(lam["pressure"], np.array([-4.0, 1, 0.2]),
                                  "kahn_2b", False)
    prop = build(creator.aerosol.AerosolPropertyHdf, pressure=lam["pressure"],
                 filename=aerosol_file, create_args={"aerosol_name": "kahn_2b"})
    d = build(creator.aerosol.AerosolDefinition, extinction=ext,
              properties=prop)
    assert d["extinction"] is ext
    assert d["properties"] is prop
    with pytest.raises(param.ParamError):
        build(creator.aerosol.AerosolDefinition, extinction=1,
              properties=prop)


# Origin: plan FT5 (A15)
def test_aerosol_optical(lam):
    a = build(creator.aerosol.AerosolOptical, aerosols=["water", "ice"],
              pressure=lam["pressure"],
              relative_humidity=lam["relative_humidity"],
              water={"creator": creator.aerosol.AerosolDefinition,
                     "extinction": {
                         "creator": creator.aerosol.AerosolShapeGaussian,
                         "shape_params": np.array([-4.38, 0.75, 0.1]),
                         "pressure": lam["pressure"]},
                     "properties": {
                         "creator": creator.aerosol.AerosolPropertyHdf,
                         "pressure": lam["pressure"],
                         "filename": aerosol_file,
                         "prop_name": "wc_008"}},
              ice={"creator": creator.aerosol.AerosolDefinition,
                   "extinction": {
                       "creator": creator.aerosol.AerosolShapeGaussian,
                       "shape_params": np.array([-4.38, 0.3, 0.04]),
                       "pressure": lam["pressure"]},
                   "properties": {
                       "creator": creator.aerosol.AerosolPropertyHdf,
                       "pressure": lam["pressure"],
                       "filename": aerosol_file,
                       "prop_name": "ice_cloud_MODIS6_deltaM_1000"}})
    assert isinstance(a, rf.AerosolOptical)
    assert a.number_particle == 2
    assert list(a.aerosol_name) == ["water", "ice"]


def water_aerosol(lam, **kw):
    return build(creator.aerosol.AerosolOptical, aerosols=["water"],
                 pressure=lam["pressure"],
                 relative_humidity=lam["relative_humidity"],
                 water={"creator": creator.aerosol.AerosolDefinition,
                        "extinction": {
                            "creator": creator.aerosol.AerosolShapeGaussian,
                            "shape_params": np.array([-4.38, 0.75, 0.1]),
                            "pressure": lam["pressure"]},
                        "properties": {
                            "creator": creator.aerosol.AerosolPropertyHdf,
                            "pressure": lam["pressure"],
                            "filename": aerosol_file,
                            "prop_name": "wc_008"}}, **kw)


# Origin: F0 step 9, bug 168: reference_wn was declared Scalar(int) with a
# float default (1e4 / 0.755), so a configuration that set it (a wavenumber,
# a float) got a ParamError. The value set reaches the C++ object: the
# optical depth of a wavenumber depends on the reference wavenumber.
def test_aerosol_optical_reference_wn(lam):
    def od(a):
        return a.extinction_optical_depth_each_layer(13000.0).value

    default = water_aerosol(lam)
    assert od(water_aerosol(lam, reference_wn=1e4 / 0.755)) == approx(od(default))
    set_wn = water_aerosol(lam, reference_wn=6000.0)
    assert od(set_wn) != approx(od(default))
    a = default
    direct = rf.AerosolOptical([a.aerosol_extinction(0)],
                               [a.aerosol_property(0)], lam["pressure"],
                               lam["relative_humidity"], 6000.0)
    assert od(set_wn) == approx(od(direct))


# Origin: plan FT5 (A16): a definition without the extinction block
def test_aerosol_optical_incomplete_definition(lam):
    with pytest.raises(param.ParamError, match="exitinction|extinction"):
        build(creator.aerosol.AerosolOptical, aerosols=["x"],
              pressure=lam["pressure"],
              relative_humidity=lam["relative_humidity"], x={"a": 1})
    with pytest.raises(param.ParamError, match="peroperties|properties"):
        build(creator.aerosol.AerosolOptical, aerosols=["x"],
              pressure=lam["pressure"],
              relative_humidity=lam["relative_humidity"],
              x={"extinction": 1})


# Origin: review pass 1 of 2026-12, P23: without a name, SWIG's overload error
# and None + "/Properties"
def test_aerosol_creators_need_a_name(lam):
    n = lam["pressure"].max_number_level
    with pytest.raises(param.ParamError, match="aerosol_name not supplied"):
        build(creator.aerosol.AerosolProfileExtinction, pressure=lam["pressure"], extinction_profile=np.full(n, 0.01))
    with pytest.raises(param.ParamError, match="aerosol_name supplied"):
        build(creator.aerosol.AerosolPropertyHdf, pressure=lam["pressure"], filename=aerosol_file)
    # prop_name is enough
    build(creator.aerosol.AerosolPropertyHdf, pressure=lam["pressure"], filename=aerosol_file, prop_name="wc_008")

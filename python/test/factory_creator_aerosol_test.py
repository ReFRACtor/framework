from test_support import *
from test_support.creator_support import *


aerosol_file = "${abs_top_srcdir}/input/common/input/l2_aerosol_combined.h5"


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

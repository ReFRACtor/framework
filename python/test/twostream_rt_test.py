# Bad input to TwostreamRt and TwostreamRtDriver.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *
from test_support.crash_support import run_python, assert_crashed, skip_unless_blitz_checks

WN = 12929.94
pars = rf.Lidort_Pars.instance()


def make_rt(objs, sza=None, zen=None, azm=None):
    atm = objs.atmosphere
    stokes = objs.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    return rf.TwostreamRt(atm, stokes,
                          np.full(n, 45.0) if sza is None else sza,
                          np.full(n, 20.0) if zen is None else zen,
                          np.full(n, 30.0) if azm is None else azm, False)


# Origin: plan FT7
@require_serialize
def test_geometry_of_the_wrong_size(lambertian_objects):
    for kw in ({"sza": np.array([45.0])}, {"zen": np.zeros(0), "sza": np.zeros(0), "azm": np.zeros(0)}):
        with pytest.raises(RuntimeError, match="all need to be size number_spectrometer"):
            make_rt(lambertian_objects, **kw)


# Origin: plan FT7: NaN angle and indexes outside the atmosphere's
@require_serialize
def test_nan_angle_and_bad_spectrometer_index(lambertian_objects):
    n = lambertian_objects.atmosphere.number_spectrometer
    with pytest.raises(RuntimeError, match="Out of range error"):
        make_rt(lambertian_objects, sza=np.full(n, np.nan)).stokes_single_wn(WN, 0, None)
    rt = make_rt(lambertian_objects)
    for spec in (-1, 99):
        with pytest.raises(RuntimeError, match="Out of range error"):
            rt.stokes_single_wn(WN, spec, None)


# Origin: plan FT7: more geometries in one call than the build allows
@require_serialize
def test_multi_view_too_many_geometries(lambertian_objects):
    rt = make_rt(lambertian_objects)
    with pytest.raises(RuntimeError, match="compiled to allow at most"):
        rt.stokes_multi_view_single_wn(WN, 0, np.array([45.0]), np.full(9, 20.0), np.full(9, 30.0), None)


# Origin: plan FT7
def test_unknown_surface_type():
    with pytest.raises(RuntimeError, match="Unhandled BRDF type index"):
        rf.TwostreamRtDriver(10, 99)


# Origin: plan FT7, bug 98: TwostreamRtDriver doesn't check the number
# of layers against what 2stream was built for (Lidort_Pars.maxlayers(), 70
# here): 71, 500, 0 and -3 are taken (twostream_driver.cc:286, the
# LIDORT driver does check, lidort_rt_driver.cc:63)
@pytest.mark.xfail(strict=True, reason="bug 98: TwostreamRtDriver takes a number of layers outside 1..maxlayers")
@pytest.mark.parametrize("nlayers", [pars.maxlayers() + 1, 500, 0, -3])
def test_layers_out_of_range_refused(nlayers):
    with pytest.raises(RuntimeError):
        rf.TwostreamRtDriver(nlayers, 1)


# Origin: plan FT7, bug 98: crash. With more layers than the build
# allows the first use of the driver, setup_height_grid, hits Blitz's slice
# assertion (SIGABRT in Debug, a write past the array in Release, which
# returned without an error there). Changed 2026-12-08: skips in a build
# without Blitz's checks.
def test_layers_above_the_maximum_crash_at_first_use():
    skip_unless_blitz_checks("the write past the array")
    r = run_python(f"""
        n = rf.Lidort_Pars.instance().maxlayers() + 1
        d = rf.TwostreamRtDriver(n, 1)
        d.setup_height_grid(np.linspace(100.0, 0.0, n + 1))
        """)
    assert_crashed(r, "Bad array slice")


# Origin: plan FT7: the grid must be the size the driver was made with
def test_height_grid_of_another_size():
    d = rf.TwostreamRtDriver(70, 1)
    with pytest.raises(RuntimeError, match="does not support the number of layers changing"):
        d.setup_height_grid(np.linspace(100.0, 0.0, 10))

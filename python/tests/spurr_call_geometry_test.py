# The geometry given in the call to LidortRt.stokes_single_wn_with_geometry gives what an
# object built with that geometry gives.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

WN = 12929.94
SENSOR_INDEX = 0


def make_rt(objs, sza, zen, azm):
    atm = objs.atmosphere
    stokes = objs.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    return rf.LidortRt(atm, stokes, np.full(n, sza), np.full(n, zen), np.full(n, azm),
                       False, 8, 16, False)


@require_serialize
def test_call_geometry(lambertian_objects):
    rt = make_rt(lambertian_objects, 45.0, 19.0, 82.5)
    v_a = make_rt(lambertian_objects, 45.0, 19.0, 82.5).stokes_single_wn(WN, SENSOR_INDEX, None)
    r_b = make_rt(lambertian_objects, 30.0, 40.0, 150.0).stokes_and_jacobian_single_wn(WN, SENSOR_INDEX, None)
    assert abs(v_a - r_b.value).max() > 1e-3 * abs(v_a).max()

    for sza, zen, azm, ref in [(45.0, 19.0, 82.5, v_a), (30.0, 40.0, 150.0, r_b.value), (45.0, 19.0, 82.5, v_a)]:
        np.testing.assert_array_equal(rt.stokes_single_wn_with_geometry(WN, SENSOR_INDEX, sza, zen, azm, None), ref)
    res = rt.stokes_and_jacobian_single_wn_with_geometry(WN, SENSOR_INDEX, 30.0, 40.0, 150.0, None)
    np.testing.assert_array_equal(res.jacobian, r_b.jacobian)
    # The constructor geometry is still used without angles
    np.testing.assert_array_equal(rt.stokes_single_wn(WN, SENSOR_INDEX, None), v_a)

    # An object built without a geometry needs it in every call
    atm = lambertian_objects.atmosphere
    stokes = lambertian_objects.rt.low_stream_radiative_transfer.stokes_coefficient
    rt0 = rf.LidortRt(atm, stokes, False, 8, 16, False)
    np.testing.assert_array_equal(rt0.stokes_single_wn_with_geometry(WN, SENSOR_INDEX, 45.0, 19.0, 82.5, None), v_a)
    with pytest.raises(Exception):
        rt0.stokes_single_wn(WN, SENSOR_INDEX, None)

    # The same for 2stream and VLIDORT, which have their own constructors without angles
    n = atm.number_spectrometer
    ts_ref = rf.TwostreamRt(atm, stokes, np.full(n, 45.0), np.full(n, 19.0), np.full(n, 82.5), False).stokes_single_wn(WN, SENSOR_INDEX, None)
    ts0 = rf.TwostreamRt(atm, stokes, False)
    np.testing.assert_array_equal(ts0.stokes_single_wn_with_geometry(WN, SENSOR_INDEX, 45.0, 19.0, 82.5, None), ts_ref)
    with pytest.raises(Exception):
        ts0.stokes_single_wn(WN, SENSOR_INDEX, None)

    with pytest.raises(Exception):
        rt.stokes_single_wn_with_geometry(WN, SENSOR_INDEX, 95.0, 19.0, 82.5, None)

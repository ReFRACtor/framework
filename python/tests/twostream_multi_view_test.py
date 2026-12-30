# Several viewing geometries in one 2stream call through TwostreamRt,
# checked against one TwostreamRt per geometry. The geometries share the
# atmosphere and surface of one spectrometer index.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

WN = 12929.94
SENSOR_INDEX = 0
SZA = np.array([45.0])
ZEN_ALL = np.array([2.0, 19.0, 36.0, 53.0, 70.0])
AZM_ALL = np.array([10.0, 82.5, 155.0, 227.5, 300.0])

# 2stream sets the number of beams, viewing angles and azimuths all to the
# number of geometries in observation geometry mode, so the smallest of the
# compiled maxima limits it
_pars = rf.Lidort_Pars.instance()
NMAX = min(_pars.maxbeams(), _pars.max_user_streams(), _pars.max_user_relazms(),
           _pars.max_user_obsgeoms())
NVIEW = min(5, NMAX)
ZEN = ZEN_ALL[:NVIEW]
AZM = AZM_ALL[:NVIEW]


def make_rt(objs, zen, azm):
    atm = objs.atmosphere
    stokes = objs.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    rt = rf.TwostreamRt(atm, stokes, np.full(n, SZA[0]), np.full(n, zen), np.full(n, azm), False)
    return rt


@require_serialize
def test_twostream_multi_view(lambertian_objects):
    rt = make_rt(lambertian_objects, ZEN[0], AZM[0])
    value = rt.stokes_multi_view_single_wn(WN, SENSOR_INDEX, SZA, ZEN, AZM, None)
    res = rt.stokes_and_jacobian_multi_view_single_wn(WN, SENSOR_INDEX, SZA, ZEN, AZM, None)
    nsv = lambertian_objects.state_vector.state.shape[0]
    assert value.shape == (NVIEW, rt.number_stokes)
    assert res.value.shape == (NVIEW, rt.number_stokes)
    assert res.jacobian.shape == (NVIEW, rt.number_stokes, nsv)
    for i in range(NVIEW):
        rt1 = make_rt(lambertian_objects, ZEN[i], AZM[i])
        v1 = rt1.stokes_single_wn(WN, SENSOR_INDEX, None)
        r1 = rt1.stokes_and_jacobian_single_wn(WN, SENSOR_INDEX, None)
        np.testing.assert_allclose(value[i], v1, rtol=0, atol=1e-12 * abs(v1).max())
        np.testing.assert_allclose(res.value[i], v1, rtol=0, atol=1e-12 * abs(v1).max())
        np.testing.assert_allclose(res.jacobian[i], r1.jacobian, rtol=0,
                                   atol=1e-12 * abs(r1.jacobian).max())


def test_twostream_multi_view_too_many():
    d = rf.TwostreamRtDriver(2, 1, False, True, False)  # 2 layers, 1 = LAMBERTIAN
    n = NMAX + 1
    with pytest.raises(Exception):
        d.setup_multi_view_geometry(SZA, np.zeros(n), np.full(n, 10.0))

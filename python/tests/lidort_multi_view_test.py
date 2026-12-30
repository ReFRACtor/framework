# Several viewing geometries in one LIDORT call through LidortRt,
# checked against one LidortRt per geometry. The geometries share the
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

# As many views as LIDORT was built for (the number of doublets is limited
# by the maximum number of viewing zenith angles and of azimuths), up to 5
_pars = rf.Lidort_Pars.instance()
NVIEW = min(5, _pars.max_user_streams(), _pars.max_user_relazms())
ZEN = ZEN_ALL[:NVIEW]
AZM = AZM_ALL[:NVIEW]


def make_rt(objs, zen, azm):
    atm = objs.atmosphere
    stokes = objs.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    rt = rf.LidortRt(atm, stokes, np.full(n, SZA[0]), np.full(n, zen), np.full(n, azm),
                     False, 8, 16, False)
    # Every call uses all the Fourier terms, so one call with several
    # geometries and one call per geometry agree to round off
    rt.rt_driver.lidort_interface.lidort_fixin.cont().ts_fourier_accuracy(0.0)
    return rt


@require_serialize
def test_lidort_multi_view(lambertian_objects):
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


@require_serialize
def test_lidort_multi_view_driver(lambertian_objects):
    '''The driver-level call returns one row per geometry.'''
    d = rf.LidortRtDriver(8, 16, False, 1, np.array([35.0]), False)  # 1 = LAMBERTIAN
    d.set_plane_parallel()
    d.lidort_interface.lidort_fixin.cont().ts_fourier_accuracy(0.0)
    heights = np.array([100.0, 0.0])
    pf = np.zeros((16, 1, 1))
    pf[0, 0, 0] = 1.0
    pf[2, 0, 0] = 0.5
    r = d.reflectance_multi_view_calculate(heights, SZA, AZM, ZEN, 1, np.array([0.1]),
                                           np.array([0.02]), np.array([0.99]), pf)
    assert r.shape == (NVIEW, 1)
    assert d.number_geometry == NVIEW
    for i in range(NVIEW):
        r1 = d.reflectance_calculate(heights, SZA[0], AZM[i], ZEN[i], 1, np.array([0.1]),
                                     np.array([0.02]), np.array([0.99]), pf)
        assert r1[0] == pytest.approx(r[i, 0], rel=1e-12)
    assert d.number_geometry == 1


def test_lidort_multi_view_too_many():
    d = rf.LidortRtDriver(8, 16, False, 1, np.array([35.0]), False)
    n = min(_pars.max_user_streams(), _pars.max_user_relazms()) + 1
    with pytest.raises(Exception):
        d.setup_multi_view_geometry(SZA, np.zeros(n), np.full(n, 10.0))

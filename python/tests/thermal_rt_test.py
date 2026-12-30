# Integration tests of thermal emission through the full RT stack
# (AtmosphereStandard -> SpurrRt -> LIDORT/VLIDORT/First Order drivers),
# checking radiance Jacobians with respect to the state vector against
# finite differences. These exercise the blackbody chain rule (atmosphere
# temperature on levels, surface temperature) that driver-level tests cannot.

import os

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

# A 2.06 micron (SC-band) wavenumber with appreciable 290 K emission
WN = 4810.0
SENSOR_INDEX = 2


@pytest.fixture(scope="function")
def thermal_setup(lambertian_objects):
    '''The sample Lambertian atmosphere, rebuilt with a retrieved surface
    temperature so it can drive a thermal RT.'''
    atm = lambertian_objects.atmosphere
    sv = lambertian_objects.state_vector
    nspec = atm.number_spectrometer
    surf_temp = rf.SurfaceTemperatureDirect(
        rf.ArrayWithUnit_double_1(np.full(nspec, 290.0), rf.Unit("K")))
    sv.add_observer(surf_temp)
    x0 = np.append(np.array(sv.state), np.full(nspec, 290.0))
    sv.update_state(x0)
    tatm = rf.AtmosphereStandard(atm.absorber, atm.pressure, atm.temperature,
                                 atm.rayleigh, atm.aerosol, atm.relative_humidity,
                                 atm.ground, surf_temp, atm.altitude_obj,
                                 atm.constant)
    stokes = lambertian_objects.rt.low_stream_radiative_transfer.stokes_coefficient
    geom = [np.full(nspec, v) for v in (30.0, 0.0, 0.0)]  # sza, zen, azm
    return sv, x0, tatm, stokes, geom


def state_index(sv, prefix):
    return [i for i, n in enumerate(sv.state_vector_name) if n.startswith(prefix)][0]


def check_jacobian_fd(rt, sv, x0, indexes, rtol=5e-3):
    r = rt.stokes_and_jacobian_single_wn(WN, SENSOR_INDEX, None)
    assert r.value[0] > 0
    for i in indexes:
        eps = 1e-4 * max(1.0, abs(x0[i]))
        x = x0.copy()
        x[i] += eps
        sv.update_state(x)
        rp = rt.stokes_single_wn(WN, SENSOR_INDEX, None)
        sv.update_state(x0)
        fd = (rp[0] - r.value[0]) / eps
        assert r.jacobian[0, i] == pytest.approx(fd, rel=rtol), sv.state_vector_name[i]
    return r


def thermal_state_indexes(sv):
    return [state_index(sv, "H2O Scaling"),
            state_index(sv, "Surface Pressure"),
            state_index(sv, "Temperature Offset"),
            state_index(sv, "Ground Lambertian SC-Band Albedo Parm 1"),
            state_index(sv, f"Surface Temperature for sensor index {SENSOR_INDEX}")]


@require_serialize
def test_lidort_thermal_jacobian(thermal_setup):
    sv, x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    rt = rf.LidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, False, True)
    check_jacobian_fd(rt, sv, x0, thermal_state_indexes(sv))


@require_serialize
def test_lidort_thermal_downwelling_jacobian(thermal_setup):
    sv, x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    rt = rf.LidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, False, True)
    up = rt.stokes_single_wn(WN, SENSOR_INDEX, None)[0]
    rt.rt_driver.set_downwelling(True)
    # Surface temperature only reaches a BOA up-looking observer through
    # scattering, so it is not checked here
    r = check_jacobian_fd(rt, sv, x0, thermal_state_indexes(sv)[:4])
    assert r.value[0] != pytest.approx(up, rel=1e-3)


@require_serialize
def test_vlidort_lidort_thermal_consistency(thermal_setup):
    sv, x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    lrt = rf.LidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, False, True)
    vrt = rf.VlidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, 1, False, True)
    idx = thermal_state_indexes(sv)
    rl = lrt.stokes_and_jacobian_single_wn(WN, SENSOR_INDEX, None)
    rv = check_jacobian_fd(vrt, sv, x0, idx)
    assert rv.value[0] == pytest.approx(rl.value[0], rel=1e-6)
    np.testing.assert_allclose(rv.jacobian[0, idx], rl.jacobian[0, idx], rtol=1e-5)


@require_serialize
def test_first_order_thermal_jacobian(thermal_setup):
    sv, x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    rt = rf.FirstOrderRt(tatm, stokes, sza, zen, azm, 1, 2, False, True)
    check_jacobian_fd(rt, sv, x0, thermal_state_indexes(sv))


# Origin: review pass 1, R3 (bug 246)
@require_serialize
def test_twostream_thermal_jacobian(thermal_setup):
    sv, x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    rt = rf.TwostreamRt(tatm, stokes, sza, zen, azm, False, False, True)
    check_jacobian_fd(rt, sv, x0, thermal_state_indexes(sv))


def has_absco_around_wn():
    '''False with the reduced ABSCO tables, which have one point of this band. The
    PCA takes the logarithm of the gas optical depths, so it needs all of them.'''
    table = os.path.join(absco_data_dir or "", "legacy/h2o_hitran12.h5")
    if not os.path.exists(table):
        return False
    wn = rf.HdfFile(table).read_double_1d("Wavenumber")
    return np.count_nonzero(np.abs(wn - WN) < 5.2) > 1000


def pca_rt(thermal_setup, num_eofs):
    _sv, _x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    # On points of the ABSCO table's 0.01 cm^-1 grid: it doesn't interpolate in wavenumber
    sd = rf.SpectralDomain(WN + 0.17 * np.arange(-30, 30), rf.Unit("cm^-1"))
    return sd, rf.PCARt(tatm, "CO2", rf.PCABinning.UVVSWIR_V3, 9, num_eofs, stokes,
                        sza, zen, azm, 4, 8, False, True)


# With more EOFs than a bin has points for, each point is a full calculation, and
# the Jacobian is exact.
# Origin: review pass 1, R3 (bug 246)
@require_serialize
def test_pca_thermal_jacobian_full_bins(thermal_setup):
    sv, x0, *_ = thermal_setup
    sd, rt = pca_rt(thermal_setup, 40)
    r = rt.reflectance(sd, SENSOR_INDEX).spectral_range.data_ad
    assert np.all(r.value > 0)
    for i in thermal_state_indexes(sv):
        eps = 1e-4 * max(1.0, abs(x0[i]))
        x = x0.copy()
        x[i] += eps
        sv.update_state(x)
        rp = rt.reflectance(sd, SENSOR_INDEX, True).spectral_range.data.copy()
        sv.update_state(x0)
        fd = (rp - r.value) / eps
        np.testing.assert_allclose(r.jacobian[:, i], fd, atol=5e-3 * np.abs(fd).max(),
                                   err_msg=sv.state_vector_name[i])


# In a bin that uses the PCA the Jacobian is an approximation: the correction
# factor times the 2stream Jacobian (the factor's own derivative is left out),
# plus the first order one. So it is compared with that, not with finite
# differences.
# Origin: review pass 1, R3 (bug 246)
@require_serialize
@pytest.mark.skipif(not has_absco_around_wn(), reason="needs the full ABSCO tables around 4810 cm^-1")
def test_pca_thermal_jacobian(thermal_setup):
    sv, x0, *_ = thermal_setup
    sd, rt = pca_rt(thermal_setup, 2)
    r = rt.stokes_and_jacobian(sd, SENSOR_INDEX)
    expected = np.empty((sd.rows, len(x0)))
    for k, wn in enumerate(sd.data):
        two = rt.twostream.stokes_and_jacobian_single_wn(wn, SENSOR_INDEX, None)
        first = rt.first_order.stokes_and_jacobian_single_wn(wn, SENSOR_INDEX, None)
        factor = (r.value[k, 0] - first.value[0]) / two.value[0]
        expected[k] = factor * two.jacobian[0] + first.jacobian[0]
    for i in thermal_state_indexes(sv):
        assert np.abs(expected[:, i]).max() > 0
        np.testing.assert_allclose(r.jacobian[:, 0, i], expected[:, i],
                                   atol=1e-9 * np.abs(expected[:, i]).max(),
                                   err_msg=sv.state_vector_name[i])


# Origin: plan F0 step 8b and FD4, bug list row 27. The thermal source is the blackbody radiance, in
# W/m^2/sr/cm^-1 (as rf.planck), so that is what an RT with only that source returns. With the sun it is sr^-1.
@require_serialize
@pytest.mark.parametrize("kind", ["lidort", "vlidort", "twostream", "first_order", "hres", "pca"])
@pytest.mark.parametrize("solar,thermal", [(False, True), (True, False), (True, True)])
def test_reflectance_units(thermal_setup, kind, solar, thermal):
    sv, x0, tatm, stokes, (sza, zen, azm) = thermal_setup
    lidort = rf.LidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, solar, thermal)
    rt = {
        "lidort": lambda: lidort,
        "vlidort": lambda: rf.VlidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, 3, solar, thermal),
        "twostream": lambda: rf.TwostreamRt(tatm, stokes, sza, zen, azm, True, solar, thermal),
        "first_order": lambda: rf.FirstOrderRt(tatm, stokes, sza, zen, azm, 4, 8, solar, thermal),
        "hres": lambda: rf.HresWrapper(lidort),
        "pca": lambda: rf.PCARt(tatm, "CO2", rf.PCABinning.UVVSWIR_V3, 9, 2, stokes, sza, zen, azm, 4, 8,
                                solar, thermal),
    }[kind]()
    expected = rf.Unit("sr^-1") if solar else rf.Unit("W / m^2 / sr / cm^-1")
    assert rt.reflectance_units.is_commensurate(expected)
    assert rt.reflectance_units.conversion_to_si == pytest.approx(expected.conversion_to_si)
    if kind in ("lidort", "twostream"):
        sd = rf.SpectralDomain(np.array([WN]), rf.Unit("cm^-1"))
        u = rt.reflectance(sd, SENSOR_INDEX, True).spectral_range.units
        assert u.is_commensurate(expected)
        assert u.conversion_to_si == pytest.approx(expected.conversion_to_si)

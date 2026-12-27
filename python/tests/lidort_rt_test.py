# Bad input to LidortRt and LidortRtDriver, and LIDORT given parameters
# outside what it was built for. The limits are the build's (Lidort_Pars).

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *
from test_support.crash_support import run_python

pars = rf.Lidort_Pars.instance()
WN = 12929.94


def make_rt(objs, nstream=8, nmoment=16, sza=None, zen=None, azm=None):
    atm = objs.atmosphere
    stokes = objs.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    return rf.LidortRt(atm, stokes,
                       np.full(n, 45.0) if sza is None else sza,
                       np.full(n, 20.0) if zen is None else zen,
                       np.full(n, 30.0) if azm is None else azm,
                       False, nstream, nmoment, False)


# Origin: plan FT7: streams and moments outside 1..maxstreams and
# 2..maxmoments_input are refused by the constructor, with the range in the message
@require_serialize
@pytest.mark.parametrize("ns,nm", [(0, 16), (-1, 16), (pars.maxstreams() + 1, 16), (100000, 16),
                                   (8, 1), (8, 0), (8, -4), (8, pars.maxmoments_input() + 1), (8, 10**6)])
def test_streams_and_moments_out_of_range(lambertian_objects, ns, nm):
    with pytest.raises(RuntimeError, match="Out of range error"):
        make_rt(lambertian_objects, ns, nm)
    with pytest.raises(RuntimeError, match="Out of range error"):
        rf.LidortRtDriver(ns, nm, False, 1, np.array([30.0]), False)


# Origin: plan FT7: the largest numbers the build allows work
@require_serialize
def test_streams_and_moments_at_the_maxima(lambertian_objects):
    rt = make_rt(lambertian_objects, pars.maxstreams(), pars.maxmoments_input())
    assert rt.stokes_single_wn(WN, 0, None)[0] > 0


# Origin: plan FT7: surface types that don't exist
@pytest.mark.parametrize("surface", [99, -1])
def test_unknown_surface_type(surface):
    with pytest.raises(RuntimeError, match="Unhandled BRDF type index"):
        rf.LidortRtDriver(8, 16, False, surface, np.array([30.0]), False)


# Origin: plan FT7: angles and spectrometer arrays of another size than the
# atmosphere's number of spectrometers
@require_serialize
def test_geometry_of_the_wrong_size(lambertian_objects):
    for kw in ({"sza": np.array([45.0])}, {"zen": np.zeros(0), "sza": np.zeros(0), "azm": np.zeros(0)}):
        with pytest.raises(RuntimeError, match="all need to be size number_spectrometer"):
            make_rt(lambertian_objects, **kw)


# Origin: plan FT7: angles outside 0..90 (or NaN) are refused when the RT is
# made or run, naming the value; a spectrometer index outside the atmosphere's
@require_serialize
@pytest.mark.parametrize("kw", [{"sza": 100.0}, {"sza": 90.0}, {"sza": -45.0}, {"sza": np.nan}])
def test_angle_out_of_range(lambertian_objects, kw):
    n = lambertian_objects.atmosphere.number_spectrometer
    arg = {k: np.full(n, v) for k, v in kw.items()}
    with pytest.raises(RuntimeError, match="Out of range error"):
        make_rt(lambertian_objects, **arg).stokes_single_wn(WN, 0, None)


# A viewing zenith of 90 is refused too, though LIDORT takes it: a horizontal
# view has no solution in a plane parallel atmosphere.
# Origin: plan FT7; bug 163, triage T19
@require_serialize
@pytest.mark.parametrize("zen", [90.0, 200.0, -1.0, np.nan])
def test_viewing_zenith_out_of_range(lambertian_objects, zen):
    n = lambertian_objects.atmosphere.number_spectrometer
    with pytest.raises(RuntimeError, match="viewing zenith angle is .* less than 90"):
        make_rt(lambertian_objects, zen=np.full(n, zen)).stokes_single_wn(WN, 0, None)
    rt = make_rt(lambertian_objects)
    with pytest.raises(RuntimeError, match="viewing zenith angle is"):
        rt.stokes_multi_view_single_wn(WN, 0, np.array([45.0]), np.array([zen]), np.array([0.0]), None)


# Origin: F0 step 9, bug 163: an azimuth of 360 degrees is the same as 0
# (LIDORT and VLIDORT take [0, 360]); the solar and viewing zenith checks are
# unchanged (LIDORT refuses a solar zenith of 90)
@require_serialize
def test_azimuth_360(lambertian_objects):
    n = lambertian_objects.atmosphere.number_spectrometer
    s0 = make_rt(lambertian_objects, azm=np.full(n, 0.0)).stokes_single_wn(WN, 0, None)
    s360 = make_rt(lambertian_objects, azm=np.full(n, 360.0)).stokes_single_wn(WN, 0, None)
    assert np.allclose(s360, s0, rtol=1e-10, atol=0)
    rt = make_rt(lambertian_objects)
    s0m = rt.stokes_multi_view_single_wn(WN, 0, np.array([45.0]), np.array([20.0]), np.array([0.0]), None)
    s360m = rt.stokes_multi_view_single_wn(WN, 0, np.array([45.0]), np.array([20.0]), np.array([360.0]), None)
    assert np.allclose(s360m, s0m, rtol=1e-10, atol=0)
    with pytest.raises(RuntimeError, match="Value:           360.5"):
        make_rt(lambertian_objects, azm=np.full(n, 360.5)).stokes_single_wn(WN, 0, None)


# Origin: plan FT7
@require_serialize
@pytest.mark.parametrize("spec", [-1, 99])
def test_spectrometer_index_out_of_range(lambertian_objects, spec):
    rt = make_rt(lambertian_objects)
    with pytest.raises(RuntimeError, match="Out of range error"):
        rt.stokes_single_wn(WN, spec, None)


# Origin: plan FT7: multi view calls with more geometries than the build
# allows, with Zen and Azm of different sizes, with none
@require_serialize
def test_multi_view_bad_geometries(lambertian_objects):
    rt = make_rt(lambertian_objects)
    sza = np.array([45.0])
    with pytest.raises(RuntimeError, match="compiled to allow at most"):
        rt.stokes_multi_view_single_wn(WN, 0, sza, np.full(pars.max_user_streams() + 1, 20.0),
                                       np.full(pars.max_user_streams() + 1, 30.0), None)
    with pytest.raises(RuntimeError, match="Zen and Azm need to be the same size"):
        rt.stokes_multi_view_single_wn(WN, 0, sza, np.full(2, 20.0), np.full(3, 30.0), None)
    with pytest.raises(RuntimeError, match="at least one solar and one viewing"):
        rt.stokes_multi_view_single_wn(WN, 0, sza, np.zeros(0), np.zeros(0), None)


# Origin: plan FT7: a wavenumber that is NaN or negative: LIDORT fails and
# the exception is raised (its reason is not in the message, bug 96).
# Changed F0 step 9 (bug 103): a NaN is refused by the absorber first
@require_serialize
@pytest.mark.parametrize("wn,msg", [(float("nan"), "is not finite"), (-5.0, "LIDORT Error")])
def test_bad_wavenumber_raises(lambertian_objects, wn, msg):
    rt = make_rt(lambertian_objects)
    with pytest.raises(RuntimeError, match=msg):
        rt.stokes_single_wn(wn, 0, None)


# Origin: plan FT7, bug 96: when LIDORT failed, the exception said
# only "LIDORT Error at <file>:<line>"; the reason ("Bad input: Fewer than 2N
# Expansion coefficients with delta-M") went to stderr only (a strict xfail
# until F0 step 9a)
@require_serialize
def test_lidort_failure_message_has_the_reason(lambertian_objects):
    rt = make_rt(lambertian_objects, 8, 10)
    with pytest.raises(RuntimeError) as e:
        rt.stokes_single_wn(WN, 0, None)
    assert "Bad input" in str(e.value)


# Origin: F0 step 9a, bug 96 (its siblings): each of the six LIDORT and
# VLIDORT masters puts the reason in its exception. A master with its
# default inputs fails LIDORT's input check (no source, no direction).
@pytest.mark.parametrize("master", ["Lidort_Masters", "Lidort_Lcs_Masters", "Lidort_Lps_Masters",
                                    "VLidort_Masters", "VLidort_Lcs_Masters", "VLidort_Lps_Masters"])
def test_every_master_failure_message_has_the_reason(master):
    m = getattr(rf, master)()
    with pytest.raises(RuntimeError) as e:
        m.run(False)
    assert "Error at" in str(e.value)
    assert "Bad input: DO_SOLAR_SOURCES,DO_THERMAL_EMISSION both not set" in str(e.value)
    # Only the messages: no names of status fields and no empty strings
    # (handoff question 32)
    assert "ts_" not in str(e.value)
    assert '""' not in str(e.value)


# Origin: plan FT7, F0 step 9a, bug 97 (ruling 4, 2026-12-10): LIDORT
# needs at least 2N moments for N streams with delta-M (2N - 1 without),
# but whether that applies depends on flags set after construction
# (refractor-muses builds LidortRt with 4 streams and 2 moments and then
# sets Rayleigh-only), so the constructor takes the pair and LIDORT
# refuses it at the first calculation, with its reason in the exception
# (bug 96). Was a strict xfail asking for a refusal at construction.
@require_serialize
@pytest.mark.parametrize("nm", [10, 8, 3])
def test_fewer_moments_than_twice_the_streams_refused_by_lidort_at_first_calculation(lambertian_objects, nm):
    rt = make_rt(lambertian_objects, 8, nm)
    with pytest.raises(RuntimeError) as e:
        rt.stokes_single_wn(WN, 0, None)
    assert "LIDORT Error" in str(e.value)
    assert "Bad input: Fewer than 2N" in str(e.value)
    assert "Expansion coefficients" in str(e.value)


# Origin: F0 step 9, bug 98: a height grid with more layers than LIDORT
# and VLIDORT were built for hit Blitz's slice assertion (SIGABRT in Debug, a
# write past the array in Release)
@pytest.mark.parametrize("driver", ["LidortRtDriver", "VLidortRtDriver"])
def test_height_grid_with_too_many_layers_refused(driver):
    d = getattr(rf, driver)(4, 16, False, 1, np.array([30.0]), False)
    n = getattr(rf, "Lidort_Pars" if driver == "LidortRtDriver" else "VLidort_Pars").instance().maxlayers()
    with pytest.raises(RuntimeError, match=f"number of layers {n + 1} is outside 1 to {n}"):
        d.setup_height_grid(np.linspace(100.0, 0.0, n + 2))
    with pytest.raises(RuntimeError, match="number of layers 0 is outside"):
        d.setup_height_grid(np.array([0.0]))
    d.setup_height_grid(np.linspace(100.0, 0.0, n + 1))


# Origin: plan FT7: LidortBrdfDriver doesn't check the numbers it is given
# either (0, a negative number and a huge one are taken), the checks are in
# LidortRtDriver
def test_brdf_driver_takes_any_number_of_streams():
    for ns in (0, -1, 100000):
        rf.LidortBrdfDriver(ns, 16)


# Origin: F1 step 3, bug 231
@pytest.mark.parametrize("name", ["Brdf_Sup_Inputs", "Lidort_Fixed_Boolean", "VLidort_Fixed_Boolean"])
def test_fortran_type_cannot_be_copied(name):
    """A copy shared the Fortran type with the original and both freed it, which ended the process."""
    cls = getattr(rf, name)
    original = cls()
    with pytest.raises(TypeError):
        cls(original)

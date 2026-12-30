# Tests of AtmosphereStandard's optical depth caches across spectrometers.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

WN = 13000.0


def fresh_atmosphere():
    return rf.read_shelve(os.path.join(serialized_test_data_dir,
                                       "lambertian_example_config.bin.gz"))["atmosphere"]


# Origin: plan F0 step 8b (probe first), bug list row 39; a strict xfail until fixed in F0 step 9.
# optical_depth_wrt_rt returns the cache hit for the previous sensor_index at the same wavenumber.
@require_serialize
def test_optical_depth_wrt_rt_sensor_index_change():
    a = fresh_atmosphere()
    a.optical_depth_wrt_rt(WN, 0)
    od_after = a.optical_depth_wrt_rt(WN, 1).value.copy()
    od_fresh = fresh_atmosphere().optical_depth_wrt_rt(WN, 1).value
    assert np.array_equal(od_after, od_fresh)


# Origin: plan F0 step 8b (probe first), bug list row 39; a strict xfail until fixed in F0 step 9.
# column_optical_depth returns the cache hit for the previous sensor_index at the same wavenumber.
@require_serialize
def test_column_optical_depth_sensor_index_change():
    a = fresh_atmosphere()
    a.column_optical_depth(WN, 0, "O2")
    c_after = a.column_optical_depth(WN, 1, "O2").value
    c_fresh = fresh_atmosphere().column_optical_depth(WN, 1, "O2").value
    assert c_after == c_fresh


# ---------------------------------------------------------------------------
# Failure paths (plan FT7): indexes and names outside what the atmosphere has.


# Origin: plan FT7: a spectrometer index outside 0..number_spectrometer-1 is a
# range error for the optical depth and the single scattering albedo
@require_serialize
@pytest.mark.parametrize("spec", [-1, 99])
def test_spectrometer_index_out_of_range(lambertian_objects, spec):
    a = lambertian_objects.atmosphere
    with pytest.raises(RuntimeError, match="Out of range error"):
        a.optical_depth_wrt_rt(WN, spec)
    with pytest.raises(RuntimeError, match="Out of range error"):
        a.single_scattering_albedo_wrt_rt(WN, spec)


# Origin: plan FT7: NaN wavenumber gave NaN optical depth (no error).
# Changed F0 step 9 (bug 103): the absorber refuses it
@require_serialize
def test_nan_wavenumber_refused(lambertian_objects):
    with pytest.raises(RuntimeError, match="is not finite"):
        lambertian_objects.atmosphere.optical_depth_wrt_rt(float("nan"), 0)


# Origin: plan FT7, bug 99: column_optical_depth with a gas that isn't in
# the absorber (absorber->gas_index gave -1 and it was used as an index) and
# with a spectrometer index outside the atmosphere's crashed: Blitz's slice
# assertion in Debug (SIGABRT), a read outside the array in Release. Changed
# F0 step 9 (fixed): a subprocess crash test before.
@require_serialize
def test_column_optical_depth_bad_arguments(lambertian_objects):
    a = lambertian_objects.atmosphere
    with pytest.raises(RuntimeError, match="Gas named XX is not in the absorber"):
        a.column_optical_depth(13000.0, 0, 'XX')
    for spec in (99, -1):
        with pytest.raises(RuntimeError, match="Out of range error"):
            a.column_optical_depth(13000.0, spec, 'O2')

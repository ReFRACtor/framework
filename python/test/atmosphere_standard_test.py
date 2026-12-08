# Tests of AtmosphereStandard's optical depth caches across spectrometers.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

WN = 13000.0


def fresh_atmosphere():
    return rf.read_shelve(os.path.join(serialized_test_data_dir,
                                       "lambertian_example_config.bin.gz"))["atmosphere"]


# Origin: plan F0 step 8b (probe first), bug list row 39.
# optical_depth_wrt_rt returns the cache hit for the previous spec_index at the same wavenumber.
@require_serialize
@pytest.mark.xfail(strict=True, reason="bug 39: optical_depth_wrt_rt returns the previous spec_index's cached value")
def test_optical_depth_wrt_rt_spec_index_change():
    a = fresh_atmosphere()
    a.optical_depth_wrt_rt(WN, 0)
    od_after = a.optical_depth_wrt_rt(WN, 1).value.copy()
    od_fresh = fresh_atmosphere().optical_depth_wrt_rt(WN, 1).value
    assert np.array_equal(od_after, od_fresh)


# Origin: plan F0 step 8b (probe first), bug list row 39.
# column_optical_depth returns the cache hit for the previous spec_index at the same wavenumber.
@require_serialize
@pytest.mark.xfail(strict=True, reason="bug 39: column_optical_depth returns the previous spec_index's cached value")
def test_column_optical_depth_spec_index_change():
    a = fresh_atmosphere()
    a.column_optical_depth(WN, 0, "O2")
    c_after = a.column_optical_depth(WN, 1, "O2").value
    c_fresh = fresh_atmosphere().column_optical_depth(WN, 1, "O2").value
    assert c_after == c_fresh


# ---------------------------------------------------------------------------
# Failure paths (plan FT7): indexes and names outside what the atmosphere has.

from test_support.crash_support import run_python, assert_crashed, skip_unless_blitz_checks

_FIXTURE_CODE = f"""
import os
os.environ.setdefault("abs_top_srcdir", {os.environ['abs_top_srcdir']!r})
c = rf.read_shelve({serialized_test_data_dir + "lambertian_example_config.bin.gz"!r})
a = c.atmosphere
"""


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


# Origin: plan FT7: NaN wavenumber gives NaN optical depth (no error)
@require_serialize
def test_nan_wavenumber_gives_nan(lambertian_objects):
    od = lambertian_objects.atmosphere.optical_depth_wrt_rt(float("nan"), 0).value
    assert np.all(np.isnan(od))


# Origin: plan FT7, bug 99: crash. column_optical_depth with a gas that
# isn't in the absorber (absorber->gas_index gives -1 and
# atmosphere_standard.cc:461 indexes with it), and with a spectrometer index
# outside the atmosphere's (optical_depth_each_layer of the absorber is not
# range checked, the optical depth path above is): Blitz's slice assertion
# in Debug (SIGABRT), a read outside the array in Release (which returned
# without an error there). Changed 2026-12-08: skips in a build without Blitz's
# range checks, and the message is checked rather than the signal.
@pytest.mark.parametrize("call", ["a.column_optical_depth(13000.0, 0, 'XX')",
                                  "a.column_optical_depth(13000.0, 99, 'O2')"],
                         ids=["unknown_gas", "spec_99"])
@require_serialize
def test_column_optical_depth_bad_arguments_crash(call):
    skip_unless_blitz_checks("an index outside the absorber's arrays")
    r = run_python(_FIXTURE_CODE + call + "\n")
    assert_crashed(r, "Precondition failure")

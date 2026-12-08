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

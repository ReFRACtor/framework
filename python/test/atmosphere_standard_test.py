# Tests of AtmosphereStandard's optical depth caches across spectrometers.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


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

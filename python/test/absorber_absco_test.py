# Bad input to AbsorberAbsco (taken from a configuration) and AbsorberVmrLevel:
# gas names and indexes that don't exist, sizes that don't agree.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan FT7, bug 103: a NaN wavenumber gave an optical depth of
# zero in every layer (each gas's table said it had no data there, which
# means no absorption). Changed F0 step 9 (fixed): a strict xfail before;
# infinities added; the form without derivatives (not in Python) is
# in absorber_absco_test.cc.
@pytest.mark.parametrize("wn", [float("nan"), float("inf"), float("-inf")])
def test_nan_wavenumber_is_refused(lambertian_objects, wn):
    a = lambertian_objects.absorber
    with pytest.raises(RuntimeError, match="is not finite"):
        a.optical_depth_each_layer(wn, 0)


# Origin: plan FT7, bug 100: a spectrometer index outside the absorber's
# crashed: gas_number_density_layer(-1 or 99) was a segmentation fault (or
# libstdc++'s assertion at -O0), optical_depth_each_layer(wn, -1 or 99)
# Blitz's slice assertion. Changed F0 step 9 (fixed): a subprocess crash
# test before.
@require_serialize
@pytest.mark.parametrize("spec", [99, -1])
def test_spectrometer_index_out_of_range(lambertian_objects, spec):
    a = lambertian_objects.absorber
    for call in (lambda: a.gas_number_density_layer(spec),
                 lambda: a.total_air_number_density_layer(spec),
                 lambda: a.optical_depth_each_layer(13000.0, spec),
                 lambda: a.xgas(spec, "O2")):
        with pytest.raises(RuntimeError, match="Out of range error"):
            call()

# Bad input to AbsorberAbsco (taken from a configuration) and AbsorberVmrLevel:
# gas names and indexes that don't exist, sizes that don't agree.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

pytestmark = require_serialize

WN = 13000.0


# Origin: plan FT7: a species index outside the absorber's, and a gas name it
# doesn't have
def test_gas_name_and_index(lambertian_objects):
    a = lambertian_objects.absorber
    for i in (-1, 99):
        with pytest.raises(RuntimeError, match="Out of range error"):
            a.gas_name(i)
    with pytest.raises(RuntimeError, match="Gas named XX not present in vmr list"):
        a.absorber_vmr("XX")
    with pytest.raises(RuntimeError, match="Gas named XX not present in vmr list"):
        a.average_vmr("XX")
    with pytest.raises(RuntimeError, match="Gas named XX not present in vmr list"):
        a.vmr_sublayer("XX")
    with pytest.raises(TypeError):
        a.gas_number_density_layer(None)


# Origin: plan FT7: gas_index of a gas that isn't there is -1, not an error
# (the sentinel is what bug 99's crash indexes with)
def test_gas_index_of_unknown_gas_is_minus_one(lambertian_objects):
    assert lambertian_objects.absorber.gas_index("XX") == -1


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


# Origin: plan FT7: AbsorberVmrLevel with a profile of the wrong size names
# the sizes; an empty one too; a NaN profile is accepted
def test_vmr_level_profile_size():
    ps = rf.PressureSigma([0, 0], [0.5, 1.0], 1000.0)
    for vmr in (np.array([1.0]), np.zeros(0)):
        with pytest.raises(RuntimeError, match="does not match VMR size"):
            rf.AbsorberVmrLevel(ps, vmr, "O2")
    rf.AbsorberVmrLevel(ps, np.array([np.nan, 1.0]), "O2")


# Origin: plan FT7: the wrapper refuses a wrong type for the vector of VMRs
def test_absorber_absco_wrong_type():
    with pytest.raises(TypeError):
        rf.AbsorberAbsco(None, None, None, None, None, None)

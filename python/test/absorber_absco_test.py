# Bad input to AbsorberAbsco (taken from a configuration) and AbsorberVmrLevel:
# gas names and indexes that don't exist, sizes that don't agree.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *
from test_support.crash_support import run_python, assert_crashed, skip_unless_blitz_checks

pytestmark = require_serialize

WN = 13000.0

_FIXTURE_CODE = f"""
import os
os.environ.setdefault("abs_top_srcdir", {os.environ['abs_top_srcdir']!r})
c = rf.read_shelve({serialized_test_data_dir + "lambertian_example_config.bin.gz"!r})
a = c.absorber
"""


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


# Origin: plan FT7, bug 100: crash. A spectrometer index outside the
# absorber's: gas_number_density_layer(-1 or 99) is a segmentation fault,
# optical_depth_each_layer(wn, -1 or 99) is Blitz's slice assertion (SIGABRT);
# neither checks the index as AtmosphereStandard's optical_depth_wrt_rt does
# (rayleigh_imp_base.cc:48 does)
# Changed 2026-12-08: any crash is accepted, not one signal (the vector index
# is a SIGSEGV at -O2 and libstdc++'s assertion, SIGABRT, at -O0); the Blitz
# case skips in a build without Blitz's range checks, where reading outside
# the array is undefined behaviour and didn't crash in a Release build.
@pytest.mark.parametrize("call,blitz", [("a.gas_number_density_layer(99)", False),
                                        ("a.optical_depth_each_layer(13000.0, 99)", True)],
                         ids=["gas_number_density_layer", "optical_depth_each_layer"])
def test_spectrometer_index_out_of_range_crashes(call, blitz):
    if blitz:
        skip_unless_blitz_checks("a spectrometer index outside the absorber's")
    r = run_python(_FIXTURE_CODE + call + "\n")
    assert_crashed(r)


# Origin: plan FT7, bug 103: a NaN wavenumber gives an optical depth of
# zero in every layer (AtmosphereStandard.optical_depth_wrt_rt, which sums
# these, gives NaN for the same wavenumber)
@pytest.mark.xfail(strict=True, reason="bug 103: AbsorberAbsco.optical_depth_each_layer(NaN) is 0, not NaN or an error")
def test_nan_wavenumber_is_not_zero(lambertian_objects):
    a = lambertian_objects.absorber
    try:
        od = a.optical_depth_each_layer(float("nan"), 0).value
    except RuntimeError:
        return
    assert np.all(np.isnan(od))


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

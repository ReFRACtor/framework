# Bad input to LidortRt and LidortRtDriver, and LIDORT given parameters
# outside what it was built for. The limits are the build's (Lidort_Pars).

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *
from test_support.crash_support import run_python


def make_rt(objs, nstream=8, nmoment=16, sza=None, zen=None, azm=None):
    atm = objs.atmosphere
    stokes = objs.rt.low_stream_radiative_transfer.stokes_coefficient
    n = atm.number_spectrometer
    return rf.LidortRt(atm, stokes,
                       np.full(n, 45.0) if sza is None else sza,
                       np.full(n, 20.0) if zen is None else zen,
                       np.full(n, 30.0) if azm is None else azm,
                       False, nstream, nmoment, False)


# Origin: plan FT7: a wavenumber that is NaN or negative: LIDORT fails and
# the exception is raised (its reason is not in the message, bug 96).
# Changed F0 step 9 (bug 103): a NaN is refused by the absorber first
@require_serialize
@pytest.mark.parametrize("wn,msg", [(float("nan"), "is not finite"), (-5.0, "LIDORT Error")])
def test_bad_wavenumber_raises(lambertian_objects, wn, msg):
    rt = make_rt(lambertian_objects)
    with pytest.raises(RuntimeError, match=msg):
        rt.stokes_single_wn(wn, 0, None)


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


WN = 12929.94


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
    assert "ts_status_inputcheck: 4" in str(e.value)


# Origin: develop_2_0 bug 231
@pytest.mark.parametrize("name", ["Brdf_Sup_Inputs", "Lidort_Fixed_Boolean", "VLidort_Fixed_Boolean"])
def test_fortran_type_cannot_be_copied(name):
    """A copy shared the Fortran type with the original and both freed it, which ended the process."""
    cls = getattr(rf, name)
    original = cls()
    with pytest.raises(TypeError):
        cls(original)

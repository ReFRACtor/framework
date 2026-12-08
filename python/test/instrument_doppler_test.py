# Tests of InstrumentDoppler.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


# Origin: plan F0 step 8b (probe first), bug list row 31.
# apply_effect on a spectral domain without a jacobian drops the derivative (a by-value ArrayAd copy
# gets the new variables, so the caller's domain stays constant).
@require_serialize
@pytest.mark.xfail(strict=True, reason="bug 31: InstrumentDoppler drops the jacobian on a domain without one")
def test_doppler_jacobian_without_input_jacobian(lambertian_objects):
    fm = lambertian_objects.forward_model
    fm_grid = rf.ForwardModelSpectralGrid(lambertian_objects.instrument,
                                          lambertian_objects.spectral_window,
                                          lambertian_objects.spectrum_sampling)
    njac = 10
    dopp = rf.InstrumentDoppler(rf.DoubleWithUnit(100.0, "m / s"))
    sv = rf.StateVector()
    sv.add_observer(dopp)
    x = np.zeros(njac)
    x[0] = 100.0
    sv.update_state(x)
    wn = np.linspace(12930.15, 12931.15, 11)
    spec = rf.Spectrum(rf.SpectralDomain(rf.ArrayAd_double_1(wn.copy()), rf.Unit("cm^-1")),
                       rf.SpectralRange(np.zeros(wn.size), rf.Unit("dimensionless")))
    dopp.apply_effect(spec, fm_grid)
    d = spec.spectral_domain.data_ad
    assert not d.is_constant
    # Shift is linear in velocity: d(wn)/dv = (wn_shifted - wn) / v
    expected = (np.asarray(d.value) - wn) / 100.0
    assert np.asarray(d.jacobian)[:, 0] == pytest.approx(expected, rel=1e-6)

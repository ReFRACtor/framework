# Tests of ForwardModelSpectralGrid as a director: a Python subclass's grid
# functions are seen by the base class's C++ functions that call them.

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *


class LowGrid(rf.ForwardModelSpectralGrid):
    """Overrides only the low resolution grid"""

    def __init__(self, inst, swin, samp, sd):
        super().__init__(inst, swin, samp)
        self.sd = sd
        self.calls = []

    def low_resolution_grid(self, i):
        self.calls.append(("low_resolution_grid", i))
        return self.sd


class InterpGrid(rf.ForwardModelSpectralGrid):
    """Overrides the grid interpolate_spectrum interpolates to"""

    def __init__(self, inst, swin, samp, sd):
        super().__init__(inst, swin, samp)
        self.sd = sd
        self.calls = []

    def high_resolution_interpolated_grid(self, i):
        self.calls.append(("high_resolution_interpolated_grid", i))
        return self.sd


def _parts(lam):
    return lam.instrument, lam.spectral_window, lam.spectrum_sampling


# high_resolution_grid (C++, not overridden) calls low_resolution_grid,
# which is the Python one.
# Origin: F0 step 9, bug 22 (DR12)
@require_serialize
def test_python_grid_seen_from_cpp(lambertian_objects):
    lam = lambertian_objects
    base = rf.ForwardModelSpectralGrid(*_parts(lam))
    low = base.low_resolution_grid(0)
    # a shorter low resolution grid: the high resolution grid made from it
    # is narrower than the base's
    sd = rf.SpectralDomain(low.data[10:20].copy(), low.units)
    g = LowGrid(*_parts(lam), sd)
    hr = g.high_resolution_grid(0)
    assert ("low_resolution_grid", 0) in g.calls
    hr_base = base.high_resolution_grid(0)
    assert hr.data.shape[0] < hr_base.data.shape[0]
    assert hr.data.min() > hr_base.data.min() and hr.data.max() < hr_base.data.max()



# interpolate_spectrum (C++, not overridden) interpolates to the Python
# high_resolution_interpolated_grid.
# Origin: F0 step 9, bug 22 (DR12)
@require_serialize
def test_python_interpolated_grid_seen_from_cpp(lambertian_objects):
    lam = lambertian_objects
    hi = rf.ForwardModelSpectralGrid(*_parts(lam)).high_resolution_grid(0)
    # a sampling that needs interpolation, so interpolate_spectrum does
    samp = rf.NonuniformSpectrumSampling(hi, hi, hi, lam.spectrum_sampling)
    spec_in = rf.Spectrum(hi, rf.SpectralRange(np.linspace(1.0, 2.0, hi.data.shape[0]),
                                               rf.Unit("dimensionless")))
    target = rf.SpectralDomain(hi.data[5:8].copy(), hi.units)
    g = InterpGrid(lam.instrument, lam.spectral_window, samp, target)
    out = g.interpolate_spectrum(spec_in, 0)
    assert ("high_resolution_interpolated_grid", 0) in g.calls
    assert out.spectral_domain.data == pytest.approx(target.data)
    assert out.spectral_range.data == pytest.approx(np.linspace(1.0, 2.0, hi.data.shape[0])[5:8])

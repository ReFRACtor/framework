# Tests of the python SpectralFitSampleGrid (refractor/framework/director/
# spectral_fit.py), a retrievable shift and squeeze of an instrument grid,
# and of SpectrumEffectNone (spectrum_effect_none.py).
import numpy as np

import refractor.framework as rf
from test_support import *

wvl = np.linspace(0.76, 0.77, 5)


# Origin: plan FT9 step 5. The grid is shift + squeeze * instrument grid,
# with the Jacobian of the two coefficients, once they are in a state vector.
def test_spectral_fit_sample_grid_values_and_jacobian():
    sd = rf.SpectralDomain(wvl, rf.Unit("micron"))
    g = rf.SpectralFitSampleGrid(0.001, 1.0, sd, "A")
    assert g.sub_state_identifier == "spectral_fit/A"
    sv = rf.StateVector()
    sv.add_observer(g)
    assert sv.state_vector_name == (
        "Instrument Grid Spectral Fit A Shift",
        "Instrument Grid Spectral Fit A Squeeze")
    sv.update_state(np.array([0.002, 1.5]))
    d = g.sample_grid
    np.testing.assert_allclose(d.data, 0.002 + 1.5 * wvl, rtol=1e-14)
    np.testing.assert_allclose(d.data_ad.jacobian,
                               np.column_stack([np.ones(5), wvl]), rtol=1e-14)
    np.testing.assert_array_equal(d.sample_index, np.arange(5))
    assert d.units.name == "micron"
    assert g.state_vector_name_i(1) == "Instrument Grid Spectral Fit A Squeeze"


# Origin: plan FT9 step 5: an instrument grid that already has derivatives
# is used as it is
def test_spectral_fit_sample_grid_with_grid_derivatives():
    ad = rf.ArrayAd_double_1(wvl, np.zeros((5, 2)))
    sd = rf.SpectralDomain(ad, np.arange(5), rf.Unit("micron"))
    g = rf.SpectralFitSampleGrid(0.0, 1.0, sd, "B")
    sv = rf.StateVector()
    sv.add_observer(g)
    sv.update_state(np.array([0.5, 2.0]))
    d = g.sample_grid
    np.testing.assert_allclose(d.data, 0.5 + 2.0 * wvl, rtol=1e-14)
    assert d.data_ad.jacobian.shape == (5, 2)


# Origin: plan FT9 step 5. F0 step 9, bug 173: clone() built the copy with
# three arguments (spectral_fit.py:58), without the sensor name the
# constructor needs, so it raised TypeError. The copy has the coefficients
# and grid of the original.
def test_spectral_fit_sample_grid_clone():
    sd = rf.SpectralDomain(wvl, rf.Unit("micron"))
    g = rf.SpectralFitSampleGrid(0.001, 1.0, sd, "A")
    sv = rf.StateVector()
    sv.add_observer(g)
    sv.update_state(np.array([0.002, 1.5]))
    c = g.clone()
    assert type(c) is rf.SpectralFitSampleGrid
    assert c.sub_state_identifier == "spectral_fit/A"
    assert c.coefficient.value == approx([0.002, 1.5])
    np.testing.assert_allclose(c.sample_grid.data, 0.002 + 1.5 * wvl,
                               rtol=1e-14)


# Origin: plan FT9 step 5. The effect that does nothing: it leaves the
# spectrum as it is.
def test_spectrum_effect_none_applies_nothing():
    e = rf.SpectrumEffectNone()
    spec = rf.Spectrum(rf.SpectralDomain(wvl, rf.Unit("micron")),
                       rf.SpectralRange(np.arange(5.0), rf.Unit("W")))
    assert e.apply_effect(spec, rf.SpectralDomain(wvl, rf.Unit("micron"))) is None
    np.testing.assert_array_equal(spec.spectral_range.data, np.arange(5.0))
    assert isinstance(e.clone(), rf.SpectrumEffectNone)


# Origin: plan FT3(e), DR10; F0 step 9, bug 34 (moved here from
# swig_director_test.py). SpectrumEffectNone defined name() where
# SpectrumEffect binds _v_name, so the property was a bound method and the
# C++ name() ended in RecursionError. The property goes through the C++
# name(), which calls the Python override.
def test_spectrum_effect_none_name():
    e = rf.SpectrumEffectNone()
    assert e.name == "passthrough"
    assert e.clone().name == "passthrough"

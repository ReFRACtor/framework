# Tests of RamanSiorisEffect (Python side of lib/RadiativeTransfer/raman_sioris_test.cc).

import numpy as np
import pytest
import refractor.framework as rf

from test_support import *

DT = 20.0  # kelvin added to the temperature offset


def raman_setup(o):
    '''A Rayleigh only atmosphere (the reduced test ABSCO tables don't cover
    740 nm), as raman_sioris_test.cc builds, and what is needed to make and
    apply the effect.'''
    solar_model = o.forward_model.spectrum_effect[0][0]
    a = o.atmosphere
    constant = rf.DefaultConstant()
    absorber = rf.AbsorberAbsco(rf.vector_absorber_vmr(), a.pressure, a.temperature,
                                a.altitude_obj, rf.vector_gas_absorption(), constant)
    atm = rf.AtmosphereStandard(absorber, a.pressure, a.temperature, a.rayleigh,
                                a.relative_humidity, a.ground, a.altitude_obj, constant)
    l1b = o.level_1b
    sd = rf.SpectralDomain(np.arange(740.0, 770.0), rf.Unit("nm"))
    padded = sd.add_padding(rf.DoubleWithUnit(0.1 * 29, "nm"))
    grid = rf.ForwardModelSpectralGrid(o.instrument, o.spectral_window, o.spectrum_sampling)

    def make_effect():
        return rf.RamanSiorisEffect(padded, 1.9, 0, l1b.solar_zenith(0), l1b.sounding_zenith(0),
                                    l1b.relative_azimuth(0), atm, solar_model)

    def apply(eff):
        spec = rf.Spectrum(sd, rf.SpectralRange(np.ones(sd.rows), rf.Unit("sr^-1")))
        eff.apply_effect(spec, grid)
        return np.array(spec.spectral_range.data)

    return atm, make_effect, apply


def temperature_index(sv):
    return [i for i, n in enumerate(sv.state_vector_name) if n.startswith("Temperature Offset")][0]


def update_temperature_then_compare(o, make_effect, apply):
    '''Change only the temperature offset; return the existing effect's
    result and that of a freshly built effect.'''
    sv = o.state_vector
    x0 = np.array(sv.state)
    sv.update_state(x0)
    eff = make_effect()
    apply(eff)
    x1 = x0.copy()
    x1[temperature_index(sv)] += DT
    sv.update_state(x1)
    return apply(eff), apply(make_effect())


# Origin: plan F0 step 8b (probe first), bug list row 29.
# The layer temperatures are only recomputed in notify_update(Pressure); with the pressure element
# before the temperature element in the state vector (the fixture's order) the effect lags one update.
@require_serialize
@pytest.mark.xfail(strict=True, reason="bug 29: RamanSiorisEffect layer temperatures lag one update (pressure attached first)")
def test_raman_temperature_update_pressure_first(lambertian_objects):
    atm, make_effect, apply = raman_setup(lambertian_objects)
    r, fresh = update_temperature_then_compare(lambertian_objects, make_effect, apply)
    assert r == pytest.approx(fresh, rel=1e-12, abs=0)


# Origin: plan F0 step 8b (probe first), bug list row 29.
# With the pressure not attached to the state vector there is no pressure notification and the
# layer temperatures are never refreshed.
@require_serialize
@pytest.mark.xfail(strict=True, reason="bug 29: RamanSiorisEffect layer temperatures never refresh (pressure not attached)")
def test_raman_temperature_update_pressure_not_attached(lambertian_objects):
    atm, make_effect, apply = raman_setup(lambertian_objects)
    lambertian_objects.state_vector.remove_observer(atm.pressure)
    r, fresh = update_temperature_then_compare(lambertian_objects, make_effect, apply)
    assert r == pytest.approx(fresh, rel=1e-12, abs=0)


# Origin: plan F0 step 8b (probe first), bug list row 31.
# apply_effect on a spectral range without a jacobian drops the derivative with respect to the
# effect's own parameter (a by-value ArrayAd copy gets the new variables).
@require_serialize
@pytest.mark.xfail(strict=True, reason="bug 31: RamanSiorisEffect drops the jacobian on a range without one")
def test_raman_jacobian_without_input_jacobian(lambertian_objects):
    o = lambertian_objects
    atm, make_effect, apply = raman_setup(o)
    njac = 10
    scale = 1.9
    sd = rf.SpectralDomain(np.arange(740.0, 770.0), rf.Unit("nm"))
    padded = sd.add_padding(rf.DoubleWithUnit(0.1 * 29, "nm"))
    l1b = o.level_1b
    raman = rf.RamanSiorisEffect(padded, scale, 0, l1b.solar_zenith(0), l1b.sounding_zenith(0),
                                 l1b.relative_azimuth(0), atm, o.forward_model.spectrum_effect[0][0])
    grid = rf.ForwardModelSpectralGrid(o.instrument, o.spectral_window, o.spectrum_sampling)
    sv = rf.StateVector()
    sv.add_observer(raman)

    def run(xval):
        x = np.zeros(njac)
        x[0] = xval
        sv.update_state(x)
        spec = rf.Spectrum(sd, rf.SpectralRange(rf.ArrayAd_double_1(np.ones(sd.rows)),
                                                rf.Unit("sr^-1")))
        raman.apply_effect(spec, grid)
        return spec.spectral_range.data_ad

    eps = 1e-3
    base = run(scale)
    fd = (np.asarray(run(scale + eps).value) - np.asarray(base.value)) / eps
    assert not base.is_constant
    assert np.asarray(base.jacobian)[:, 0] == pytest.approx(fd, abs=1e-6)

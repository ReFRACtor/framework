# Probe of RamanSiorisEffect::apply_effect and InstrumentDoppler::apply_effect when the incoming
# spectrum (range for Raman, domain for Doppler) has no jacobian: does the derivative with respect
# to the effect's own retrieved parameter reach the caller's Spectrum?
#
# Origin: plan F0 step 8b, bug 31 (a by-value ArrayAd copy gets resize_number_variable, so the new
# jacobian lives only in the local copy).
# Run with the installed package: python spectrum_effect_jacobian_probe.py
# Each effect is attached to a StateVector so its parameter is retrieved (state element 0). It is
# applied to (a) a spectrum with a zero jacobian of the state vector's size, the control, and
# (b) the same spectrum without a jacobian; both are compared with a finite difference.
# Result of 2026-12-07: confirmed; the output is in the comment at the end of this file.
import numpy as np
import refractor.framework as rf

F = ("/data2/smythdata/refractor-framework/test/unit/data/in/configuration_fixture/"
     "lambertian_example_config.bin.gz")
NJAC = 10

def jac_of(arr_ad):
    j = np.asarray(arr_ad.jacobian)
    return j

# ---- RamanSiorisEffect, set up as lib/RadiativeTransfer/raman_sioris_test.cc does (a rayleigh
#      only atmosphere, since the reduced ABSCO tables don't cover 740 to 770 nm)
c = rf.read_shelve(F)
fm = c["forward_model"]
solar_model = fm.speceff_val(0, 0)
print("solar model:", type(solar_model).__name__)
atm_full = c["atmosphere"]
constant = rf.DefaultConstant()
absorber = rf.AbsorberAbsco(rf.vector_absorber_vmr(), atm_full.pressure, atm_full.temperature,
                            atm_full.altitude_obj, rf.vector_gas_absorption(), constant)
atm = rf.AtmosphereStandard(absorber, atm_full.pressure, atm_full.temperature, atm_full.rayleigh,
                            atm_full.relative_humidity, atm_full.ground, atm_full.altitude_obj,
                            constant)
l1b = c["level_1b"]
ch = 0
sd = rf.SpectralDomain(np.arange(740.0, 770.0), rf.Unit("nm"))
padded = sd.add_padding(rf.DoubleWithUnit(0.1 * 29, "nm"))
scale = 1.9
raman = rf.RamanSiorisEffect(padded, scale, ch, l1b.solar_zenith(ch), l1b.sounding_zenith(ch),
                             l1b.relative_azimuth(ch), atm, solar_model)
fm_grid = rf.ForwardModelSpectralGrid(c["instrument"], c["spectral_window"], c["spectrum_sampling"])
sv = rf.StateVector()
sv.add_observer(raman)
x = np.zeros(NJAC); x[0] = scale
sv.update_state(x)
print("raman coefficient jacobian shape:", np.asarray(raman.coefficient.jacobian).shape)
units = rf.Unit("W / m^2 / sr / cm^-1")
n = sd.rows

def raman_apply(with_jac, xval):
    x = np.zeros(NJAC); x[0] = xval
    sv.update_state(x)
    if with_jac:
        r = rf.ArrayAd_double_1(np.ones(n), np.zeros((n, NJAC)))
    else:
        r = rf.ArrayAd_double_1(np.ones(n))
    spec = rf.Spectrum(sd, rf.SpectralRange(r, units))
    raman.apply_effect(spec, fm_grid)
    return spec.spectral_range.data_ad

eps = 1e-3
ra = raman_apply(True, scale)
rb = raman_apply(False, scale)
rp = raman_apply(False, scale + eps)
fd = (np.asarray(rp.value) - np.asarray(rb.value)) / eps
print("Raman values (with jac) == values (without jac):", np.array_equal(ra.value, rb.value))
print("Raman max |value - 1| (effect applied):", np.abs(np.asarray(rb.value) - 1).max())
print("Raman finite difference d/dscale, max:", np.abs(fd).max())
ja, jb = jac_of(ra), jac_of(rb)
print("Raman (a) jacobian shape", ja.shape, " max |jac[:,0] - fd|:", np.abs(ja[:, 0] - fd).max())
print("Raman (b) jacobian shape", jb.shape, " is_constant:", rb.is_constant,
      " max |jac|:", (np.abs(jb).max() if jb.size else "empty"))

# ---- InstrumentDoppler
dopp = rf.InstrumentDoppler(rf.DoubleWithUnit(100.0, "m / s"))
sv2 = rf.StateVector()
sv2.add_observer(dopp)
v0 = 100.0
wn = np.linspace(12930.15, 12931.15, 11)

def dopp_apply(with_jac, vel):
    x = np.zeros(NJAC); x[0] = vel
    sv2.update_state(x)
    if with_jac:
        d = rf.ArrayAd_double_1(wn.copy(), np.zeros((wn.size, NJAC)))
    else:
        d = rf.ArrayAd_double_1(wn.copy())
    spec = rf.Spectrum(rf.SpectralDomain(d, rf.Unit("cm^-1")),
                       rf.SpectralRange(np.zeros(wn.size), rf.Unit("dimensionless")))
    dopp.apply_effect(spec, fm_grid)
    return spec.spectral_domain.data_ad

eps = 1.0
da = dopp_apply(True, v0)
print("doppler coefficient jacobian shape:", np.asarray(dopp.coefficient.jacobian).shape)
db = dopp_apply(False, v0)
dp = dopp_apply(False, v0 + eps)
fd = (np.asarray(dp.value) - np.asarray(db.value)) / eps
print("Doppler values shifted:", np.asarray(db.value)[0] - wn[0], " (a)==(b) values:",
      np.array_equal(da.value, db.value))
print("Doppler finite difference d/dvel, first:", fd[0])
ja, jb = jac_of(da), jac_of(db)
print("Doppler (a) jacobian shape", ja.shape, " max |jac[:,0] - fd|:", np.abs(ja[:, 0] - fd).max())
print("Doppler (b) jacobian shape", jb.shape, " is_constant:", db.is_constant,
      " max |jac|:", (np.abs(jb).max() if jb.size else "empty"))

# Output of 2026-12-07 (installed Debug package, framework-build/pixi-env-debug): bug 31 confirmed for
# both classes. With a jacobian of the right size (a) the derivative matches the finite difference;
# without one (b) the values change but the caller's spectrum has no jacobian at all.
#   solar model: SolarAbsorptionAndContinuum
#   raman coefficient jacobian shape: (1, 10)
#   Raman values (with jac) == values (without jac): True
#   Raman max |value - 1| (effect applied): 0.15585267401176983
#   Raman finite difference d/dscale, max: 0.08202772316412421
#   Raman (a) jacobian shape (30, 10)  max |jac[:,0] - fd|: 1.4769457358509985e-13
#   Raman (b) jacobian shape (0, 0)  is_constant: True  max |jac|: empty
#   doppler coefficient jacobian shape: (1, 10)
#   Doppler values shifted: 0.0043130337853654055  (a)==(b) values: True
#   Doppler finite difference d/dvel, first: 4.313033787184395e-05
#   Doppler (a) jacobian shape (11, 10)  max |jac[:,0] - fd|: 2.298636602511995e-12
#   Doppler (b) jacobian shape (0, 0)  is_constant: True  max |jac|: empty

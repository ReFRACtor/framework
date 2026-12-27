# Probe of the unit labels of a thermal RT's reflectance and of the forward model radiance around it.
#
# RadiativeTransferFixedStokesCoefficient::reflectance labels its result sr^-1 whatever the sources; with
# thermal emission on, LIDORT's thermal source is the blackbody in W/m^2/sr/cm^-1 (planck.cc), so the thermal
# part of the "reflectance" is a radiance in those units. The probe runs LidortRt on the Lambertian configuration
# fixture's atmosphere with a surface temperature (as python/tests/thermal_rt_test.py does), solar only, thermal
# only and both, prints the labels and the values beside planck(wn, 290 K), then puts the thermal-only RT in a
# StandardForwardModel with the fixture's instrument, with and without the fixture's spectrum effects (solar model
# and Doppler), and prints the label of the radiance after the instrument.
# ChapmanBoaRT (the other suspect, a transmittance labelled sr^-1) has no SWIG wrapper, so it is not reached here.
#
# Origin: plan F0 step 8b, bug list row 27.
# Run with the installed package: python thermal_rt_units_probe.py
#   (with setup_fp_env.sh sourced; see AGENTS.md "Testing")
# Result of 2026-12-07 (Debug build): see the bug list row 27 report; in short, every reflectance is labelled
# 1/sr; the thermal-only values are planck-sized (W/m^2/sr/cm^-1), and solar+thermal is their plain sum; the
# forward model labels the thermal radiance 1/sr without spectrum effects, and with the fixture's solar model
# multiplies the blackbody radiance by the solar spectrum and labels it ph/s/m^2/micron/sr.
import time
import numpy as np
import refractor.framework as rf

FIX = ("/data2/smythdata/refractor-framework/test/unit/data/in/configuration_fixture/"
       "lambertian_example_config.bin.gz")
SPEC_INDEX = 2
WN = np.array([4810.0, 4810.5, 4811.0])

o = rf.read_shelve(FIX)
atm = o["atmosphere"]
sv = o["state_vector"]
nspec = atm.number_spectrometer
surf_temp = rf.SurfaceTemperatureDirect(rf.ArrayWithUnit_double_1(np.full(nspec, 290.0), rf.Unit("K")))
sv.add_observer(surf_temp)
sv.update_state(np.append(np.array(sv.state), np.full(nspec, 290.0)))
tatm = rf.AtmosphereStandard(atm.absorber, atm.pressure, atm.temperature, atm.rayleigh, atm.aerosol,
                             atm.relative_humidity, atm.ground, surf_temp, atm.altitude_obj, atm.constant)
stokes = o["rt"].low_stream_radiative_transfer.stokes_coefficient
sza, zen, azm = (np.full(nspec, v) for v in (30.0, 0.0, 0.0))


def lidort(solar, thermal):
    return rf.LidortRt(tatm, stokes, sza, zen, azm, False, 4, 8, False, solar, thermal)


sd = rf.SpectralDomain(WN, rf.Unit("cm^-1"))
print("planck(wn, 290 K) [W/m^2/sr/cm^-1]:", [rf.planck(w, 290.0) for w in WN])
temps = np.array(atm.temperature.temperature_grid(atm.pressure).value.value)
print(f"atmosphere temperatures {temps.min():.1f} to {temps.max():.1f} K")
res = {}
for label, solar, thermal in (("solar only", True, False), ("thermal only", False, True),
                              ("solar + thermal", True, True)):
    r = lidort(solar, thermal).reflectance(sd, SPEC_INDEX, True)
    res[label] = np.array(r.spectral_range.data)
    print(f"{label:16s} units '{r.spectral_range.units.name}'  values {res[label]}")
print("solar+thermal - (solar + thermal):", res["solar + thermal"] - res["solar only"] - res["thermal only"])

rt = lidort(False, True)
fm0 = o["forward_model"]
inst = o["instrument"]
print("instrument:", type(inst).__name__)
for label, effects in (("no spectrum effects", None), ("fixture spectrum effects", fm0.spectrum_effect)):
    if effects is None:
        fm = rf.StandardForwardModel(inst, o["spectral_window"], rt, o["spectrum_sampling"])
    else:
        fm = rf.StandardForwardModel(inst, o["spectral_window"], rt, o["spectrum_sampling"], effects)
    fm.setup_grid()
    t = time.time()
    rad = fm.radiance(SPEC_INDEX, True)
    d = np.array(rad.spectral_range.data)
    print(f"FM radiance, {label}: units '{rad.spectral_range.units.name}', {d.shape[0]} pixels, "
          f"median {np.median(d):.4e}, max {d.max():.4e} ({time.time() - t:.0f} s)")

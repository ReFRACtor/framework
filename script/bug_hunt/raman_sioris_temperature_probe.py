# Probe of RamanSiorisEffect's layer temperatures: are they refreshed when only the temperature changes?
#
# RamanSiorisEffect recomputes temperature_layers_ only in notify_update(const Pressure&), and it never observes
# the Temperature. The probe builds the effect on the Lambertian configuration fixture's atmosphere, applies it
# to a flat spectrum of ones (the result is 1 + scale * raman), changes the temperature offset through the
# state vector, applies again, and compares with a freshly built effect on the changed atmosphere (whose
# constructor reads the current temperature). Three orders of the state vector are tried:
#   A. the fixture's own (the Lua order: pressure element before the temperature element),
#   B. pressure removed from the state vector (no pressure notification at all),
#   C. pressure re-added after the temperature (temperature first).
#
# Origin: plan F0 step 8b, bug list row 29.
# Run with the installed package: python raman_sioris_temperature_probe.py
#   (with setup_fp_env.sh sourced; see AGENTS.md "Testing")
# Result of 2026-12-07 (Debug build): see the bug list row 29 report; in short, A lags one update (the
# first update after a temperature change leaves the effect equal to the old temperature's, a second identical
# update brings it level with the fresh effect), B never refreshes, C is right at once.
import numpy as np
import refractor.framework as rf

FIX = ("/data2/smythdata/refractor-framework/test/unit/data/in/configuration_fixture/"
       "lambertian_example_config.bin.gz")
DT = 20.0  # kelvin added to the temperature offset


def setup():
    o = rf.read_shelve(FIX)
    fm = o["forward_model"]
    solar_model = fm.spectrum_effect[0][0]
    a = o["atmosphere"]
    # Rayleigh-only atmosphere, as raman_sioris_test.cc builds (the reduced test ABSCO tables don't cover 740 nm)
    constant = rf.DefaultConstant()
    absorber = rf.AbsorberAbsco(rf.vector_absorber_vmr(), a.pressure, a.temperature, a.altitude_obj,
                                rf.vector_gas_absorption(), constant)
    atm = rf.AtmosphereStandard(absorber, a.pressure, a.temperature, a.rayleigh, a.relative_humidity,
                                a.ground, a.altitude_obj, constant)
    l1b = o["level_1b"]
    ch = 0
    angles = (l1b.solar_zenith(ch), l1b.sounding_zenith(ch), l1b.relative_azimuth(ch))
    # 740 to 769 nm, padded 10%, as raman_sioris_test.cc does
    sd = rf.SpectralDomain(np.arange(740.0, 770.0), rf.Unit("nm"))
    padded = sd.add_padding(rf.DoubleWithUnit(0.1 * 29, "nm"))
    return o, atm, solar_model, angles, sd, padded


def make_effect(atm, solar_model, angles, padded):
    return rf.RamanSiorisEffect(padded, 1.9, 0, angles[0], angles[1], angles[2], atm, solar_model)


def apply(eff, sd, o):
    spec = rf.Spectrum(sd, rf.SpectralRange(np.ones(sd.data.shape[0]), rf.Unit("sr^-1")))
    grid = rf.ForwardModelSpectralGrid(o["instrument"], o["spectral_window"], o["spectrum_sampling"])
    eff.apply_effect(spec, grid)
    return np.array(spec.spectral_range.data)


def tindex(sv):
    return [i for i, n in enumerate(sv.state_vector_name) if n.startswith("Temperature Offset")][0]


def run(case):
    o, atm, solar_model, angles, sd, padded = setup()
    sv = o["state_vector"]
    ip_orig = [i for i, n in enumerate(sv.state_vector_name) if n.startswith("Surface Pressure")][0]
    if case in ("B", "C"):
        sv.remove_observer(atm.pressure)
    if case == "C":
        sv.add_observer(atm.pressure)
    names = list(sv.state_vector_name)
    ip = [i for i, n in enumerate(names) if n.startswith("Surface Pressure")]
    it = tindex(sv)
    print(f"--- case {case}: pressure index {ip}, temperature index {it}, sv size {len(names)}")
    # Put the state vector in a consistent state first (initial guess values for what is attached)
    x0 = np.array(sv.state)
    if len(x0) < len(names):  # case C: the re-added surface pressure element at the end
        x0 = np.append(x0, x0[ip_orig])
    sv.update_state(x0)
    eff = make_effect(atm, solar_model, angles, padded)
    r0 = apply(eff, sd, o)
    x1 = x0.copy()
    x1[it] += DT
    sv.update_state(x1)
    print("  temperature at 90000 Pa after update:",
          atm.temperature.temperature(rf.AutoDerivativeWithUnitDouble(rf.AutoDerivativeDouble(90000.0), "Pa")).value.value
          if hasattr(rf, "AutoDerivativeWithUnitDouble") else "n/a")
    r1 = apply(eff, sd, o)
    fresh = make_effect(atm, solar_model, angles, padded)
    rf1 = apply(fresh, sd, o)
    sv.update_state(x1)  # same state again
    r2 = apply(eff, sd, o)
    i = np.argmax(np.abs(r0 - 1))
    print(f"  at {sd.data[i]:.0f} nm: before {r0[i]:.8f}  after one update {r1[i]:.8f}  "
          f"fresh effect {rf1[i]:.8f}  after a second identical update {r2[i]:.8f}")
    print(f"  max|after one update - fresh| = {np.max(np.abs(r1 - rf1)):.3e}   "
          f"max|after one update - before| = {np.max(np.abs(r1 - r0)):.3e}   "
          f"max|second update - fresh| = {np.max(np.abs(r2 - rf1)):.3e}   "
          f"max|fresh - before| = {np.max(np.abs(rf1 - r0)):.3e}")


for c in ("A", "B", "C"):
    run(c)

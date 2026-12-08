# Probe of AtmosphereStandard's optical depth caches across spectrometers: does a total_od_cache
# (or column_od_cache) hit for one spec_index get returned when the same wavenumber is asked for
# another spec_index?
#
# Origin: plan F0 step 8b, suspicion "stale optical-depth caches" (optical_depth_wrt_rt and
# column_optical_depth return a cache hit without fill_cache, the only place that notices a change
# of spec_index).
# Run with the installed package: python atmosphere_od_cache_probe.py
# Each comparison uses two freshly read copies of the lambertian configuration fixture: copy A is
# asked for spectrometer 0 and then 1 at the same wavenumber, copy B only for spectrometer 1.
# In this fixture the spectrometers differ (at one wn) only through the gravity at each band's
# latitude, so the differences are small but they should be exactly 0.
# Result of 2026-12-07: confirmed; the output is in the comment at the end of this file.
import numpy as np
import refractor.framework as rf

F = ("/data2/smythdata/refractor-framework/test/unit/data/in/configuration_fixture/"
     "lambertian_example_config.bin.gz")
WN = 13000.0

def fresh():
    return rf.read_shelve(F)

def rel(a, b):
    a = np.asarray(a, dtype=float); b = np.asarray(b, dtype=float)
    return np.abs(a - b).max() / np.abs(b).max()

# 1. total optical depth, then single scattering albedo and intermediate jacobian
A = fresh()["atmosphere"]
od_a0 = A.optical_depth_wrt_rt(WN, 0).value.copy()
od_a1 = A.optical_depth_wrt_rt(WN, 1)
ssa_a1 = A.single_scattering_albedo_wrt_rt(WN, 1)
ij_a1 = A.intermediate_jacobian(WN, 1).copy()
od_a1_again = A.optical_depth_wrt_rt(WN, 1).value.copy()
B = fresh()["atmosphere"]
od_b1 = B.optical_depth_wrt_rt(WN, 1)
ssa_b1 = B.single_scattering_albedo_wrt_rt(WN, 1)
ij_b1 = B.intermediate_jacobian(WN, 1).copy()
print(f"wn {WN}")
print("od spec0 (A) vs od spec1 fresh (B), max rel diff:", rel(od_a0, od_b1.value))
print("od spec1 after spec0 (A) vs fresh (B), max rel diff:", rel(od_a1.value, od_b1.value))
print("   ... equal to A's spec0 answer bit for bit:", np.array_equal(od_a1.value, od_a0))
print("od jacobian spec1 after spec0 vs fresh, max rel diff:", rel(od_a1.jacobian, od_b1.jacobian))
print("ssa spec1 after spec0 vs fresh, max rel diff:", rel(ssa_a1.value, ssa_b1.value))
print("intermediate_jacobian spec1 after spec0 vs fresh, max rel diff:", rel(ij_a1, ij_b1))
print("od spec1 asked a second time (A) vs fresh, max rel diff:", rel(od_a1_again, od_b1.value))

# 2. column optical depth of O2 (nothing in between calls fill_cache)
A = fresh()["atmosphere"]
c_a0 = A.column_optical_depth(WN, 0, "O2").value
c_a1 = A.column_optical_depth(WN, 1, "O2").value
c_a2 = A.column_optical_depth(WN, 2, "O2").value
B = fresh()["atmosphere"]
c_b1 = B.column_optical_depth(WN, 1, "O2").value
c_b2 = fresh()["atmosphere"].column_optical_depth(WN, 2, "O2").value
print(f"column O2 od: A spec0 {c_a0!r}, A spec1 {c_a1!r}, A spec2 {c_a2!r}")
print(f"column O2 od: fresh spec1 {c_b1!r}, fresh spec2 {c_b2!r}")
print("column od spec1 after spec0 vs fresh, rel diff:", abs(c_a1 - c_b1) / abs(c_b1))

# 3. a real RT call: LidortRt, same geometry for every spectrometer, so spectrometers differ only
#    through the atmosphere and the surface
def make_rt(c):
    atm = c["atmosphere"]
    n = atm.number_spectrometer
    stokes = c["rt"].low_stream_radiative_transfer.stokes_coefficient
    return rf.LidortRt(atm, stokes, np.full(n, 45.0), np.full(n, 10.0), np.full(n, 30.0),
                       False, 4, 8, False)

for label, call in [("stokes_single_wn", lambda rt, s: np.array(rt.stokes_single_wn(WN, s, None))),
                    ("stokes_and_jacobian_single_wn value",
                     lambda rt, s: rt.stokes_and_jacobian_single_wn(WN, s, None).value.copy())]:
    rtA = make_rt(fresh())
    rtA_0 = call(rtA, 0)
    rtA_1 = call(rtA, 1)
    rtB_1 = call(make_rt(fresh()), 1)
    print(f"RT {label}: spec1 after spec0 {rtA_1[0]!r}, fresh {rtB_1[0]!r}, rel diff {rel(rtA_1, rtB_1):.3e}")

# jacobian of the RT call
rtA = make_rt(fresh())
rtA.stokes_and_jacobian_single_wn(WN, 0, None)
jA = rtA.stokes_and_jacobian_single_wn(WN, 1, None).jacobian.copy()
jB = make_rt(fresh()).stokes_and_jacobian_single_wn(WN, 1, None).jacobian.copy()
print(f"RT jacobian spec1 after spec0 vs fresh, max rel diff {rel(jA, jB):.3e}")

# Output of 2026-12-07 (installed Debug package, framework-build/pixi-env-debug): the stale cache is
# confirmed. The second spectrometer's total optical depth (and column O2 optical depth) is the first's
# bit for bit; ssa and intermediate_jacobian are right (fill_cache sees the change there); the RT result
# for spectrometer 1 is off by the same relative amount as the od difference between spectrometers.
#   wn 13000.0
#   od spec0 (A) vs od spec1 fresh (B), max rel diff: 4.310841853206866e-08
#   od spec1 after spec0 (A) vs fresh (B), max rel diff: 4.310841853206866e-08
#      ... equal to A's spec0 answer bit for bit: True
#   od jacobian spec1 after spec0 vs fresh, max rel diff: 0.0
#   ssa spec1 after spec0 vs fresh, max rel diff: 0.0
#   intermediate_jacobian spec1 after spec0 vs fresh, max rel diff: 0.0
#   od spec1 asked a second time (A) vs fresh, max rel diff: 0.0
#   column O2 od: A spec0 0.5788058850294326, A spec1 0.5788058850294326, A spec2 0.5788058850294326
#   column O2 od: fresh spec1 0.5788058579986707, fresh spec2 0.578805836356165
#   column od spec1 after spec0 vs fresh, rel diff: 4.6700912902906484e-08
#   RT stokes_single_wn: spec1 after spec0 np.float64(0.007499007957134847), fresh np.float64(0.00749900823135228), rel diff 3.657e-08
#   RT stokes_and_jacobian_single_wn value: spec1 after spec0 np.float64(0.007499007957134847), fresh np.float64(0.00749900823135228), rel diff 3.657e-08
#   RT jacobian spec1 after spec0 vs fresh, max rel diff 6.386e-08

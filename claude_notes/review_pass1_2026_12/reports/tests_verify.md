# Verification of tests.md

Verifier VT, 2026-12-28, `develop_2_0` at `8820685f`. Probes are in
`/data2/smythdata/framework-build/review_pass1/scratch/VT/` (`cc/` holds copies of the test files and their support
headers, changed there; `cc/common.h` replaces the driver). All ran through `probe.sh`, so against the installed Debug
build and, for the C++ copies, the reduced ABSCO tables. The tree was not changed.

## Summary table

| ID | reviewer | verdict | mine | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| T1 | medium | **confirmed, and wider than reported** (V1 below) | medium, the first to do | golden files: yes; snapshot helper: no (2.0, FT9) | no. FT9's rule is "a relative tolerance"; it doesn't say relative to what | small helper change, about 10 call sites | before Phase FD |
| T2 | medium | **confirmed**, with a third site | medium | yes (LIDORT, first order; same 6e-3) | no | three numbers and the comments | now |
| T3 | medium | **confirmed**; 30 sites, not 26; the swap needs no new tolerance | low | yes | no; plan 2565/4257 (argument order kept) is about other functions | 30 one-line edits | now |
| T4 | low to medium | **confirmed** | low | no | no | 3 to 5 lines | with T1 |
| T5 | medium | **overstated in the counts, right in the point** | medium | no (FT3) | bug 157 and 222 touch the tolerances, not this | small | before Phase FD |
| T6 | low to medium | **confirmed** | low | yes (long cases); the quick case is FT9's | bug 87 (the behaviour is ruled "keep") | small | with T5 |
| T7 | low, absorber suite medium | **confirmed; the absorber part overstated and its fix doesn't do what it says** | low | yes | no | small | any time |
| T8 | low | **overstated; the recommendation goes against a decision** | low | yes | plan FT9 step 3: "the long cases stay"; bugs 10 to 12, 124 | - | maintainer |
| T9 | low | **confirmed; more names differ than said** | low | yes | no | small | any time |
| T10 | low | **confirmed** | low | - | FT0 asks for it (plan, FT0), only the C++ half was built | small to medium | next environment update |
| T11 | low | **confirmed** (83) | low | - | F0 step 7 was to delete them: left over | mechanical | any time |
| T12 | low | **confirmed** | low | yes | `AGENTS.md` rule | 4 sites | any time |
| T13 | medium (gap) | **confirmed as a gap; the suggested fixture can't do it** | medium | yes | none found | medium | before Phase FD |
| T14 | low | **confirmed** (checked by name) | low | yes | no | small | any time |

Counts: 10 confirmed (T1, T2, T3, T4, T6, T9, T10, T11, T12, T14), 1 confirmed as a gap with a wrong fix (T13),
3 overstated (T5, T7, T8), none wrong outright.

**Added by the verifier, V1 (medium, part of T1):** the snapshot of the retrieved state itself checks almost nothing,
and T1's proposed per-column fix does not reach it, because it is a rank 1 array.

## Details

### T1 One tolerance for a whole Jacobian
**Evidence.** `t4.cc` runs the repository's own `check_snapshot` on the committed files, with one nonzero column changed
at a time:

| Snapshot (its tolerance) | nonzero columns | pass with the sign flipped | pass when 1% off |
|---|---|---|---|
| `connor_cost_function/all_pixels_quick/jacobian` (1e-8) | 19 | 10 | 16 |
| `standard_forward_model/.../radiance_jacobian` (1e-10) | 19 | 1 (surface pressure) | 3 (H2O, surface pressure, temperature) |
| Python retrieval, `Iteration_1/.../Convolved/jacobian` (1e-6) | 19 | 15 | 16 |

The reviewer's column counts for these files and for `lambertian_plane_parallel` (17 nonzero, 9 below 1e-4, 14 below
1e-3) come out the same (`snapaudit.py`, `lidrt.py`). Corrections:
- Files that lose a whole column: 2 C++ and **8** Python (5 covariances and 3 Jacobians), not 5 Python; 32 files of
  rank 2 or more have a column checked to worse than 0.1%.
- 12 C++ checks pass a looser tolerance, not 9.
- The simulation test passes 1e-8, not 1e-6.
- "What stays is the albedo and dispersion" is right for the 1e-8 and 1e-6 sites, not for the 1e-10 one, where 16 of 19
  columns are checked to better than 1%.

**V1: rank 1.** The retrieved state, `Iteration_1/StateVector/values`, is compared at 1e-6 of its largest element, the
surface pressure, so to +-0.1. `pyplug.py`, the repository's `check_snapshot` on the committed file:
```
retrieved CO2 profile set to 0: PASS
CO2 doubled: PASS
29 elements set to 0: PASS  (of 47)
A band albedo 0.1095 * 1.5: PASS
a posteriori covariance, CO2 block * 100: PASS
```
This is the only test of a retrieval through the executor. The same fault is in 13 more rank 1 snapshots (`rank1.py`):
the solver gradient (33 of 40 nonzero elements), the initial state (27 of 43), the simulation's state (23 of 43),
`connor_error_analysis/solver_accessors` a posteriori variance (32 of 47) and a priori variance (28 of 47),
`heritage_configuration_interface_test`'s a priori diagonal (28 of 47); the other seven lose one or two elements.
(`rank1.py` takes 1e-10 for the C++ files; `connor_error_analysis` passes 1e-8, so it loses at least that many.)

**The smallest helper change.**
1. In `compare` (and `snapshot.py`), for rank 2 or more, take the scale per column of the last axis. About 6 lines each;
   the files stay as they are.
2. An optional scale argument (an array of the value's shape), for what a column doesn't describe. The callers then pass:
   the a priori sigma for a state vector, `1/sigma` for the gradient, `sigma^2` for variances, `sqrt(C_ii C_jj)` for a
   covariance. An element-by-element relative tolerance would not do for the state: its unretrieved elements are rounding
   noise (5.8e-20, -5.5e-30).

**Which tests would start failing.** I ran copies of four test files with change 1 (`cc/t1_*.cc`).
- In Debug: none. The difference from the committed files is exactly 0 in every column of all of them, so the files need
  no regeneration.
- Other builds: Debug being bit-identical says nothing about Release, sanitizers or another compiler. As a stand-in I
  moved each state element by up to 4 units in the last place, two seeds:

| Snapshot | tolerance | largest change, relative to its column | would fail |
|---|---|---|---|
| `connor_cost_function` jacobian | 1e-8 | 1.7e-11 | no |
| `standard_forward_model` radiance_jacobian | 1e-10 | **1.9e-10** (column 34, ice aerosol) | **yes** |
| `l_rad_rt_lambertian` enhanced and second order Jacobians | 1e-10 | **1.3e-10** (column 34) | **yes**, one seed of two |
| `l_rad_rt_lambertian` regular / plane parallel | 1e-10 | 9.9e-11 / 2.2e-11 | borderline / no |
| `atmosphere_standard_jac` optical depth, ssa | 1e-10 | 1e-14 | no |

So the default of 1e-10 is too tight per column for Jacobians that went through an RT. Give those checks 1e-8 per column:
that has a margin of about 50 over this noise and is still far stricter than today. Probably also affected, by the same
mechanism, but not run: `l_rad_rt_coxmunk`, `lsi_rt`, `nonuniform_lsi_rt`, `pca_rt`, `twostream_rt_call_geometry`,
`vlidort_rt_call_geometry`, `hres_wrapper` (all in the list of 32). The Python retrieval's Jacobians at 1e-6 should
pass; not run. For the covariance, a numpy imitation of the formula moves by 1.4e-12 of `sqrt(C_ii C_jj)`
(`covnoise.py`), so 1e-6 on that scale should be safe. Release and the sanitizer build have to confirm this.

The absolute golden-file comparisons (`lidort_rt_test.cc:55, 71, 88`, the long cases) are separate edits. I did not
measure how close those old files are per column: expect some to need regenerating.

### T2 "Rayleigh only" passes for a reflectance of zero
**Evidence.** Copies of both test files with the Rayleigh optical depth and the tolerances settable (`cc/t2_lidort.cc`,
`cc/t2_vlidort.cc`):

| | LIDORT | VLIDORT |
|---|---|---|
| difference from the expected 2.387e-3 today | -3.9e-13 | -5.1e-12 |
| no scattering (reflectance 1.2e-10), tolerance 6e-3 | **passes** | **passes** |
| no scattering, tolerance 1e-9 | fails | fails |
| unchanged input, tolerance 1e-9 | passes | passes |

The reviewer could not run VLIDORT; it has the same fault. The macro was already absolute in 1.12. "Its only check of
scattering" holds for `run_test`; other cases of both files do check scattering (the finite difference and multi-view ones).

**Fix.** 1e-9 for Rayleigh. For the closed forms beside it the differences are -5.2e-7 (surface only: the two 1e-6
optical depths are really there) and 2.3e-8 (gas): use 1e-6 and 1e-7, not tighter for the first. Correct the "%"
comments. Nothing else should fail.

**A sibling the report missed:** `first_order_driver_test.cc:230-231` compares LIDORT with the first order driver at 6e-3
for every solar case, and in `rayleigh_only` the reflectance is 2.3e-3, so that comparison can't fail either. Measured
(`cc/t2_first_order.cc`): the difference is exactly 0 in the other solar cases and at most 1.6e-14 in `rayleigh_only`, so
1e-9 is safe. Less serious than the other two: the same case also compares the Jacobians. In 1.12 too.

### T3 Zenith where the azimuth goes
**The declared order, settled:** `reflectance_calculate(height_grid, sza, azm, zen, ...)` and
`reflectance_and_jacobian_calculate(height_grid, sza, azm, zen, ...)` (`spurr_rt_driver.h:43-45, 52-54`, the `.i`, and
`spurr_rt_driver.cc:24-34`, which passes them on as `setup_geometry(sza, azm, zen)`). The same order holds for
`setup_geometry` of the SpurrRt, BRDF, 2stream, first order and multiscatt drivers and for the multi-view functions.
Only `LRadDriver::setup_geometry` takes `(sza, zen, azm)`. In refractor-muses there is no call.

**Sites:** 30 calls pass `(sza, zen, azm)`, not 26. Missed: `lidort_driver_test.cc:316`,
`vlidort_driver_test.cc:343, 390, 444`; there zenith and azimuth are both 0. The effect is only where the reviewer says:
the 4 calls in `test_twostream`, with zenith 20 and azimuth 0.

**Evidence.** `t3_values.py`, one LIDORT stream and 2stream over Lambertian and Cox-Munk surfaces: in the test's order
the result is the same to all printed digits for "zenith" 0, 20 and 60, so the tests run at nadir. Cox-Munk 2stream:
1.63470 in the test's order, 1.63371 in the declared order.

**The fix passes as it is:** the copy with the 4 calls in the declared order (`cc/t3_twostream.cc`) passes all
`twostream_driver` cases with today's tolerances (20 of 20 assertions in `lambertian_solar`, 5 of 5 in `coxmunk` and
`brdf`). So does `first_order_driver` (`cc/t2_first_order.cc`, where the angles are equal).

**Severity low**, not medium: `ross_li` and `ross_li_scaled` in the same file already compare 2stream with LIDORT at six
off-nadir geometries in the right order, and production never calls these functions. What is missing is the
comparison with LIDORT off nadir for Cox-Munk, BRDF and Lambertian surfaces. One argument order everywhere would be an API change for Phase FD.

### T4 A snapshot file cut short passes
**Evidence** (`t4.cc`, the repository's header): header only passes with any value; 1 of 4 numbers passes. By reading,
more numbers than the shape reads past the value's vector, and a line that isn't a number reads as 0. The Python twin
raises on a wrong count (`reshape`) or a bad line (`float`).

**Smallest change.** In `read`: require `data.size()` to equal the product of the shape (1 for a scalar), and use
`strtod`'s end pointer. **Nothing would start failing:** all 264 committed files have the right count and only numbers
(`snapaudit.py`, which parses strictly). Hence low: no file is affected today.

### T5 `derivative_all`: CO2 is 0 against 0
**Why it is zero, settled:** the CO2 ABSCO table doesn't cover the wavenumber: `have_data(13000)` is false for CO2, so
its optical depth is exactly 0 (`names.py`; the same with the full tables). It is not a weak line or a masked error.

**Which entries sample element 10** (`cc/t5.cc`, the test's table with the finite difference's column scales printed):

| Entries | CO2 column | Would a CO2 band change it? |
|---|---|---|
| `AbsorberVmrLevel CO2` | nonzero | already tested |
| `AbsorberAbsco`, `AtmosphereStandard` optical depth and ssa | 0 | **yes** |
| `TwostreamRt`, `LidortRt`, `FirstOrderRt` | 0 | **yes** |
| the other 10 of `atmosphere`, the 4 of `instrument` | 0 | no: these classes don't depend on CO2 |
| `VlidortRt` (elements 23 to 28), both `LRadRt` (34, 35) | **not sampled** | needs the element added |

So six entries matter, not "about 30", and "every RT entry" is three of six. Not in the report: `AerosolPropertyHdf`,
`solar_model` and `instrument_doppler` have **no** nonzero column at all, so those entries compare 0 with 0 entirely; and
the RT entries' absolute floor of 2e-9 is 22% (2stream) and 12% (LIDORT) of the surface pressure column (8.9e-9, 1.7e-8).

`small_window_jacobian` also steps a CO2 element, and says in a comment that it is 0 there. The gap itself is right: I
found no finite difference of an RT's radiance with respect to CO2 except through `LRadRt`.

**The proposed fix works today.** The same tables at 4820 cm^-1, spectral index 2, with element 39 (that band's albedo)
added, pass with today's tolerances. The CO2 column agrees with the finite difference to 2.9e-9 (2stream), 4.4e-9
(LIDORT), 4.6e-11 (first order), 1.3e-12 (optical depth), 7.8e-9 (ssa). `VlidortRt`: CO2 to 1.5e-9, but aerosol element
24 then misses its limit by rounding (0.43% at the fixture's step of 1e-8, 0.037% at ten times the step), so use a larger
step there. **So the CO2 derivatives are right; only the test is missing.**

**Fix.** A second case per table at 4820, plus a list of columns that must be nonzero. `check_state_vector_jacobian`
should at least fail an entry in which every sampled column is zero, unless the entry says so.

### T6 `l_rad_rt` second order, surface pressure
`cc/t1_l_rad_rt.cc` prints it: finite difference 2.6e-8, tolerance 1e-4, so 3,829 times the value. The real difference is
2.1e-11, 0.08%, so a relative tolerance of 2e-3 passes in the Lambertian case. The aerosol element of the first order
case is checked to 10% and agrees to 0.05%. Low: the snapshot in the same case covers the column (to 0.8%).

### T7 No assertion
Read: the absorber case, `no_aerosols`, the cloud handling pair, `dispersion_polynomial/basic` and the Python
serialization ones are as described. Two corrections on the absorber case:
- "No other value check in C++" is wrong: `absco_aer/read_o2` and `two_broadeners` check the two-broadener table.
- The suggested check would not test two broadeners: the only two-broadener gas there is O2 at 6200.1, whose optical
  depth is exactly 0 with the full tables (`broad.py`), and whose cross sections are at most 1.2e-36 in the reduced ones
  (`absco_aer_test.cc`, the comment on `read_o2`). Comparing the `_nder` form is still worth its two lines.

### T8 Long cases
- "Set by no script" is wrong for the timing cases: `script/timing_baseline.py:98` sets `L2_FP_TIMING_CHECK`. It is right
  for the two long switches.
- Deleting the long cases goes against the plan, FT9 step 3: "the long cases stay". They also found bugs 10 to 12 and
  124. A `long` configuration that runs them now and then is compatible with that; deletion is the maintainer's to reopen.

### T9 Names read and not compared
Confirmed for all six fixtures (`t9.py`, `broad.py`): **32 names differ in each**, not only the aerosols' capital: 12 by
case (`Kahn_2b` / `kahn_2b`) and the 20 CO2 names, `CO2 at_indexes VMR at ...` in the file, `CO2 linear VMR at ...` in the
fixture. Adding the check fails all six cases until the lists are regenerated.

### T13 No closed-loop retrieval
The gap is real as far as my own searches go. The suggested base is wrong: `small_window_forward_model_fixture.h` uses
`AlbedoRt`, a stand-in whose radiance depends only on the ground albedo, so H2O or the surface pressure can't be
retrieved with it. `quick_cost_function` in `connor_cost_function_test.cc` (the real `LsiRt`, 13144 to 13145.2 cm^-1) or
the Python `retrieval_run` fixture is the right start. V1 raises the value of this: today a retrieval could return any CO2
profile unnoticed. (The A band holds no CO2 information: a closed loop there tests H2O, pressure, albedo, dispersion.)

## Low findings
Checked: T8, T9, T10, T11, T12, T14, and T7 in part. None is wrong as a whole; the wrong parts are under T7 and T8.
- T10: `importorskip` and `skipif` sites read; `test/full/sample/run_test` is an `echo` and `exit 0`. FT0 asks for
  expected skips per machine "after every environment change"; the Python half was only written into the progress log.
- T11: 87 uses, 83 early returns. The progress log says "F0 step 7 deletes the guards"; that step is marked done, these
  stayed.
- T12: the four sites are as quoted (all read).
- T14: no file outside `expected/` uses the directories. `gosat_noise_model` appears once, in a comment of
  `spectrally_resolved_noise_test.cc` about a class that no longer exists.

Not checked: the census totals (822, 444, 61 files), the hand count of cases without assertions beyond those read, and
"Order dependence: 0 found".

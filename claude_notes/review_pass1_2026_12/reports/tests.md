# The tests as tests

Reviewer T, 2026-12-28, `develop_2_0` at HEAD. Probe files are in
`/data2/smythdata/framework-build/review_pass1/scratch/T/`.

## Coverage

**Read in full**: `test/CMakeLists.txt`, `ctest_wrap.sh.in`, `run_suite.sh.in`, `unit_tests.cmake.in`,
`skip_check.sh.in`, `pytest_wrap.sh.in`, `check_build_id.sh`, `check_test_files.cmake`, `unit/test_all.cc`,
`unit/global_fixture_default.cc.in`, `unit/tests_not_built.txt`, `unit/expected_skips/default.txt`,
`unit/serialization/serialize_config_fixtures.py`, `full/`, `sdk_consumer/`; `lib/Support/unit_test_support.h`,
`global_fixture.{h,cc}`, `derivative_test_support.h`, `snapshot_test_support.h`, `expected_failure_support.h`;
`lib/Implementation/configuration_fixture.h`, `serialized_configuration_fixture.{h,cc}` and its `_test.cc`;
`python/tests/test_support/{test_support,approx,snapshot,sample_data}.py`, `pytest.ini`.

**Read in large part**: `lidort_rt_test.cc` (1-330), `lidort_driver_test.cc`, `twostream_driver_test.cc` and
`l_rad_rt_test.cc` (fixtures, helpers, the Jacobian cases), `derivative_all_test.cc` (1-530),
`standard_forward_model_test.cc` (95-420), `atmosphere_standard_test.cc` (100-280, 600-780),
`absorber_absco_test.cc` (1-175, 335-358), `absco_hdf_test.cc` (1-120), `array_ad_cache_test.cc`,
`temperature_level_test.cc` (80-140), `heritage_strategy_executor_test.py` (340-460), `serialization_test.py`
(outline and three parts).

**Skimmed by census** (scripts `census.py`, `pycensus.py`, greps): all 236 `lib/*/*_test.cc` (1293 test cases:
cases without an assertion, tolerance histograms, skips, disabled blocks, try/catch, files written) and all 91
`python/tests/*.py` (704 test functions: no assertion, marks, duplicate names). The golden files: magnitudes of
`test/unit/data/expected/**` against the tolerances used (`blitzstats.py`, `snapcols.py`, `snapcol1.py`).

**Not opened**: `lidort_interface_types_test.cc` and `vlidort_interface_types_test.cc` (5000 lines), the NLLS solver
tests beyond an outline of one, most of `lib/Support` and `lib/StateMapping` tests, `lib/Lua` and OSS tests, the
bodies of `golden_archive_test.cc` and `serialize_all_test.cc`, most Python test bodies, `test/offline` (Fortran).

## Overall

The machinery around the tests is the best part of the tree: someone has asked "can this pass when it shouldn't"
of the driver, the wrappers and the comparison macros, and it shows (see "What is well done"). The weak spot is the
layer above it: what the numeric tests compare with. Three patterns account for nearly everything found. (1) One
tolerance for a whole Jacobian whose columns span eight or more orders of magnitude, in the old golden-file
comparisons (an absolute tolerance) and again in the new snapshot helper (a tolerance relative to the largest element
of the array): in both the aerosol, pressure, temperature and H2O columns are compared loosely or not at all, while
the albedo column is pinned to ten digits. (2) Old test code that was never asked whether it can fail: a tolerance
written as "percent" for a macro that takes an absolute one (a Rayleigh reflectance of 0 passes), zenith and azimuth
passed in the wrong order at 26 call sites, a handful of cases that only print. (3) The newest and most careful
checks (the finite difference table, the snapshots) sit at one wavenumber of the O2 A band, where the CO2 columns
are exactly zero, so the retrieved quantity is compared as 0 against 0 there. Nothing found says the code is wrong;
each says a class of regressions would go unseen. Most of it is cheap to fix, and two helper changes (T1, T4) fix
dozens of call sites at once.

### Counts by kind of problem

| Kind | Count | Where |
|---|---|---|
| Tolerance larger than the value (whole check) | 2 sites, 4 test cases | T2 (LIDORT, VLIDORT Rayleigh) |
| Tolerance larger than whole Jacobian columns, golden file, absolute | 5 comparisons in 3 files | T1 |
| Same, snapshot helper (relative to the array's largest element) | 2 C++ and 5 Python snapshot files lose whole columns at the tolerance used; about 30 snapshots of rank 2 or more have at least one column checked to worse than 0.1% even at 1e-10 | T1 |
| Same, hand written finite difference | 4 test cases (l_rad second order, quick and long) | T6 |
| Comparison that compares nothing | truncated snapshot file (helper); state vector names (6 test cases); 0 against 0 in the CO2 column of about 30 table entries | T4, T9, T5 |
| Test does not run what it says (wrong argument order) | 26 call sites, 4 with an effect (about 9 test cases) | T3 |
| No assertion at all | C++ 7 cases (and 6 timing cases that only print), Python 5 | T7 |
| Exception caught, passes for any message | 4 | T12 |
| Silent return that can never trigger | 83 in 41 files | T11 |
| Never run by any script of the repository | 25 C++ cases (14 long, 5 really long, 6 timing); the one "full" test is an empty placeholder | T8, T10 |
| Skips nobody is told about | Python: 7 modules and 8 functions behind `importorskip`, no expected-skip list | T10 |
| Stale known-problem marks | 0 (11 strict xfails, 2 guarded `expected_failures`) | Not findings |
| Order dependence, shared files, machine dependence | 0 found | Not findings |
| Risky behaviour without a test | no closed-loop retrieval; the radiance Jacobian with respect to CO2 against a finite difference only through `LRadRt` | T13, T5 |
| Dead test data and stale test documentation | 9 directories and 3 files of expected data (2.8 MB), 2 READMEs, 3 comments | T14 |

### The ten most worth the work

1. **Make the snapshot comparison per column (T1)**: one change in `snapshot_test_support.h` and `snapshot.py`
   (scale by the largest element of each last-axis column, as `check_jacobian` already does), then regenerate
   nothing: the files stay, the check tightens.
2. **`lidort_driver` and `vlidort_driver` Rayleigh check: 6e-3 to 1e-9 (T2)**. One line each; the agreement today is
   4e-13.
3. **Zenith and azimuth order in the driver tests (T3)**: `twostream_driver_test.cc`'s helper runs at nadir, not at
   20 degrees.
4. **A closed-loop retrieval on the small window (T13)**: simulate, perturb, retrieve, compare with the truth
   within the a posteriori error. Nothing ties solver, forward model and Jacobian together today.
5. **`derivative_all`: a second wavenumber in a CO2 band, and a guard against all-zero columns (T5)**.
6. **Snapshot reader: check the number of values (T4)**. Three lines.
7. **`absorber_absco_aer`: the suite's only case prints and checks nothing (T7)**.
8. **An expected-skip list for the Python tests (T10)**, as the C++ tests have: the only end-to-end retrieval test
   is behind `pytest.importorskip("netCDF4")`.
9. **The long cases (T8)**: delete those that have a quick twin, or run them in a `long` configuration; their
   tolerances are the weakest in the tree.
10. **Compare the state vector names in `state_check` (T9)** (they differ from the expected file today), and give the
    l_rad surface pressure difference a tolerance below the value (T6).

## Findings

### T1 One tolerance for a whole Jacobian: the small columns are not compared
- Where:
  - `lib/Support/snapshot_test_support.h:205-222` (`compare`: `allowed = Tol * scale`, `scale` the largest finite
    element of the whole array) and its twin `python/tests/test_support/snapshot.py:77-82`;
  - `lib/Heritage/connor_cost_function_test.cc:160` (`all_pixels_quick`, tolerance 1e-8) and `:61` (long case,
    absolute 1e20);
  - `python/tests/heritage_strategy_executor_test.py:415` (retrieval output, tolerance 1e-6) and `:452`;
  - `lib/RadiativeTransfer/lidort_rt_test.cc:55, 71, 88` (Lambertian, absolute 1e-4);
  - `lib/Implementation/standard_forward_model_test.cc:157-158` (long case, radiance 1e-7 on values of 1e-4, Jacobian
    absolute 1e-5).
- Severity: medium
- Kind: tests
- What: a radiance Jacobian has columns from 1e-10 (surface pressure) to 10 or 1e25 (albedo). Each of these
  comparisons uses one number for all of them. Counted from the committed golden files (`snapcol1.py`):

  | Comparison | Allowed difference | Nonzero columns | Columns whose largest element is below the allowed difference |
  |---|---|---|---|
  | `connor_cost_function/all_pixels_quick/jacobian` (tol 1e-8) | 1.7e17 | 19 | 13 (53 of 76 nonzero elements) |
  | Python `test_retrieval_output_file_contents`, `Iteration_1/Spectrum/Channel_1/Convolved/jacobian` (tol 1e-6) | 1.9e19 | 19 | 15 (378 of 456 elements) |
  | same test, `Iteration_1/Solver/covariance_a_posteriori` | 0.155 | 47 | 33 (1492 of 1529 elements) |
  | `lidort_rt_lambertian_compare/compare_sphericity`, plane parallel (absolute 1e-4) | 1e-4 | 17 | 9; 14 are compared to worse than 10% |
  | `standard_forward_model/radiance_and_jacobian` (long, absolute 1e-5) | 1e-5 | 19 | at least 11 |
  | `standard_forward_model/radiance_and_jacobian_quick/radiance_jacobian` (tol 1e-10) | 1.2e-9 | 19 | 1 (surface pressure, 7.6e-11) |

  The columns lost are all the aerosol, surface pressure, temperature and H2O columns; what stays is the albedo and
  dispersion. With the default 1e-10 the snapshot helper is sound for most arrays, but about 30 snapshots of rank 2 or more have
  at least one column compared to worse than 0.1% even then, and every caller that passes a looser tolerance (9 C++
  call sites pass 1e-8 or 1e-6, the Python retrieval test 1e-6) loses columns outright.
- Why it matters: these are the tests that are meant to say "the refactoring didn't change the forward model's
  Jacobian" and "the retrieval's a posteriori covariance is what it was". For most of the state vector they say
  nothing. A sign error in the aerosol columns of the instrument-convolved Jacobian passes all of them.
- Suggested fix (small): in `compare`, when the array has rank 2 or more, take the scale per column of the last
  axis (`check_jacobian` in `derivative_test_support.h` does exactly this and explains why); the same in
  `snapshot.py`. A covariance needs `sqrt(C_ii C_jj)` as the scale of element (i, j), or a snapshot of the
  correlation matrix and the diagonal. For the golden-file comparisons, replace
  `BOOST_CHECK_MATRIX_CLOSE_TOL(jac, jac_expect, 1e-4)` by a per-column helper (medium: the long cases' files may
  then need regenerating, they predate some fixes according to their own comments).
- Verified: `snap_trunc.cc` (probe): with the helper as it is, a 2 x 3 "Jacobian" with a column zeroed passes at
  1e-8, and a column with the wrong sign passes at 1e-8 and fails only at 1e-10:
  `jacobian, column 2 zeroed, tol 1e-8: 1`, `column 1 sign flipped, tol 1e-8: 1`, `... tol 1e-10: 0`. The table above
  is `snapcol1.py` and `blitzstats.py` on the committed files.

### T2 LIDORT and VLIDORT driver tests: "Rayleigh only" passes for a reflectance of zero
- Where: `lib/RadiativeTransfer/lidort_driver_test.cc:96-98`, `lib/RadiativeTransfer/vlidort_driver_test.cc:103-104`
  (and the comment "This checks % differerence, so tol is % diff" at `lidort_driver_test.cc:58`, with its twin in
  the VLIDORT file)
- Severity: medium
- Kind: tests
- What: `// Note the tolerance here is in %` / `refl_expected = 2.387246757232095E-003;` /
  `BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 6e-3);`. The macro's tolerance is absolute, so the allowed
  error is 2.5 times the expected value. `run_test` is what `solar_sources` and `serialization` of both suites call,
  and this is their only check of scattering (the other two scenarios are a surface with no atmosphere and pure
  absorption).
- Why it matters: it is the one value in the driver tests that comes from another source (VLIDORT, per the comment)
  and exercises multiple scattering, and it cannot fail.
- Suggested fix (small): tolerance 1e-9 (the calculation agrees with the expected value to 3.9e-13 today). The
  "surface only" and "gas + surface" checks beside it (absolute 1e-3 on 0.318 and on 0.043) are closed forms and
  could be 1e-6 or tighter too.
- Verified: probe `rayleigh_tol.py`, the test's inputs through `rf.LidortRtDriver`:
  ```
  as the test              refl = 2.387247e-03  |diff| = 3.877e-13  passes (< 0.006): True
  half the Rayleigh OD     refl = 1.193743e-03  |diff| = 1.194e-03  passes (< 0.006): True
  twice                    refl = 4.771267e-03  |diff| = 2.384e-03  passes (< 0.006): True
  no scattering at all     refl = 1.193661e-10  |diff| = 2.387e-03  passes (< 0.006): True
  albedo 0.01 added        refl = 5.508215e-03  |diff| = 3.121e-03  passes (< 0.006): True
  ```
  (VLIDORT's driver isn't exported to Python; its test is the same text.)

### T3 Driver tests pass zenith where azimuth goes: the 2stream comparisons run at nadir
- Where: `SpurrRtDriver::reflectance_calculate(height_grid, sza, azm, zen, ...)` and
  `reflectance_and_jacobian_calculate` (`lib/RadiativeTransfer/spurr_rt_driver.h:44, 53`); called as
  `(heights, sza(0), zen(0), azm(0), ...)` at 26 places: `twostream_driver_test.cc:139, 144, 202, 236`;
  `first_order_driver_test.cc:210, 214, 279, 312`; `lidort_driver_test.cc:54, 73, 91, 155, 173, 190, 410, 504, 535,
  552, 567, 587, 602, 675, 701`; `vlidort_driver_test.cc:62, 80, 98`.
- Severity: medium
- Kind: tests
- What: at 22 of the 26 the two angles are equal (0 and 0, or 1e-5 and 1e-5), so nothing changes. In
  `twostream_driver_test.cc` the shared helper `test_twostream` sets `sza = 30; zen = 20; azm = 0` (lines 28-30), so
  LIDORT and 2stream are both run at zenith 0 with azimuth 20: every case that goes through it (`lambertian_solar`,
  `lambertian_thermal`, `coxmunk`, `brdf` and their `_serialization` twins) compares the two codes, and the Jacobian
  with a finite difference, at nadir, where the azimuth has no effect at all. The comparison itself stays valid;
  the off-nadir geometry the test sets up is never run. (The newer code is right: `thermal_jacobian_check.h:77-85`,
  `python/tests/lidort_multi_view_test.py:71`, `ross_li_driver_test.cc`.)
- Why it matters: a Cox-Munk or BRDF error that depends on the viewing zenith or the relative azimuth is invisible
  to the 2stream driver tests. And the next test written by copying one of the 22 harmless calls with real angles
  will be wrong without anyone noticing. Nothing in production calls these two functions (searched `lib/**/*.cc`,
  `*.h`: only tests and `thermal_jacobian_check.h`; `SpurrRt` calls `setup_geometry` itself), so their odd parameter
  order is a trap only for tests and for Python users.
- Suggested fix (small): swap the arguments at the 26 sites; expect the 2stream comparisons' numbers to move (their
  tolerances are relative to the LIDORT result, so they may simply pass). A design change worth a thought in the
  next phase: one argument order (`sza, zen, azm`) everywhere, as `LidortRt`, `LRadDriver::setup_geometry` and every
  test fixture have it.
- Verified: probe `angle_order.py`:
  ```
  LIDORT  reflectance_calculate(h, 30,  20.0,   0.0) = 4.3555503319e-02
          reflectance_calculate(h, 30,  90.0,   0.0) = 4.3555503319e-02      (4th argument has no effect: azimuth at nadir)
          reflectance_calculate(h, 30,   0.0,  20.0) = 4.1198027375e-02
          reflectance_calculate(h, 30,   0.0,  60.0) = 4.6145549779e-02      (5th argument is the zenith)
  2stream reflectance_calculate(h, 30,  20.0,   0.0) = 6.2204264799e-03
          reflectance_calculate(h, 30,  90.0,   0.0) = 6.2204264799e-03
          reflectance_calculate(h, 30,   0.0,  20.0) = 6.4615782799e-03
  ```

### T4 A snapshot file cut short passes with any value (C++ helper)
- Where: `lib/Support/snapshot_test_support.h:134-161` (`read`) and `:209-221` (`compare`)
- Severity: low to medium
- Kind: tests
- What: the shape line is compared with the value's shape, but the loop runs over the numbers found in the file
  (`for i < exp.data.size()`), and the count is never compared with the shape. A file with fewer numbers compares
  only those; a file with only its header compares nothing and passes. (More numbers than the shape reads past the
  value's vector.) Lines are parsed with `strtod(line, nullptr)`, so `6oops` is 6 and `oops` is 0. The Python twin
  fails on a short file (`reshape` raises), so the two helpers, "same file format and rules", differ.
- Why it matters: a merge conflict resolved badly, a disk that filled during `REFRACTOR_UPDATE_SNAPSHOTS=1`, or a
  hand edit leaves 264 files in which this can hide. It is the "golden file read closely" case of the brief.
- Suggested fix (small): after reading, require `data.size()` to equal the product of the shape; use the end
  pointer of `strtod` and require the rest of the line to be empty. `snapshot_test_support_test.cc` gets the three
  cases.
- Verified: probe `snap_trunc.cc`:
  ```
  full, right value:        1
  full, wrong value:        0
  cut file, wrong value:    1
  header only, wrong value: 1
  '6oops' line, right value:1
  ```

### T5 `derivative_all`: the CO2 column is 0 against 0 in every entry but one, and nothing says so
- Where: `lib/Implementation/derivative_all_test.cc:79` (`const double wn = 13000.0`, "every entry uses spectral
  index 0"), `:237-245` (`sample_columns`: element 10, "CO2 in the middle"); `lib/Support/derivative_test_support.h:52-90`
  (`check_jacobian`: a column whose finite difference is all zero passes with `err <= Abs_tol`)
- Severity: medium
- Kind: tests
- What: the table is the place where "every class that returns an ArrayAd after a state vector update" meets a
  finite difference. At 13000 cm^-1 CO2 does not absorb, so for the absorber, the atmosphere's optical depth and
  single scattering albedo, and every RT entry, the column of the CO2 VMR is exactly zero on both sides. The only
  entry in which element 10 moves anything is `AbsorberVmrLevel CO2` (the VMR grid itself). `check_jacobian` has no
  way to say "this column was expected to be nonzero" (the old hand written loops in the quick cases do:
  `BOOST_CHECK(max(abs(jacfd)) > 0)`).
- Why it matters: CO2 is what the example configurations retrieve. Its derivative chain is tested elsewhere at
  4820 cm^-1, but thinly: `absorber_absco/jacobian` (optical depth, forward difference),
  `atmosphere_standard_jac/*_quick` (a few elements) and `l_rad_rt_*/jac_first_order_quick` (one CO2 element through
  `LRadRt` only). No test compares the radiance Jacobian of `LidortRt`, `TwostreamRt`, `FirstOrderRt`, `VlidortRt`,
  `LsiRt` or of a forward model with respect to a CO2 element against a finite difference: the forward model windows
  are all in the A band too (`standard_forward_model_test.cc`: 12950-13190 and 13143-13145.5; the golden Jacobians
  have 20 zero CO2 columns).
- Suggested fix (small to medium): run the `atmosphere` and `rt` tables a second time at 4820 cm^-1, spectral index
  2, on the CO2, H2O, pressure and temperature elements; give `StateVectorJacobianCheck` a list of columns that must
  not be zero (or have `check_state_vector_jacobian` report the columns that were zero in every entry, as a message
  at least).
- Verified: probe `fixture_mags.py` on the Lambertian fixture, largest element per sampled column at 13000, band 0:
  ```
  AbsorberAbsco optical_depth_each_layer     10:0.0e+00 20:4.2e-04 21:1.6e-06 22:1.2e-03 ...
  AtmosphereStandard optical depth           10:0.0e+00 20:4.2e-04 21:1.7e-06 22:1.2e-03 24:8.5e-03 34:7.2e-02
  AtmosphereStandard ssa                     10:0.0e+00 20:5.2e-04 21:6.2e-06 22:8.2e-03 24:1.0e-01 34:3.0e+00
  (10 = "CO2 linear VMR at 541.640 hPa")
  ```
  and the committed A band Jacobians (`lidort_driver/lambertian_*`, `standard_forward_model/radiance_and_jacobian`,
  the snapshots of T1) all have columns 0 to 19 exactly zero. "No test of the RT Jacobian with respect to CO2" is
  from a search of `lib/RadiativeTransfer/*_test.cc`, `lib/Implementation/*forward_model*_test.cc` and
  `derivative_all_test.cc` for the CO2 band wavenumbers and spectral indexes 1 and 2: only `l_rad_rt_test.cc` and
  `nonuniform_lsi_rt_test.cc` (grids, no finite difference) have them.

### T6 `l_rad_rt` second order: the surface pressure finite difference has a tolerance 3,800 times the value
- Where: `lib/RadiativeTransfer/l_rad_rt_test.cc:570-571` and `:902-903` (`jac_second_order_quick`, Lambertian and
  Cox-Munk: `lrad_quick_check(..., {idx[1], idx[4]}, wn, 2, 1e-4, "stokes")`), the long cases `:526` and `:858`
  (`BOOST_CHECK(diff < 1e-4)` for all 47 elements), `:483`, `:817` (first order, 1e-6)
- Severity: low to medium
- Kind: tests
- What: `idx[1]` is "Surface Pressure". The largest element of that column of the Stokes Jacobian is 2.6e-8
  (Lambertian) and 6.4e-10 (Cox-Munk); the check is `|jac - fd| < 1e-4`. The comment above the call says "the finite
  difference on the surface pressure and the ground". In the long cases 15 of the 37 nonzero columns are below
  1e-4 as a whole. In `jac_first_order_quick` the aerosol element (9.8e-6) is checked with 1e-6, so to 10%.
- Why it matters: the case documents a known inaccuracy of the second order derivative (0.26%, bug 87 in the
  comment) and is the only finite difference check of it; for the pressure it is a check in name only.
- Suggested fix (small): use `check_state_vector_jacobian` (central difference, tolerance per column) as
  `derivative_all` does for `LRadRt`, with the relative tolerance the bug comment gives.
- Verified: the column magnitudes are read from the snapshots the same cases write
  (`snapshot/l_rad_rt_lambertian/jac_second_order_quick/stokes_jacobian.txt`: column 21 max 2.61e-08;
  `l_rad_rt_coxmunk/...`: 6.40e-10); the tolerance by reading.

### T7 Test cases with no assertion
- Where (C++, 7 besides the timing cases):
  - `lib/Implementation/absorber_absco_test.cc:335-358`, `absorber_absco_aer/two_broadener_optical_depth_each_layer`:
    the suite's only case; computes four optical depths "to check the logic for all of these" and writes them to
    `std::cerr`;
  - `lib/Implementation/atmosphere_standard_test.cc:224-275`, `no_aerosols`: every check is inside one `/* */`;
  - `lib/Implementation/forward_model_with_cloud_handling_test.cc:63-67`, `serialization`: the body is only the
    `have_serialize_supported` return; and `basic` (`:27-61`) ends at `fm.radiance(0, true)`;
  - `lib/Implementation/dispersion_polynomial_test.cc:11-20`, `basic`; `sample_grid_spectral_domain_test.cc:9-17`,
    `basic` ("TODO: Better test");
  - `lib/Support/auto_derivative_test.cc:135-143`, `array_assignment` (a compile test).
- Where (Python, 5): `serialization_test.py:605-617` (`TestSolarAbsorptionAndContinuum.check` is `pass`),
  `:619` (`test_pickle`: dumps, never loads), `:622` (`test_forward_model`: two round trips, nothing compared);
  `pca_eigensolver_test.py:18` (`test_eigen_solver_generic`); `factory_test.py:101` (`test_array_with_unit_param`).
- Severity: low (the absorber suite: medium, a two-broadener table has no other value check in C++)
- Kind: tests
- What / Suggested fix (small each): the absorber case has a free independent check in its own lines
  (`optical_depth_each_layer(...).value()` against `optical_depth_each_layer_nder(...)`, and a snapshot);
  `no_aerosols` duplicates what `atmosphere_standard` checks 100 lines earlier (`:108-140`) and can go; the
  serialization ones should compare a value after the round trip, as their neighbours do; the smoke cases should say
  so in a comment or check one value.
- Verified: by reading; found with `census.py` and `pycensus.py` (cases whose body has no check macro or helper
  call), each then read. Seven more Python tests without `assert` are deliberate "does not raise" tests and say so.

### T8 The long, really long and timing cases run in no script, and are the weakest checks in the tree
- Where: `REFRACTOR_SKIP_UNLESS(long_tests_enabled() ...)` in `atmosphere_standard_test.cc`, `l_rad_rt_test.cc`,
  `lsi_rt_test.cc`, `nonuniform_lsi_rt_test.cc`, `standard_forward_model_test.cc`,
  `lib/Heritage/connor_cost_function_test.cc`; `test/unit/expected_skips/default.txt` (14 long, 5 really long,
  6 timing)
- Severity: low
- Kind: tests
- What: `L2_FP_LONG_CHECK`, `L2_FP_REALLY_LONG_CHECK` and `L2_FP_TIMING_CHECK` are set by no script in `script/`,
  `env/` or `test/` (`check_all.sh` and `ci_local.sh` don't mention them; `script/test_suites.py` only knows how to
  check such a run). The cases are the pre-snapshot generation: forward differences with one absolute tolerance
  (`diff < 1e-4`, `max(abs(diff)) < 3e-4`, `4e-6 || 5e-4 relative`), golden files with the tolerances of T1, and one
  (`nonuniform_lsi_rt/stokes_and_jacobian`) is recorded in its own skip reason as failing when run, so a really long
  run can't be green. Each has a quick twin since the snapshot work.
- Suggested fix: decide per case. Where the quick twin covers the same code (all but perhaps the full band forward
  model run), delete the long case and its expected file; keep one full-band forward model run and put it in a
  `long` configuration of `ci_local.sh` so that it has a result somewhere. The timing cases print and assert nothing:
  they are programs, not tests (`script/timing_baseline.py` exists for that).
- Verified: grep for the three variables over `script env test .github`; "fails when run" is the text of
  `expected_skips/default.txt`. Not run by me (suspected: that they pass today, except the one recorded).

### T9 `state_check` of the configuration fixtures reads the expected names and never compares them
- Where: `lib/Implementation/serialized_configuration_fixture_test.cc:63-79` (`compare_state_vector`), used by the
  six `*_configuration_fixture/state_check` cases
- Severity: low
- Kind: tests
- What: `names_expt` and `names_test` are parameters, read with care from the expected file (`:112-134`), and used
  only in the `if(DEBUG)` print. The values are compared, so a reordering of unequal values is caught; a renamed
  element, or two equal values swapped, is not. The names do differ today: the expected file has
  `Aerosol Kahn_2b gaussian_log Aerosol Ext for Press Lvl 2`, the fixture's state vector
  `Aerosol kahn_2b gaussian_log ...`.
- Suggested fix (small): `BOOST_CHECK_EQUAL(names_expt(i), names_test(i))`, and regenerate the six name lists (or
  decide which spelling is meant: refractor-muses may match on these names). Also `int DEBUG = false;` at `:12` is a
  global with external linkage in `test_all`.
- Verified: by reading; the fixture's names printed by probe `fixture_mags.py` (`24 Aerosol kahn_2b ...`), the
  expected ones in `test/unit/data/expected/serialized_configuration_fixture/state_vector_lambertian:30`.

### T10 Python skips are counted, not checked; the "full test" is a placeholder
- Where: `pytest.importorskip` at module level in `heritage_strategy_executor_test.py:5`,
  `heritage_configuration_interface_test.py:6`, `heritage_output_test.py:6`, `absco_coeff_test.py:3`,
  `absco_aer_valid_range_test.py:3`, `create_solar_tables_test.py:10`, `hdf5_summary_test.py:5`, and in 8 functions;
  `skipif` on missing ABSCO files, `mkinit`, `ruff`, Lua; `script/check_all.sh:190-206` (counts from the junit file);
  `test/full/sample/run_test`, `test/full/test_regular_list.cmake`, `test/full/README`
- Severity: low
- Kind: tests
- What: the C++ side compares every skip with a committed list per configuration (`expected_skips/*.txt`,
  `skip_check.sh`). The Python side has nothing like it: if netCDF4, h5py or scipy drops out of an environment, or
  `abscodir` isn't set (then `absco_data_dir` is `None` and the `skipif` conditions are simply true), whole modules
  skip and the run is green; `check_all.sh` prints a count. `heritage_strategy_executor_test.py` is the only test
  that runs a retrieval through the executor. Separately, `ninja full_test` runs one test, `full/regular/sample`,
  whose `run_test` is `echo "Running sample test"; exit 0`; `AGENTS.md` lists `full_test` as "full tests in
  test/full/", and `test/full/README` describes a `test.list` and a `make update_tests` that don't exist.
- Suggested fix (small): a committed list of expected Python skips compared after the run (pytest's `-rs` output or
  the junit file), in the same script as the C++ one; in the framework's own environment turn the module-level
  `importorskip` of packages the environment declares (`env/linux/pixi.toml` has netcdf4, h5py, scipy) into plain
  imports. Remove the `full` target and directory until there is a full test, or put the closed-loop retrieval of
  T13 there.
- Verified: by reading the scripts and `pytest.ini`; the environment's packages in `env/linux/pixi.toml:58-60`.

### T11 83 `if(!have_serialize_supported()) return;` that can never be taken
- Where: 41 test files (87 uses, 83 of them an early return, 4 an `if` around part of a case), e.g.
  `lib/RadiativeTransfer/lidort_driver_test.cc:112`; `swig_rules/lib/serialize_function.cc:274-281`;
  `lib/Support/refractor_config.h:17`
- Severity: low
- Kind: tests
- What: `SWIG_HAVE_BOOST_SERIALIZATION` is defined unconditionally in `refractor_config.h`, so the function returns
  true in every build. The guard is a silent skip of exactly the kind `REFRACTOR_SKIP_UNLESS` was written to replace:
  were the macro ever off, 83 cases would pass without running and the skip check would not see them. One case
  consists of nothing else (T7).
- Suggested fix (small, mechanical): delete the 83 returns (and Python's `require_serialize` mark in
  `test_support.py:24`), or make them `REFRACTOR_SKIP_UNLESS`.
- Verified: grep; the definition read.

### T12 Four exception checks that pass for any `Exception`
- Where: `lib/Support/array_ad_cache_test.cc:52-57, 61-66, 100-105, 109-114`
- Severity: low
- Kind: tests
- What: `try { cache[key]; BOOST_ERROR(...); } catch(const Exception& e) { BOOST_CHECK(true); }`, the form
  `AGENTS.md` rules out ("never a try/catch with BOOST_CHECK(true)"). They do fail when nothing is thrown; they don't
  tell a missing key from any other error. The other 10 `catch` in the tests check the message or report the
  exception as an error.
- Suggested fix (small): `CHECK_THROW_EXCEPTION_CONTAINS(cache[key], "<the message>")`.
- Verified: by reading.

### T13 Gap: no retrieval is ever checked against a known answer with the real forward model
- Where: missing. Nearest: `python/tests/heritage_strategy_executor_test.py:404-425` (one step, `number_iterations
  == 1`, the output file snapshotted with the tolerances of T1); `lib/Heritage/connor_solver_test.cc` and
  `connor_solver_map_test.cc` (hand-made models); the NLLS solver suites (Rosenbrock, Bard, Meyer and the other
  classic problems, with known minima)
- Severity: medium (when: before the design changes start moving the solver and state vector interfaces)
- Kind: tests
- What: the solvers are well tested on textbook problems, the forward model's pieces against finite differences.
  Nothing puts them together and asks for an answer known in advance: simulate a radiance at a state x_true, start
  the retrieval at the a priori, and require the retrieved state within a few a posteriori sigma of x_true and a
  reduced chi-square near its expectation. Searched for it in `lib/*/*_test.cc` and `python/tests` ("truth",
  "synthetic", "closed", "true state", solver tests that use `config_forward_model`): none.
- Why it matters: a consistent error in value and Jacobian together (a unit, a sign convention between the forward
  model and the cost function, the mapping of the state vector) passes every finite difference and every snapshot
  made by the same code, and only shows as a retrieval that converges somewhere else.
- Suggested fix (medium): `small_window_forward_model_fixture.h` already builds a forward model that runs in
  seconds; with two or three retrieved elements (albedo, a dispersion offset, the H2O scaling or surface pressure) a
  closed loop should take under a minute in Debug. One for the MAP problem with `NLLSSolverGSLLMSDER` and one with
  the Connor solver.
- Verified: the searches named; "no such test" is a negative and could have missed one under another name.

### T14 Dead test data and stale test documentation
- Where: `test/unit/data/expected/{absco_binary, create_run_scripts, gosat_instrument, gosat_noise_model,
  oco_noise_model, old_lidort_driver_coxmunk, old_lidort_driver_coxmunk+lamb, old_lidort_driver_lambertian,
  precomputed_noise_model}` (2.3 MB), `expected/lsi_rt/lsi_all_stokes` (556 kB), `expected/absorber_absco/ecmwf`;
  `test/unit/README`; `test/full/README`; `lib/Implementation/standard_forward_model_test.cc:236, 244` and
  `lib/Heritage/connor_cost_function_test.cc:100`
- Severity: low
- Kind: dead code / docs
- What: no test names these directories or files (searched `lib`, `python/tests`, `test`, `script`, by directory
  and by file name; the files of the other directories are all named or built from a gas or band name). The unit
  README recommends "gfortran-4.5 rather than ifort" for valgrind; three comments point to
  `python/tests/executor_retrieval_test.py`, which doesn't exist.
- Suggested fix (small): delete, after the day's own search (the rule for "no caller").
- Verified: the searches named.

## Themes

- **One tolerance per comparison, whatever the range of the data** (T1, T2, T6, T8): 822 uses of
  `BOOST_CHECK_MATRIX_CLOSE_TOL` and 444 of the 1e-8 default, absolute unless the caller scales the tolerance
  (about 30 do); the snapshot helper relative to the array's largest element. Fine for a pressure grid or a reflectance; wrong for a Jacobian, a covariance, or a list
  of optical depths per layer (`absorber_absco/optical_depth_each_layer_direct_integrate`: 1e-8 on values from
  5.6e-7 to 2e-5, so 2% for the top layer). `derivative_test_support.h` shows the right form and says why; it is
  used in 9 files, hand written difference loops in 14.
- **Expected values written by the code under test**: 41 test files read `expected/` files and 61 use snapshots
  (264 files); many carry an `if(false) { write expected }` block (about 30). This is declared ("says the value
  hasn't changed, not that it's right") and is the right tool for a refactoring. Where an independent check exists
  it is often already there and good: the LIDORT closed forms (T2, once tightened), plane parallel against pseudo
  spherical at small angles (`lidort_rt_sphericity`), 2stream and first order against LIDORT, direct integration
  against quadrature, the classic NLLS problems, `test/offline/chapman_boa` as an outside reference. Missing and
  cheap: the two-broadener optical depths (T7), the closed loop (T13), Gauss-Legendre (`rf_gauleg` has no test and
  an exact one costs five lines).
- **Two generations of test code side by side**: the cases marked `Origin:` (finite difference table, snapshots,
  boundary cases, message checks) and the older ones they were built around. Nearly every finding is in the older
  generation or at the seam (a new quick case that kept the old case's tolerance, T6).
- **Everything numeric happens in the A band at one or two wavenumbers** (12929.94, 13000, 13143-13145.5), except
  six cases at 4820 (T5).

## What is well done (keep)

- `BOOST_CHECK_MATRIX_CLOSE`: shape and base must match, two empty arrays fail, NaN and infinity fail, and the
  message gives the index and both values. `BOOST_CHECK_ARRAYAD_CLOSE` treats "no Jacobian" explicitly.
- Skips are accounted for: `REFRACTOR_SKIP_UNLESS` prints, `test_all` exits 77 when everything skipped, and
  `script/test_suites.py skips` compares with a committed list per configuration, including the reason text.
- The run can't pass by accident: `run_suite.sh` requires Boost's "No errors detected" besides the exit status (a
  Fortran STOP or `exit(0)` inside a case), `unit_tests.cmake` turns an unlistable `test_all` into a failing test,
  unknown lines of `--list_content` are errors, every suite has a timeout.
- The tests load what was built: `unit_library_build_id` as a fixture of every suite, the two Build ID checks in
  `pytest_wrap.sh`, the rpath fix in `test/CMakeLists.txt`.
- `unit_test_files_built` with `tests_not_built.txt`: a test file that is compiled nowhere fails the run.
- Known problems can't go stale: `xfail_strict = true` and every xfail written `strict=True` (11);
  `check_expected_failures` behind both `expected_failures` marks (probe `expfail.cc`: a case with no failing check
  and the guard exits 200 with "Only 0 of the 2 expected failures").
- `derivative_test_support.h`: central differences, tolerance per column, the value function checked against the
  value with the Jacobian, the state restored afterwards, the names of the failing columns in the message.
- The quick finite difference cases assert that the perturbed element changes something
  (`BOOST_CHECK(max(abs(jacfd)) > 0)`), which is the guard T5 asks for in the table.
- `test/sdk_consumer`: a real outside project, built with the environment's flags unset, with its own class
  serialized through the framework's macros, and a check for absolute paths in the CMake package.
- The fixture's arrays are copies (`serialized_configuration_fixture.cc:34-40`), one fresh fixture per case,
  scratch files have names unique to their suite and are removed by the fixture.
- The solver tests use problems with published minima and check the number of function and Jacobian calls.
- Floating point exceptions are on in every C++ test (`GlobalFixture`), so a NaN is a failure where it is made.

## Not findings

- **Order dependence and shared files**: every scratch file name written by a C++ test is used by one suite only
  (35 names checked against the suites of their files), so suites running at once in `build/test` don't collide;
  Python tests write under `tmp_path` or `isolated_dir`. No test sets a global and leaves it (the logger is reset in
  `~GlobalFixture`, `expandvars_test.cc` unsets what it sets).
- **Duplicate test names**: none in the Python modules (AST check; a second `def test_x` would hide the first).
- **`radiance_scaling_linear_fit_test.cc:62`, `max(abs(rad_diff)) < 1.5e5`** and
  **`observation_level_1b_test.cc:30`, tolerance 1e-1**: the radiances are 1e17 to 6e19, so these are tight.
- **`absco_hdf/basic`, tolerance 1e-35** on values of 1e-29: right, and commented.
- **The hand written finite differences of `absorber_absco/jacobian`, `aerosol_optical/optical_depth_jac`,
  `rayleigh_young/jacobian`**: their absolute tolerances are below every nonzero column (probe `fixture_mags.py`;
  the surface pressure column of the absorber is checked to 6%, of `atmosphere_standard_jac/optical_depth_jac`
  (long) not at all: 2.3e-7 against 1e-6).
- **`CHECK_THROW_EXCEPTION`**: catches `FullPhysics::Exception` only, anything else reaches Boost as an error.
- **`python_files = python/tests/*.py`** in `pytest.ini` also matches the helpers in `test_support/`; they define no
  `test*` function, so nothing is collected from them.
- **`derivative_all/l_rad_rt` with `expected_failures(6)`**: any six failures satisfy it, not only the six
  recorded; with the guard this is as good as Boost allows.

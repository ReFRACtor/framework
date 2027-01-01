# ReFRACtor framework modernization: progress log

What each step of `modernization_plan.md` did, measured and found (§1 rule 9 there). The plan keeps what each
step is for, a one-line status and what is left; this file keeps the record. Newest entries at the end.

## The bug list

One row per bug from the moment it is found (§1 rule 9). Status: open, fixed, accepted, code deleted. Backport:
undecided, yes, no, not applicable.

| # | Bug | Test that shows it | Found in | Status | Fix commit | Backport |
|---|---|---|---|---|---|---|
| 1 | `bindings/python/CMakeLists.txt` asks `distutils.sysconfig` for the python install directory. `distutils` left the standard library in python 3.12, so without `setuptools` (whose shim answers instead) `PYTHON_INSTALL_DIR` is empty, and `setup_fp_env.sh` and `RefractorConfig.cmake` get no python path; configure only prints a traceback | None yet: configure in an environment without `setuptools` | FT0, env (2026-11-24) | fixed (FT0 group B: `sysconfig.get_path('platlib', ...)`; the generated `setup_fp_env.sh` and `RefractorConfig.cmake` unchanged) | `27364142` | yes: `c7bcddee` (2026-12-25) |
| 2 | `ninja install` runs `pip install --prefix ... <source>` (`bindings/python/CMakeLists.txt`) without `--no-deps --no-build-isolation`, so it downloads the build backend into an isolated environment and installs undeclared run-time dependencies from PyPI into the conda environment, outside the lock: `future`, `nlopt`, `progressbar33` (from `setup.py`'s `install_requires`) on 2026-11-24. It also writes `python/refractor_framework.egg-info` into the source tree (ignored by git), which every build directory shares | None yet: `grep Collecting build.log` after an install | FT0, env (2026-11-24) | fixed (FT0 group B: `--no-deps --no-build-isolation` on both installs, the source-tree install made from a copy in the build directory, `future`, `nlopt`, `progressbar33`, `six` out of `setup.py`); to be proven in a recreated environment (group D) | `27364142` | yes: `c7bcddee` (2026-12-25); the pip options only |
| 3 | The python tests read the ABSCO directory from `ABSCODIR` (`python/test/test_support/test_support.py:17`), but `setup_fp_env.sh.in` and `ctest_wrap.sh.in` export `abscodir` and nothing exports the upper-case name, so `absco_coeff_test.py` and `absco_aer_valid_range_test.py` skip ("not found") under `ninja python_test` and have never run there | The two tests' skip lines in any `ninja python_test` run | FT0, "Before starting" review A3 (2026-12-06) | fixed (FT0 group A2: `test_support.py` reads `abscodir`, then `ABSCODIR`; both tests now pass) | `ce65f07a` | not applicable (test only) |
| 4 | The disabled case `solar_absorption_gfit_file/basic` points at a wrong path (`<srcdir>/test/unit/data//../input/common/input/solar/solar_merged.108`; the file is under the top `input/`), and the Fortran it calls then ends the process: with status 0 under ctest (2026-11-24 log: "Linelist size not divisible by record length 108", no "Leaving test case", ctest "Passed"), with a segmentation fault (139) when `test_all --run_test=solar_absorption_gfit_file` is run from `build-*/test` (2026-12-06, Release and Debug). Either way the suite reports nothing about the case, and ctest counted it as a pass | `solar_absorption_gfit_file/bad_line_list_is_an_exception` (each case in a child process: before the fix the Fortran ended the process). Failed first: the child exited with status 0 after "Linelist size not divisible by record length 108" (missing file, size not a multiple of 108) and after "using wrong solar linelist" (record length 100), with a Fortran runtime error (status 2, "Bad integer for item 1 in list input") for a name not ending in a number, and on a Blitz `Range` assertion for one spectral point | FT0, "Before starting" review A2 and the per-case record (2026-12-06) | fixed (F0 step 9a: `solar_pts` returns a status in place of its three `stop`s (no points; a size not a multiple of the record length, which a missing file gave too, `inquire` returning -1; a record length other than 108), and reads the record length and opens the file with `iostat`; the C++ throws an `Exception` naming the file and the reason, and refuses fewer than 2 points (the grid spacing). The disabled case `basic` (wrong path, stale comment) deleted: `absorption_real_path` covers the real file. Not covered: a malformed record inside a well-sized file still ends in a Fortran runtime error (`posnall`, the main `read`), not reachable with the line list framework ships) | 57a9d692 (F0 step 9a) | candidate; **ported** 2026-12-25, `f951001b` |
| 5 | `fluorescence_effect/timing` fails as soon as it runs: "FullPhysics::Exception: Attempt to convert between Units that are not commensurate" after about 50 s. It had never run (a timing test, skipped unless `L2_FP_TIMING_CHECK`) | `L2_FP_TIMING_CHECK=1 ctest -R unit/fluorescence_effect`; failed first as the row says (Debug, `L2_FP_TIMING_CHECK=1`, from `FluorescenceEffect::apply_effect` → `conversion`); with the unit corrected it then aborted on a Blitz shape check (the spectrum had 114 Jacobian columns, the configuration's state vector another number). The case now also checks the fluorescence was added | FT0 group A1 (2026-12-06), the first timing run | fixed (F0 step 9a: a test bug, twice. The case gave the spectrum `small_range`'s units (those of a solar model in W) while this configuration retrieves the fluorescence in `ph / s / m^2 / micron sr^-1` (`fluorescence_example_config.py`): not commensurate. And it fixed the Jacobian width at 114, an older configuration's state vector size. Both now from the configuration. No library change) | 73dc66a9 (F0 step 9a) | candidate (test only; the same case is on `maintain_1.12`) |
| 6 | `GroundRossLi::NUMBER_PARAMS` (`ground_ross_li.h:71`, `static const int` with an in-class initializer, added 2026-11-22 in `df9c3adf`) is odr-used (bound to `const T&` by `Exception`'s `operator<<`, `ground_ross_li.cc:42`) with no out-of-line definition. Optimized and `-Og` builds inline it; the ASan and coverage (`-O0`) builds left `librefractor.so` with an undefined symbol, so `test_all` couldn't start (`--list_content` exit 127) and `import refractor.framework` failed. `ldd -r` found no other such symbol | The ASan or coverage build: `ldd -r lib/librefractor.so` | FT0, the first sanitizer and coverage builds (2026-12-06) | fixed (definition in `ground_ross_li.cc`; an `inline constexpr` after F0 step 3's C++23 switch) | `e14f2175` | yes: `c7bcddee` (2026-12-25) |
| 7 | `CostMinimizerGSL::solve()` (`cost_minimizer_gsl.cc:97`) allocates the minimizer with `gsl_multimin_fminimizer_alloc` and never frees it (no `gsl_multimin_fminimizer_free` anywhere in `lib/`): every solve leaks it (LeakSanitizer: 11,608 bytes in 364 allocations over the suite) | `cost_minimizer_gsl/solve_frees_its_memory` (200 solves, glibc heap growth from `mallinfo`). Failed first: the heap grew by 225,296 bytes (about 1.1 kB a solve); now under 2000. The ASan build checks it through LeakSanitizer | FT0, the sanitizer run (2026-12-06) | fixed (F0 step 9: the minimizer and the step-size vector are held by `unique_ptr`s with the GSL free functions, so they are freed however `solve()` ends; the last line called `gsl_multimin_fminimizer_name` where `_free` was meant. Siblings: `NLLSSolverGSL` and `NLLSSolverGSLSM` free theirs) | `e9111604` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 8 | Test bug: `state_mapping_at_indexes_test.cc:57-58` (`flags`) assigns 10 values to an `Array<bool, 1>` of size 5: a heap buffer overflow in Blitz's list initializer; in normal builds it writes past the array silently, so the test runs on what it overwrote | `state_mapping_at_indexes/flags`, now 10 flags and the 5 indexes they give. Failed first: valgrind on the old test, 5 "Invalid write of size 1" (Blitz's list initializer); now 0 errors | FT0, the sanitizer run (2026-12-06) | fixed (F0 step 9: the flags array has the 10 elements given it; the test checks all 5 retrieved values, it checked 2) | `b69d156d` | n/a |
| 9 | Test bug: `twostream_interface_test.cc` (`twostream_l_master`) makes `lambertian_kernel_flag` with 4 elements and sets only element 0 (line 206); the other three are read uninitialized (UBSan: "load of value 190, which is not a valid value for type 'bool'", reached from line 240) | `twostream_interface/twostream_l_master`. Not seen failing here: the failure is FT0's UBSan report (no sanitizer build was used in this batch; valgrind doesn't report a load of an uninitialized bool that is copied, before and after) | FT0, the sanitizer run (2026-12-06) | fixed (F0 step 9: the whole `lambertian_kernel_flag` array is set to false before use) | `5b97eca5` | n/a |
| 10 | The long and really long cases of `lsi_rt` fail against their expected values the first time they are run (2026-12-06): `err_est` 2.4e-6 against a tolerance of 1e-7 (`lsi_rt_test.cc:42`); `stokes` and `stokes_and_jacobian` 1.7e-8 against 1e-8 (lines 120, 158). Never run before (skipped unless `L2_FP_LONG_CHECK`/`L2_FP_REALLY_LONG_CHECK`), so the expected values may be stale rather than the code wrong: to be told apart (FT2/F0 step 9) | `L2_FP_REALLY_LONG_CHECK=1`: `lsi_rt/err_est` failed first with 2.37e-6 (tolerance 1e-7), `stokes` and `stokes_and_jacobian` 1.73e-8 (1e-8); `expected/lsi_rt/lsi_expected` changed by at most 2.4e-6 (1.0e-5 relative), `expected/lsi_rt/stokes` by 1.7e-8 (9.4e-6 relative) | FT0, the first long run | fixed (F0 step 9: the expected file regenerated, its values only predated `48356a2d`; no code change) | `58e24942` | candidate (`maintain_1.12` has the same SSA limit and the same four expected files; its long cases presumably fail the same way, not run there) |
| 11 | The long cases of `connor_cost_function` (`all_pixels`, `serialization`) fail: residual off by 1.2e14 against a tolerance of 1e12 (about 1e-4 relative; `connor_cost_function_test.cc:44`), jacobian 2.6e21 against 1e20 (line 48). Same question as 10 | `L2_FP_LONG_CHECK=1`: `connor_cost_function/all_pixels` failed first with 1.24e14 (residual, tolerance 1e12) and 2.56e21 (jacobian, 1e20); `expected/connor_cost_function/all_pixels` changed by at most 8.8e-5 of the largest residual, 4.1e-6 of the largest Jacobian element, Se unchanged | FT0, the first long run | fixed (F0 step 9: the expected file regenerated, its values only predated `48356a2d`; no code change) | `58e24942` | candidate (`maintain_1.12` has the same SSA limit and the same four expected files; its long cases presumably fail the same way, not run there) |
| 12 | The long case `standard_forward_model/radiance_and_jacobian` fails: jacobian off by 0.062 against 1e-5 (`standard_forward_model_test.cc:146`). Same question as 10 | `L2_FP_LONG_CHECK=1`: `standard_forward_model/radiance_and_jacobian` failed first with 0.0616 (jacobian, tolerance 1e-5); `expected/standard_forward_model/radiance_and_jacobian` changed by at most 2.2e-5 of the largest radiance, 4.4e-5 of the largest Jacobian element | FT0, the first long run | fixed (F0 step 9: the expected file regenerated, its values only predated `48356a2d`; no code change) | `58e24942` | candidate (`maintain_1.12` has the same SSA limit and the same four expected files; its long cases presumably fail the same way, not run there) |
| 13 | Test robustness: `expandvars_test/basic` builds a `std::string` from `getenv("abs_top_srcdir")`, so without that variable it fails with "basic_string: construction from null is not valid" instead of skipping by name (it passes under ctest, which sets it) | `expandvars_test/basic` (rewritten). It could not fail under `test_all` as run today: the global fixture sets `abs_top_srcdir` before any case (`global_fixture_default.cc.in`, overwrite 1). Failed first with the variable unset in the process (a temporary case running the old body after `unsetenv`): "std::logic_error: basic_string: construction from null is not valid"; the new case passes after the same `unsetenv` | FT0, the files-written run | fixed (F0 step 9a: the case sets and expands its own two variables, checks `~` against `HOME` only when there is one, and checks a command substitution's first word, where it printed three results without checking them) | 015a3487 (F0 step 9a) | not applicable (test) |
| 14 | **NOT A BUG (closed 2026-12-07; the row was wrong).** The `if (false) {` at line 12 closes at line 31 and holds only the prints that regenerate the expected values; lines 33 to 68 run 19 `BOOST_CHECK_CLOSE` calls, and the per-case junit of 2026-12-06 records `assertions="19"`. Read by a sonnet sub-agent and by the lead. Original text: A test that can't fail: `error_analysis/basic` (`error_analysis_test.cc:12`) wraps its whole body in `if (false) {`, so it only builds the fixture (5 s) and checks nothing. Last change 2022-01-26 ("Relax some unit test tolerance ...") | read the test | FT0, reading the long run's logs | **closed, not a bug** (2026-12-07) | | not applicable (test) |
| 15 | Test support: `BOOST_CHECK_MATRIX_CLOSE_TOL` (`lib/Support/unit_test_support.h:25`; 942 uses in the C++ tests, the `ARRAYAD` forms included) is `BOOST_CHECK_LT(max(abs(A - (B))), tol)`. It passes when an array holds NaN (Blitz's `max` skips them; all NaN gives `-DBL_MAX`), when both arrays are empty, and, in a build without `BZ_DEBUG`, when the shapes differ (3 against 5 and 5 against 3 both pass; 3 against empty is a segmentation fault). The Debug build aborts on a shape mismatch, so only NaN and empty arrays pass there. Which of the 942 sites compare empty or NaN arrays is not known yet (geocal: 5 of 232, three of them Jacobian tests) | `script/bug_hunt/matrix_close_probe.cc` | Plan review, 2026-12-07 (geocal's TS1) | **fixed** (2026-12-07): a checking function, `matrix_close` taken from geocal (C++14 here), and `jacobian_close` for the `ARRAYAD` forms (two Jacobians with no columns of the same shape are equal); self-test `unit_test_support/matrix_close_detects_errors`. No site newly failed: 214 of 214 suites pass in the default run, and with `L2_FP_REALLY_LONG_CHECK` the same three suites fail on the same lines as before (bugs 10 to 12). The multiview build is not rerun yet (FT8) | `b3eff2b6`
| 16 | `ArrayAd.__getitem__` (`lib/Support/array_ad.i:112-125`) checks only the upper bound for rank 1 and nothing for rank 2 and up: `a[-1]` and `a2[5, 5]` on a 2x2 read outside the array and return what is there. `__setitem__` hands its index to `write` unchecked (read, not run: it would write outside the array) | `swig_array_test.py::test_array_ad_index_out_of_range_raises` (subprocess; ranks 1 to 4, each index negative and too large, `read`, `write` and `[]`; failed first: aborted on Blitz's range check); replaces `test_array_ad_negative_index_aborts_bug_16` | Plan review, 2026-12-07 | fixed (F0 step 9, by DR27: `read` and `write` (the `%extend` functions of `array_ad.i`, which `__getitem__` and `__setitem__` call) check each index and the number of indexes, raising `IndexError`; the C++ `operator()` unchanged. A negative index is refused, not counted from the end (question). `ArrayAdWithUnit` goes through `ArrayAd`'s `__getitem__`; `ArrayWithUnit` indexes its numpy value, so it was right. F5 step 5a writes it again for nanobind) | `51cb6e7a` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 17 | `ArrayAd(value, jacobian)` (`array_ad.h:88`) doesn't check that the jacobian's leading shape is the value's: 3 values with a 5x2 jacobian are accepted | `array_ad/jacobian_shape_checked` (C++; failed first: no exception for a 4x2 jacobian of 3 values and the two rank 2 cases) and `swig_array_test.py::test_array_ad_jacobian_of_the_wrong_shape_is_rejected` (was a strict xfail; failed first: DID NOT RAISE); both check that an empty jacobian is taken | Plan review, 2026-12-07 | fixed (F0 step 9: the constructor from a value and a jacobian throws when the jacobian's first extents aren't the value's, unless it has no variables) | `217c9367`, `943e5efa` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 18 | Python `SpectralRange.copy()` (`spectral_range.i:44-45`) rebuilds from the data and units only, so the copy has no uncertainty (shape `(2,)` becomes `(0,)`); `SpectralDomain.copy()` (`spectral_domain.i:65-66`) loses `sample_index` the same way (read, and run by the reviewer) | `spectral_domain_test.py::test_spectral_range_and_domain_copy` (failed first: the copy's uncertainty `[]`; the domain's sample index `[]` too) | Plan review, 2026-12-07 | fixed (F0 step 9, with 32: `copy()` of `SpectralRange`, `SpectralDomain`, `Spectrum` and `NamedSpectrum` is a `%extend` that calls the C++ `clone()`; the deep copy rule is FD7 (DR26)) | `9ea7c77c` | candidate; **ported** 2026-12-25, `f951001b` |
| 19 | `SpectralRange(data, units, uncertainty)` (`spectral_range.h:44-53`) accepts an uncertainty of another size | `spectral_range/uncertainty_size_checked` (C++; failed first: no exception from either constructor or the setter) and `spectral_domain_test.py::test_spectral_range_uncertainty_size` (failed first: DID NOT RAISE); both check that no uncertainty takes any size | Plan review, 2026-12-07 | fixed (F0 step 9: the two constructors with an uncertainty and the setter `data_ad` throw when the uncertainty is neither empty nor as long as the data) | `e52abafe` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 20 | `python/refractor/framework/factory/creator/mapping.py:57,65,73,81` call `rf.StateMappingInerpolate*`; the classes are `StateMappingInterpolate*` (`state_mapping_interpolate.i:40-43`), so the four interpolating mapping creators raise `AttributeError` when used. No test, no user found | `factory_creator_mapping_test.py::test_interpolate_mappings` (each of the four builds its `StateMappingInterpolate*`; failed first with the `AttributeError`) | Plan review, 2026-12-07 | fixed (F0 step 9: the four names corrected, and their docstrings, which said "Gaussian") | `1e140a06` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 21 | Component `clone()` gives a wrong copy. Five classes pass the retrieval-view coefficients to a constructor that applies `retrieval_state` to them again (`temperature_level.cc:83`, `aerosol_extinction_level.cc:25`, `pcloud_direct.cc:38`, `scale_cloud_direct.cc:34`, `surface_temperature_direct.cc:38`): right only for the linear mapping. `AtmosphereStandard::clone` (`atmosphere_standard.cc:517-548`) drops the surface temperature, dereferences `rh` unchecked, and gives every child its own clone of the pressure the original shares. `StateMappingGaussian::clone` drops `min_desired` (`state_mapping_gaussian.h:30`). Read, not run (`TemperatureLevel` traced through `init`). No production caller of a component `clone()` was found (tests only) | None yet | Plan review, 2026-12-07 (two reviewers, independently) | closed 2026-12-25, code deleted; **the maintainer decided on 2026-12-07 to remove `clone()`** (plan §0, DR1), so this row closes as "code deleted" at F1 step 2b and the defects are not fixed first. **Closed 2026-12-25, code deleted (`ff144c14`)** | | no (the maintainer, 2026-12-25); a known problem in `RELEASE_NOTES_1.12.md` |
| 22 | `ForwardModelSpectralGrid` is a SWIG director (`forward_model_spectral_grid.i:22`) but its grid functions are not virtual (`forward_model_spectral_grid.h:44-70`). The python subclass `OSSForwardModelSpectralGrid` (`director/oss_forward_model_spectral_grid.py:16`, reached by refractor-muses' tropomi through `rf.director.OSSForwardModel`) overrides `high_resolution_grid`, which C++ callers of the base (`fluorescence_effect.cc:77`, `ObservationLevel1b`) never see. Read, not run | `forward_model_spectral_grid_test.py` (DR12: a Python subclass's `low_resolution_grid` seen by the C++ `high_resolution_grid`, its `high_resolution_interpolated_grid` by `interpolate_spectrum`; failed first: the Python override never called) and the `ForwardModelSpectralGrid` scenario of `swig_director_test.py` (was a strict xfail; its run called `setup_grid()`, which replaces the grid, and the grid had no parts: fixed) | Plan review, 2026-12-07 | fixed (F0 step 9, DR12: the five grid functions and `number_spectrometer` are virtual, in the header and the `.i`; `script/director_virtual_check.py` lists every director's `.i` function that its header doesn't make virtual: the rest are `init` functions, accessors and `apply_raman_effect`, which refractor-muses calls and doesn't override) | `f9cb835c` | candidate; **left out** (the maintainer, 2026-12-25) |
| 23 | The `LidortRt` creator can't build its object: `python/refractor/framework/factory/creator/rt.py:161` passes `lidort_pars.maxmoments_input`, which is a method (`lidort_interface_types.i:127`), where an integer is wanted, so `rf.LidortRt(...)` raises `TypeError`. Run by a sub-agent (`process_config` on `test/unit/config/lambertian_example_config.py`, Debug environment); the two lines read by the lead | None (no test builds a `LidortRt` through the creator) | The sitting's look at `create_solar_tables.py`, 2026-12-07 | **fixed** (2026-12-07): `lidort_pars.maxmoments_input()`, and its sibling on the line above, the low stream's moments `min(2n, 3)` where the Lua it was ported from has `max` (latent: the examples use the dedicated two-stream). Test `factory_creator_test.py::test_example_config_builds` (each example) and `test_lsi_rt_creator_moments`. The generator scripts then run: see the 2026-12-07 "fixture check" entry | `4c8e9223` | not in the T28 list; its missing `()` **ported** 2026-12-25 in a commit of its own, `a39cd1da` (the example configurations and the creator tests need it); the low stream's moments left as they were |
| 24 | `SolarAbsorptionGfitFile`'s test would not pass with its path fixed (bug 4 is the path and the `stop`): against `expected/solar_absorption_gfit_file/absorption` the largest relative difference is 1.0e-3, and the test's tolerance is 1e-4. Run by a sub-agent through the Python wrapper, not through the test; stale expected values or a changed line list, not known which | `solar_absorption_gfit_file/absorption_real_path` at 1e-10 (failed first: 9.9e-4 at point 27); `script/bug_hunt/solar_absorption_gfit_shift_probe.py` | The same, 2026-12-07 | fixed (F0 step 9: `solar_pts` is given the point one grid step below the first wavenumber, so its 1-based points match the interpolation grid; the expected file kept) | `a1aa9e44` | candidate; **ported** 2026-12-25, `f951001b` |
| 25 | Reverse division fails from Python: `2.0 / rf.Unit(...)` and `1.0 / rf.AutoDerivativeDouble(...)` raise `TypeError`. The `.i` files define the Python 2 names `__div__` and `__rdiv__` (`unit.i:46,51`, `auto_derivative.i:76,78,85`, `double_with_unit.i:39`, `scalar_with_unit.i:39`) and `__truediv__`, but no `__rtruediv__` anywhere. Run by a sub-agent in the Debug environment; not repeated by the lead | `unit_test.py::test_number_divided_by_unit`, `auto_derivative_test.py::test_number_divided_by_auto_derivative` (failed first: `TypeError: unsupported operand type(s) for /: float and Unit` / `AutoDerivativeDouble`) | The sitting's check of DR6, 2026-12-07 | fixed (F0 step 9, by DR31: `__rtruediv__` beside `__rdiv__` in `unit.i` and `auto_derivative.i`, the two `.i` files that have one; `DoubleWithUnit` and `ScalarWithUnit` have no number-over-value operator in C++ either. The Python 2 names stay for F1 step 2b) | `419af90c` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 26 | `python/refractor/framework/factory/creator/atmosphere.py:244` calls `rf.array_ad.np_to_array_ad(...)`; there is no `rf.array_ad` (the function is `rf.np_to_array_ad`), so the `alt_grid` closure of `AtmosphereDictCreator` raises `AttributeError` if reached. Nothing calls the closure or uses the creator. Read and run (`hasattr`) by a sub-agent | `factory_creator_atmosphere_test.py::test_atmosphere_dict_creator_alt_grid` (failed first with the `AttributeError`) and `::test_atmosphere_dict_creator_alt_grid_per_sensor` (a sibling in the same closure: the grid was cached once for whichever sensor asked first; failed first, sensor 0's grid for sensor 1, 5e-8 relative) | The same, 2026-12-07 | fixed (F0 step 9: the call is `rf.np_to_array_ad`, and the grid is cached per sensor; it moves to the `ArrayAd` factory with DR31 at F5) | `8c123e08` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 27 | The unit label of what an RT returns is wrong for thermal and for Chapman: `RadiativeTransferFixedStokesCoefficient::reflectance` always labels its result `sr^-1` (`.cc:69`), also with thermal emission on, where the blackbody input is in W/m²/sr/cm⁻¹ (`planck.cc:13`, `atmosphere_standard.cc:468-497`); `ChapmanBoaRT::reflectance` returns a transmittance labelled `sr^-1` (`chapman_boa_rt.cc:149,166`). Read by an opus sub-agent, not run, not read by the lead | `script/bug_hunt/thermal_rt_units_probe.py`; strict xfail in `thermal_rt_test.py` | The sitting's check of DR11 and Q38, 2026-12-07 | **fixed** in FD4, 2026-12-29 (`76316677`): the label follows what was calculated; mixed solar and thermal is documented, not refused (was: open; **left in F0 step 9 for FD4** (2026-12-10): the label fix needs the source switches of every RT (`LidortRt`, `TwostreamRt`, `FirstOrderRt`, `PCARt`, the `LRadRt`/`LsiRt` wrappers) and the two parts Q38 left open: the mixed solar and thermal case (refused or documented, the maintainer's) and `ChapmanBoaRT`: labelled a transmittance (dimensionless) its result is refused by `SolarModel::apply_solar_model`, which accepts only sr^-1, so the Lua Chapman configuration would need the solar model to take a transmittance too. Questions in the batch 4a log entry) | | no (the maintainer, 2026-12-25) |
| 28 | Two creators set an attribute on a C++ object that has none, so the assignment stays in the Python proxy and C++ never sees it: `creator/forward_model.py:500` (`spectral_grid` on an `OssForwardModel`) and `creator/cloud.py:92`. Read by the same sub-agent; not run | None | The same, 2026-12-07 | open (the creators are kept, DR7; setting an attribute on a SWIG object works today, so this breaks at F5: fixed there, with the creator's test) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 29 | `RamanSiorisEffect` recomputes `temperature_layers_` only when the pressure notifies (`raman_sioris.cc:322-332`) and never observes the temperature. With the pressure attached before the temperature (the Lua order) the layer temperatures lag one update; with the pressure not attached they are never refreshed. Read by an opus sub-agent, not run; refractor-muses' default `MusesRaman` uses `ray_info.tbar()` and is not affected | `script/bug_hunt/raman_sioris_temperature_probe.py`; strict xfail in `raman_sioris_test.py` | The sitting's check of DR24, 2026-12-07 | **confirmed** (probe, 2026-12-07, rerun by the lead; Rayleigh-only atmosphere, 20 K added through "Temperature Offset"): pressure attached before the temperature, the effect lags exactly one update (5.24e-3 off at 752 nm, right after a second identical update); pressure not attached, never refreshed; pressure attached after the temperature, right at once. Lines: `raman_sioris.cc:227,230,322-332`, `raman_sioris.h:60,79`. **Fixed 2026-12-25** (the maintainer, with the 1.12 port): `apply_effect` calculates the layer temperatures itself. The missing dependency on the temperature stays for DR24 (FD3) | `a8901ce0` | yes: `58cd57cf` (2026-12-25) |
| 30 | A missing dependency edge, latent: `TemperatureLevel`'s cache depends on the pressure grid (`temperature_level.cc:42`) but is invalidated only by its own state update (`temperature_imp_base.h:48`). Harmless while the temperature is attached whenever the pressure is. Read by the same sub-agent, not run | `pressure_changed_alone` in `temperature_level`, `absorber_vmr_level`, `aerosol_shape_gaussian` | The same, 2026-12-07 | **fixed** in FD3, 2026-12-29 (was: open (FD3, with a test that changes one input and checks a value downstream: no test does that today)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 31 | A derivative may be dropped in two spectrum effects: `raman_sioris.cc:293` and `instrument_doppler.cc:75` work on a by-value `ArrayAd` copy of the spectrum (which shares storage) and call `resize_number_variable` on it; when the incoming spectrum or grid has no Jacobian this allocates a new Jacobian in the local copy only, so the values reach `Spec` and the derivative computed there doesn't. Read by an opus sub-agent, not run, not read by the lead | `raman_sioris_test.py::test_raman_jacobian_without_input_jacobian` (against a finite difference) and `instrument_doppler_test.py::test_doppler_jacobian_without_input_jacobian` (against the known linear derivative), strict xfails until now (failed first: no Jacobian, shape (0, 0)); the C++ suites that apply the Doppler effect (`instrument_doppler`, `standard_forward_model`, `fd_forward_model`, ...) and their snapshots unchanged | The sitting's check of DR26, 2026-12-07 | fixed (F0 step 9: `RamanSiorisEffect` works on a reference to the spectrum's own data; `InstrumentDoppler` builds a new `SpectralDomain` from the shifted values, keeping the sample index, instead of changing the old one through the `const` `data_ad()`) | `a4992447` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 32 | More copies from Python that lose data or aren't copies (siblings of bug 18): `Spectrum.copy()` and `NamedSpectrum.copy()` lose the uncertainty (`spectrum.i:41`, `named_spectrum.i:58`), `SpectralDomain.copy()` loses `sample_index`; `copy.copy(AutoDerivativeDouble)` returns a proxy of the same C++ object and `copy.deepcopy` raises `TypeError`. Run by the same sub-agent (Debug environment). Also: `script/bug_hunt/value_type_probe.py` aborts the interpreter in a Debug build (`a[-1]` trips `BZ_DEBUG`), its recorded results are the Release build's | `spectral_domain_test.py::test_spectrum_and_named_spectrum_copy` (failed first: the copy's uncertainty `[]`) | The same, 2026-12-07 | partly fixed (F0 step 9, with 18: the `copy()` of the four spectral types keeps the uncertainty and the sample index. Left, by the ruling: `copy.copy` and `copy.deepcopy` of `AutoDerivativeDouble` go with DR31's pickling at F5 step 5a. The `value_type_probe.py` note (Release results) unchanged) | `9ea7c77c` | candidate; **ported** 2026-12-25, `f951001b` |
| 33 | `None` for a pointer argument crashes the interpreter: SWIG accepts `None` for every `shared_ptr` or reference, and C++ dereferences it. `rf.AbsorberVmrLevel(None, ...)` aborts on the assertion `px != 0` (exit 134); `rf.StateVector().add_observer(None)` is a segmentation fault (exit 139). Run by an opus sub-agent on the Debug build; the probes are in the session's scratchpad and belong in `script/bug_hunt/` | None; FT7: 20 subprocess tests in `python/test/none_argument_test.py` (the two named cases, nine more that crash at once, five constructors that accept `None` and crash at first use) | The sitting's check of DR32, 2026-12-07 | open (F5 step 5: `None` accepted only where C++ accepts null, which is this fix; geocal's §10 adds `None` inside a list argument, to check in the shared caster) | | no (the maintainer, 2026-12-25) |
| 34 | `python/refractor/framework/director/spectrum_effect_none.py:17` defines `name()` where `SpectrumEffect` binds `_v_name`: `SpectrumEffectNone().name` is a bound method, not a string, and the C++ `name()` ends in `RecursionError`. Run by the same sub-agent. The general case: a Python override written under the property's name is never called (loud for a pure virtual, silent for a defaulted one such as `PressureImpBase.type_preference`) | `spectral_fit_sample_grid_test.py::test_spectrum_effect_none_name` (moved from `swig_director_test.py`, where it was a strict xfail; failed first: `.name` a bound method). The general case stays a strict xfail, `downstream_contract_test.py::test_state_mapping_plain_name_override_is_called`, for DR33's check | The sitting's check of DR33, 2026-12-07 | fixed (F0 step 9: renamed to `_v_name`. A scan of every class of the package that derives from a SWIG class, for a method under the name of a property the base binds to `_v_<name>`, finds one more, `OSSForwardModel.spectral_grid` over `StandardForwardModel._v_spectral_grid`: not a dispatch bug (the C++ `spectral_grid()` is not virtual), left for DR33 and bug 22, a question in the step 9 batch 1 entry) | `9469e4d6` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 35 | Tests that check nothing (the real instances, found while bug 14 was shown false): `fp_logger_test.cc:8` (`basic`: its whole body is `if(false) {`); `absco_aer_test.cc:143` (`read_o2`: computes a value and prints it only under `if(false)`); `absco_aer_test.cc:161` (`full_wn_range`: an immediate `return`). By a scan for cases with no check outside an `if(false)` block (a sonnet sub-agent); the `serialization` cases of the three driver tests were flagged too and probably check through helpers: not examined | `fp_logger_test.cc` `basic` (output captured and checked), `absco_aer_test.cc` `read_o2` and `full_wn_range` (each with `Origin: plan FT4, bug 35`); the three driver tests' `serialization` cases check through `run_test` | The sitting's check of triage D8, 2026-12-07 | fixed (FT4 part 2, 2026-12-08: the three cases check values; the row was not updated then (F0 step 9a's triage)) | `6f24c7fa` | not applicable |
| 36 | `AlbedoFromSignalLevel` (`factory/creator/ground.py`) took the solar distance to be in meters (`884f336a`, 2022-07-27, six months after the fixtures were made) and divided by 1 AU; `SolarDistanceFromL1b` gives AU, so the albedo initial guess of every example configuration came out as about 5e-24 instead of 0.11 (the ratio is 1 AU² in m²). Found by regenerating the fixtures | `factory_creator_test.py::test_albedo_from_signal_level_solar_distance_units`, `test_example_config_albedo_initial_guess` | F0 step 6a (the fixture check, brought forward), 2026-12-07 | **fixed** (2026-12-07): the distance is converted through its units (to meters, then AU), so either source gives the same albedo | `4c8e9223` | yes: `c7bcddee` (2026-12-25) |
| 37 | The configuration fixture of a configuration with a spectrum effect on some channels only can't be loaded by C++: `SpectrumEffectList` (`creator/forward_model.py:168`, `71462300`, 2025-02) fills the empty channels with the Python `SpectrumEffectNone`, which is serialized as a SWIG director holding a pickle (`SwigDirector_SpectrumEffectImpBase`); `test_all` then fails `fluorescence_effect` (3 cases) with `unregistered class`. The committed fixture (2022) holds a null pointer there, which `StandardForwardModel` skips (`standard_forward_model.cc:103`). The placeholder exists because `None` can't be passed: `vector_spectrum_effect().push_back(None)` is a segmentation fault (exit 139; a sibling of bug 33) | regenerate the fluorescence fixture and run `unit/fluorescence_effect` (2026-12-07 entry) | F0 step 6a, 2026-12-07 | open (the binding, F5 step 5, DR32); **the fixture half done 2026-12-18**: the writer's `SpectrumEffectListWithNull` leaves the empty channels null, the fluorescence fixture regenerated and `unit/fluorescence_effect` passes on it; **ruled 2026-12-08**: `None` made to work in the binding at F5 (DR32); until then the fluorescence fixture script writes null pointers, as the committed fixture holds | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 38 | `ConnorSolver` left `gamma` and `gamma_last_step_` uninitialized until `solve()`, so a solver serialized before it ran (the configuration fixtures) wrote whatever was in memory (denormals in both the committed and the regenerated fixtures) | `connor_solver/gamma_before_solve` | F0 step 6a, 2026-12-07 | **fixed** (2026-12-07): initialized in the constructor | `4c8e9223` | yes: `c7bcddee` (2026-12-25) |
| 39 | **Stale optical depth across sensors**: `AtmosphereStandard::optical_depth_wrt_rt` (`atmosphere_standard.cc:430-436`) returns a `total_od_cache` hit without `fill_cache`, the only place that notices a change of `spec_index` (`:355-358`); `column_optical_depth` (`:442-461`) is keyed on the wavenumber alone. Asked for sensor 1 right after sensor 0 at the same wavenumber, the total optical depth is sensor 0's bit for bit (the SSA and phase function, which call `fill_cache`, are right), the column optical depth stays sensor 0's for every later sensor, and `LidortRt`'s Stokes and Jacobian are off by 4e-8 relative in the lambertian fixture, where sensors differ at one wavenumber only through gravity at each band's latitude. Reached only with `can_cache_channel` (a `StateVector` attached) and the same wavenumber, as an exact double, for two sensors one after the other: the fixture's bands don't overlap; whether refractor-muses or `LsiRt` (`lsi_rt.cc:399-401` calls `column_optical_depth`) can meet it is unchecked | `atmosphere_standard/caches_follow_the_sensor` (sensors 0, 1, 1, 0, 2, 0 at 13000 cm^-1; failed first: sensor 1 got sensor 0's total optical depth, off by 3.1e-9 (5.5e-9 in its Jacobian), and column O2 optical depth, off by 4.7e-8 relative; also checks `AtmosphereLegacy`); the two strict xfails of `atmosphere_standard_test.py` now pass | The review's §5, confirmed by reading at the DR15 check; probe F0 step 8b, 2026-12-07 (rerun by the lead) | fixed (F0 step 9: `optical_depth_wrt_rt` and `column_optical_depth` empty the caches when the sensor changes, as `fill_cache` did; sibling: `AtmosphereLegacy::column_optical_depth` with a cache set) | `a4aa11a9` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 40 | `ValueFromLevel1b.create` (`factory/creator/l1b.py:80`) returns `param.ParamError(...)` for a missing field instead of raising it, so the error object becomes the value | `factory_creator_l1b_test.py::test_value_from_level1b_missing_field` (failed first: DID NOT RAISE) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: raised. No other `return ...Error(` in the package (grep)) | `a94a2147` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 41 | `AbscoCreator.create` (`creator/absorber.py:227`): the typo `check_filenmae = absco_filename` after a glob that matches one file, so the existence check uses the pattern and a matching glob raises "HDF ABSCO filename does not exist" | `factory_creator_absorber_test.py::test_abscocreator_filename_glob` (now also checks the file read is the one matched; failed first: "HDF ABSCO filename does not exist" for the matched file) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the variable name corrected. Siblings: ruff F841 (assigned, never used) over the package finds the variables of bugs 46 and 47 and two harmless ones (`creator/forward_model.py:409`, `creator/muses.py:160`)) | `59df6123` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 42 | `AbscoCreator.absco_object` (the base) takes `(filename, table_scale)` but `create()` passes `cache_size` and `interp_method`, so the intended `NotImplementedError` is a `TypeError` | `factory_creator_absorber_test.py::test_absco_creator_base_is_abstract` (now both calls, with and without a table scale per channel; failed first with the `TypeError` on `cache_size`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the base takes the arguments of its two subclasses) | `ca1f2c5a` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 43 | `BrdfIndexes.weight_indexes` (`creator/ground.py:284`) is a classmethod `(cls, brdf_type)` whose body uses `self`: any call is a `NameError` | `factory_creator_ground_test.py::test_brdf_indexes_weight_indexes` (now the two indexes of each BRDF type, and the error for an unknown one; failed first with the `NameError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the classmethod makes a `BrdfIndexes` of the type and returns its two indexes. Siblings: ruff F821 (undefined name) over the package finds bugs 48 and 51 and three outside this batch (the batch 1 entry)) | `39958685` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 44 | `GroundPiecewise.retrieved_indexes` (`creator/ground.py`): for windows not in sample_index units, the window bounds are already floats after the first `convert_wave(...).value` and `.convert_wave` is called on them again: `AttributeError` | `factory_creator_ground_test.py::test_ground_piecewise_wavelength_windows` (now windows in microns and in wavenumbers, with the expected grid points; failed first with the `AttributeError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the window bounds are converted once, by the common conversion below the branch) | `0b9c93b4` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 45 | `GroundPiecewise.retrieved_indexes`: the "grid insufficient" `ParamError` fires only when both bisect indexes are 0, so a grid wholly below or above a window silently gives wrong indexes | `factory_creator_ground_test.py::test_ground_piecewise_grid_too_short` (now a grid wholly below and one wholly above the windows; failed first: DID NOT RAISE for the one below, a `ValueError` from an empty index list for the one above) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the check also catches a grid wholly below or above a window; the old condition (only the first point in the window) is kept, so no configuration that was refused is accepted now) | `9246666b` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 46 | `EmpiricalOrthogonalFunction.create` (`creator/instrument.py`): the `scale_uncertainty=False` branch never returns its object, so the result is `None` | `factory_creator_instrument_test.py::test_empirical_orthogonal_function` (now the sensor's scale, the order and the group; failed first: `None`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the branch returns its object) | `ef612e9d` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 47 | `RadianceScaling.create` (`creator/instrument.py:315`) calls `self.desc_band_name()`, which it doesn't declare as a parameter: every call is an `AttributeError` | `factory_creator_instrument_test.py::test_radiance_scaling` (now the sensor's coefficients and band name; failed first with the `AttributeError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the unused line deleted (the band name comes from `channel_name`)) | `4b213a32` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 48 | `FluorescenceEffect.create` (`creator/forward_model.py`) raises `ParamError`, which that module doesn't import: a channel index past `num_channels` is a `NameError` | `factory_creator_forward_model_test.py::test_fluorescence_effect_channel_out_of_range` (now the message too; failed first with the `NameError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: `param.ParamError`. Siblings: ruff F821 over the package (bug 43's row)) | `f6aa218e` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 49 | `GroundWithCloudHandling.create` (`creator/cloud.py:31`) passes the albedo float where C++ takes `(Ground_clear, Ground_cloud, bool)`: `TypeError`; `AtmosphereWithCloudHandling` fails through it | `factory_creator_cloud_test.py::test_ground_with_cloud_handling` (now the clear surface parameters without the cloud, the cloud albedo with it, in each channel, and no state vector element for the cloud) and `::test_atmosphere_with_cloud_handling` (each failed first with the `TypeError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the creator makes the cloud ground the C++ takes since `bc9a5d8b` (2023): a Lambertian surface of the fixed albedo in each channel, not retrieved, as `serialize_omi_forward_model.py` does; it takes `num_channels`, `band_reference` and `desc_band_name`, which the example configurations have in their common store) | `1d7a0f5c` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 50 | `OssForwardModel.ground_flags` (`creator/forward_model.py`): `emiss_flags`, `refl_flags` set only when the ground is retrieved, returned always: `UnboundLocalError` for a fixed ground | `factory_creator_forward_model_test.py::test_oss_forward_model_creator_ground_flags_not_retrieved` (now the empty flags, and the flags of a retrieved ground; failed first with the `UnboundLocalError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the flags start empty. The other three flag functions of the creator set their value on every path) | `5605dd5c` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 51 | `Creator.register_parameter` (`creator/base.py:126`): the reserved-name message uses an undefined `attr_name`: `NameError` instead of `ParamError` | `factory_creator_base_test.py::test_register_reserved_parameter_name` (now the message names the parameter and the creator; failed first with the `NameError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: `param_name`. Siblings: ruff F821 over the package (bug 43's row)) | `67175e65` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 52 | `param.Array`/`ArrayWithUnit.check_type` (`factory/param.py:125`): `isinstance(value.dtype, self.dtype)` tests a dtype instance against a type, so a `dtype=` refuses every array | `factory_param_test.py::test_array_dtype` (now concrete and abstract types accepted, and arrays of another type still refused, for both; failed first: `ParamError` for a float64 array with `dtype=np.float64`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: `np.issubdtype` in both `check_type`s; nothing in framework or refractor-muses passes a `dtype` to them today) | `5a6fa244` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 53 | `ExtendedFormatter.convert_field` (`creator/util.py`) discards `super().convert_field`'s result: `!s`, `!r`, `!a` do nothing | `factory_creator_util_test.py::test_extended_formatter_standard_conversions` (now `!r`, `!s` with a format spec, `!a`, and an unknown conversion; failed first: `!r` did nothing) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the base's result is returned) | `d465b062` | candidate (the same code on `maintain_1.12`); **left out** (the maintainer, 2026-12-25) |
| 54 | The `OSSForwardModel` director (`director/oss_forward_model.py`): `spectral_domain`, `radiance`, `apply_spectrum_corrections` test `if not self.oss_spectral_grid` to say "setup_grid needs to be called", but the attribute exists only after `setup_grid`: `AttributeError` | `oss_forward_model_test.py::test_oss_director_needs_setup_grid` (now the three functions, and the attribute `None` before `setup_grid`; each failed first with the `AttributeError`) | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | fixed (F0 step 9: the constructor sets `oss_spectral_grid` to `None` and the three checks test `is None`. The other director classes set every attribute they read in their constructor. Not fixed here: the class defines `__init__` twice, so the first (no arguments) is dead code (ruff F811), a question in the batch 1 entry) | `aa550f50` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 55 | `ConfigurationCreator` (`executor/configuration_interface.py:115`) captures the solver with `ObjectCapture(IterativeSolver)`; the example configurations' `LegacyConnorSolver` makes a `ConnorSolver`, which isn't one, so `config.solver` is `None` and `run_rf_config.py` on an unmodified example stops with "Solver object was not defined in configuration" (run) | `executor_retrieval_test.py::test_example_configuration_solver_is_captured` (the strict xfail's marker taken off; now also checks it is a `ConnorSolverMAP` and the initial guess and a priori are reachable); new `executor_configuration_interface_test.py::test_configuration_creator_refuses_connor_solver` (the lambertian example with `LegacyConnorSolver` put back; failed first: "DID NOT RAISE TypeError") | FT5, 2026-12-07 (a sonnet sub-agent; spot-checked by the lead in the code) | **fixed** (F0 step 9a, ruling 1, (a) and (b)): the examples (`example_base_config.py`) use `ConnorSolverMAP` (the old parameters, plus `max_cost_function_calls` 10, an upper bound only: the Connor loop stops on its convergence check); `ConfigurationCreator` also captures a `ConnorSolver` and, if there is one, raises a `TypeError` naming `ConnorSolverMAP` after the configuration is processed (so the creator registry is left clean). `LegacyConnorSolver` itself still makes one, for the fixture writer and `factory_creator_retrieval_test.py`. **Fixtures keep Connor** (the maintainer, 2026-12-11): `serialize_config_fixtures.py` puts `LegacyConnorSolver` back with the old parameters (`ErrorAnalysis` and the C++ fixture tests, `connor_solver_test.py`, `none_argument_test.py` take a `ConnorSolver`); the committed `.bin.gz` are unchanged, and the writer (now given an output directory) writes byte for byte what it wrote before the change. Moving `ErrorAnalysis` and the fixtures to the MAP solver is left to **FD**. Release note | `ac3d9c90` | yes: `58cd57cf` (2026-12-25); the examples only, not the `TypeError` |
| 56 | `state_used` aborts ("Bad array slice: Range(-1,...)") on an unattached `GroundImpBase` or `ObservationSvImpBase`; `AbsorberVmrImpBase` has the guard (`ground_imp_base.h:24-31`, `observation_sv_imp_base.h:26-33`, `absorber_vmr_imp_base.h:30`). `state_used` is in F1 step 2b's deletion list (DR5) | subprocess `swig_smoke_test.py::test_state_used_unattached_crashes` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | **closed 2026-12-25, code deleted (`bc66e3f6`)** | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 57 | The protected `AerosolExtinctionImpBase::total_aod` is a `%python_attribute` (`aerosol_extinction_imp_base.i:57`); reading it on a non-director object aborts ("'self' is not a director") | subprocess `test_protected_attribute_total_aod_aborts` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5 (binding)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 58 | `PressureImpBaseCache` and six `vector_*` types (`vector_ils`, `vector_instrument_correction`, `vector_vector_instrument_correction`, `vector_state_mapping`, `vector_aerosol_extinction_imp_base`, `vector_generic_object_with_cloud_handling`) are in `refractor.framework_swig.<module>` but not exported to `refractor.framework` (each generated module's `__all__` lists only its class) | xfail `test_pressure_imp_base_cache_exported`, `test_every_template_of_the_i_files_is_exported` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5 (binding; DR34's `__all__`)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 59 | `MaxAPosteriori` attributes that use X abort before the first parameter update (`max_a_posteriori.h:94`): `parameter_a_priori_diff`, `cov_weighted_parameter_a_priori_diff`, `weighted_model_measure_diff_aug`, `a_posteriori_covariance`, `param_a_posteriori_uncertainty` | subprocess `swig_smoke_test.py::test_max_a_posteriori_attribute_before_update_raises` (renamed from `..._aborts`, 5 cases; asserts a `RuntimeError` naming the parameters and no crash; failed first: abort -6 on Blitz's `Range(2301,2300,1)` and `compute_ubound` assertions); C++ `max_a_posteriori_standard/before_parameters_set` (8 functions; failed first: SIGABRT) | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: an exception, not an abort: `MaxAPosteriori::assert_parameter_set()` throws when X isn't the a priori's size, called by every function that uses X (`parameter_a_priori_diff`, `cov_weighted_...`, `model_measure_diff_aug`, `weighted_model_measure_diff_aug`, `weighted_jacobian_aug`, `a_posteriori_covariance`, `averaging_kernel`, `param_a_posteriori_uncertainty`). The smoke table `CRASH_ATTRIBUTE` is now `UPDATE_FIRST_ATTRIBUTE` (still not read in the walk: after the first update they run the forward model)) | `6c0df53d` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 60 | `pickle.dumps(Time)` raises `AttributeError`: `__reduce__` calls `self.pgs()`, the attribute is `pgs_time` (`fp_time.i:249`; read by the lead) | `swig_smoke_test.py::test_pickle[Time]`, the strict xfail's marker taken off (failed first: `AttributeError: 'Time' object has no attribute 'pgs'`); the copy's `str()` (the date) is compared | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: `__reduce__` reads the property `pgs_time`; no other hand-written `__reduce__` in the `.i` files, and no `%pickle_init`) | `e7119844` | candidate (the same line on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 61 | `FdForwardModel` can't be serialized ("unregistered class"): `serialize()` is declared (`fd_forward_model.h:48`) but never defined or `FP_IMPLEMENT`ed | `swig_smoke_test.py::test_pickle[FdForwardModel]`, the strict xfail's marker taken off (failed first: `RuntimeError: unregistered class`); now compares the number of channels, the state and the spectral domain of the copy | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: `serialize()` defined (the `ForwardModel` base, the forward model, the state vector, the perturbation), a private default constructor, `FP_IMPLEMENT`. A scan for a class declaring `serialize` with no `FP_IMPLEMENT` found no other) | `24220045` | candidate (the same on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 62 | `SolarDopplerShiftDistanceVelocity` has no serialization, so `SolarAbsorptionAndContinuum` and `RamanSiorisEffect` built with it can't be pickled | `swig_smoke_test.py::test_pickle` of `SolarAbsorptionAndContinuum` and `RamanSiorisEffect`, the strict xfails' markers taken off (failed first: `RuntimeError: unregistered class`), and a new case `test_pickle[SolarDopplerShiftDistanceVelocity]` (its `.i` now has `%pickle_serialization`); each compares the copy's `str()`, which has the values | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: `serialize()` (the `SolarDopplerShift` base and the four members), a private default constructor, `FP_EXPORT_KEY`/`FP_IMPLEMENT`, `%pickle_serialization`. Siblings, not fixed here: bug 184) | `7bbb6d50` | candidate (the same on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 63 | `TemperatureImpBaseCache` pickle: "unregistered void cast ...<-GenericObject": it is not a `GenericObject` (`temperature_imp_base.h:10`) but its `.i` (`:55`) asks for pickling | `swig_smoke_test.py::test_pickle[TemperatureImpBaseCache]`, the strict xfail's marker taken off, and C++ `pressure/caches_written_as_generic_object` (both caches, xml and binary; `PressureImpBaseCache` isn't exported to Python, bug 58). Failed first: "unregistered void cast ...TemperatureImpBaseCache<-...GenericObject" (and `PressureImpBaseCache` in C++) | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: the claim that it isn't a `GenericObject` was wrong; it is one, through `CacheInvalidatedObserver`, but its `serialize()` names `CalculationCache` as the base, which has no `serialize()` of its own, so no cast to `GenericObject` was registered. `FP_GENERIC_BASE` added in both caches' `serialize()`; the archive is unchanged. The other caches (`AltitudeHydrostaticCache`, `AbsorberXSecCache`, `ChapmanBoaRTCache`) name `CacheInvalidatedObserver` and were right) | `220700a2` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 64 | `FmNLLSProblem` has `%pickle_serialization` (`fm_nlls_problem.i:23`) but is not a `GenericObject`: `TypeError` in `serialize_write_binary` | `swig_smoke_test.py::test_pickle[FmNLLSProblem]`, the strict xfail's marker taken off (failed first: `TypeError: Wrong number or type of arguments for overloaded function 'serialize_write_binary'`); now compares `parameter_size` and `residual_size` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: the C++ class is a `GenericObject` (through `NLLSProblem`); its `.i` declared it with no base, so SWIG didn't know. The `.i` now derives it from `NLLSProblem` (`%base_import(nlls_problem)`), with `%feature("notabstract")` because the `.i` doesn't list every function of the bases. **Python API:** `FmNLLSProblem` is now an `NLLSProblem` (release notes). Every other `%pickle_serialization` class pickles (the smoke test)) | `0ca0f534` | candidate (the same `.i` on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 65 | `%python_attribute_derived` makes no property: `AbsorberAbsco.number_layer`, `.number_spectrometer`, `.number_species` don't exist, only `_v_*` (`absorber_absco.i:47-49`; read by the lead); `AbsorberXSec` has them as plain methods | xfail `test_absorber_absco_derived_attributes` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 66 | The LIDORT/VLIDORT array setters don't check the shape: `bs_beam_szas(np.arange(2.0))` aborts in Debug and reads past the end in Release (`lidort_interface_types.h:1213`, the same in every array member and in `vlidort_interface_types.h`) | subprocess `test_setter_with_the_wrong_shape_aborts` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F1 phase end, 2026-12-27: every generated array setter checks the shape and throws, `fortran_array_shape.h`, through the generator's templates; test: `swig_array_test.py::test_setter_with_the_wrong_shape`, `::test_logical_setter_that_does_not_fit`) | `424a0430` | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 67 | `np.asarray(ArrayAd_double_1..3)` raises `AttributeError`: `__array__` uses `np.object`, removed from numpy (`array_ad.i:83,87,92`; read by the lead) | `swig_array_test.py::test_array_ad_as_numpy_object_array` (was a strict xfail; failed first: `AttributeError` on `np.object`) | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | fixed (F0 step 9: `object` for `np.object`) | `d8f0856e` | candidate; **ported** 2026-12-25, `8b45e025` |
| 68 | Use after free: a numpy array from a LIDORT/VLIDORT structure points to Fortran memory the structure's destructor frees (`lidort_interface_types.h:1204-1207`, `:1727` `neverDeleteData`): `VLidort_Linprof().ts_profilewf()` kept after `del o` segfaults on use | subprocess `test_array_returned_from_a_fortran_structure_outlives_it_and_crashes` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5 (the array casters keep the owner alive)) | | no (the maintainer, 2026-12-25) |
| 69 | Six vector types are unusable: `vector_Time`, `vector_level1b`, `vector_optical_properties_{lsi,pca,wrt_input,wrt_rt}` raise `TypeError` on `len()` and every method (`fp_time.i:263`, `level_1b_info.i:12`, `optical_properties_*.i:13-16`) | xfail, `swig_vector_test.py` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 70 | A Python list isn't converted to a vector of a value class (`ArrayAd` 1-4, `AutoDerivative`, `DoubleWithUnit`, `Spectrum`), so `vector_X([...])` and the `SpectralBound` and `AerosolPhaseFunctionPassThruHelper` constructors reject lists | xfail `test_from_list` and others | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 71 | Iterating a vector of a value class yields raw `SwigPyObject`s, not the proxies indexing gives | xfail `test_iteration` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 72 | `vector_SpectralDomain(2)[0].data` (and `vector_SpectralRange`) segfaults: the vectors hold `shared_ptr`, a sized one holds nulls, and indexing returns a proxy of null instead of `None` | subprocess `test_default_element_of_spectral_vectors_crashes` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 73 | `push_back`, `append`, `insert` and item assignment of a derived instance into a vector of `shared_ptr<Base>` abort on SWIG's `own` assert ("badly formed typemap"; a leak in Release); lists and C++ arguments work | subprocess `test_push_back_of_a_derived_instance_aborts` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 74 | A slice starting at or past the end returns the whole vector: `rf.vector_int([1,2,3])[5:]` is `[1,2,3]` | xfail `test_slice_starting_beyond_the_end_is_empty` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 75 | Erasing from a `vector_ArrayAd_*` changes arrays pushed earlier: `ArrayAd`'s copy constructor shares storage and its assignment writes into it (`array_ad.h:51-55,62-86`); after `del v[0]`, `els[0].value[0]` went from 0 to 1 (DR26's shallow copy) | xfail `test_erase_leaves_the_pushed_arrays_alone` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | **documented** in FD7, 2026-12-29 (`7272dd67`): copies of an `ArrayAd` share their data (DR26), with a test (was: open (FD (DR26) or F5)) | | no (the maintainer, 2026-12-25) |
| 76 | `vector_spectrum.push_back(Spectrum)` raises `TypeError`: the vector holds `Spectrum` by value and nothing can be added from Python (`spectrum.i`) | xfail `test_vector_spectrum_push_back` | FT3(d,g,h), 2026-12-07 (a sonnet sub-agent; the lead checked P5, P10, P12 in the code) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 77 | `Return1Point` and `LinearInterpolate2Point` register their void cast only to `InterpolatePoint`, not to `GenericObject` as `LinearInterpolate` does (`linear_interpolate.cc:17,26` against `:35`): writing either through a `shared_ptr<GenericObject>` throws "unregistered void cast" | `serialize_all/round_trip_interpolate_point`, now an ordinary case (failed first: both round trips threw "unregistered void cast"); the two entries lose their `known_round_trip_bug`, so `round_trip_support` and the golden archives include them (two new golden files) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: each also registers its cast to `GenericObject`, as `LinearInterpolate` does; `InterpolatePoint` isn't a `GenericObject`. The archives are unchanged. The other `void_cast_register`s (`ScatteringMomentInterpolate*`, the value types) name `GenericObject`) | `daf226fb` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 78 | `Level1bInfo` derives from `Printable<GenericObject>` (`level_1b_info.h:14`) and its `print()` is private (`:84`): neither it nor `ExampleLevel1bInfo` can be printed (a compile error if tried) | the print table marked it `known_print_bug`; now `example_level_1b_info/print` and the table entry (failed first: did not compile, `GenericObject has no member named print_wrapper`) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: `Printable<Level1bInfo>`, `print` public, `ExampleLevel1bInfo` prints its name; `print_to_string` in the `.i`) | `28c55690` | candidate; **left out** (the maintainer, 2026-12-25) |
| 79 | `SolarModel::print(std::ostream&)` (`solar_model.h:34`) hides `SpectrumEffect::print(std::ostream&, bool)` instead of overriding it, so `SolarAbsorptionAndContinuum` and `SolarReferenceSpectrum` print "SpectrumEffect" (two more siblings of the known "print overrides that don't override") | `serialize_all/print_solar_model`, expected failures 2; now part of `serialize_all/print_spectrum_effect_overrides`, a plain check (the two expected failures were the failing test) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9, with the plan row "print overrides that don't override": `SolarModel`, `SolarAbsorptionAndContinuum` and `SolarReferenceSpectrum` declare `print(std::ostream&, bool) const override`) | `22c26b96` | candidate; **left out** (the maintainer, 2026-12-25) |
| 80 | `ForwardModelWithCloudHandling` prints "FowardModelWithCloudHandling" (`forward_model_with_cloud_handling.cc:92`) | `serialize_all/print_forward_model_with_cloud_handling`, expected failures 1 (the failing test; now a plain check) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: spelt right) | `1486e149` | candidate; **left out** (the maintainer, 2026-12-25) |
| 81 | `GroundPiecewise::serialize` (`ground_piecewise.cc:9-13`) never calls `split_member`, so its `load()`, which rebuilds `ground_interp`, never runs: a `GroundLambertianPiecewise` or `GroundEmissivityPiecewise` read back (a Python pickle too) aborts in `surface_parameter` ("Assertion `px != 0' failed", exit 134). Read by the lead | new `serialize_all/round_trip_ground_piecewise`, and the two table entries now have the value check `check_ground` (so `round_trip_implementation` checks them too). Failed first: the copy's `surface_parameter` aborted ("Assertion `px != 0' failed", SIGABRT) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: `serialize()` calls `split_member`; `save` writes nothing, so the archive is unchanged (the golden `GroundLambertianPiecewise` and `GroundEmissivityPiecewise` still match). A scan of every class with a `load()`: no other `serialize()` without `split_member`) | `80aeec92` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 82 | `StokesCoefficientFraction` read back computes into the 0x0 cache `StokesCoefficientImpBase` doesn't serialize (`stokes_coefficient_fraction.cc:34,69`): Debug aborts on a Blitz shape check, an optimized build returns an empty array | new `serialize_all/round_trip_stokes_coefficient_fraction`; the entry loses its `known_round_trip_bug`, so `round_trip_implementation` and the golden archives include it (a new golden file). Failed first: Debug aborted on Blitz's shape check in `calc_stokes_coeff` ("Shape check failed", SIGABRT) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: `calc_stokes_coeff` gives the cached array its shape (and zero Jacobian) when it differs, so a loaded object computes it; no archive change. `StokesCoefficientFraction` is the only `StokesCoefficientImpBase`) | `18bb68c3` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 83 | `ScatteringMomentInterpolate` tests `nummom - 1 > pf0.rows()` where `nummom + 1 > rows` is meant (`scattering_moment_interpolator.h:49,62`): a `nummom` equal to the rows or one more slices past the table (latent: the aerosol tables hold many moments) | `scattering_moment_interpolator/number_moments` (nummom 0 to 5 of a 3-row table, through both classes; failed first with a Blitz SIGABRT at nummom 3), and the serialization round trip in `serialize_all_instances_implementation.cc` asks for 3 moments | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: `nummom + 1 > rows` in both places; the moments past the table are zero) | `374ac345` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 84 | `Lidort_Brdf_Sup_Accessories` (`lidort_interface_masters.h:2025`) and `VLidort_Vbrdf_Sup_Accessories` (`vlidort_interface_masters.h:2081`) can't be read back: the default constructor leaves the input pointers null and `load()` calls `read_fortran_file`, which dereferences them | `./probe accessories` | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F1 phase end, 2026-12-27: the generator's templates; test: the golden archives of both classes, new) | `424a0430` | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 85 | **A wrong Jacobian**: `TemperatureLevel` and `TemperatureLevelOffset` build their interpolation from the level pressures without derivatives (`pressure_profile()` uses `.value.value()`, `temperature_level.h:45`, `temperature_level_offset.h:26`; read by the lead): the value doesn't depend on the surface pressure but the Jacobian does (dT(level 1)/dPs = 1.36e-4 K/Pa where the finite difference is 0; every level of both classes). Separate from bug 30 | `derivative_all_hand_built/temperature_level` against finite differences, no longer an expected failure (failed first: 12 errors, d T(level i)/d Ps from 3.4e-5 to 7.7e-4 K/Pa where the finite difference is 0) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: the interpolation is built from the pressure levels with their derivatives: in `TemperatureLevel`, and in `TemperatureOffset` through a new protected virtual `pressure_profile_ad()` that `TemperatureLevelOffset` overrides; `TemperatureMet` keeps fixed levels) | `fa891686` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 86 | **A wrong Jacobian**: `VlidortRt`'s derivative with respect to the aerosol: Q and U d/d(kahn_2b level 2) is 1.35e-4 where the finite difference is -9.9e-8; I is off by 0.6 to 2%. Cause, read by the lead: `vlidort_rt_driver.cc:259` divides the signed derivative `sign * num` by the unsigned element `pf_in` (`:244-247`), while the element stored is `sign * src` (`:181`), so for b1 (sign -1) the relative derivative has the wrong sign. From the VLIDORT vector work of 2026-09-22 (`a9cd6e48` to `b2eb9bbe`) | `derivative_all_rt/vlidort_rt` against finite differences, no longer an expected failure (failed first: its 11 errors, e.g. Q d/d(kahn_2b level 1) -6.4e-5 where the finite difference is -7.8e-7) | FT3(a-c), 2026-12-07 (an opus sub-agent) | fixed (F0 step 9: the relative derivative given VLIDORT is `num / pf_in`, the sign of the b1 element cancelling, per the ruling as James McDuffie gave no view by then; JPL issue #130 can be closed) | `6cae650c` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 87 | `LRadRt`'s Jacobian with respect to the Lambertian albedo is off by 4% wrapping Twostream (0.04677 against 0.04883) and 1.6% wrapping LIDORT; Q with respect to the ice aerosol by 1 to 2%. The wrapped RTs agree to 2e-4. May be an approximation L_rad makes on purpose: **for the maintainer**. FT4 (2026-12-08) found a likely cause at the driver level: in the regular and enhanced modes L_rad's **second-order** d/dtau differs from finite differences by about 0.26% (I, Q, U, top layer), while plane parallel agrees to 1e-9 and the first order to 1e-9 in every mode | `derivative_all_rt/l_rad_rt`, expected failures 6 | FT3(a-c), 2026-12-07 (an opus sub-agent) | **accepted** (2026-12-18: `LRadRt`'s class comment says so and names #131; `derivative_all/l_rad_rt` holds it); **ruled 2026-12-08: today's behaviour is "correct" for the modernization** (the tests keep it from changing); a JPL issue for a scientist (`issues_to_file_2026-12-08.md`, issue 1), looked at after the plan; JPL issue #131 filed 2026-12-08 | | no (the maintainer, 2026-12-25) |
| 88 | `copy.deepcopy` or pickle of a Python subclass of `SpectralWindowRange` returns a plain `SpectralWindowRange`: the class isn't a director and `%pickle_serialization()` (`spectral_window_range.i:31`) rebuilds the C++ class, losing the subclass, its attributes and overrides. refractor-muses copies a plain one (`muses_spectral_window.py:171`), which works | strict xfail `downstream_contract_test.py::test_spectral_window_range_python_subclass_deepcopy_keeps_subclass` | FT6, 2026-12-07 (a sonnet sub-agent) | open (F5 (DR10's trampoline list)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 89 | Calling the protected `apply_raman_effect` (`raman_sioris.i:73`) on a plain C++ `RamanSiorisEffect` aborts ("'self' is not a director"); the mechanism of bug 57. refractor-muses calls it only from its own subclass | subprocess `test_protected_apply_raman_effect_on_a_non_python_object_aborts` | FT6, 2026-12-07 (a sonnet sub-agent) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 90 | Reading `.cache_valid` on a plain `rf.CacheInvalidatedObserver()` aborts the same way (`observer.i:33`, a `%python_attribute_with_set_virtual` over a protected virtual). refractor-muses holds such an object (`muses_altitude_pge.py:56`) and never reads it | subprocess `test_cache_valid_of_a_plain_cache_invalidated_observer_aborts` | FT6, 2026-12-07 (a sonnet sub-agent) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 91 | `apply_raman_effect` given a temperature array of the wrong length (20 levels for 19 layers) aborts on a Blitz shape check in Debug, so it reads out of bounds in Release: no size check | `raman_sioris/apply_raman_effect_temperature_size` (20 and 18 temperatures for 19 layers; failed first: aborted on Blitz's shape check, `(20)` against `(19)`) | FT6, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `apply_raman_effect` checks the number of temperatures against the atmosphere's layers before sizing anything by it; `compute_raman_sioris` already checked its own arrays) | `75f9d52f`, `5a30a02c` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 92 | `HdfFile("")` raises "basic_string: construction from null is not valid" instead of naming the file. **Cause found** (FT9 step 4e, read by the lead): `expandvars` (`expandvars.cc:21-25`) builds a string from `we_wordv[0]` when `wordexp` gave no words (an empty string, or an unset `$VAR`), a null pointer; and its failure path never calls `wordfree`. `HdfFile::init` calls it with the file name | strict xfail `hdf_file_test.py::test_open_empty_name_message` | FT7, 2026-12-07 (a sonnet sub-agent) | **fixed** (FT9 step 4f): `expandvars` returns "" for no words and frees correctly; `HdfFile("")` says "While trying to open file ''"; the python xfail is a normal test | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 93 | **Writes that fail say nothing**: `write_shelve` to a missing or read-only directory, or over a directory, writes no file and raises nothing (.xml, .bin, .gz): `serialize_write`/`serialize_write_binary` never check the stream (`swig_rules/lib/serialize_function.cc:260,272`; the read side checks at `:366,388`) | strict xfails turned into tests: `shelve_xml_bin_test.py::test_write_to_missing_directory_is_an_error` (4), `test_write_to_unwritable_directory_is_an_error`, `test_write_over_a_directory_is_an_error` (each now checks the message); new `test_write_full_disk_is_an_error` (8: `/dev/full`, plain and `.gz`, xml and bin, small and large, each in a subprocess with a timeout) and C++ `generic_object_map/write_full_disk`, `write_unopenable_file`. Failed first: the opens returned without an error; on `/dev/full` the small archives "succeeded", the large plain ones threw Boost's "output stream error" naming no file, and the large `.gz` ones hung at 100% CPU until the 300 s timeout | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: the skeleton's T2 and the open check of R3.3, as geocal's `6ad2566d5`/`fbfdf5bca`: a `CheckedSink` at the end of the filter chain that throws on a short write and records it, `close()` after the archive is destroyed, the recorded error rethrown, and `Trouble opening file ... for writing: <reason>`) | `5c96e422` | candidate (the same code on `maintain_1.12`; the port needs C++14: no `ends_with`); **ported** 2026-12-25, `f951001b` |
| 94 | A corrupt xml archive that exists is reported as "input stream error-No such file or directory" (a stale errno); a garbage `.bin` as `std::bad_alloc` | `shelve_xml_bin_test.py::test_read_corrupt_file_message` (xml and bin; was the strict xfail `test_read_corrupt_xml_message`). Failed first: "input stream error-No such file or directory" and "std::bad_alloc", neither naming the file | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: the file reads, as the skeleton's R3.3: `Trouble reading file <f>: <why> (the file isn't an archive of the kind its name says, or it is damaged or incomplete)` for Boost's stream error (with errno's text only if the read set it), an invalid signature, a gzip error or `std::bad_alloc`; `Trouble reading file <f>: <what>` for other archive errors (an unregistered class); the open error says `for reading: <reason>`. Exceptions from a class's own load code pass through) | `fc030a0c` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 95 | `swig_shelve.py` on bad names: `write_shelve("p", obj)` gives "not enough values to unpack", `read_shelve(None)` an `AttributeError`, `read_shelve("dir/")` an `IndexError` | `shelve_xml_bin_test.py::test_bad_shelve_names` (4: the three of the strict xfail and `write_shelve(None, ...)`), now checking the message; new `test_path_shelve_names`. Failed first: "not enough values to unpack", `AttributeError` on `split`, `IndexError`, a `TypeError` from `os.path`, and SWIG's `TypeError` for a `Path` | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `_shelve_name` checks the name first: not a str or path is a `TypeError` ("the shelve name must be a str"), a name that is neither an archive file nor `file:key` a `ValueError` ("... is not a shelve name, expected ..."); a `pathlib.Path` is accepted. Also `ext not in (".gz")`, a substring test, is `ext != ".gz"`) Then (maintainer 2026-12-10, keep `Path`): `shelve_time_after` takes a str or path for both arguments (it raised a `TypeError` on `':' in` a `Path`), `swig_shelve_test.py::test_shelve_time_after_paths`, failed first | `6e509f39`, `74aa1a13` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `f951001b` |
| 96 | A LIDORT failure's exception says only "LIDORT Error at lidort_interface_masters.h:1699"; the reason goes to stderr (`lidort_interface_masters.h:1699-1710`) | `lidort_rt_test.py::test_lidort_failure_message_has_the_reason` (was the strict xfail) and `test_every_master_failure_message_has_the_reason` (the six LIDORT and VLIDORT masters, plain, LCS and LPS, run with their default inputs). Failed first: all seven, the message holding only "(V)LIDORT Error at ...:<line>" | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9a: the three `run()` of `lidort_interface_masters.h` and of `vlidort_interface_masters.h` stream `*_out().status()` (check messages and actions, or the calculation's message and traces) into the exception and no longer print to stderr. **A hand edit of generated files, allowed until F1 step 2a: it must be carried into the generator's `templates/lidort_masters.h` and `templates/vlidort_masters.h` at F1 step 2a** (recorded in plan §6.6's table of hand edits). 2stream's driver already put the reason in its message. Not this bug: the BRDF supplement masters never check their status, new row 203) | 483f07b4 (F0 step 9a) | candidate; **ported** 2026-12-25, `f951001b` |
| 97 | `LidortRt` accepts fewer moments than twice the streams (each checked alone, `lidort_rt_driver.cc:63-64`); the first calculation then fails | `lidort_rt_test.py::test_fewer_moments_than_twice_the_streams_refused_by_lidort_at_first_calculation` (3 cases, 8 streams with 10, 8 and 3 moments; F0 step 9a: was the strict xfail `test_fewer_moments_than_twice_the_streams_refused_at_construction`, which xfailed as recorded; the rewrite passed as written, since bug 96 already put LIDORT's reason in the exception) | FT7, 2026-12-07 (a sonnet sub-agent) | closed, no code change (ruling 4, 2026-12-10: (a), no check of ours; the constructor takes the pair and LIDORT refuses it at the first calculation with "Bad input: Fewer than 2N Expansion coefficients ..." in the exception). Before: open (F0 step 9 looked, no code: refractor-muses builds `LidortRt` with 4 streams and 2 moments and then sets Rayleigh-only, and `PCARt` with 4 streams and 3 moments and then turns delta-M off (`refractor_fm_object_creator.py`); LIDORT accepts both with those flags (its check, `lidort_inputs.f90:3083-3101`, depends on delta-M, the first order correction and Rayleigh-only, set after construction), so a constructor check of moments >= 2 x streams would break refractor-muses. Question for the maintainer: leave the check to LIDORT (and make its message carry the reason, bug 96), or check at calculation time from the flags then set. The strict xfail stays) | `32bda504` (test only) | no (the maintainer, 2026-12-25) |
| 98 | `TwostreamRtDriver` doesn't check the layer count (`twostream_driver.cc:286-309`; LIDORT's does): 71 (max 70), 500, 0, -3 accepted; the first use aborts on a Blitz slice in Debug, writes past the array in Release | `twostream_rt_test.py::test_layers_out_of_range_refused` (no longer a strict xfail; the subprocess crash test is gone, its case is now refused at construction); siblings `lidort_rt_test.py::test_height_grid_with_too_many_layers_refused` (LIDORT and VLIDORT drivers) and `first_order_driver/layers_out_of_range`. Failed first: "DID NOT RAISE" for 71, 500, 0, -3; Blitz SIGABRT ("Bad array slice: Range(0, 71, 1)") in the LIDORT driver's and the first order driver's height grid; the first order constructor took 71, 0 and -3 | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `TwostreamRtDriver` checks the number of layers against `Lidort_Pars.maxlayers()`. The row's "LIDORT's does" was wrong: `MultiScattRtDriver::setup_height_grid` (LIDORT, VLIDORT) and `FirstOrderDriver` (constructor, `notify_update`, `setup_height_grid`) didn't check either, and now do; a grid of 0 layers is refused too) | `2a028ac6` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 99 | `AtmosphereStandard.column_optical_depth` aborts for an unknown gas (indexes with `gas_index` = -1, `atmosphere_standard.cc:461`) and for a sensor index out of range (`optical_depth_wrt_rt` checks it, this one doesn't) | `atmosphere_standard_test.py::test_column_optical_depth_bad_arguments` (was the subprocess crash test) and `atmosphere_standard/column_optical_depth_bad_arguments` (C++, both atmospheres). Failed first: Blitz SIGABRT ("Slice is out of range") in both | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `column_optical_depth` range-checks the sensor index and refuses a gas `gas_index` doesn't find, naming it; sibling: `AtmosphereLegacy::column_optical_depth`, whose sensor index `fill_cache` already checked, the same gas check. Batch 4a's bug 39 fix didn't cover this) | `7ec0dda0` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 100 | `AbsorberAbsco` doesn't range-check the sensor index (`absorber_absco.h` checks only the species): `optical_depth_each_layer(wn, 99)` aborts, `gas_number_density_layer(99)` segfaults | `absorber_absco_test.py::test_spectrometer_index_out_of_range` (was the subprocess crash test; 99 and -1, four functions); `absorber_absco/spectrometer_index_out_of_range` and `absorber_xsec/spectrometer_index_out_of_range` (C++). Failed first: libstdc++'s vector assertion (SIGABRT) in `total_air_number_density_layer` (AbsorberAbsco, Python) and in AbsorberXSec's density functions (C++). The AbsorberAbsco C++ case, which adds `optical_depth_each_layer_nder` (not bound in Python), was written after the fix and not seen failing | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `tau_gas_der`, `tau_gas_nder` and `total_air_number_density_layer` range-check the index, which covers every public function taking one; sibling: `AbsorberXSec`'s `total_air_number_density_layer` and `gas_number_density_layer` (its optical depth already checked)) | `fe2f7343` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 101 | `NLLSSolverLM.solve()` never returns on NaN or infinite parameters, even with the cost function call limit at 1 | `solver_test.py::test_lm_solver_nan_parameters_terminates` (NaN and inf; no longer a strict xfail; also checks the status `ERROR`). Failed first: the subprocess timed out after 60 s | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `iterate()` returns `ERROR` when the residual or the Jacobian has a value that isn't finite (checked with `std::isfinite`: Eigen's `allFinite` computes x - x, which traps on an infinity when floating point exceptions are on); the trust region loop never ended on NaN. Siblings probed with NaN and inf parameters: `NLLSSolverGSL`, `NLLSSolverGSLLMDER`, `NLLSSolverGSLLMSDER`, `NLLSSolverGSLSM`, `CostMinimizerGSL` all return; `ConnorSolverMAP` read only (its loop ends at the convergence check's iteration limit, NaN comparisons give neither convergence nor divergence); F1 phase end, triage T22: `ConnorSolverMAP` returns `ERROR` at once when the model or its Jacobian isn't finite, `model_not_finite`) | `4297aa06`, `424a0430` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 102 | `PressureSigma` accepts NaN for the surface pressure or a coefficient; the increasing-grid check uses `<`, false for NaN | `pressure_sigma_test.py::test_nan_is_refused` (no longer a strict xfail; NaN in each input, inf, one level, the decreasing grid) and `test_nan_from_the_state_vector_is_refused`; sibling `pressure_with_cloud_handling/nan_cloud_level_refused`. Failed first: "DID NOT RAISE"; the cloud level: no exception, NaN stored. `check_all` then failed FT7's `state_vector_test.py::test_update_with_nan_reaches_the_components`, which pinned a NaN update going through without an error: `update_state` with NaN now raises (an observer makes the pressure grid during the notification); the test changed to that and to a finite update putting things right (question for the maintainer) | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `calc_pressure_grid` refuses a level that isn't finite before the ordering checks, naming the level and its terms; sibling: `PressureWithCloudHandling` refuses a NaN cloud pressure level (constructor, setter); infinities stay allowed there (+inf keeps every level, -inf is refused as "too low"). It is the only other pressure class; F1 phase end, triage T20: `StateVector::update_state` refuses a value that isn't finite before any observer is told, `state_vector_test.cc` `not_finite`) | `b2519246`, `6866a4a0`, `424a0430` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 103 | `AbsorberAbsco.optical_depth_each_layer(NaN, 0)` is all zeros (the atmosphere gives NaN for the same input) | `absorber_absco_test.py::test_nan_wavenumber_is_refused` (NaN, +-inf; no longer a strict xfail), `absorber_absco/wavenumber_not_finite` (with `_nder`), `absorber_xsec/wavenumber_not_finite`; `atmosphere_standard_test.py::test_nan_wavenumber_refused` and `lidort_rt_test.py::test_bad_wavenumber_raises` changed to expect the error (they pinned NaN results). Failed first: "DID NOT RAISE"; the AbsorberAbsco C++ case a floating point trap (SIGFPE) in the table lookup; AbsorberXSec no exception (NaN out, and a finite value for inf) | FT7, 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `tau_gas_der` and `tau_gas_nder` refuse a wavenumber that isn't finite (an error, not NaN out: a NaN wavenumber is always a caller's mistake, and 0 was silently wrong); sibling: `AbsorberXSec::optical_depth_each_layer`, which gave NaN for NaN and extrapolated for inf. **Behavior change** (release notes)) | `c98c76a6` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 104 | `SQLiteShelf.__del__` after a failed constructor raises "no attribute _database" (`swig_shelve.py:249`), shown as an unraisable-exception warning | none (the sqlite shelve is deleted, DR36) | FT7, 2026-12-07 (a sonnet sub-agent) | open (code deleted: the sqlite shelf is dropped in F5 step 8 (DR36, plan F5 step 8 item 3), not F1 step 2b (owner corrected by F0 step 9a's triage)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 105 | `named_spectrum.i:72`'s `%python_export` lists `ObserverNamedSpectrum` twice and not `ObserverNamedSpectrumVector`, so `rf.ObserverNamedSpectrumVector` is missing (it is in `refractor.framework_swig.named_spectrum`). Read by the lead | `swig_director_test.py::test_vector_observer_exported` (was a strict xfail; failed first: `rf` has no `ObserverNamedSpectrumVector`) | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: the name in `%python_export`) | `3f8b51ac` | candidate; **ported** 2026-12-25, `f951001b` |
| 106 | The director of `SubStateVectorArray<InstrumentCorrection>` (`instrument_correction.i:53`) has no `%sub_state_virtual_func`: a Python subclass added to a `StateVector` ends in `RecursionError` in `notify_add`; the template isn't registered for serialization | strict xfails, the `SubStateVectorArrayInstrumentCorrection` scenario | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | partly fixed (F1 phase end, with bug 236: the four functions are declared); pickling still open, F5 (DR10) | `b76dbdcc` (the first half) | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 107 | `vmr_grid` is virtual in `AbsorberVmr` but not declared in `AbsorberVmrImpBase`'s `.i` (`absorber_vmr_imp_base.i:37`): `vmr_grid` on a Python subclass, and `AbsorberXSec.optical_depth_each_layer` using one (`absorber_xsec.cc:127`), end in `RecursionError` | strict xfails, the `AbsorberVmrImpBase` scenario; since F0 step 9a the scenario is a plain test, and `swig_director_test.py::test_absorber_vmr_imp_base_vmr_grid_override` (the base's `vmr_grid` through the director, and a Python override of it reached from `AbsorberXSec`). Failed first: the three `AbsorberVmrImpBase` scenario tests and the new test with `RecursionError` | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9a: `absorber_vmr_imp_base.i` declares `vmr_grid`. Siblings: a scan of every director class for virtuals of its C++ header chain that its `.i` doesn't declare lists about 30 classes, most of them functions SWIG gets from macros or bases (`print`, the observer functions); the leads of the same kind as this bug (a computed virtual of the interface) are `TemperatureImpBase` (`temperature_grid`, `important_pressure_level`), `PressureImpBase` (`max_number_level`), `Absco`, `Observation` and `StandardForwardModel` (`radiance_all`, `spectral_domain_all`, `stacked_pixel_range`), `RadiativeTransferImpBase` (`reflectance`), `Level1bSampleCoefficient`; not run, left to F5 step 4 (DR10's trampolines replace these declarations), a question for the maintainer) | 66127b7a (F0 step 9a) | candidate; **ported** 2026-12-25, `f951001b` |
| 108 | `ils_grating.i:21` declares a constructor with `double Ils_half_width` that `ils_grating.h:24` doesn't have: `IlsGrating(disp, fn, 20.0)` gets a half width without a unit and `apply_ils` raises "not commensurate" | `swig_director_test.py::test_ils_grating_half_width_as_number` (was the strict xfail; now: a plain number is a `TypeError`, a `DoubleWithUnit` works). Failed first: "DID NOT RAISE TypeError" | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9a: the constructor the header lacks is deleted from `ils_grating.i`. Python callers passing a number get a `TypeError` where they got a unitless half width (release note); refractor-muses' one call, `refractor_fm_object_creator.py:522`, passes a `DoubleWithUnit` in cm^-1) | 56897e35 (F0 step 9a) | candidate; **ported** 2026-12-25, `f951001b` |
| 109 | `Observer<Instrument>`, `Observer<Ils>`, `Observer<SampleGrid>` aren't directors (`instrument.i:23`, `ils.i:21`, `sample_grid.i:27`): a Python subclass's `notify_update` is silently never called, so the kept chain (DR9, DR24) is reachable from Python only through a cache observer | strict xfails `observer_test.py::test_python_typed_observer_of_the_chain_is_called` (3) | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | open (F5 (DR10's list: decide whether these get trampolines)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 110 | `observation.i:38` has `%pickle_serialization` but no `%fp_director_serialization`: pickling a Python `Observation` subclass, or anything holding one (`NLLSMaxAPosteriori`), raises "unregistered class" | strict xfails, the `Observation` and `NLLSMaxAPosteriori` pickle tests | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | open (F5) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 111 | **A crash in the observer core**: `Observable::notify_update_do` (`observer.h:264-270`; read by the lead) walks `olist` with a range-for while an observer's `notify_update` may call `remove_observer` on itself, which erases the element the loop is on: two self-removing observers on a `StateVector` segfault every time | subprocess `observer_test.py::test_observer_removes_itself_during_notification` (renamed from `..._crashes`; now asserts both observers notified once and the process lives; failed first: SIGSEGV, -11); C++ `observer/observer_removes_itself_during_notification` (observers and cache observers; failed first: memory access violation); sibling C++ `state_vector/observer_removes_itself_in_state_vector_name` (failed first: memory access violation) | FT3(e,f), 2026-12-07 (a sonnet sub-agent) | fixed (F0 step 9: `notify_update_do` walks copies of `olist` and `colist`, as the skeleton's `277b657`. Sibling: `StateVector::state_vector_name()` walked `olist` the same way; `clear_observers` already copied. Shares its commit with bug 123) | `06866f14` | candidate (the same loops on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 112 | `averaging_kernel()` uses K only while `a_posteriori_covariance()` uses K - K_meas (`model_measure.cc`, `uncert_weighted_jac_inner_product`): with a state-dependent measurement AK isn't I - S_post Sa⁻¹ (AK(0,1) 0.363 against 0.066) | `max_a_posteriori_standard/averaging_kernel_measurement_depends_on_state`, expected failure taken off; now also checks I - S_post Sa^-1 and that the inner product is W^T W of `uncert_weighted_jacobian()` (failed first: AK(0,1) 0.363 against 0.066, inner product (0,0) 6.25 against 5.06) | FT4 (triage A), 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `ModelMeasure::uncert_weighted_jac_inner_product()` is built from `uncert_weighted_jacobian()` (K - K_meas), as its documentation said; `averaging_kernel()` uses it. Unchanged for a constant measurement. No other caller (framework, refractor-muses source)). Behavior change for a state-dependent measurement: release notes | `c8bf1e6d` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `d1aa5e3a` |
| 113 | **In refractor-muses' path**: `MaxAPosterioriSqrtConstraint::set_state` doesn't restore Se, and `measurement_eval` returns early once the measurement is set, so the residual after `set_state` (refractor-muses' `get_state`/`set_state` flow) divides by an empty array; Debug aborts on a Blitz shape check (4 against 0) | `max_a_posteriori_sqrt_constraint/set_state_measurement_error_cov`, expected failure taken off; now also checks Se's values, the weighted residual against the first object's and the measurement kept (failed first: Se size 0 against 4, then SIGABRT in the residual's division) | FT4 (triage A), 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `measurement_eval` (`ModelMeasureStandard` and `MaxAPosterioriSqrtConstraint`) fills Se from the observations' uncertainties (new `ModelMeasureStandard::measurement_error_cov_eval()`) when the measurement is set but Se isn't; the measurement set by `set_state` is kept. `get_state`/`set_state`'s signatures unchanged, so refractor-muses needs no change; its `cost_function.py` TODO now describes a fixed gap) | `dc132dbf` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 114 | An out-of-bounds write in L_rad for nstokes = 1 on Cox-Munk and land BRDF surfaces: `l_rad_fortran/l_surface.F90:328,611,629,915,1313` write `R1(2)`/`Ls_R1(2,:)` whatever nstokes (read by the lead); L_rad's first order on those surfaces writes past `R1`, a Fortran bounds error in Debug. Reachable from `LRadRt` wrapping a scalar RT | `l_rad_driver/intensity_only_matches_polarized` and `intensity_only_jacobian` now run the first order with nstokes 1 on every surface (Cox-Munk with and without shadow, both land BRDFs), against nstokes 3 and finite differences; failed first: Fortran bounds error at `l_surface.F90:611` | FT4 (triage A), 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: the five writes of `R1(2)` and `Ls_R1(2,2)` only when nstokes > 1) | `4825a305` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 115 | `pca_eigensolver_aer_alb` and `_aer_alb_qbb` declare their `fail` argument as default `LOGICAL` (4 bytes) where the others use `logical(c_bool)` (`pca_eigensolvers.f90:592,852`): a caller passing `bool*` gets 3 bytes overwritten. No current C++ caller. The same two hard-code 5 aerosol aggregates (not probed) | `pca_eigensolver/eigensolver_variants` calls both with a bool between guard bytes and with 5 and 3 aggregates, against the generic solver (failed first: the 3 guard bytes after the bool overwritten with 0, and with 3 aggregates a Fortran bounds error, index 234 of `o3data` outside 1:232) | FT4 (triage A), 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `fail` is `logical(c_bool)` in both; the albedo and black body means are read from their columns, `nlayers2pa` and `nlayers2pa - 1`, not from those of 5 aggregates) | `12acc0c9` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 116 | `EmpiricalOrthogonalFunction`'s waveform constructor leaves `spec_index_`, `eof_scale_uncertainty_`, `scale_to_stddev_` uninitialized: `sub_state_identifier()` is `eof_1_1` or `eof_1_2139062144` depending on memory | `empirical_orthogonal_function/waveform_constructor_initializes_members`, expected failures 1; under UBSan (`build-debug-asan`) it ends `unit/empirical_orthogonal_function` and `unit/serialize_all` ("load of value 123/190, which is not a valid value for type 'bool'", `empirical_orthogonal_function.cc:371` and when the table serializes it) | FT4 (triage A), 2026-12-08 (an opus sub-agent) | **fixed** (F0 step 6, 2026-12-09: the golden archive check found it, `EmpiricalOrthogonalFunction`'s archive differed run to run); the sibling `clone()` lost `spec_index_` and the scale, fixed too (`clone_keeps_members`, failed first) | bug 116 commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `6a74f5ba` |
| 117 | `CloudFractionFromState::cloud_fraction()` returns the retrieval view `coeff(0)`, not the mapped value: with `StateMappingLog` it is log(cf) (-0.916 for 0.4), and the gradient is with respect to the log | `forward_model_with_cloud_handling/cloud_fraction_log_mapping`, expected failures taken off; also the setter (failed first: -0.916 for 0.4, gradient 1 for 0.5, the setter wrote 0.3 where log(0.3) belongs) | FT4 (triage A), 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `cloud_fraction()` returns `mapped_state()(0)`, the setter maps with `retrieval_state`. With bug 122 and its siblings, one commit. `clone()` still maps twice: bug 190, with bug 21) | `7a96a266` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `d1aa5e3a` |
| 118 | `AbscoAer` with `INTERPOLATE_WN` reads past its cache: the test before reading line wi+1 is inverted (`absco_aer.cc:380-388`, read by the lead; also `read_float`, `_2b` forms): when wi is the last line of a cache block it reads one row past, Debug aborts. Also `read_float_2b` uses the double cache's bounds, so a float two-broadener table is reread on every call | `absco_aer/interpolate_across_cache_blocks` (a 2-line cache, every read function, wavenumbers on both sides of block ends, against the full cache; failed first: Blitz SIGABRT at line 1 in `read_double`; the float forms ran only after the fix); `full_wn_range` now includes the last point (it passed there before the fix too: the exclusion was not needed). The float two-broadener table reread on every call has no test (a cost, not a value) | FT4 (triage A), 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: the test before reading line wi+1 the right way round in all four functions; `read_float_2b` tests the float cache's bounds) | `d3c91a24` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 119 | `SpectrallyResolvedNoise::uncertainty` scales the base model's result in place (`spectrally_resolved_noise.cc:35-37`): a base model returning its stored array (a Blitz copy shares data) is multiplied on every call (300 where 30 is expected on the second call; the base model's own value went from 3 to 300) | `spectrally_resolved_noise/base_model_not_changed`, expected failures taken off (failed first: 300 where 30 on the second call, base model 300 where 3) | FT4 part 2, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: the scaled uncertainty goes into a new array. The other `NoiseModel` wrapper, `BadSampleNoiseModel`, already did; `Level1bScaleRadiance` and `Level1bAverage` make new arrays too) | `c7032668` | candidate (the same code on `maintain_1.12`); **not ported** (T28, 2026-12-25): 1.12 never compiles the class |
| 120 | `MerraAerosol::aerosol()` builds and caches the `AerosolOptical` once; an aerosol added after it goes into the initial guess but not the aerosol (2 particles where 3 are expected) | `merra_aerosol/add_aerosol_after_aerosol`, rewritten for the fix: `add_aerosol` after `aerosol()` throws and changes nothing (failed first: no exception, initial guess 9 where 6) | FT4 part 2, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `add_aerosol` throws once `aerosol()` has been made (`AerosolOptical` has no way to add a particle). The one caller, `config_common.lua`'s `merra_aerosol_creator`, adds before `aerosol()`. The class still goes to Heritage in F1 step 2c. Release notes) | `2987f94b` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 121 | **Wrong finite differences**: `FdForwardModel::radiance` takes `Array<double,1> initial_sv(statev->state())`, which shares the state vector's storage, and `update_state` writes each perturbed state into it: the perturbations accumulate (column k is (R(x+e1+...+ek) - R(x))/ek; the second albedo column 7.7% off) and the state isn't restored (element 35 left 1e-6 off) | `fd_forward_model/two_elements_perturbed`, expected failures taken off (failed first: element 35 left 1e-6 off, second albedo column 7.7% off the analytic Jacobian) | FT4 part 2, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `initial_sv` is a copy of the state. No other library code keeps `state()` across an `update_state` (searched)) | `39641f66` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `d1aa5e3a` |
| 122 | `FluorescenceEffect` takes a `StateMapping` and never applies it: `apply_effect` and the accessors use the retrieval view (`fluorescence_effect.cc:70-71`, `.h:47,65`); with `StateMappingLog`, `fluorescence_at_reference()` is -20.42 where 1.35e-9 is expected. Sibling of bug 117 | `fluorescence_effect/log_mapping`, expected failures taken off, plus the slope (failed first: -20.42 for 1.35e-9, effect -4.1e8 for 6.7e-6); siblings `ground_coxmunk/log_mapping` (failed first: windspeed and surface parameter 1.96 for 7.1, gradient 1 for 5), `cloud_3d_effect/log_mapping` (failed first: offset -1.61 for 0.2), in `raman_sioris/effect` a log-mapped effect against the linear one (failed first: 1.053 against 1.156, Jacobian 0.082 against 0.156) | FT4 part 2, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `apply_effect` and the two accessors use `mapped_state()`. The search (a sub-agent, checked by the lead) found three more classes that take a mapping and use the retrieval view: `GroundCoxmunk::windspeed()` (so the RT's surface parameter), `RamanSiorisEffect::apply_effect` (and its print), `Cloud3dEffect::offset()`/`slope()` (its `apply_effect` was right); fixed and tested. Left as new rows: the `clone()`s that map twice or drop the mapping (190, with bug 21), `DispersionPolynomial` (191), `GroundPiecewise`'s loop size (192). With bug 117, one commit) | `7a96a266` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `d1aa5e3a` |
| 123 | `Observable::add_observer_do` (`observer.h`) pushes the observer before calling `notify_add`; when `notify_add` throws (a `SubStateVectorObserver` attached to a second state vector) it stays in the list, and that state vector's updates overwrite its state (x(0) 7 where 1 is expected) | `state_vector/failed_attach_leaves_observer`, expected failure taken off (failed first: x(0) 7 where 1); C++ `observer/failed_add_leaves_no_observer` (a throw from either `notify_add`, and the overload without the object; failed first: each refused observer notified, 3 failures) | FT4 part 2, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: `add_observer_do` (both overloads) takes the observer out of the list again when `notify_add` throws, and rethrows. Every `add_observer` override goes through `add_observer_do` (checked). With bug 111, one commit) | `06866f14` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 124 | `nonuniform_lsi_rt` (the never-built test, now built, A11): on the A band the nonuniform-grid reflectance differs from the uniform one by 3.3e-3 (tolerance 1e-3), many Jacobian columns by up to 3.4%; the other bands pass. The grids were made for ABSCO v3.1.0 in 2018: stale values or a changed `LsiRt`, not known. 21 minutes for both cases in Debug | both cases, behind `L2_FP_REALLY_LONG_CHECK`; since F0 step 9a the low stream part exactly and the LSI result at 6e-3: `stokes` passes, `stokes_and_jacobian` fails in its Jacobian only (`script/bug_hunt/nonuniform_lsi_rt_ruling5.log`) | FT4 part 2, 2026-12-08 (an opus sub-agent) | open, Jacobian tolerance **back to the maintainer, with the measurement** (ruling 5's measurement, F0 step 9a, 2026-12-11, Debug, 11 m 44 s: with jac_compare's measure, the uniform grid against every second point of it, a second uniform grid with nothing LSI-specific, differs in the Jacobian by at most 9.7e-4, 2.1e-3, 3.2e-3 in the three bands, no column over 6e-3; the nonuniform grid by 3.4e-2, 2.9e-2, 2.4e-2 (5, 10 and 5 columns over 6e-3), 10 to 35 times more. The every-second grid's reflectance differs more than the nonuniform one's (5.4e-3, 1.05e-2, 2.5e-2 against 3.3e-3, 6.5e-4, 5.1e-4). So grid noise doesn't justify a tolerance that covers the nonuniform grid's Jacobian: no number picked, the skip stays with the numbers in its reason and in the test's comment. `script/bug_hunt/nonuniform_lsi_rt_jacobian_grid_probe.patch` and `.log`. Before: ruling 5 (ruling 5, 2026-12-10: low stream exactly, the full result at about 6e-3, a comment saying why, behind the switch; done, run once 2026-12-11 in Debug, 20 m 49 s: the low stream values and Jacobian are exactly equal in all three bands, the reflectance 3.28e-3, 6.5e-4, 5.1e-4, but 20 Jacobian columns are over 6e-3, up to 3.4e-2 in the A band, 2.9e-2 and 2.4e-2 in the other two; the 6e-3 came from the reflectance, the uniform control's Jacobian wasn't measured. `stokes_and_jacobian`'s skip reason says it fails when run). Before: cause found (F0 step 8a, 2026-12-10): no regression and not the SSA change; LSI's correction at a wavenumber depends on the set of wavenumbers it is given (low stream alone: exactly equal; the correction differs by 2.5e-3; every second uniform point against all of them differs by 5.4e-3, more than the nonuniform grid). The test asks for more than LSI gives. `script/bug_hunt/nonuniform_lsi_rt_grid_probe.patch` and `.log`. F0 step 9: a test fix; **for the maintainer**: a looser tolerance (about 6e-3), the low stream part only, or the same LSI bins for both calls | `61e5a310` (test only); the measurement `d01822e4` (test comment and skip reason only). **Ruled 2026-12-13 (handoff question 47): a bug, for Phase FB**: fix the underlying problem (the nonuniform path's Jacobian, 8 to 35 times the grid noise while the value isn't), time-boxed; if it can't be fixed, record it (OCO-specific). The skip stays until then | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 125 | Test bug: the long case `l_rad_rt_coxmunk/jac_first_order` (`l_rad_rt_test.cc:715`) loops over state elements from 103, but the coxmunk fixture's state vector has 42: it checks nothing (read by the lead). Its quick version (FT9) does check | `l_rad_rt_coxmunk/jac_first_order` (long): before, 0 iterations (the loop began at 103 of 42 elements); now 126 assertions, all pass; the sibling `l_rad_rt_lambertian/jac_first_order` passes with the reset | FT9 step 3, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9: the loop starts at 0; each mode starts again from the initial state, in the Lambertian case too) | `10c8f530` | not applicable (test) |
| 126 | `planck.F90:38,71`: `message_out = trim(message_lcl) // c_null_char` assigns a scalar string to a `character(kind=c_char) :: message_out(message_len)` array, which Fortran broadcasts: every element gets the message's first character and no NUL is written, so `planck.cc:29,54`'s `err << message` reads past the 50-byte buffer. The non-plus `planck()` also says "plankfunction_plus failed". Reached when LIDORT's `get_planckfunction` fails | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 127 | `dispersion_fit.cc:91`: `Range(srch_beg.position()(0), srch_end.position()(0))` takes the `upper_bound` iterator as an inclusive end: the fit always uses one point past the search window, an empty window inside the grid gives one point (so the `rows() == 0` check at :96 can't fire), a window past the last wavenumber reads out of bounds | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 128 | `SpectralWindowRange::bad_sample_mask(M, i)` on an object without masks fills the other channels with empty masks; `grid_indexes` then throws "size mismatch ... Bad sample mask size: 0" for a channel that never had one (`spectral_window_range.cc:188-194`, `.h:79-91`) | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 129 | `IlsGrating::apply_ils` (both overloads, `ils_grating.cc:75,83` and `:193,201`): `Range(jmin, jmax)` holds jmax-jmin+1 points, but `jmax - jmin <= 1` rejects a window of exactly 2, which the trapezoid integration handles and the message calls enough; the message reports jmax-jmin, one less than the count | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 130 | `AerosolOptical::pf_mom(wn, frac_aer)` (both overloads, `aerosol_optical.cc:271,306`) compares with `nlay` without calling `fill_cache()`: `nlay` is -1 after construction and stale after an invalidation, so a fresh object with a correctly sized `frac_aer` throws "needs to be number_active_layer = -1". `AtmosphereLegacy` avoids it only by calling another function first | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 131 | The `AbscoInterpolator` constructor (`absco.cc:190-192`) never checks the broadener VMR count against `number_broadener()`; the loop near :208 reads `absco->bgrid[j]` unchecked: 2 VMR rows on a 1-broadener table read out of range and then throw the misleading "Don't support 2 broadners" (`absco.h:175,177`); 3 rows read out of range before the checks at :272, :443. `AbsorberAbsco` subsets the broadeners first; direct (python) users are exposed | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 132 | `StateMappingAtIndexes::retrieval_state` replaces `full_state` (:52) before the index check (:61-65): after a throw the object holds the short array and the next `mapped_state` writes out of range. `mapped_state` itself never checks the size of `updated_coeff` (:28-45) | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 133 | `state_mapping_interpolate.h:50-52`: the message says "Destination pressure grid size" for `press_from`, the source grid | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 134 | `StateMappingBasisMatrix`'s two-argument constructor (`state_mapping_basis_matrix.cc:45-53`) doesn't check the inverse's shape against the basis's; a mismatched inverse fails later, in `mapped_state` | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 135 | The `SpectralWindowRange::range_array` setter (`.h:62-65`) skips the depth-2 check the constructors do (`.cc:57,77,109`) and doesn't reconcile `bad_sample_mask_`: a depth-1 array makes `grid_indexes` read out of range | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 136 | `AerosolOptical`'s setters `aerosol_extinction(i, V)`, `aerosol_property(i, V)` (`.h:102,117`) don't register the object as an observer of the new `V` (the constructor does, `.cc:72-75`): a state update of a replaced part doesn't invalidate the cache | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 137 | `GroundLambertian::albedo`, `GroundEmissivityPolynomial::emissivity`, `GroundBrdf::weight` read `reference_points(spec_index)` before the callee's `range_check` runs: a bad index is read out of bounds in Release before the check throws | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 138 | `GroundCoxmunk::update_sub_state_hook` (`ground_coxmunk.cc:80`) throws after the coefficients are written and before observers are notified: after a step to a negative windspeed throws, the object keeps it and nothing throws again | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 139 | `StokesCoefficientFraction` (`stokes_coefficient_fraction.cc:35-41`) checks only the rows; columns 1 and 2 are written without checking there are 3 | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 140 | Messages without the offending values or naming the wrong thing: `absco.cc:192`, `aerosol_optical.cc:71`, `fm_nlls_problem.cc:35,38`, `ils_grating.cc:44,152`, `ils_instrument.cc:44`, `level_1b_average.cc:155,165`, `refractive_index.cc:253`, `spectral_window_range.h:85-86` | none (read) | FT9 step 4e (reading the error paths no test runs), 2026-12-08, an opus reader; the lead read the code of 126, 127, 129, 130 | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 141 | `AerosolPhaseFunctionPassThruHelper::phase_function_moments_per_particle` (`optical_properties_imp_base.cc:625`) tests `num_scattering <= source_pf.rows()` (the moments) where `depth()` (the scattering elements, as its message says) is meant: a particle with depth 1 and many moments asked for 6 elements passes and reads out of bounds; one with few moments throws wrongly. **Reproduced** in FT9 step 4b: 6 moments and 3 scattering elements asked for (-1, 5) pass the check and abort in Debug on the Blitz slice check | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 142 | `aerosol_phase_function_moments_portion`'s cache test (`optical_properties_imp_base.cc:418`) compares `cached_num_scattering` with `num_moments` where `cached_num_moments` is meant: calls with (3,3), (5,3), (3,3) return the 5-moment portion for the third | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 143 | `OpticalPropertiesImpBase` (`.cc:92-93`): the `else if` needs the per-particle array 0 rows but non-zero columns, which an unset 0x0 array never is, so a per-layer gas optical depth with the wrong number of layers is never caught (`OpticalPropertiesLsi`/`Pca` set only that) | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 144 | `SpectralDomain::add_padding` (`spectral_domain.cc:272`) rejects only 1 row; an empty domain reads `grid_in(1)` and `grid_in(-1)` out of bounds | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 145 | `LinearInterpolateAd` (`linear_interpolate_ad.h:113,147-166`) takes the number of variables from the first point only: a constant first point followed by points with derivatives throws "All X and Y need to have the same number of variables", though padding constants is evidently intended | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 146 | `OpticalPropertiesLsi`'s constructor (`optical_properties_lsi.cc:35-37`) lacks `OpticalPropertiesPca`'s check that the packed columns are `num_aerosol + 2` (`optical_properties_pca.cc:44`): too many aerosols index out of bounds | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 147 | `LsiRt` reading its configuration: the text constructor sets only `badbit` exceptions (`lsi_rt.cc:94-104`), so a short or malformed file parses silently to no boundaries; the HDF constructor (:144-152) indexes `mg(i)` without checking its size against the number of sensors | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 148 | `HdfFile::create_attribute` (`hdf_file.cc:500-518`) doesn't turn an empty group name into "/" as `open_attribute` does: writing a root-level attribute ("/Name") likely fails while reading one works (not run) | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 149 | Messages naming the wrong thing: `raman_sioris.cc:76-78` prints the rows as the layer count while checking the columns; `optical_properties_imp_base.cc:563-572` calls a layer index a "moment index"; `linear_interpolate.h:181,201` and `linear_interpolate_ad.h:208,232` report the range's lower end as the second x; `multiscatt_rt_driver.cc:540,580,594` and `twostream_driver.cc:594,608` say LIDORT (and old configure options) for VLIDORT and 2stream too | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 150 | `AutoDerivativeRef::operator=` (`auto_derivative.h:68-74`) writes the value before the gradient-size check throws: the referenced value changes, its gradient doesn't | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 151 | `Exception::what()` (`fp_exception.h:90-108`) returns a null pointer if building the message throws; printing it, or SWIG's `PyErr_SetString`, dereferences null. A fallback string is needed (also the plan's ST.7 item, F1 step 6) | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f): a fixed fallback string; no test (building the message can't be made to throw in-process) | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 152 | `setup_linear_inputs` of `MultiScattRtDriver` and `TwostreamRtDriver` turn the linearization flags on (and set `layer_vary_number`) before their capacity checks: a throw leaves linearization on with stale inputs (low) | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 153 | `range_check` (`fp_exception.h:150-167`) rejects `Val == Max` while its message calls Max the maximum allowed: `range_check(sza, 0.0, 90.0)` rejects 90 and says 90 is allowed (seen outside the listed sites) | none (read) | FT9 step 4e, 2026-12-08, an opus reader; the lead read the code of 141, 142 and of 92's cause | **fixed: the message** ("must be less than"), not the condition: of 170 callers nearly all check an index against a size and need the maximum excluded (FT9 step 4f); the double bounds that may exclude a valid value are row 163 | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 154 | `ArrayAd::operator==` (`array_ad.h` about line 413) compares values and Jacobians as Blitz expressions even when the shapes differ: two `ArrayAd`s with different numbers of variables abort in Debug (`bounds.h:94`) and read out of bounds in Release; it should return false | a comment in `array_ad_test.cc` (case `equality`); not called (a crash) | FT9 step 4a, 2026-12-08, a sonnet sub-agent | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 155 | `Printable::print_parent()` (`printable.h`) always returns "blah", the buffer's seed: the `OstreamPad` flushes only when destroyed, after `os.str()` is taken. The concrete effect of the plan's "blah seed" item (F1 step 6, ST.7), which had no row | snapshots `printable/print_parent/*` held "blah" (labelled); now `printable/print_parent` checks the padded text (failed first: `blah != "    Test"`), and `printable/print_short_text` | FT9 step 4a, 2026-12-08, a sonnet sub-agent | fixed (F0 step 9: the pad is destroyed, so flushed, before the string is taken; the buffer starts empty) | `74339e62` | candidate; **left out** (the maintainer, 2026-12-25) |
| 156 | `PCARt`'s Jacobian is corr x (J_2S + J_FO) and leaves out d(corr)/dx (`pca_rt.cc` about line 409), which the PCA routines provide | FT4's PCA tests (the routines' derivatives); `pca_rt` cases hold today's Jacobian | FT4, 2026-12-08 | **accepted** (2026-12-18: `PCARt`'s class comment says so and names #132); **ruled 2026-12-08: today's behaviour is "correct" for the modernization**; a JPL issue for a scientist (`issues_to_file_2026-12-08.md`, issue 2), looked at after the plan; JPL issue #132 filed 2026-12-08 | | no (the maintainer, 2026-12-25) |
| 157 | The gas optical depth's Jacobian with respect to the surface pressure agrees with finite differences only to 5e-4 (the single scattering albedo to 1.4e-3); every other column to 1e-6. Finite differences always differ somewhat from the chain rule, but this is two orders worse than the rest | `derivative_all` (a wider tolerance on that column) | FT3, 2026-12-07 | **accepted** (the maintainer 2026-12-13, triage T14; 2026-12-18: the reason by `AbsorberAbsco::tau_gas_der` and beside `derivative_all`'s tolerance); **understood (F0 step 9, 2026-12-10), for the maintainer to accept**: not the step and not a kink at the finite difference: forward and central differences agree from h = 1 Pa to 0.01 Pa and the difference stays (4.8e-4, 7.7e-4, 1.0e-4 at 13000, 6200, 4820 cm^-1). `AbsorberAbsco::tau_gas_der` differentiates the exact layer integral (the integrand at the layer edges times the edges' derivatives), the finite difference Simpson's rule on sublayer points that move with the surface pressure; they differ by the derivative of the quadrature error, which shrinks with more sublayers (40: 3.0e-4, 4.4e-4, 4.5e-5; 160: 1.2e-4, 2.4e-4, 1.5e-5), slowly, as kinks of the tables' pressure interpolation inside sublayers would make it. No code error; the SSA follows the optical depth. `script/bug_hunt/surface_pressure_fd_probe.py` | | no (the maintainer, 2026-12-25) |
| 158 | Print text: `AbsorberVmrScaled::print` writes "AbosorberVmrScaled\n" (misspelt, `absorber_vmr_scaled.cc:79`); `AbsorberVmrScaled` and `TemperatureOffset::print` (`temperature_offset.cc:96`) end with a newline, which the other prints don't | snapshots in `absorber_test.cc`, `pressure_test.cc` (labelled) | FT9 step 4b, 2026-12-08, a sonnet sub-agent | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **left out** (the maintainer, 2026-12-25) |
| 159 | `aerosol_parameter_uncertainty()` of `AerosolExtinctionImpBase` and `AerosolPropertyImpBase` (`aerosol_extinction_imp_base.h:50-56`, `aerosol_property_imp_base.h:55-61`) allocates the result for every coefficient and fills only the rows of the covariance: before a covariance is set it returns uninitialized memory (a sum of -2.9e234 seen). `AbsorberVmrScaled::scale_uncertainty` guards this | `aerosol_test.cc` checks only the size until a covariance is set | FT9 step 4b, 2026-12-08, a sonnet sub-agent | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 160 | `Meteorology::interpolate_to_grid` (`meteorology.cc:96`) takes `pressure_levels().begin()` and `.end()` from two calls; `ExampleMetFile::pressure_levels()` returns a new array each time, so `LogLogInterpolate`'s loop never meets its end: `specific_humidity(grid)`, `vmr(species, grid)`, `temperature(grid)` abort in Debug ("dereference invalid iterator") with `ExampleMetFile` | tested through a double that keeps one array; the abort not tested (a crash) | FT9 step 4b, 2026-12-08, a sonnet sub-agent | **fixed** (FT9 step 4f, 2026-12-08), with a test beside the class that failed or crashed first | FT9 4f commit | yes (same code on `maintain_1.12`; small); **ported** 2026-12-25, `815b6809` |
| 161 | `IlsGrating::apply_ils` (the `ArrayAd` form) with no variables at all aborts in Debug: `integrate()` slices an empty Jacobian. `AerosolOptical::pf_mom(wn, ArrayAd frac)` with a constant `frac_aer` aborts the same way | `ils_grating/no_variables` and `aerosol_optical/pf_mom_constant_fractions` (the value against the plain array form). Failed first: Blitz SIGABRT in both ("Slice is out of range", "Bad array slice") | FT9 step 4f, 2026-12-08 (an opus sub-agent, while fixing) | fixed (F0 step 9: `IlsGrating::integrate` adds Jacobian rows only when the input has a Jacobian; `pf_mom` slices the fractions' Jacobian only when they have one. Siblings: `IlsFastApply`'s loop runs over the variables, none for a constant input; `OpticalPropertiesImpBase::aerosol_phase_function_moments_portion` slices the aerosol fraction's Jacobian the same way but gets it from `aerosol_fraction()`, whose result always has a Jacobian array (read, not tested)) | `dc71d14f` | candidate; **ported** 2026-12-25, `815b6809` |
| 162 | The cache keys of `OpticalPropertiesImpBase` are shared between `aerosol_phase_function_moments_per_particle`, the aerosol portion and the total: calling the first directly with new sizes can make the next portion call with those sizes return a stale portion (bug 142's neighbour) | `optical_properties/phase_function_caches_kept_apart`. Failed first: the aerosol portion for 5 moments had 3 rows, the total for 4 moments 3 rows | FT9 step 4f, 2026-12-08 (an opus sub-agent, while fixing) | fixed (F0 step 9: the aerosol portion and the total have their own cache sizes, set once the computation has succeeded (so one that throws, as the total's normalization check, isn't taken as done); a protected `clear_phase_function_caches()` resets all of them and the arrays, used by the five places that reset the per-particle sizes (`OpticalPropertiesInitBase` (3), `OpticalPropertiesLsi`, `OpticalPropertiesPca`), so a re-initialized object recomputes. The portion's old condition (scattering size compared only with a helper) dropped) | `036a259d` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 163 | Double bounds that exclude a value that may be valid (`range_check` excludes the maximum): `refractive_index.cc:30,69` rejects an interpolation value of exactly 1 (the layer top); `solar_doppler_shift_polynomial.cc:127` rejects latitude 90 (the north pole); the RT drivers reject sza and zenith 90 and azimuth 360; `chisq_convergence`'s dropf rejects 1. To look at, not changed | `refractive_index_classes/layer_ends`, `solar_doppler_shift_polyomial/range_ends`, `chisq_convergence/drop_factor_range`, `l_rad_rt_lambertian/azimuth_360`, `lidort_rt_test.py::test_azimuth_360` (single and multi view); each checks an end of the range against its equivalent (interpolation 1 = the level, azimuth 360 = 0) and that a NaN is still refused. Failed first: "Out of range error ... Value: 1" (and 90, 360 and dropf 1 likewise); the NaN cases trapped (SIGFPE: `range_check`'s `<` raises a floating point exception on NaN when traps are on) | FT9 step 4f, 2026-12-08 (an opus sub-agent, while fixing) | fixed (F0 step 9: decided from the documented ranges: the interpolation value 1, latitude +-90, solar zenith 90 and azimuth 360 in the Doppler shift, dropf 1, and the RTs' relative azimuth 360 (LIDORT and VLIDORT accept [0, 360]) are valid and now taken, with a new `range_check_inclusive` (NaN refused with `!=`, which raises no floating point exception). Kept: the RTs' solar zenith < 90 (LIDORT refuses 90: "should be < 90") and viewing zenith < 90 (LIDORT accepts 90, but framework code may divide by its cosine: question for the maintainer; F1 phase end, triage T19: the viewing zenith stays < 90, one `check_view_zenith` with a message that says why, `lidort_rt_test.py::test_viewing_zenith_out_of_range`). `RadiantDriver`'s solar zenith the same. **Behavior change** (release notes)) | `8eeebad7`, `424a0430` | candidate; **left out** (the maintainer, 2026-12-25) |
| 164 | `OutputHdfIterationHelper::add_iteration` (`output_hdf_iteration.cc:48,53`), when a later iteration's array is smaller than the first, builds `RectDomain<D-1>(lower, dt.shape())`; a `RectDomain`'s upper bound is inclusive, so the destination is one larger in each dimension: a 2x3 iteration then a 1x2 one aborts in Debug ("Incompatible shapes (2,3) (1,2)") | `output_hdf_iteration/smaller_iterations` (2x3, then 1x2, then 3x1: smaller in one dimension and bigger in the other). Failed first: SIGABRT (the shapes' mismatch); `bigger_iterations`' comment about this bug dropped | FT9 step 4c, 2026-12-08, a sonnet sub-agent | fixed (F0 step 9: the destination domain ends at `dt.shape() - 1`, a `RectDomain`'s upper bound being included) | `98a7a292` | candidate; **ported** 2026-12-25, `6a74f5ba` |
| 165 | Jacobian widths can mix (JPL #63): `AerosolOptical` keeps `nvar` from the state vector's notification (`aerosol_optical.h:28,162`) and sizes its cache with it, and a holder whose state vector is destroyed gets no `notify_remove` (`observer.h:187`, an empty destructor) and keeps the old width; mixed widths then reach `AutoDerivative::operator+=` (`auto_derivative.h:331-333`), which has no size check outside `BZ_DEBUG`. refractor-muses isn't affected (read 2026-12-25): it has no `AerosolOptical`, and makes a new state vector and forward model objects for each step | `twostream_rt_smaller_state` | The review of the old JPL issues, 2026-12-08 (refractor-framework-ac, read only) | **fixed** in FD1, 2026-12-29: the number of variables is the one of the inputs | | no (the maintainer, 2026-12-25: the fix is FD1's) |
| 166 | `StandardForwardModel::radiance` passes `Skip_jacobian` only to the RT (`standard_forward_model.cc:76`, checked by the lead): the spectrum effects and the instrument never see it, so `FluorescenceEffect` widens the spectrum again and the ILS convolves every Jacobian column in a call that asked for none (JPL #83). A cost, not a wrong number. Bug 31 is the reverse direction | none | The review of the old JPL issues, 2026-12-08 (refractor-framework-ac, read only) | **fixed** in FD4, 2026-12-29 (`76316677`): the instrument gets `Skip_jacobian`; what a spectrum effect adds is dropped (was: open (FD4: ruled 2026-12-08, plan FD4 "Also for FD4 (the old JPL issues)": pass `Skip_jacobian` to the spectrum effects and the instrument. 165 with FD1, 167 FB, 168 F0 step 9 (done). Status corrected by F0 step 9a's triage: it said a question for the maintainer)) | | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 167 | `Time::time_pgs` adds a constant to a TAI93 count (`fp_time.h:57`), so a time is off by the leap seconds since 1993 if the value is meant as UTC; `time_iet` (:63-64) is a sibling (JPL #40; the review's §5 suspicion, FB) | none (FB probe) | The review of the old JPL issues, 2026-12-08 (refractor-framework-ac, read only) | open (165 with FD1; 166 a question for the maintainer; 167 FB; 168 F0 step 9) | | no (the maintainer, 2026-12-25) |
| 168 | `creator/aerosol.py:25` declares `reference_wn = param.Scalar(int, default=1e4 / 0.755)` (checked by the lead): a float set in a configuration raises `ParamError` (`param.py:99-100`), while the float default is never checked. No configuration sets it today | `factory_creator_aerosol_test.py::test_aerosol_optical_reference_wn` (a float set reaches the C++ object; failed first: the `ParamError`) and `factory_creator_test.py::test_creator_defaults_pass_their_check` (every default of every creator against its own check; failed first on this one and a sibling) | The review of the old JPL issues, 2026-12-08 (refractor-framework-ac, read only) | fixed (F0 step 9: `Scalar(float)`. The sibling: `CrossSectionTableAscii.conversion_factor` is `Scalar(float, default=1)`, an int default; now `1.0`) | `10bc926c` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 169 | `PCARt` truncates the wavenumber to an int in its four per-bin loops (`pca_rt.cc` about lines 290, 313, 391, 426: `int dom_wn = wavenumbers(grid_idx)`). Latent: with the test configuration (optical properties passed in, an albedo without slope) the exact and truncated wavenumbers agree to 12 digits; a wavenumber-dependent ground or solar term would show it | `pca_rt/full_calculation_exact_wavenumber` (an albedo slope of 0.01; the full calculation against LIDORT plus the first order at each exact wavenumber, values and Jacobian; failed first: 2.3e-4 in the value, 0.023 in the Jacobian). The snapshot `pca_rt/full_calculation_and_accessors/stokes_and_jacobian_jacobian` held the bug: its column 36 (the A band albedo slope) changed by up to 0.0225 of 6.65 at the 11 non-integer wavenumbers, nothing else | FT9 step 4d, 2026-12-08 (a sonnet sub-agent) | fixed (F0 step 9: the wavenumber is a double in the four loops) | `9cc137d7` | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 170 | `StrategyExecutor` (`executor/strategy_executor.py:120`, read by the lead): `if not hasattr(solver, "problem") and not hasattr(solver.problem, ...)` should be `or`: a solver without `problem` raises `AttributeError` instead of logging and returning | `executor_retrieval_test.py::test_strategy_executor_update_covariance_solver_without_problem` (now also a problem that is not a MAP one; failed first with the `AttributeError`) | FT9 step 5, 2026-12-08 (a sonnet sub-agent) | fixed (F0 step 9: `or`. The same test in `output/solver.py:88` is the positive one and right) | `3f841efd` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 171 | A simulation of a configuration that has a solver writes its atmosphere and state vector under `Simulation/Step_1` but its spectra under `Retrieval/Step_1/Initial/Spectrum`: `ForwardModelRadianceOutput` gets the solver whatever `simulation` is (`configuration_interface.py:190`, `output/radiance.py:39-45`) | `executor_retrieval_test.py::test_simulation_spectra_are_written_under_simulation` (now also the spectrum's values; failed first: no `Simulation/Step_1/Spectrum`); the snapshot `test_simulation_output_file_contents` regenerated: the six spectrum files moved from `Retrieval/Step_1/Initial/Spectrum` to `Simulation/Step_1/Spectrum`, byte for byte the same values | FT9 step 5, 2026-12-08 (a sonnet sub-agent) | fixed (F0 step 9: a simulation gives the spectrum output no solver. **Output file layout change** for a simulation of a configuration with a solver: release notes) | `c8dbfb5f`, `c6e9ce9e` | candidate (the same code on `maintain_1.12`; changes the layout of output files); **left out** (the maintainer, 2026-12-25) |
| 172 | `output/solver.py:82-85` (read by the lead) checks for `num_accepted` but creates `iteration_index`, so a second notification for the same iteration fails (variable exists) | `output_test.py::test_solver_iteration_output_twice_for_one_iteration` (now the second notification overwrites the first; failed first: NetCDF "String match to name in use" for `iteration_index`) | FT9 step 5, 2026-12-08 (a sonnet sub-agent) | fixed (F0 step 9: the check uses the name created, `iteration_index` (the file layout is unchanged). Every other check-then-create pair in `output/` uses one name) | `2991cf20` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 173 | `SpectralFitSampleGrid.clone()` (`director/spectral_fit.py:58`) calls the constructor without `sensor_name`: `TypeError` (may go with DR1) | `spectral_fit_sample_grid_test.py::test_spectral_fit_sample_grid_clone` (now the copy's class, coefficients and grid; failed first with the `TypeError`) | FT9 step 5, 2026-12-08 (a sonnet sub-agent) | fixed (F0 step 9: the sensor name is passed. The only other Python `clone()` in the package, `SpectrumEffectNone`'s, is right. DR1 removes `clone()` later) | `530f13d6` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 174 | The `LegacyConnorSolver` creator's solve wrapper (`creator/retrieval.py:340-341`) calls `orig_solve_func()` with no arguments when given three, which the C++ `solve` refuses; the no-argument branch passes the creator's values: inverted or dropped arguments (the right call form is the sub-agent's guess) | `factory_creator_retrieval_test.py::test_legacy_connor_solver_solve_wrapper_passes_given_arguments` (now the values passed through, by keyword, by position and mixed, and the errors for two or four; failed first with a `TypeError`: the wrapper took keywords only and passed none on) | FT9 step 5, 2026-12-08 (a sonnet sub-agent) | fixed (F0 step 9: the wrapper passes the three on in the C++ order (initial guess, a priori, covariance), by position or keyword; a wrong count is a `TypeError` with the old message. No other wrapper of a C++ function in the creators) | `5682e1bb` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `8b45e025` |
| 175 | `lib/Lua/lua_callback.i:39` calls `inspect.getargspec`, removed in Python 3.11: a Lua callback defined in Python fails in every Lua build (the fix is `getfullargspec`) | `lua_test.py::test_callback` fails in the `debug-lua` build; `lua_callback_test.py` (runs the `%pythoncode` without Lua; failed first: `AttributeError: module inspect has no attribute getargspec`, all 12 cases) | F0 step 2, 2026-12-08 (an opus sub-agent; the line checked by the lead) | fixed (F0 step 9: `getfullargspec`; with it the 6-argument call (`oj6`), the 10-argument one (`obj9.cast_type().` then `obj10`) and the two `raise "string"` fixed; not run in a Lua build) | `6022268a` | candidate; **ported** 2026-12-25, `f951001b` |
| 176 | `lua_test.py::test_config` gets a surface pressure of 102911.6 where it expects 96716.6249: a stale expected value or a change in the Lua configuration, not yet looked at | `lua_test.py::test_config` fails in the `debug-lua` build; the expected value corrected, it passes in `debug-lua` (2026-12-10, with `test_callback`, bug 175, which passes there too) | F0 step 2, 2026-12-08 (an opus sub-agent) | fixed (F0 step 9a: a stale expected value. 102911.609375 is the example met file's surface pressure for the configuration's sounding (`test/unit/data/in/common/met_example_data.h5`, `/Meteorology/surface_pressure`, sounding 2014090915251774), which the test Lua configuration takes as its apriori; 96716.6249 was the surface pressure of the OCO-2 test configuration (`config_oco2.lua`, its initial guess), which `7bad7fc5` (2017-08-28) replaced with the example L1B and met data without updating this test. An expected value that recorded the bug, changed) | 7ea58c56 (F0 step 9a) | candidate (test only; the same value is on `maintain_1.12`) |
| 177 | `lib/Support/blitz_array_serialize_support.h:62` typedefs `blitz_auto_derivative_array_5d` as `Array<AutoDerivative<double>, 15>`, so line 109's `BOOST_SERIALIZATION_SPLIT_FREE` registers rank 15 and a rank 5 `AutoDerivative` array has no serialization (latent: nothing serializes one today) | `blitz_array_serialize_support/auto_derivative_every_rank` (ranks 3 to 5; failed first to compile: "`blitz::Array<AutoDerivative<double>, 5>` has no member named 'serialize'") | F0 step 6, 2026-12-09 (the golden archive sub-agent; read again by the lead) | fixed (F0 step 9: the typedef is gone with the rank-generic Blitz serialization, bug 187, which takes `AutoDerivative<double>` up to rank 5 from `fp_blitz_serialize_types.h`) | `25007226` | candidate (the same line on `maintain_1.12`; latent); **left out** (the maintainer, 2026-12-25) |
| 178 | `lib/Support/boost_rational_serialize_support.h`: the include guard tests `BOOST_RATIONAL_SERIALIZE_SUPPORT_H` but defines `BOOST_RATIOANL_SERIALIZE_SUPPORT_H`, so the header isn't guarded (latent: a second inclusion in one translation unit redefines its templates) | `blitz_array_serialize_support_test.cc` includes the header twice (failed first: "redefinition of ... serialize(Archive&, boost_rational_int&, unsigned int)") | F0 step 6, 2026-12-09 (the golden archive sub-agent; read again by the lead) | fixed (F0 step 9: the `#define` names the macro tested) | `ccc4b23a` | candidate (the same line on `maintain_1.12`); **left out** (the maintainer, 2026-12-25) |
| 179 | The SWIG wrappers depended only on their own `.i` file: a change to a file one includes (the `swig_rules` typemaps, `fp_common.i`, another module's `.i`) left every old wrapper in place, so a typemap fix reached only the `swig_array` module itself (seen when the copied typemaps still crashed) | after touching `swig_rules/include/swig_array_inc.i`, `ninja -n swig_wrap` schedules every module (was 1, now 299) | F0 step 10, 2026-12-10 | **fixed** (2026-12-10): `SWIG_USE_SWIG_DEPENDENCIES` (CMake's UseSWIG takes SWIG's own list of included files) | `db035479` | yes: `58cd57cf` (2026-12-25) |
| 180 | The by-value and director-return `blitz::Array` typemaps set a `TypeError` on bad input and went on: a null numpy object (segmentation fault) or `to_blitz_array`'s `std::runtime_error` with no handler (`terminate`), e.g. `StateMappingScale(1.0, np.zeros((2, 2)))` | `swig_array_test.py::test_wrong_input_to_an_array_by_value_is_a_type_error`, `swig_director_test.py::test_override_returning_a_bad_array_is_a_type_error` | the skeleton's ST.3; reached here in F0 step 10, 2026-12-10 | **fixed** (2026-12-10): the skeleton's typemaps (`277b657`) return or throw `PythonException` | `db035479` | yes: `58cd57cf` (2026-12-25); the checks only |
| 181 | `skip_weak_ptr_handling(true)` left the marks of the previous archive in place (stale marks) | none in framework (nothing calls it; the skeleton's test needs its sample classes) | the skeleton's ST.5 | **fixed** (2026-12-10) with the skeleton's `serialize_function.cc` (`277b657`) | `db035479` | no (the maintainer, 2026-12-25) |
| 182 | `.json` shelves: dictionary keys that aren't strings don't round trip (`{3: "x"}` read back as `{"3": "x"}`): `swig_shelve.py` calls `jsonpickle.encode`/`decode` without `keys=True` (jsonpickle 4 warns that the default changes in 5.0.0) | `swig_shelve_test.py::test_json_shelve_non_string_keys` (failed first: the int, float and tuple keys came back as strings; also reads a shelf in the old form) | plan step 9 table (geocal's jsonpickle row), 2026-12-10 | fixed (F0 step 9: `keys=True` on both sides; the golden `pressure_sigma.json` is unchanged and still reads) | `fc7336ac` | candidate (the same code on `maintain_1.12`); **left out** (the maintainer, 2026-12-25) |
| 183 | `swig_rules/lib/serialize_shared_ptr.h` has no include guard: a second inclusion in one translation unit fails to compile (redefinitions of `version<boost::shared_ptr<T>>` and its `save`/`load`). Siblings without a guard: the test fixtures `fluorescence_fixture.h`, `ground_fixture.h`, `pca_fixture.h` (a second inclusion redefines the fixture class) | `generic_object_map_test.cc` includes it a second time after `fp_serialize_support.h`; `fluorescence_effect_test.cc`, `ground_lambertian_test.cc` and `pca_binning_test.cc` include their fixture twice (each failed first to compile: "redefinition of") | plan step 9 table (skeleton F1.2) | fixed (F0 step 9: `#pragma once`, its Boost includes and those of `weak_ptr_serialize_support.h` inside `SWIG_HAVE_BOOST_SERIALIZATION`, no `<iostream>`, as geocal's `9132d908a`; the three fixtures `#pragma once`) | `6c275ea8` | candidate (the same headers on `maintain_1.12`); **left out** (the maintainer, 2026-12-25) |
| 184 | Concrete classes derived from a serialized interface that have no serialization of their own, so an object holding one can't be written or pickled ("unregistered class"), as bug 62 was: `ApplyInstrumentUnits` (`InstrumentCorrection`), `SpectrallyResolvedNoise` (`NoiseModel`), `Level1bAverage`, `Level1bScaleRadiance` (`Level1b`), `IlsFastApply` (`Ils`), `AerosolPropertyRhHdf` (`AerosolPropertyImpBase`), `ChisqConvergence` (`ConvergenceCheck`), `RadiantDriver` (`RadiativeTransferSingleWn`), `CompositePerturbation`, `NLLSSolverLM`, `OssForwardModel`, the eight NLLS test problems (`BrownNLLSProblem` ...), and `GenericObject`s `PCABinning`, `OssRetrievalFlags`, the `Oss*` interface classes, `StringVectorToChar`. None has `%pickle_serialization`, so the smoke pickles don't see them | C++ `serialize_all/round_trip_implementation` and `round_trip_solver`: new table entries for the group 1 classes and `BadSampleNoiseModel` (each with a value check: the correction, the uncertainty, the radiance, `apply_ils`, the optical properties, the convergence step), the two noise wrappers around a test-only serialized `SqrtNoiseModelTest`; failed first, all eight "unregistered class". Their golden files `class/<name>.bin.gz` (new, written with `REFRACTOR_GOLDEN_FILTER`; no existing golden file changed). Python `swig_smoke_test.py::test_pickle[...]` (the `.i` files have `%pickle_serialization`): `ApplyInstrumentUnits`, `IlsFastApply`, `AerosolPropertyRhHdf`, `ChisqConvergence` failed first ("unregistered class"); `Level1bAverage`, `Level1bScaleRadiance` are new cases (factories in `swig_smoke_table.py`) | F0 step 9 batch 2, 2026-12-10 (the sibling scan of bug 62) | **fixed for group 1** (F0 step 9a, ruling 7): `serialize()` (base and members), a private default constructor where there was none, `FP_EXPORT_KEY`/`FP_IMPLEMENT`, `%pickle_serialization`. `IlsFastApply` writes its complex FFT as real and imaginary parts and remakes the GSL tables on load (split save/load; the destructor now allows null tables). `ChisqConvergence` qualifies: `ConnorSolver` and `ConnorSolverMAP` (both serialized) hold a `ConvergenceCheck`, and the solver tests give them a `ChisqConvergence`. Sibling, not in the list: `BadSampleNoiseModel` (the other `NoiseModel` wrapper), done the same way. On the way: `Level1bAverage` and `Level1bScaleRadiance` were abstract in Python (their `.i` didn't declare `number_spectrometer`: "No constructor defined"), and `Level1bAverage` took no list until its `.i` imported `level_1b_info.i` (the `vector_level1b` type is still unusable, bug 69). **Not serialized:** `RadiantDriver`, although `LsiRt`, `HresWrapper` and `PCARt` (serialized) hold a `RadiativeTransferSingleWn`: nothing makes one (no `.i`, no Lua, no test, no caller in framework or refractor-muses' source), and it is broken by reading: bug 216. **Groups 2 to 4 stay without (ruling 7)**: group 2, the solver objects (`NLLSSolverLM`, `CompositePerturbation`): made for a retrieval and run where they are made; nothing serialized holds a solver of this kind or a `Perturbation` (the configuration fixtures hold a `ConnorSolver`). Group 3, the eight NLLS test problems: the fixed test functions of the solver tests, no data of their own to keep. Group 4, the helpers and OSS: `PCABinning` is `PCARt`'s per-calculation binning, which `PCARt` doesn't write; `StringVectorToChar` is a buffer for the OSS Fortran call; `OssForwardModel`, `OssRetrievalFlags` and the `Oss*` interface classes hold the OSS library's Fortran state, which lives in liboss (and OSS isn't built here). **Found by a rescan, not in the ruling** (for the maintainer): `HdfConstant` (`Constant`; a stub that ignores its file and returns -1 for everything), `AtmosphereLegacy` (`RtAtmosphere`), `PCAEigenSolver` (`GenericObject`) and the `Output` templates have no serialization either. **Settled (question 50):** `HdfConstant` deleted (F1 step 2b); `AtmosphereLegacy` goes at the end of FD; `PCAEigenSolver` and `Output` stay without, the reason in each class's comment (F1 phase end). Release note | `1fdd1bf3` | no (the maintainer, 2026-12-25) |
| 185 | Nested serialization loses `weak_ptr`s: the marks of which objects are in an archive were one process-wide set, cleared by every `serialize_write*`; a write in the middle of another (pickling a Python subclass object that holds a C++ object) cleared the outer write's marks, so the observer lists written after it came back empty (the observable no longer notified its observers) | `observer_test.py::test_serialized_observer_lists_after_a_nested_write` (bin, xml, string) and C++ `observer/observer_list_after_nested_write`, `concurrent_writes_keep_observer_lists`. Failed first: the state vector read back didn't update its pressure/grid (the C++ two-thread case: 20 of 20 bad for the map with the nested write) | plan step 9 table (skeleton F1.1) | fixed (F0 step 9: the skeleton's F1.1 as geocal's `a89754093`: a per-thread stack of mark sets, `PtrSerializeScope` (replacing `PtrSerializeLock` and its process-wide mutex) in each `serialize_write*`; the bottom set is used outside any write) | `4c151a5a` | candidate (the same code on `maintain_1.12`); **left out** (the maintainer, 2026-12-25) |
| 186 | An observer that registers itself in its `load()`, read from inside its Observable's observer list (the Observable is read first), registers before its entry of the list is read, so it is in the list twice and notified twice: `FP_OBSERVER_SERIALIZE` loads `olist` straight into the list. Latent in framework's own classes (the one `load()` that registers, `ChapmanBoaRT`'s through `init()`, registers caches that aren't serialized); the pattern is the skeleton's `ObserverExample` and downstream code | C++ `observer/observer_registered_in_load_once` (test-only `ObservableLoadTest`/`ObserverLoadTest` with `FP_OBSERVER_SERIALIZE`; also checks the rewrite is the same archive). Failed first: notified twice (`count` 2) | plan step 9 table (skeleton S5) | fixed (F0 step 9: the skeleton's `277b657`: `Observable::serialize` split, `load` reads the lists into temporaries and `merge_loaded` keeps the archive's order and adds the observers registered during the load that aren't there. Archive format unchanged: the golden archives match) | `696c96a5` | candidate (the same macro on `maintain_1.12`); **left out** (the maintainer, 2026-12-25) |
| 187 | Blitz serialization: `load` resized the target, which keeps its storage order, and read the values in memory order, so loading into a column-major array scrambled them (and into a reversed one read past the end of its memory); float, unsigned int, short and unsigned short arrays had instantiations but no `serialize()` (no `BOOST_SERIALIZATION_SPLIT_FREE` line). Latent: framework's column-major members are loaded into empty row-major arrays and converted in each class's `load` | `blitz_array_serialize_support/load_into_existing_storage` (failed first: the column-major 2-d and 3-d and the reversed targets came back scrambled) and `more_element_types` (failed first to compile: "`blitz::Array<float, 1>` has no member named 'serialize'", and the same for the other three types); the follow-up: `blitz_array_serialize_support/nonzero_base` (F0 step 9a; failed first: no exception for the four arrays, base 3, (0,-2), Fortran (1,1) and an `AutoDerivative` one with base 1) | plan step 9 table (skeleton R1.1, R3.2, P2) | fixed (F0 step 9: the skeleton's rank-generic `blitz_array_serialize_support.{h,cc}.sample` (one `save`/`load` template, one generic `serialize`, the type list `FP_BLITZ_SERIALIZE_TYPES`), with framework's `AutoDerivative<double>` (rank 5) in the project-owned `fp_blitz_serialize_types.h`; a loaded array is a new row-major array. The throw on a nonzero base was left for the maintainer, who ruled for it (ruling 6, 2026-12-10). Archives byte for byte the same: every golden `member/` and `class/` archive matches. The header no longer includes `auto_derivative.h` (two test files relied on it; release notes). Follow-up, F0 step 9a: saving an array with a nonzero base throws, the message naming the rank and base, as the skeleton and geocal do; the golden entry `member/blitz_double_1d_base_3` and its file are gone (the test above replaces it); no real class tripped it (golden, `serialize_all*` and the python shelve/pickle tests pass); release notes) | `25007226`, `2deebc4b` | candidate (the same code on `maintain_1.12`; latent, low priority); **left out** (the maintainer, 2026-12-25) |
| 188 | Copying an `Observer`, a `CacheInvalidatedObserver` or an `Observable` copied the self pointer (`this_obj`) or the observer list: registering a copy registered the original, and a copied Observable notified observers that never registered with it. Framework's one copy: `ChapmanBoaRT` registered copies of its caches (`BOOST_FOREACH(auto i, cache)`), which worked only because the copied `this_obj_` pointed at the original | `static_assert`s in `observer_test.cc` (none of the three copyable or movable). Failed first: the three assertions | plan step 9 table (skeleton R1.2) | fixed (F0 step 9: copy construction and assignment deleted in the three (which removes the implicit moves); `ChapmanBoaRT` holds its caches by `unique_ptr` and registers each one (`init_cache`); the `cache` members of the `PressureImpBase` and `TemperatureImpBase` directors are `%immutable` in their `.i` (SWIG's setter assigned). Trial build: nothing else in framework, its tests or its SWIG wrappers copied one. **C++ API change** (release notes)) | `5ad6cf49` | no (an API change; on `maintain_1.12` a fix would be copies that start unregistered) |
| 189 | A `ChapmanBoaRT` written again after reading has 3 more null entries in its atmosphere's cache observer list per round trip: its caches aren't serialized, so the atmosphere's weak pointers to them are written as null entries, read back as null and kept, and `load()` (`init()`) registers new caches. FT3 attributed it to the observer copies and the double registration (bugs 188, 186); fixing both left it unchanged. The archives grow, the values are right | C++ `observer/observers_outside_archive_not_written` (an `ObservableLoadTest` with an outside `ObserverLoadTest`, an outside and an expired cache observer writes the archive of one with none, text and binary; failed first, both) and `observer/null_entries_dropped_on_load` (reads `test/unit/data/in/observer/observable_null_entries.xml`, written by the code before the change, with its 3 null entries; written again it is the archive of no observers; failed first, both); `golden_archive/archive_with_null_observer_entries_reads` (the committed `class/PressureSigma` from before, kept as `test/unit/data/in/serialization/pressure_sigma_null_observer_entries.bin.gz`, reads and rewrites to the new golden file; failed before the regeneration); `serialize_all/round_trip_chapman_boa_rt` passes, no longer an expected failure, and `ChapmanBoaRT` is in the `round_trip_rt` table and has a golden file. Earlier try (d): `script/bug_hunt/observer_drop_null_on_load.patch` | F0 step 9 batch 2, 2026-12-10 (the cause read in the code after bugs 186 and 188 were fixed; not probed further) | fixed (F0 step 9a, ruling (e) of 2026-12-11: `FP_OBSERVER_SERIALIZE`'s save, so every Observable, writes only the entries whose observer is written in the same archive (`observer_entries_to_write`, `observer_serialize_support.h`, the same `is_ptr_serialized` test the `weak_ptr` save makes; an expired entry is left out too); `Observable::merge_loaded` drops null entries, so old archives still read and rewrite to a fresh write. 35 golden files changed (34 regenerated, `ChapmanBoaRT` new): only null observer entries removed, 301 in all (`script/bug_hunt/golden_xml_decode.py`, `golden_observer_xml_compare.py`); the configuration fixtures not regenerated, still read (`golden_archive_fixture`). `observer_null_entries_probe.py`: the atmosphere 1141218 bytes on every write. Release note. Before: ruling 8 (d), tried and not committed, broke the rewrite checks) | `56707b5f` | no (the maintainer, 2026-12-25) |
| 190 | More `clone()`s that map twice or drop the mapping (bug 21's kind, found by bug 122's search, read by a sub-agent, not run): `CloudFractionFromState` (`forward_model_with_cloud_handling.h`, the retrieval value with the mapping), `RamanSiorisEffect` (`raman_sioris.cc` clone), `Cloud3dEffect` (`cloud_3d_effect.cc` clone: now passes the mapped offset and slope, right, but shares the mapping object), `GroundCoxmunk`, `FluorescenceEffect`, `GroundLambertianPiecewise`, `GroundEmissivityPiecewise` (retrieval value, mapping dropped), `DispersionPolynomial` and `InstrumentDoppler` (mapped value, mapping dropped: an `AtIndexes` mapping is lost, so the clone retrieves every element); `AbsorberVmrLevel` is right except for `StateMappingScale`/`Offset`, whose `retrieval_state` ignores its input | none | F0 step 9, batch 3 (bug 122's search) | closed 2026-12-25, code deleted (`ff144c14`) (was with bug 21: `clone()` is deleted at F1 step 2b, DR1) | | no (the maintainer, 2026-12-25); a known problem in `RELEASE_NOTES_1.12.md` |
| 191 | `DispersionPolynomial`: the constructor that takes a `Unit` ignores its `Mapping` argument (`dispersion_polynomial.cc`, `UNUSED(Mapping)`, `init(Coeff)`), so a mapping given to it is dropped silently; `dispersion_offset()`/`dispersion_spacing()` (`dispersion_polynomial.h:42,49`, for `DispersionPolynomialOutput`) return `coeff(0)`/`coeff(1)`, the retrieval view, and their uncertainties come from the retrieval covariance: with the `StateMappingAtIndexes` of `disp_poly_flagged_create` (Lua) `coeff(0)` is the first *retrieved* coefficient, and `coeff(1)` is past the end when only one is retrieved. `print` indexes the mapped array by the retrieval size | `dispersion_polynomial/constructor_mapping` (all three constructors with a `StateMappingAtIndexes`). Failed first: the `Unit` constructor's mapping was "linear" and it retrieved 3 coefficients, not 2; `print` gave a wrong last coefficient ("(1, 2, 2)") for the two constructors that kept the mapping | F0 step 9, batch 3 (bug 122's search, checked by the lead) | partly fixed (F0 step 9a: the constructor with a `Unit` passes its mapping to `init`, and `print` ends with the mapped array's last element, not the one at the retrieval size. Siblings: every other constructor taking a `StateMapping` (the ground, aerosol, temperature, pressure-like, spectrum effect, instrument correction classes and the `ImpBase`s) passes it on; none other has `UNUSED(Mapping)`. **Open, a question for the maintainer:** `dispersion_offset()`/`dispersion_spacing()` and their uncertainties (the retrieval view and covariance); the same kind of question for `GroundLambertian::albedo_covariance` and `GroundEmissivityPolynomial`'s, which index the retrieval covariance by mapped offsets) | 2f88b61e (F0 step 9a) | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 192 | `GroundPiecewise::update_sub_state_hook` (`ground_piecewise.cc:72`) loops over `coefficient().rows()`, the retrieval size, to pair spectral points with the mapped coefficients: wrong for a mapping that changes the size (`StateMappingAtIndexes`, a basis matrix). No configuration does that today | `ground_lambertian_piecewise/mapping_changes_size` (a `StateMappingAtIndexes` retrieving 2 of 3 points: values, a state vector update, the gradient, and a mapping of the wrong size refused) and `ground_emissivity_piecewise/mapping_changes_size`. Failed first: the interpolation used the first two points only (0.25 for 0.3 at 1150 cm^-1, 0.75 for 0.7), and the wrong-size case aborted on a Blitz index assertion (Debug) | F0 step 9, batch 3 (bug 122's search, checked by the lead) | fixed (F0 step 9a: `GroundPiecewise::update_sub_state_hook` loops over the mapped values and throws when their number isn't the number of spectral points. Siblings: no other ground class pairs points with coefficients by the retrieval size (the polynomial and BRDF classes slice the mapped array); the two piecewise `clone()`s drop the mapping, which is bug 190 (DR1 deletes `clone()`)) | 7a996827 (F0 step 9a) | candidate; **ported** 2026-12-25, `d1aa5e3a` |
| 193 | `VLidortRtDriver` with nstokes 4 gives VLIDORT the b2 element with the same sign in both greek slots it fills (`vlidort_rt_driver.cc`, `greek_slot` 11 and 14, `derooij_elem` 5, sign +1), where VLIDORT's own F-matrix supplement documents GREEKMAT(L,N,12) = -b2 and GREEKMAT(L,N,15) = +b2 (`thirdparty/vlidort-2.8/vsup/vfzmat/vfzmat_Master.f90:148-157`, 1-based); the same comment gives b1 the minus sign framework already applies. If refractor's b2 follows the same convention as its b1, the (3,4) slot has the wrong sign and V (and through it U) is wrong for aerosols with nstokes 4; Rayleigh has b2 = 0. Read, not run: whether refractor's aerosol tables use that convention for b2 wasn't checked, and nothing compares nstokes 4 with a benchmark | none | F0 step 9 (bug 86's sibling search), 2026-12-10 | fixed (F1 phase end, 2026-12-27: the probe against `vfzmat` agreed in every slot but (3,4), whose sign was wrong; test: `vlidort_driver_test.cc` `greek_matrix_convention`; `script/bug_hunt/vlidort_greek_sign_probe.py`) | `424a0430` | no (2.0 only; `master` brought to agree after James has verified it) |
| 194 | `Printable::print_to_string()` and `Exception`'s constructor start their stream from the string "blah" with the put position at 0 (`printable.h`, `fp_exception.h`), so a print or message shorter than 4 characters keeps the rest of the seed: a print of "x" is "xlah", `Exception()` with nothing written says "blah", `Exception e; e << "x"` "xlah" (the plan's step 9 row "`blah` seed", ST.7; `print_parent` is bug 155). The other two parts of that row were already right here: the copy constructor streams the message in (`s_ << E.s_.str()`), and `what()` returns a fixed string on failure (FT9 step 4f) | `printable/print_short_text` (was the expected failure `serialize_all/print_short_text`; failed first: `xlah != x`), `fp_exception/short_message` (failed first: `abah`, `xlah`, `blah`, and `xlahyz` for a copy written to) | Plan step 9 table (ST.7); FT3(b) | fixed (F0 step 9: plain `std::ostringstream`, no seed) | `74339e62` | candidate; **left out** (the maintainer, 2026-12-25) |
| 195 | `InstrumentDoppler`, `FluorescenceEffect`, `RamanSiorisEffect` and `Cloud3dEffect` declare `print(std::ostream&) const`, which hides `SpectrumEffect::print(std::ostream&, bool)` instead of overriding it, so `<<`, `print_to_string()` and Python's `str()` print "SpectrumEffectImpBase" (the plan's step 9 row "`print` overrides that don't override"; bug 79 is the solar models' sibling). The other `-Woverloaded-virtual` sites: `ModelState::set` and its siblings (an overload on purpose), the SWIG directors of `SpectrumEffectImpBase` and `RadiativeTransferImpBase` (`%sub_state_virtual_func` declares `print(std::ostream&)`) and of `CacheInvalidatedObserver` (`cache_valid_flag`): warnings in generated code, no print reaches them | `serialize_all/print_spectrum_effect_overrides`, expected failures 4 (the failing test; now a plain check), and `raman_sioris/effect` (`<<`) | Plan step 9 table; FT3(b) | fixed (F0 step 9: the four declare `print(std::ostream&, bool) const override`, in the `.i` files too) | `22c26b96`, `6d4d9b23` | candidate; **left out** (the maintainer, 2026-12-25) |
| 196 | `director/oss_forward_model.py`: `OSSForwardModel` defines `__init__` twice; the first (no arguments, printing "OSS python default const") is replaced by the second when the class is made, so it is dead code (ruff F811, batch 1's question 3) | `oss_forward_model_test.py::test_oss_forward_model_defines_each_method_once` (an `ast` check of the module's classes). Failed first: "OSSForwardModel defines a method twice" | F0 step 9 batch 1 (ruff), triage 2026-12-10 | fixed (F0 step 9a: the dead `__init__` deleted; nothing changes at run time. Siblings: ruff finds no other method defined twice (its other F811 is an import in `bin/write_optical_properties.py`). The remaining `__init__` and `setup_grid` still `print` debug lines: left) | 3711a1fa (F0 step 9a) | candidate |
| 197 | `swig_smoke_test.py::test_every_class_accounted_for` fails in a Lua build: `NOT_IN_MODULE` listed the five Lua classes as "not built" unconditionally, so where they are built the stale-entry check fails. The OSS classes had the same pattern (an OSS build) | the test itself in the `debug-lua` build. Failed first: "NOT_IN_MODULE entries that are in the module or not in the .i files: [L2FpConfigurationLua, LuaCallback, LuaState, LuabindIterator, LuabindObject]"; passes in `debug-lua` since the fix (2026-12-10) | F0 step 9 closed (the lead's `debug-lua` run), triage 2026-12-10 (with 176) | fixed (F0 step 9a: the Lua and OSS classes go to `NOT_IN_MODULE` when their part isn't built, else to a new `NOT_SMOKE_TESTED` (in the module, tested by their own tests, not smoke tested), and the test checks those are in the module) | 14211ad0 (F0 step 9a) | no (the test is not on `maintain_1.12`) |
| 198 | `muses_osp.py:456`: `SpeciesOSP._co_star_filename`'s error for a missing covariance or constraint directory names `cbase_dir`, which isn't defined, so it raises `NameError` instead of its message (ruff F821, batch 1's question 3). Sibling: `climatology_base_dir`'s message has one placeholder for two arguments and drops the species | `muses_osp_test.py::test_missing_osp_directories_are_reported`. Failed first: "name 'cbase_dir' is not defined" | F0 step 9 batch 1 (ruff), triage 2026-12-10 | fixed (F0 step 9a: `cov_base_dir`, and the species in the climatology message. The file is deleted at F1 step 2b (DR8)) | adebaea3 (F0 step 9a) | candidate; **ported** 2026-12-25, `8b45e025` |
| 199 | `plot.py:41`: `plot_microwindows(..., show_residual=True)` divides by `uncert`, which isn't defined (`NameError`; ruff F821, batch 1's question 3); it means `meas_uncert` | `plot_test.py::test_plot_microwindows_residual` (Agg backend). Failed first: "name 'uncert' is not defined" | F0 step 9 batch 1 (ruff), triage 2026-12-10 | fixed (F0 step 9a: `meas_uncert`. The file is deleted at F1 step 2b (DR7)) | 1a98d3a4 (F0 step 9a) | candidate; **ported** 2026-12-25, `8b45e025` |
| 200 | `config/muses_simulation.py:227`: `MusesCaseDirectoryConfig.configure_atmosphere` calls `self.setup_atmosphere_profiles(atm_gas_list, atmosphere_column)`: `atmosphere_column` isn't defined (`NameError`; ruff F821, batch 1's question 3), and `setup_atmosphere_profiles` takes one argument (a profile getter; the local `atmosphere_profile` is the likely one) and reads `self.atm_gas_list` itself. Not a one-line fix | none (it needs a MUSES case directory) | F0 step 9 batch 1 (ruff), triage 2026-12-10 | closed 2026-12-25, code deleted (F1 step 2b; was: the file goes at F1 step 2b (DR8, the MUSES files)) |  | no (the maintainer, 2026-12-25) |
| 201 | `swig_shelve.py:44,52`: `to_db_type`/`from_db_type` have a Python 2 branch using `buffer` (undefined in Python 3; ruff F821, batch 1's question 3). Dead code behind `sys.version_info > (3,)` | none (unreachable) | F0 step 9 batch 1 (ruff), triage 2026-12-10 | open (code deleted: the sqlite shelf code goes at F5 step 8 (DR36)) |  | not applicable (dead code) |
| 202 | `factory/param.py:7`: `ParamError` derives from `BaseException`, so `except Exception` doesn't catch it (batch 1's question 3; a behavior change to fix) | `factory_param_test.py::test_param_error_is_an_exception` (was `test_param_error_is_a_base_exception`, which pinned the old base). Failed first | F0 step 9 batch 1, triage 2026-12-10 (question 3) | fixed (maintainer 2026-12-10: derive from `Exception`; release note. No `except Exception` in framework's Python sees one; refractor-muses' stub `param.pyi` still says `BaseException`, valid but less exact) | `74aa1a13` | candidate (a behavior change: only if wanted); **left out** (the maintainer, 2026-12-25) |
| 203 | The BRDF supplement masters never check their status: `Lidort_Brdf_Sup_Masters::run` and its VLIDORT twin call the Fortran and return without reading `brdf_sup_outputstatus` (`lidort_interface_masters.h:190`, `vlidort_interface_masters.h`), and `MultiScattBrdfDriver::setup_brdf_inputs` and `TwostreamBrdfDriver::calculate_brdf` don't either, so a BRDF supplement failure would go on with whatever the outputs hold. Read, not run: whether the BRDF masters can fail for inputs framework gives them wasn't checked | C++ `spurr_failure_message_test/brdf_supplement` (the LIDORT and VLIDORT supplements, plain and linearized, with a total white-sky albedo above 1) and `twostream_interface/brdf_supplement_failure_throws` (more beams than its arrays). Before the fix, run from Python: all four `run()` returned with status 4 and "Fatal error: Total White-sky albedo is > 1" in the outputs | F0 step 9a, bug 96's sibling search (read by the session) | fixed (F1 step 2a, ruling 31 of 2026-12-13): `run()` of each BRDF supplement reads its status and throws with the messages (templates `lidort_masters.h`, `vlidort_masters.h`, `twostream_masters.h`) |  | decide when fixed on 2.0 (the maintainer, 2026-12-25) |
| 204 | `OssMasters::init` called `cppinitwrapper` once. liboss's results after the first initialization in a process differ from those after any later one (MUSESCI-1240): against refractor-muses' `MusesOssHandle`, which initializes twice the first time, the radiance was 1.2e-5 off (relative to its largest value), the temperature Jacobian 2e-4, the cloud pressure Jacobian 1.4e-2; reproduced with `MusesOssHandle` itself (`script/make_oss_reference.py --single-init`) | `oss_interface/matches_refractor_muses` (the suite's first case) | F0 step 2a (the step's check 2) | fixed (`init` calls `cppdestrwrapper` and `cppinitwrapper` twice the first time in a process, once after; the reference is then matched to float round off) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 205 | `OssMasters::run_fwd_model` sized `xk_em` and `xk_rf` by the initialization's `num_surf_points`, but liboss declares them `(n_sfgrd, n_channel)` with `n_sfgrd` the surface grid passed to the call (read from `cppwrapper.mod`): a longer grid wrote past the arrays, a shorter one gave the columns at the wrong stride. `OssForwardModel` passes the same number both times, so only a direct user of `OssMasters` saw it. Siblings: no input array's size was checked against the counts given to the Fortran (levels, gases, surface and cloud grids), and arrays went by data pointer whatever their layout | `oss_interface/surface_grid_size` (52 columns where 42 were written), `oss_interface/input_sizes_checked` | F0 step 2a (the step's check 1) | fixed (sized by the grid passed; the sizes checked, an `Exception` otherwise; contiguous copies when needed) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 206 | `OssForwardModel::radiance` reversed the pressure and temperature profiles for OSS (surface first) but not the VMR profiles, so each gas went in upside down (the radiance 1e16 off in the test); and it took the Jacobian columns of the retrieved levels at OSS's level index, while `OssRetrievalFlags` holds framework's (top first; the creator computes them from framework's pressure grid) | `oss_forward_model/radiance` (63 failed checks with the VMR order and level index put back, the other fixes kept) | F0 step 2a | fixed (every profile asked for in `DECREASING_PRESSURE` order; the level index mapped to OSS's, with a range check, and the ground flags range-checked too) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 207 | The creator `OssForwardModel` (`factory/creator/forward_model.py`) found each retrieved level with `bisect(fm_press, press)`, which for a level on the grid gives the index after it: every temperature and gas level one too high, the surface level past the end | `factory_creator_forward_model_test.py::test_oss_forward_model_creator_builds` (OSS variant) | F0 step 2a | fixed (the nearest level, `fm_level_index`) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 208 | The same creator's `ground_flags` gave a retrieved ground's flags as `np.ones(n)`, the index 1 for every point, where `OssRetrievalFlags` takes the indexes of the points retrieved (the commented-out line it stands for is `np.where(used_flag)[0]`). Bug 50's test had taken the ones as the expected value | `test_oss_forward_model_creator_ground_flags_not_retrieved` (every build; failed first against the installed creator) | F0 step 2a | fixed (`np.arange(n)`) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 209 | `OssForwardModel` with channel domains: `spectral_domain(i)` returned every OSS channel and `num_channels()` was 1, while `radiance(i)` returns sensor `i`'s channels, so `radiance` threw ("Spectral domain and range aren't the same size"). `OssFixedOutputs::sensor_spectral_point` was declared and never filled | `oss_forward_model/radiance` | F0 step 2a | fixed (`init` fills `sensor_spectral_point`; `spectral_domain(i)` is it, `num_channels()` the number of domains) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 210 | `OssForwardModel`'s constructor took the absorbers as `std::vector<...>&` (non-const), which SWIG binds only to a `vector_absorber_vmr`, so its creator, which passes a list, could never build the object (`TypeError`) | `test_oss_forward_model_creator_builds` (OSS variant) | F0 step 2a (DR7's creator test) | fixed (`const&`, in `.h`, `.cc`, `.i`) | a2997ed5 | candidate (the same code on `maintain_1.12`, not built there either); **left out** (the maintainer, 2026-12-25) |
| 211 | `OssForwardModel`'s gas Jacobian columns are OSS's `xkOutGas`, derivatives with respect to the log of the VMR, put into the Jacobian of whatever state the absorber has (`AbsorberVmrLevel` with the default linear mapping wants the derivative with respect to the VMR: a factor 1/VMR off). refractor-muses converts (`dlog_vmr_dvmr` in `muses_radiative_transfer_oss.py`) | none yet | F0 step 2a (read, not run) | fixed (F1 phase end, 2026-12-27: the chain rule through the state vector's Jacobian; test: `oss_forward_model_test.cc` `jacobian_by_the_state_vector`, `state_vector_that_does_not_fit`) | `424a0430` | candidate (the same code on `maintain_1.12`, not built there either) |
| 212 | Enums without a fixed underlying type took values that are none of theirs: an int from Python (SWIG casts it unchecked) or a cast outside the enum's range is undefined behavior, so the defensive "unknown value" branches (`PCABinning`'s method, `LinearInterpolate`'s and `LinearInterpolateAd`'s out-of-range behavior, `IterativeSolver::status_str`, `CostFunc::message_str`, `LRadDriver`'s pseudo-spherical mode, `FpLogger::flush`'s level, `HdfFile`'s mode) were undefined too; UBSan stopped three suites ("load of value 99, which is not a valid value for type ...") | `pca_binning`, `linear_interpolate/argument_checks` and `auto_derivative_argument_checks`, `cost_func/iterative_solver_status` (FT9's tests, failing under UBSan); `cost_func/cost_func_and_diff`, `hdf_file/unknown_mode`, `l_rad_driver/unknown_ps_mode_is_detect` (new, failed under UBSan; `unknown_mode` also on its message), `fp_logger/unknown_level` (new; passed before: UBSan checks only an enum loaded from memory) | F0's sanitizer run (2026-12-10) | fixed (the 16 public enums given `: int`, in the headers and the `.i` files that repeat them; `HdfFile`'s unknown mode error says which) |  | no (the maintainer, 2026-12-25) |
| 213 | `HdfFile` leaked HDF5's copy of every variable length string it read: `read_field<std::string, D>` (each rank, whole and hyperslab) and `read_attribute<std::vector<std::string> >` read into `char*` arrays and never reclaimed the strings (HDF5 leaves them to the caller). `LsiRt` reads its tables this way (the `lsi_rt` leak). LeakSanitizer is conservative and saw it only when later test cases had run (stale copies of the pointers hid it: `hdf_file/write` alone reports nothing, followed by `write_scalars_and_int64`, added in FT9 step 4a after FT8's sanitizer run, it does) | `hdf_file/variable_length_strings_freed` (heap measured with `mallinfo`: 15.7 MB grown before the fix in Debug; LeakSanitizer 14 MB) | F0's sanitizer run (2026-12-10) | fixed (`HdfVlenStrings`, a buffer that reclaims the strings with `H5Treclaim` when it goes out of scope, also when the copy throws; an element never written, a null pointer, reads as an empty string instead of undefined behavior) |  | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 214 | `HdfFile::read_attribute<std::vector<std::string> >` on a fixed length string attribute read it into an array of `char*`: the characters were taken as pointers (a crash or garbage), and strings longer than a pointer wrote past the array | `hdf_file/fixed_length_string_vector_attribute` (heap-buffer-overflow under ASan, "corrupted size vs. prev_size" in Debug) | F0's sanitizer run (2026-12-10), the sibling read paths of bug 213 | fixed (fixed length strings read into a character buffer, each ending at its first NUL, trailing spaces removed as the other string reads do) |  | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `6a74f5ba` |
| 215 | `Level1bAverage::radiance` (`level_1b_average.cc`) takes the first `Level1b`'s radiance as `Array<double, 1> rad(t.data())`, a reference, and adds the others into it: when the first one hands out its own storage (`Level1bCache` returns its stored `SpectralRange`), each call changes that `Level1b`'s radiance, and the average drifts call by call (run: the cache's first values 6.28e19, the average 9.43e19, then 1.10e20, and the cache itself 1.10e20) | C++ `level_1b_average/first_level_1b_not_changed` (a `Level1bCache` first, the average asked twice per band; failed first: the cache's radiance changed and the two calls differed, in all three bands; the first call matched the mean); `script/bug_hunt/level_1b_average_aliasing_probe.py` | F0 step 9a, 2026-12-11 (reading `Level1bAverage` for bug 184) | fixed (F0 step 9a, 2026-12-11: the sum starts from a copy. Siblings: `Level1bScaleRadiance` makes a new array (`rad.data() * scaling`) and passes the uncertainty through unchanged; no other `Level1b` wraps another; the C++ and Python callers of `Level1b::radiance` (`Level1b::signal`, `ObservationLevel1b`, `DispersionFit`, `ErrorAnalysis`, the creators, the output) only read it. `Level1bCache` still hands out its storage, by design. Release note) | `bb51180c` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `d1aa5e3a` |
| 216 | `RadiantDriver` (`radiant_driver.cc`, `radiant2.8_direct.F90`) looks broken, by reading only: `rad_init` allocates `l_tau` as (2, 100) but the C++ makes `l_tau_in` a (100, 100) view of it; `rad_cleanup` declares its first two arguments `type(c_ptr), intent(out)` without `value`, so it reads the C++ data pointer as the address of a `c_ptr`, and the shape the destructor passes back for `l_tau` is (100, 100) again. Nothing makes a `RadiantDriver` (no `.i`, no Lua, no test, no caller in framework or refractor-muses' source) | none (read; not run) | F0 step 9a, 2026-12-11 (bug 184, ruling 7's check of `RadiantDriver`) | closed 2026-12-25, code deleted (F1 step 2b) | | no (the maintainer, 2026-12-25) |
| 217 | `StateMappingGaussian::mapped_state` (`state_mapping_gaussian.cc`) sized its result for the coefficients' derivatives alone, so a pressure with derivatives (attached to a state vector) and coefficients without (an aerosol shape not retrieved) threw "Size of gradient in AutoDerivative doesn't match ... destination is 0 and size of source is 47". Shown by bug 55's change: `ConnorSolverMAP`'s creator sets the state vector (a priori and covariance), so the processed example's pressure now has 47 derivatives, and `factory_creator_aerosol_test.py::test_aerosol_optical_reference_wn` (a new `AerosolShapeGaussian` on that pressure) failed in `check_all` | that test (failed after `ac3d9c90`, passes); C++ `state_mapping_gaussian/pressure_with_derivatives` (failed first: the same exception; also both with derivatives) | F0 step 9a, 2026-12-11 (check_all after bug 55) | fixed (F0 step 9a: the result takes the larger count of the coefficients', the pressure grid's and the surface pressure's derivatives. Siblings: no other state mapping reads the pressure; the `ArrayAd` sized from one input elsewhere (`altitude_hydrostatic.cc`, `aerosol_property_hdf.cc`, ...) fill from that same input) | `fa4a2488` | candidate (the same code on `maintain_1.12`); **ported** 2026-12-25, `d1aa5e3a` |
| 218 | `OpticalPropertiesImpBase::surface_blackbody_` (`optical_properties_imp_base.h`) is never set (nothing assigns it) and an `AutoDerivative<double>`'s default constructor leaves the value uninitialized, but it is serialized: the archives of `OpticalPropertiesWrtRt` and `OpticalPropertiesWrtInput` hold whatever was in memory (the committed golden files 4.65e-310 and 6.01e-154, a fresh write here 12700.7 and 0.989). One reason these two entries are marked machine dependent ("optical properties computed at construction") | none yet (seen comparing the golden XML for bug 189) | F0 step 9a, 2026-12-11 (bug 189's golden regeneration) | fixed (F1 phase end, 2026-12-27: the three members deleted, serialization version 1, old archives still load; test: the three golden files written again) | `424a0430` | no (the maintainer, 2026-12-25) |
| 219 | Reading an archive that holds a LIDORT or VLIDORT master object (here `VBrdf_Linsup_Masters`) in a build whose RT dimensions differ from the writer's **ends the process**: the masters are serialized as Fortran unformatted dumps (`*_interface_types_io.F90`, `read(UNIT=lun)` without `iostat`) whose record sizes follow the `*_pars` maxima, and gfortran's "I/O past end of record on unformatted file" calls `exit(2)` (no exception, no message naming the cause). Seen with the committed golden archives in the multiview build (5 geometries), `golden_archive/rewrite_identical` | `unit/golden_archive` in `build-debug-multiview` (gdb: `vbrdf_sup_inputs_f_read`, `vlidort_interface_types_io.F90:300`, from `VBrdf_Linsup_Masters::read_fortran_file`) | F1 before starting (multiview check), 2026-12-18 | **fixed** (2026-12-19): each master's `load()` compares the archived image's size with the size this build writes (`fortran_record_image.h`) and throws naming the class, both sizes and the RT code; tests `lidort_interface_masters/record_image_of_other_dimensions_throws` and its VLIDORT twin (new `vlidort_interface_masters_test.cc`), both failed first (the process ended). The two `*_interface_masters_serialization.cc` are generated: the hand edit goes into the generator's template at **F1 step 2a**. Golden suite: handoff question 66, (a). Release note | (this commit) | candidate (a crash); **ported** 2026-12-25, `f951001b` |
| 220 | Test support: `swig_smoke_test.py` decided at collection which classes are abstract through `swig_smoke_table.shared_ctx()`, which reads all eight configuration fixtures and keeps every object of their graphs (4.6 GB) in a module global for the rest of the session. Every pytest process paid it while collecting, each pytest-xdist worker included, whether or not it ran a smoke test: much of the 2026-12-10 `-n 11` swap. A serial run grew to 9.4 GB in Debug, 8.7 GB in the coverage build (handoff question 69) | `script/bug_hunt/pytest_rss_plugin.py` (memory after collection and after each test): collection 4.9 GB before, 281 MB after; the serial run's end 9.4 GB before, 4.1 GB after (2.5 GB after `malloc_trim`) | handoff question 69, 2026-12-19 | **fixed**: a table `FIXTURE_ONLY` (the 24 LIDORT and Spurr interface classes that are reached only through the fixtures) replaces the fixture lookup at collection, kept honest by `test_construct` and `test_abstract_classes`; `swig_smoke_test.py` and `swig_vector_test.py` drop the shared context (and `malloc_trim`) at the end of their module. pytest: 2588 passed, as before | (this commit) | not applicable (test support) |
| 221 | `FullPhysics::Exception::what()` (`fp_exception.h`) built its text again on every call into the mutable `scratch_`, so each call freed the buffer the previous call returned: a caller holding one `what()` while calling it again read freed memory. `blitz_array_serialize_support_test.cc` did, through a `BOOST_CHECK_MESSAGE` that called `e.what()` in its condition and its message (heap-use-after-free under ASan; silent in Debug, where the freed text usually still reads right). The same code is on `maintain_1.12` | C++ `fp_exception/what_stays_valid` (two calls return the same pointer; failed first, shown with a standalone program linked against `build-debug`'s library, since stashing the header rebuilds nearly everything); `unit/blitz_array_serialize_support` under ASan | F1 before starting (the ASan check), 2026-12-19 | **fixed**: `what()` builds the text once and returns it on later calls; `append` (every `<<`) clears it, so the text follows the message and only a non-const call invalidates an earlier pointer. Siblings: no class overrides `what()`; the copy constructor starts with an empty text; copy assignment is implicitly deleted (`std::ostringstream`) | (this commit) | candidate (a memory error; in the T28 batch, A); **ported** 2026-12-25, `f951001b` |
| 222 | `VlidortRt`'s Jacobian with respect to the aerosol, with bug 86 fixed, still differs a little from the finite difference, by the same amount at every step size (1e-9 to 1e-5, central differences), so it isn't rounding: Lambertian fixture, 13000 cm^-1, 4 streams, Q d/d(aerosol extinction level 3) 3.1401e-7 against 3.1048e-7 (1.1%), Q d/d(level 2) -9.974e-8 against -9.864e-8, I up to 2.6e-4 relative. Absolute differences are at most 4e-9 for Q and 3e-8 for I. **Cause** (found 2026-12-25): VLIDORT marks two eigenvalues of a layer as degenerate when they differ by less than 1e-4 (`thirdparty/vlidort-2.8/vlidort_main/regular/vlidort_solutions.f90:618`), and `VLIDORT_L_QHOM_SOLUTION` (`linearized/vlidort_lpc_solutions.f90:503`) then sets the derivative of the eigenvalue and of its eigenvector to zero. The radiances are right, and so are the Jacobians with one Stokes parameter and LIDORT's. With the limit at 1e-8 in a scratch copy of VLIDORT the error falls from 2.7e-8 to 2.4e-12 for I and 3.8e-9 to 8e-13 for Q (8 streams: 6.3e-10 to 3.3e-11, and 1.0e-9 to 1.7e-12). Not the cause: the Fourier series, the ASYMTX tolerance, the Taylor order. The classical solution has a smaller error (4.6e-10 for I) from the same cause | On 1.12 `vlidort_rt_aerosol_jacobian/against_finite_difference` has its floor just above it (5e-9). `derivative_all_rt/vlidort_rt` here compares with the largest derivative of each column, too loose to see it | The T28 ports, 2026-12-25, measured on `maintain_1.12`; the same on `develop_2_0` (`script/bug_hunt/vlidort_rt_aerosol_jacobian_probe.py`) | fixed (the maintainer, 2026-12-25: the limit is 1e-8; `vlidort_rt_aerosol_jacobian/against_finite_difference`, failed first; Debug, 288 C++ suites no failure (5 skipped), Python 2601 passed. Worth reporting to VLIDORT's author, for the maintainer to send) | `5964c5ea` | no (the maintainer, 2026-12-25: a known problem in 1.12's release notes, `0c39f813`) |
| 223 | Reading an archive file that isn't there was reported as "Trouble reading file ...: input stream error (the file isn't an archive of the kind its name says, or it is damaged or incomplete)", without "No such file or directory": `read_file` (`swig_rules/lib/serialize_function.cc`) tested the filtering stream, which doesn't know the file behind it failed to open (from bug 94's fix; 1.12.0 gave the reason, without the name) | `shelve_xml_bin_test.py::test_read_missing_file_message` (four names; failed first on both branches) | The review of `maintain_1.12` (V1), 2026-12-25 | **fixed** 2026-12-25 (tests `is_open()`), both branches. `swig_rules` is copied from the skeleton: the same change goes there | | yes: `4d2060fa` (2026-12-25) |
| 224 | Saving, loading or pickling an object that holds a LIDORT or VLIDORT master **ends the process** (a Fortran runtime error, exit 2) when the current directory, or for a load the archive's, isn't writable: the temporary Fortran file was made there (`unique_path()` without a directory, `*_interface_masters_serialization.cc`, `fortran_record_image.h`) | `shelve_xml_bin_test.py::test_rt_masters_with_read_only_directory` (its own process; failed first on both branches) | The review of `maintain_1.12` (V3), 2026-12-25 | **fixed** 2026-12-25: the file is in `temp_directory_path()`, both branches. A full or unwritable temporary directory still ends the process | | yes: `4d2060fa` (2026-12-25) |
| 225 | An array argument whose stride isn't a multiple of the element size, e.g. a field of a packed record array (`rec["a"]`, type `[("a","f8"),("b","i4")]`), **ends the process** ("blitz::Array can't handle strides that aren't an even multiple of sizeof(T)"): `to_blitz_array` throws outside the `try` of four array typemaps and the vector helper (`swig_array_inc.i`). Seen with `StateMappingScale`, `ArrayAd_double_1`, `SpectralDomain` and `PressureSigma`, on both branches | none yet (run by the review's checker) | The review of `maintain_1.12` (V5), 2026-12-25 | open, owner F5 step 5 (nanobind's array casters replace the rule; until then a fix would be about 20 lines in the shared SWIG rules) | | no (the maintainer, 2026-12-25: a known problem in 1.12's release notes) |
| 226 | `ModelMeasureStandard`: with observations that have no uncertainty the first `measurement()` works and every later `measurement()`, `measurement_size()` or `measurement_error_cov()` throws "The observations' uncertainty has size 0, the measurement 3" (from bug 113's fix: `Se` never gets the measurement's size, so it is calculated again and refused) | C++ `model_measure_standard/observation_without_uncertainty` (1.12: in `max_a_posteriori_sqrt_constraint`) | The review of `maintain_1.12` (V9), 2026-12-25 | **fixed** 2026-12-25 (`Se` stays empty), both branches | | yes: `4d2060fa` (2026-12-25) |
| 227 | Two archive errors still didn't name the file after bugs 93 and 94: a `.gz` of a few hundred objects written to a full disk ("No space left on device" thrown while the filters close), and a `.bin` of 0xff bytes (`std::length_error`, "basic_string::_M_replace_aux") | `shelve_xml_bin_test.py`: the "medium" size of `test_write_full_disk_is_an_error`, "h.bin" of `test_read_corrupt_file_message` | The review of `maintain_1.12` (V11, V12), 2026-12-25 | **fixed** 2026-12-25, both branches. `swig_rules`: the same change goes to the skeleton | | yes: `4d2060fa` (2026-12-25) |
| 228 | `Cloud3dEffect::apply_effect` with the effect in a state vector threw "Size of gradient in AutoDerivative doesn't match" for a spectrum without a Jacobian (bug 31's sibling) | C++ `cloud_3d_effect/spectrum_without_jacobian` | The review of `maintain_1.12` (V13), 2026-12-25 | **fixed** 2026-12-25 (the spectrum gets the coefficients' Jacobian, as in `RamanSiorisEffect`), both branches | | yes: `4d2060fa` (2026-12-25) |
| 229 | `InstrumentDoppler` with its velocity in the state vector gives the spectral domain a Jacobian that nothing reads: the ILS and the sampling take the domain's values only, so the radiance's column for the velocity is exactly 0 (a finite difference gives 5.7e-9 per m/s). Only Lua's `instrument_doppler` has a retrieval flag; the Python creator and refractor-muses don't retrieve it | none yet (run by the review's checker) | The review of `maintain_1.12` (V8), 2026-12-25 | open, owner FD4 (with bug 27, the other Jacobian by a grid) | | no (a known problem in 1.12's release notes) |
| 230 | VLIDORT with an albedo of exactly 0: its BRDF supplement checks the total white-sky albedo with `.le. zero` ("is Negative") and returns before the Fourier components, so `BS_LS_BRDF_F*` (their derivatives with respect to the albedo) stay 0 where they are 1, and the surface Jacobian lacks the diffuse part. The values are 0 either way, so radiances are right. Nothing read the status (bug 203). LIDORT turned the check off in 2016 (`DO_CHECK_ALBEDO`) | C++ `vlidort_driver_vector_jacobian/surface_jacobian_fd_black_surface`, and the ten existing cases of three suites with albedo 0, which threw once bug 203 was fixed. Before the fix, from Python: `bs_ls_brdf_f_0` 0 at albedo 0, 1 at 1e-30 and 0.3 | F1 step 2a, 2026-12-26 (found by bug 203's check) | fixed: an albedo of 0 is refused only with white- or black-sky scaling, which divides by it (`vbrdf_sup_masters.f90`, `vbrdf_lin_sup_masters.f90`). LIDORT's supplement has the same `.le. zero`, reached only with scaling or `bs_do_wsabsa_output`, which framework doesn't set: left | | ported (the maintainer, 2026-12-26): `2766d9b7`. Its new test fails without the fix there (0.22 off). 1.12 copies the Fortran of `thirdparty/` into a build directory once, so an existing one needs its `vlidort-prefix` deleted (in its release notes) |
| 231 | Python (and C++): a copy of a LIDORT or VLIDORT Fortran type object, e.g. `rf.Brdf_Sup_Inputs(other)`, shared the Fortran type and both freed it: "free(): double free detected", the process ends when the second goes. The generator's `.i` template declared a copy constructor for every type | Python `lidort_rt_test.py::test_fortran_type_cannot_be_copied`; before the fix a script with a copy aborts (rc 134) | F1 step 3, 2026-12-26 (`-Wdeprecated-copy-dtor`) | fixed: the classes can't be copied, the constructors are gone from Python (`TypeError`). No use in framework's Python or refractor-muses | | ported 2026-12-26 (`38bef980`; the maintainer the same day), crash |
| 232 | Lua: `ConnorSolverMAP.create(..., Gamma_initial)` passed the initial gamma as the constructor's argument before it, `vrbs`, so the solver started from gamma 0 (and was verbose for any other value) | C++ `connor_solver_map/create_gamma_initial` | F1 step 5, 2026-12-26 (`bugprone-narrowing-conversions`) | fixed | | ported 2026-12-26 (`e626a0ae`; the maintainer the same day), changes results of Lua configurations with a gamma |
| 233 | `HdfFileGenerating`'s destructor renames the file and throws if it can't: an exception out of a destructor ends the process | C++ `hdf_file_generating/rename_failure` | F1 step 5, 2026-12-26 (`bugprone-exception-escape`) | fixed: the destructor logs the error, `close()` still throws | | ported 2026-12-26 (`e626a0ae`; the maintainer the same day), crash |
| 234 | Arrays read through a raw pointer as if stored in C order. The ground classes (`GroundLambertian`, `GroundEmissivityPolynomial`, `GroundRossLi`, `GroundBrdf*`) took wrong coefficients, silently, from a Fortran-ordered or sliced table, and read outside of a reversed one. `NonuniformSpectrumSampling` and `ErrorAnalysis::signal_level` sorted outside of a reversed array (Blitz's `copy()` keeps the direction) | C++ `ground_*/coefficient_layout`, `ground_brdf/kernel_parameter_layout`, `nonuniform_spectrum_sampling/reversed_grid`, `error_analysis/signal_level_reversed`, `linear_algebra/flatten_c_order_test` | F1 step 5, 2026-12-26 (the search for sorts of array holders) | fixed: `flatten_c_order`, copies into a new array | refractor-muses passes C-ordered tables | ported 2026-12-26 (`9e5d08bc`; the maintainer the same day), wrong results |
| 235 | `RayleighGreekMoment::array(depolar_fact)` calculates its array on the first call and returns that one ever after, so a second call with another depolarization factor gets the first one's array | none yet (`l_rad_driver_test.cc:322` asks for 0.03 and gets 0.0279 when the whole suite runs) | F1 step 11, 2026-12-26 (reading the static) | open, owner FD4; the class comment says it | none in the library, which only uses the default factor | not proposed |
| 236 | A Python class derived from `TemperatureImpBase` without its own `temperature_grid` or `important_pressure_level`, or from `SubStateVectorArrayInstrumentCorrection` without its own `notify_update`, `notify_add`, `notify_remove`, `state_vector_name`: calling the C++ version ends in `RecursionError` (bug 107's kind; the second class was bug 106: the function is declared only in the `.i` of a base class that isn't a director) | `swig_director_test.py::test_temperature_defaults`, `::test_substate_vector_array_attached_to_a_state_vector`; `script/director_virtual_check.py` ("defaults") finds them all | F1 phase end, 2026-12-27 (handoff question 30's tests) | fixed (declared in the class's own `.i`) | `b76dbdcc` | not proposed |
| 237 | A `PressureWithCloudHandling` read from an archive has lost its clear pressure's order (`type_preference_` isn't in the archive), so a decreasing grid comes back reversed and the forward model throws "X needs to be sorted" | C++ `absorber_xsec/follows_the_state_after_a_load`, `pressure_with_cloud_handling/serialization` | review pass 1 (A1), 2026-12-28 | fixed: `type_preference()` asks the clear pressure; no archive change | refractor-muses' saved files hold such objects | approved 2026-12-28, with 238 |
| 238 | An `AbsorberXSec` read from an archive isn't told of changes: its cache isn't registered with the pressure, temperature, altitudes and VMRs again, so it keeps its first densities (also for the cloudy half) | C++ `absorber_xsec/follows_the_state_after_a_load` | review pass 1 (A2, VDP1), 2026-12-28 | fixed: registered in `load()`; no archive change | with 237, which hides it | approved 2026-12-28 (the `load()` only) |
| 239 | `AbsorberXSec` never tells its observers that an input changed, and `AtmosphereStandard::invalidate_cache()` keeps the cached optical properties: stale optical depths when the atmosphere itself isn't attached to the state vector | C++ `absorber_xsec/tells_what_depends_on_it` | review pass 1 (DP2), 2026-12-28 | fixed | refractor-muses attaches the atmosphere | not proposed |
| 240 | `FirstOrderDriver` doesn't write `do_deltam_scaling`; a loaded one has it off | C++ `first_order_driver/deltam_scaling_after_a_load` | review pass 1 (R7), 2026-12-28 | fixed: class version 1, golden file regenerated | | not proposed |
| 241 | An `HdfFile` opened with `CREATE` creates its file again, empty, when it is read from an archive | C++ `hdf_file/loading_a_created_file_keeps_it` | review pass 1 (S1), 2026-12-28 | fixed: opened with `READ` | no class of framework saves one | not proposed |
| 242 | `LRadRt`'s surface Jacobian is transposed when the object's first call was without Jacobians (`jac_surf_f` was sized in C order): wrong values for every call after | C++ `reused_rt/l_rad` | review pass 1 (R1), 2026-12-28 | fixed: the Fortran arrays are column-major from the start | refractor-muses' OMI and TROPOMI use `LRadRt` | approved 2026-12-28 |
| 243 | A change of surface type under a live RT (a Cox-Munk or BRDF ground under a Lambertian cloud) added the new kernels to the old ones: wrong radiance, NaN, then an index out of range. `LRadDriver::surface_type(int)` changed the Fortran's type only, so an archive had the old one | C++ `reused_rt/lidort`, `/vlidort`, `/first_order`, `/twostream`, `/l_rad`; `spurr_brdf_driver/kernels_start_over`; `l_rad_driver/surface_type_after_a_load` | review pass 1 (R4, R11, B1, V2), 2026-12-28 | fixed: the counts start over, the RTs compare the type at each call | hidden in the creators by 254 | not proposed |
| 244 | `LRadRt` without l_rad's first order (`Use_first_order_scatt_calc = false`) and with its second order added Q and U, and their Jacobians, to those of the call before | C++ `reused_rt/l_rad` | review pass 1 (R6), 2026-12-28 | fixed | no user of the option found | not proposed |
| 245 | `TwostreamRt`'s thermal emission used the surface emissivity of the previous spectral point, zero for the first | C++ `reused_rt/twostream_thermal` | review pass 1 (R2), 2026-12-28 | fixed: copied in `calculate_rt`, as `FirstOrderDriver` does | no thermal 2stream in refractor-muses | not proposed |
| 246 | `TwostreamRt` with thermal emission has no Jacobians by the surface and atmosphere blackbody, and `SpurrRt` indexed the empty arrays | C++ `reused_rt/twostream_thermal_jacobian` | review pass 1 (R3), 2026-12-28 | fixed: calculated from one run for each source, the radiance being linear in them | as 245 | not proposed |
| 247 | The LIDORT, VLIDORT and first order drivers kept the phase function moments (and scattering matrix elements) of an earlier call that had more of them | C++ `spurr_rt_driver/moments_of_the_last_call` | review pass 1 (R5), 2026-12-28 | fixed: the rest is set to zero | the RT classes ask for the same number at each call | not proposed |
| 248 | `LsiRt::stokes` and `stokes_and_jacobian` returned the object's own work arrays, so a later call changed an earlier result | C++ `lsi_rt/results_are_copies` | review pass 1 (R18), 2026-12-28 | fixed | `reflectance()` copies | approved 2026-12-28 |
| 249 | The RT drivers didn't check their input at the public boundary: too many moments for `FirstOrderDriver` (heap corruption), arrays of other sizes than the height grid, fewer than three moments for 2stream, a constant phase function beside an optical depth with derivatives, too few surface parameters for l_rad, NaN | C++ `spurr_rt_driver/input_sizes`, `first_order_driver/size_limits`, `l_rad_driver/surface_parameter_count` | review pass 1 (R10, R12), 2026-12-28 | fixed: errors that name the input | direct users of the drivers | not proposed |
| 250 | `SpurrBrdfDriver::setup_brdf_inputs` changed the caller's surface parameters through a const reference | C++ `spurr_brdf_driver/surface_parameters_of_the_caller` | review pass 1 (R15), 2026-12-28 | fixed: works on a copy |  | not proposed |
| 251 | Failure flags of the Fortran that nothing read: l_rad's geometry (its outputs are then not set) and two early returns of the Raman code, one after it had written past its array | C++ `l_rad_driver/geometry_failure`, `raman_sioris/compute_raman_sioris_checks` | review pass 1 (R16), 2026-12-28 | fixed: errors with the Fortran's text |  | not proposed |
| 252 | PCA: a zero in the binned data gave non-finite components without an error, more EOFs than values indexed past an array, an eigenvalue that doesn't converge looped for ever; the binning method V5 wrote past its arrays when the data needed more bins than asked for | C++ `pca_eigensolver/data_checks`, `pca_binning/too_many_bins_v5` | review pass 1 (R8, R9), 2026-12-28 | fixed: errors | PCA isn't used by refractor-muses | not proposed |
| 253 | `LogTiming` printed the user CPU time in nanoseconds as "Total Wall clock time ... seconds" | C++ `log_timing/wall_clock_seconds` | review pass 1 (R17), 2026-12-28 | fixed |  | not proposed |
| 254 | The `ForwardModelWithCloudHandling` creator never gave the forward model the pressure and ground to switch, so it calculated the clear scene twice and the cloud's fraction, pressure and albedo had no effect. The creators also gave the profiles (temperature, VMR, aerosol) the cloudy pressure | `factory_creator_cloud_test.py::test_cloud_changes_the_radiance`; C++ `forward_model_with_cloud_handling/clear_after_an_exception` | review pass 1 (V1, first half of DC1, A27), 2026-12-28 | fixed: adds the objects it finds, raises if there are none; the profiles are on the clear pressure; an exception leaves the scene clear | refractor-muses adds its objects itself and gives the profiles the clear pressure | not proposed |
| 255 | The creators of the four MAP solvers put the a priori into the state vector while the problem started at the initial guess, so the first model run was of another state | `factory_creator_retrieval_test.py` | review pass 1 (P1), 2026-12-28 | fixed | refractor-muses has its own solver set-up | approved 2026-12-28 |
| 256 | `OSSForwardModel` (Python) returned a Jacobian of uninitialized memory when `jacobian_ids` wasn't given | `oss_forward_model_test.py` | review pass 1 (P5), 2026-12-28 | fixed: an error if a Jacobian is asked for | `tropomi_fm_object_creator.py:410`, agreed with its session | approved 2026-12-28 |
| 257 | `PythonFpLogger` leaked each message, its method's name and what the method returned; a message that isn't UTF-8 was lost, and one written while a Python error was pending replaced that error | `python_logger_test.py::test_messages_are_released` | review pass 1 (the logger's leak), 2026-12-28 | fixed | refractor-muses turns this logger on | approved 2026-12-28 |
| 258 | `TwostreamRt` with thermal emission: the surface Jacobian is NaN when a BRDF kernel's factor is 0 (Cox-Munk without a Lambertian part, an emissivity of 1): 2stream's supplement divides by the factor. LIDORT's and VLIDORT's were corrected in `3301a77c`, for the Lambertian kernel | C++ `spurr_brdf_driver/zero_kernel_factor`, `reused_rt/twostream_thermal` | review pass 1, 2026-12-28 (the test of 245) | fixed in `SpurrBrdfDriver`: a factor of 0 becomes 1e-200 | as 245 | not proposed |
| 259 | The version step of the CMake configure stopped without an error message in a tree that is no git clone, and could hang on a clone with many modified files | `version_util_test.py::test_source_version_without_a_repository` | review pass 1 (P14), 2026-12-28 | fixed: `subprocess.run`, "unknown" without a clone |  | not proposed |
| 260 | The heritage `StrategyExecutor` left its output file open, unreadable for another process until the executor was deleted, and put the covariances in the caller's steps | `heritage_strategy_executor_test.py::test_output_file_is_closed_after_each_run` | review pass 1 (P22), 2026-12-28 | fixed |  | not proposed |
| 261 | `ScalarWithUnit::convert_wave` with a pixel grid was in no build (a link error), its default value was unset, and `ArrayWithUnit` couldn't be subset by one index and two ranges (two templates fitted) | C++ `scalar_with_unit`, `array_with_unit/index_and_ranges` | review pass 1 (B6, S28), 2026-12-28 | fixed |  | not proposed |
| 262 | A `ForwardModelWithCloudHandling` with a Raman effect couldn't be read back from an archive: `RamanSiorisEffect::load` asked the pressure for its grid before the pressure was read (it leads to the Raman effect through its observers) | C++ `forward_model_with_cloud_handling/serialization` | review pass 1 (found by T9's test), 2026-12-28 | fixed: not calculated on loading, `apply_effect` does it at every call |  | not proposed |
| 263 | A scalar `HdfFile::read_field<T>` reads the whole dataset over the one `T` | C++ `hdf_file/read_scalar_checks_size` | review pass 1 (S3), 2026-12-28 | fixed, needs one element | `gas_vmr_apriori.cc`, with files of the right form | approved 2026-12-28 |
| 264 | `HdfFile` passes file names through the shell: blanks truncate the name, commands run | C++ `expandvars_test/*`, `hdf_file/file_name_*` | review pass 1 (S2, I13.3), 2026-12-28 | fixed, own expansion | every HDF5 file; no muses name changes meaning | not proposed |
| 265 | `remove_observer` detaches an observer of another object | C++ `state_vector/remove_observer_of_another` | review pass 1 (S6), 2026-12-28 | fixed | none seen | not proposed |
| 266 | Removing a `SubStateVectorProxy` (Cox-Munk plus Lambertian ground) reads out of range; its state update doesn't notify; an exception if the wind speed isn't retrieved | C++ `sub_state_vector_proxy/*`, `ground_coxmunk_plus_lambertian/*` | review pass 1 (S7, A13, batch 5), 2026-12-28 | fixed | no muses use | approved 2026-12-28 |
| 267 | `ArrayAd<double, 2>::to_array` fails if it isn't square | C++ `array_ad/to_array_not_square` | review pass 1 (S8), 2026-12-28 | fixed | none | not proposed |
| 268 | `ArrayAd = AutoDerivative` reads an empty gradient, or drops one | C++ `array_ad/assign_auto_derivative` | review pass 1 (S9), 2026-12-28 | fixed | none seen | not proposed |
| 269 | `ArrayAd` from values without a Jacobian column | C++ `array_ad/value_without_variables` | review pass 1 (S10(a)), 2026-12-28 | fixed | none seen | not proposed |
| 270 | `Time::frac_year` divides by one day too few | C++ `fp_time/frac_year` | review pass 1 (S14), 2026-12-28 | fixed, results move | `ReferenceVmrApriori` | not proposed |
| 271 | Names, times and numbers follow the global locale | C++ six `*_other_locale` cases | review pass 1 (S12, A23), 2026-12-28 | fixed, with the XML archives (`serialize_all/archive_in_another_locale`); and the integers in names | non-English programs | not proposed |
| 272 | `HdfFileGenerating` leaves a half-written file under the final name and deletes the old one first | C++ `hdf_file_generating/*` | review pass 1 (S15), 2026-12-28 | fixed | output programs | not proposed |
| 273 | `StateMappingGaussian` returns memory that isn't set for one or two coefficients | C++ `state_mapping_gaussian/number_of_coefficients` | review pass 1 (S16), 2026-12-28 | fixed | no muses use | approved 2026-12-28 |
| 274 | `ArrayAdMapCache` and `ArrayAdVectorCache` `insert` keep the old value | C++ `array_ad_cache/*` | review pass 1 (S20), 2026-12-28 | fixed | `AtmosphereStandard`, harmless as the cache is cleared | not proposed |
| 275 | `scattering_angle` gives NaN at some exact backscatter angles | C++ `angle_util/scattering_angle_backscatter` | review pass 1 (S21), 2026-12-28 | fixed | Raman | not proposed |
| 276 | `SpectralDomain::add_padding` pads too little, aborts for bad input | C++ `spectral_domain/padding_*` | review pass 1 (S22), 2026-12-28 | fixed | Raman; even grids unchanged | not proposed |
| 277 | `solve_least_squares_qr` overwrites its input | C++ `linear_algebra/least_squares_qr_keeps_input` | review pass 1 (S23), 2026-12-28 | fixed | one caller, passes a local | not proposed |
| 278 | `closest_point`, `BinMap` crash for empty input | C++ `misc/*` | review pass 1 (S30), 2026-12-28 | fixed | none seen | not proposed |
| 279 | `AbscoCoeff` returns the table's first row at the start of every later extent | C++ `absco_coeff/start_of_extent` | review pass 1 (A6), 2026-12-28 | fixed | none | not proposed |
| 280 | `AerosolOptical`'s Jacobian is wrong for a property that depends on the state | C++ `aerosol_optical/jacobian_of_property` | review pass 1 (A7), 2026-12-28 | fixed | no built-in class | not proposed |
| 281 | `GroundBrdf`'s covariance uses the wrong indices | C++ `ground_brdf/covariance_of_part_of_the_parameters` | review pass 1 (A8), 2026-12-28 | fixed | no caller | not proposed |
| 282 | `AbsorberAbsco` takes `Nsub` 0 or 1, and misses "h2o" | C++ `absorber_absco/settings_that_change_the_answer` | review pass 1 (A9), 2026-12-28 | fixed | none seen | not proposed |
| 283 | Cross sections are extrapolated outside of their table, down to negative | C++ three `outside_of_table` cases | review pass 1 (A10), 2026-12-28 | an error now | refractor-muses' `absorber_xsec` | not proposed |
| 284 | `Meteorology::interpolate_to_grid` reads past a short profile, NaN for a zero | C++ `meteorology/*` | review pass 1 (A11), 2026-12-28 | fixed | downstream classes | not proposed |
| 285 | `OpticalPropertiesWrtRt` leaves a Jacobian row unset without gases | C++ `optical_properties/no_gases` | review pass 1 (A12(b)), 2026-12-28 | fixed | none seen | not proposed |
| 286 | `PressureSigma::set_levels_from_grid` leaves the old grid; the uncertainty reads an empty covariance | C++ `pressure_sigma/*` | review pass 1 (A14), 2026-12-28 | fixed | none seen | not proposed |
| 287 | The refractive index of moist air counts water or dry air wrong | C++ `refractive_index/*` | review pass 1 (A15, VA1), 2026-12-28 | fixed, results move | `ChapmanBoaRT`; no muses use | not proposed |
| 288 | The tropopause search reads outside the profile | C++ `reference_vmr_apriori/*` | review pass 1 (A16), 2026-12-28 | fixed | profiles that end near the tropopause | not proposed |
| 289 | Indices and sizes that end the process (sensor, particle, one-point tables, cache size, no broadener) | the A17 cases above | review pass 1 (A17), 2026-12-28 | exceptions, or handled | none seen | not proposed |
| 290 | `load_file` on an ABSCO object that has a table adds to the old one | C++ `absco_coeff/load_another_file`, `absco_{hdf,aer}/cache_size_and_second_load` | review pass 1 (A18), 2026-12-28 | fixed | none seen | not proposed |
| 291 | `planck` gives NaN at 0 K, and its gradient version can't be called from Python | C++ `planck_function/zero_temperature` | review pass 1 (A20), 2026-12-28 | fixed | none seen | not proposed |
| 292 | `ExampleLevel1b`'s default units are wrong | C++ `example_level_1b/default_units` | review pass 1 (B5), 2026-12-28 | fixed | example only | not proposed |
| 293 | Dispersion, EOF and radiance scaling Jacobians lost with a constant radiance | C++ `ils_instrument/state_of_*` | review pass 1 (I1, I4), 2026-12-28 | fixed: Jacobian branch also for the grid's and the correction's own variables | instrument-only retrievals | known problem in the notes, 2026-12-28 |
| 294 | `NLLSSolverLM` never ends on NaN at a trial point | C++ `nlls_solver_lm/nan_at_trial_point` | review pass 1 (I2), 2026-12-28 | fixed: step rejected, 100 at most | OMI base configuration | approved 2026-12-28 |
| 295 | A solver that takes no step reports SUCCESS | C++ `*/no_step_accepted` | review pass 1 (I19), 2026-12-28 | fixed: `STALLED` | none live | approved 2026-12-28 |
| 296 | GSL solvers end at a rejected point, or SUCCESS with NaN | C++ `nlls_solver_gsl*/nan_*`, `no_step_accepted` | review pass 1 (I19, VI-1), 2026-12-28 | fixed: GSL's position, `ERROR` | none live | approved 2026-12-28 |
| 297 | GSL solvers abort with fewer residuals than parameters | C++ `fewer_residuals_than_parameters` | review pass 1 (I12), 2026-12-28 | fixed: exception | none live | not proposed |
| 298 | `ConnorSolverMAP` records diverged points, aborts after a load | C++ `accepted_points`, `solve_after_load` | review pass 1 (I11), 2026-12-28 | fixed: recorded when accepted; map set from the problem | none in muses | not proposed |
| 299 | `FmNLLSProblem` a priori residual is one number | C++ `a_priori_residual` | review pass 1 (I6), 2026-12-28 | fixed: matrix product | none | not proposed |
| 300 | `FmNLLSProblem` reads a Jacobian without columns | C++ `a_priori_constant_radiance` | review pass 1 (batch 4), 2026-12-28 | fixed: zeros | none | not proposed |
| 301 | `spectral_bound` counts empty microwindows | C++ `bound_with_unused_microwindow` | review pass 1 (I7), 2026-12-28 | fixed: skipped | framework configurations | approved 2026-12-28 |
| 302 | Bad sample mask applied by position | C++ `mask_by_sample_index` | review pass 1 (I16), 2026-12-28 | fixed: by sample index | none affected in muses | not proposed |
| 303 | Widths converted as wavelengths | C++ `edge_extension_units`, `half_width_units` | review pass 1 (I8), 2026-12-28 | fixed: commensurate or an error | none live | not proposed |
| 304 | `IdentityIls` reverses descending pixels | C++ `identity_ils_descending_pixels` | review pass 1 (I9), 2026-12-28 | fixed: order of the pixels | muses' grids ascend | not proposed |
| 305 | `Level1bCache::set_radiance` for pixels: units, uncertainty, out of range write | C++ `set_radiance_of_some_pixels` | review pass 1 (I10), 2026-12-28 | fixed: converted, checked | no Python caller found | not proposed |
| 306 | `InstrumentDoppler` ignores the velocity's unit | C++ `velocity_units` | review pass 1 (I5a), 2026-12-28 | fixed: converted | none live | not proposed |
| 307 | `Level1bAverage` averages across the wrap | C++ `angles`, `empty_list` | review pass 1 (I15), 2026-12-28 | fixed: mean direction | none live | not proposed |
| 308 | `IlsTable` extrapolates | C++ `ils_table/outside_of_table` | review pass 1 (I17), 2026-12-28 | fixed: zero | every `IlsTable` user | not proposed |
| 309 | `parameters_different` misses NaN | C++ `any_change_of_the_parameters` | review pass 1 (I18), 2026-12-28 | fixed: any change counts | all problems | not proposed |
| 310 | `FdForwardModel`: zero column, state left perturbed | 3 cases | review pass 1 (I22), 2026-12-28 | fixed: see above | none live | not proposed |
| 311 | GFIT solar lines wrong on a grid with a gap | C++ `grid_with_a_gap` | review pass 1 (I3), 2026-12-28 | fixed: refused | none found | not proposed |
| 312 | Solar tables extrapolate | C++ `outside_of_table`, `outside_of_spectrum` | review pass 1 (I24.7), 2026-12-28 | fixed: an error | no live use affected | not proposed |
| 313 | Second `OutputHdf::write` destroys the first | C++ `second_write` | review pass 1 (I13), 2026-12-28 | fixed: an error | heritage | not proposed |
| 314 | OSS: columns assume the flags' order; a second object takes the state | C++ `state_vector_in_another_order`, `state_of_another_object` (not run) | review pass 1 (I23), 2026-12-28 | fixed: an error | OSS users | not proposed |
| 315 | `CostMinimizerGSL` recorded the point tried last as accepted and ended there, not at the best point it found | C++ `cost_minimizer_gsl/ends_at_the_minimum_found` | review pass 1 (sibling of I19), 2026-12-28 | fixed: the simplex's minimum | none live | not proposed |
| 316 | `ConnorSolverMAP` leaves the problem and the state vector at the diverged point when it gives up (`EXCEED_MAX_DIVERGENT`) | none | review pass 1 (batch 4), 2026-12-28 | **fixed** in Phase FD, 2026-12-29: back to the last accepted state (`connor_solver_map`) | none in muses | not proposed |
| 317 | `PCABinning` with the V3 method: the check of the result looked at all 9 bins asked for, past the end of the vector when small bins had been merged (an abort in Debug, undefined in Release); with fewer than 30 points in all the merging went on below the first bin, and with fewer than 10 the bin limits were written past their array | C++ `pca_binning/merged_bins_v3`, python `thermal_rt_test.py::test_pca_thermal_jacobian` | review pass 1 (found by R3's new PCA test), 2026-12-29 | fixed | PCA isn't used by refractor-muses | not proposed |
| 318 | `std::min` and `std::max` of `FloatWithUnit` don't compile (`std::min(float, double)`) | C++ `scalar_with_unit/min_max` | review pass 1 (clang-tidy of `scalar_with_unit.h`), 2026-12-29 | fixed | none | not proposed |
| 319 | `IlsTable` without interpolation takes the table's last row below the pixel's center. The creator (and OCO's tables) has a row at each pixel's own center, so the two are equal and the pixel gets the row of the pixel before; when rounding or the dispersion fit moves the center up by one unit in the last place it gets its own. Radiances jump by up to 1e-4, the dispersion offset's Jacobian by 5e-4 | C++ `ils_table/row_at_center` | review pass 1 (why `standard_forward_model/*_quick`, `connor_cost_function/*_quick` and `fm_nlls_problem_config/residual_and_jacobian` jump for a state moved by 4 ulp), 2026-12-29; measured with the Lambertian example: 1015 of 1016 A band pixels use the row before, all 1016 their own after a move of 2e-16 | fixed (maintainer 2026-12-29): the nearest row, without interpolation only | TROPOMI interpolates (not affected); the OMI configuration (`omi/config/base_config.py`) does not, so its row would move | in 1.12 too (from the OCO code, before 2015), not proposed |
| 320 | `AerosolExtinctionLevel` throws "Trying to assign Jacobian with N variables to size 0" when its mapping has derivatives and its coefficients have none: a Gaussian profile (`StateMappingGaussian`) that isn't retrieved with a surface pressure that is. The cache was sized from the coefficients (`aerosol_extinction_imp_base.h`, `fill_cache`) | `aerosol_shape_gaussian/only_the_pressure_retrieved` | The test of a smaller next state (JPL #63), 2026-12-29 | **fixed** with FD1's last commits: the mapped state is taken as it is | none: an exception, not a wrong number | not backported (2026-12-30) |
| 321 | `FirstOrderDriver::set_plane_parallel`, `set_pseudo_spherical` and `set_line_of_sight` after a calculation: the flags changed, but the geometry already calculated was kept until the angles or heights changed (0.2% in the radiance of the Lambertian fixture for plane parallel) | `first_order_rt_archive_settings/driver_functions` | The first full run of FD4's archive tests, 2026-12-29 | **fixed** in FD4, 2026-12-29: the geometry is calculated again | not looked for in muses | not backported (2026-12-30) |
| 322 | `RadianceScalingSvFit` and `SvMusesFit` removed from the state keep scaling with the old derivatives (refreshed only in `notify_update`) | C++ `removed_from_the_state` | review of Phase FD, 2026-12-29 | fixed | not checked | not backported (2026-12-30) |
| 323 | `OpticalProperties` with `WRT_INPUT`: totals, albedo and fractions have the number of variables of one input, so a constant one loses the others' derivatives or writes outside | C++ `wrt_input_constant_rayleigh_with_aerosol` (now part of `wrt_input_one_input_constant`) | review of Phase FD, 2026-12-29 | fixed | not checked | not backported (2026-12-30) |
| 324 | `StateVector::attach` raises the claimed size when it refuses, or for an object without elements; such an object past the end makes `update_state` throw | C++ `attach_at_start` | review of Phase FD, 2026-12-29 | fixed; new in FD | none | not needed |
| 325 | `AtmosphereStandard` and `AerosolOptical` take the state's size for its number of variables (`06fdd02c`) | C++ `state_of_other_variables`, `state_vector_without_a_state` | review of Phase FD, 2026-12-29 | fixed; new in FD | none | not needed |
| 326 | The heritage `ConnorSolver` ends at the refused point after too many diverging steps (sibling of 316) | C++ `exceed_max_divergent` | review of Phase FD, 2026-12-29 | fixed | not checked | not backported (2026-12-30) |
| 327 | Python: `spectrum.spectral_range.data_ad[i] = v` changed a copy, so a `SpectrumEffect` in Python did nothing that way | Python `spectrum_test.py`, `test_python_effect_changes_the_spectrum` | review of Phase FD, 2026-12-29 | fixed; new in FD | not checked | not needed |
| 328 | VLIDORT's surface Jacobian with one layer (or one active layer in the telescoped solution) is wrong from the second surface parameter on: `vlidort_ls_wfsurface.f90:514, 676, 1133` reuse the layer index `N` as a loop counter. Optical depth 1: 112 to 144% and 12%; 0.01: 0.008% | C++ `ross_li_vlidort/surface_jacobian_fd_single_layer`, `surface_jacobian_fd_single_active_layer` (framework's driver never telescopes by itself: it raises zero moments to 1e-11; the test uses VLIDORT's specialist option 2) | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | **fixed**, ruled by the maintainer 2027-01-01 | with this row | yes, ported |
| 329 | `TwostreamRtDriver` never sets `taylor_order` and `taylor_small` (0), so two stream's Jacobian is meaningless where a layer's eigenvalue is close to the beam's secant; one wavenumber (6218.54 cm^-1) spoiled up to seven pixels of `connor_cost_function/all_pixels`. Radiances right | C++ `twostream_driver/jacobian_near_resonance`, `old_archive_gets_taylor_limits` | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | **fixed**, ruled by the maintainer 2027-01-01 | with this row | yes, ported |
| 330 | With a C++ global locale that has a decimal comma `IfstreamCs` misreads every text data file, `LsiRt`'s configuration file is "missing or malformed" and `ConnorSolver`'s saved test data can't be read back. Python's `locale.setlocale` doesn't do this | C++ `ifstream_cs/decimal_comma_locale`, `lsi_rt/text_configuration_decimal_comma`, `connor_solver/save_test_data_decimal_comma`. `LsiRt` needed no fix of its own, it reads through `IfstreamCs` | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | **fixed**, ruled by the maintainer 2027-01-01 | with this row | no |
| 331 | `OutputHdfIterationHelper::add_iteration`: when an array grows, the earlier iterations' new elements are written to the file uninitialised (0 when it shrinks) | C++ `output_hdf_iteration/bigger_iterations` | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | **fixed**, ruled by the maintainer 2027-01-01 | with this row | no |
| 332 | An index from Python used without a check aborts or reads a wrong value: `state_vector_name_i` of six classes, `GroundCoxmunk::refractive_index`, `LsiRt` and `LRadRtFixedStokesCoefficient` `stokes*`, `AbsorberAbsco::integrand`'s sensor, `speceff_size2`/`speceff_val`, `do_kparams_derivs` | C++ `*/bad_index`, `*/bad_sensor_index`, `twostream_driver/bad_kernel_index`; Python `test_spectrum_effect_bad_index` | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | **fixed**, ruled by the maintainer 2027-01-01 | with this row | no |
| 333 | Empty arrays or zero moments end the process: `phase_function_moments_wrt_*`, `OpticalProperties::initialize`, `DispersionPolynomial()`, `RadianceScalingSv*Fit::apply_correction`, `SimpleFixedSpectrumSampling::print` with one point, `total_optical_depth`, `setup_linear_inputs` | none; `typed_probe.py` | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | open, with the maintainer | | not checked |
| 334 | `None` inside a Python list of objects crashes the interpreter (nine constructors and setters with a vector of shared_ptr); the rest of bug 33 | none; `typed_probe.py` | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | open, with the maintainer | | not checked |
| 335 | The setters of LIDORT's, VLIDORT's and the BRDF's settings take an empty `bool` array (Debug aborts, Release ignores it); `Brdf_Lin_Sup_Masters.run` takes a number of moments over the maximum and crashes; some structure members are never set | none; `typed_probe.py`, valgrind | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | open, with the maintainer | | not checked |
| 336 | Tests: `all_pixels`' absolute Jacobian tolerance can't see the aerosol columns; three tests don't fill their state arrays (`raman_sioris`, `radiance_scaling_sv_fit`, `radiance_scaling_sv_muses_fit`); two tests lost; three wrong statements in the notes | the tests themselves | bug hunt round 1, 2027-01-01 (`bug_hunt_round1_2027-01-01.md`) | open, with the maintainer | | no |

## 2026-11-24: the framework development environment (FT0, environment)

Maintainer, 2026-11-24: framework builds get their own environment, separate from `muses-env`.

* `env/` (new, as geocal's `env/`): `Makefile` (`create-env`, `recreate-env`, `update-env`, `update-lock`,
  `configure`), `linux/pixi.toml` and `linux/pixi.lock`, `README.md`, `.gitignore` (`Makefile.local`). The
  channel path is written `fake-muses-conda-channel` in the committed files and replaced by the supplement's
  `muses-conda-channel` when the environment is made, as geocal and the supplement do.
* The environment is `../framework-build/pixi-env` (3.6 GB); build directories are
  `../framework-build/build-<type>` (`make -C env configure BUILD_TYPE=Debug`), installing into the environment.
  The old `framework-build/build_conda*` directories (September, `muses-env`) are left alone.
* Contents: gcc, g++ and gfortran 16.2 (the RT packages' `.mod` files need gfortran 16), Boost 1.92 (the
  supplement's `variants.yaml`), python 3.13 (the plan's minimum, so the locked environment is the minimums
  build), SWIG 4.5.1 until F5, `lidort` build 4, `vlidort` build 1 (the `rifle` thermal fixes) and
  `lidort-twostream` from the supplement's channel, and FT0's tools: `gcovr` 8.8, `pytest-cov`, `clang-tools`
  and `clang-22` 22.1. No MUSES package, no conda `refractor-framework`, so `ninja install` overwrites nothing
  that a `pixi install` can put back (the `muses-env` problem in `AGENTS.md`).
* **conda-forge packages published after 2026-11-16 are left out** (`exclude-newer` on the conda-forge channel
  only; a workspace-wide `exclude-newer` also dropped the supplement's `lidort` and `vlidort` to their old
  builds, since those were built on 2026-11-22). The first solve without it had 38 packages less than a week old.
* Found: bug 1 (`distutils`). `muses-env` hid it because it has `setuptools`.
* `pytest` is held below 8.2 there (`<8.2`, as the supplement's recipe): with pytest 9.2 every python test
  module failed to import (`test_support/approx.py` imports `_pytest.python_api`). FT0's fix of the test
  support removes the pin.
* **The Debug build** (`make -C env configure`, then `ninja all install test_all` under `pixi run`; full ABSCO
  tables `/bigdata/smyth/absco` through `env/Makefile.local`): builds and installs. 9,082 lines with `warning:`
  in the build log (not yet sorted: FT0's baseline counts them by file and flag). No `-DNDEBUG` in `build.ninja`.
  `import refractor.framework` works after `source $CONDA_PREFIX/setup_fp_env.sh`.
* Found: bug 2 (`ninja install`'s `pip install` takes `future`, `nlopt` and `progressbar33` from PyPI, and an
  isolated build backend).
* **C++ unit tests** (`ninja unit_test`, `CTEST_PARALLEL_LEVEL=20`, `OPENBLAS_NUM_THREADS=1`): **199 of 199
  suites pass**, 107 s (the longest `first_order_rt_lambertian`, 107 s; `pca_rt` and the two
  `first_order_rt_coxmunk*` about 60 s). So the thermal cases that came with the `rifle` merge pass against
  `lidort` build 4 and `vlidort` build 1.
* **Python tests** (`pytest -n 20 python/test` with `abscodir=/bigdata/smyth/absco`): **109 passed, 17
  skipped**, 12 s, `thermal_rt_test.py` among the passes. The skips: 11 unconditional, 4 for Lua not compiled
  in, 2 "ABSCO aer/coeff test file not found" (the test's path under `abscodir` is to be checked in FT0's list
  of tests that never run).
* Not done here (the rest of FT0): the Release build, the full `ninja all_test`, the long tests, the warning
  and per-suite timing baselines.

## 2026-11-24: `env/` on frenchpeas, RT libraries from `thirdparty/`

After the merge of `rifle2` into `develop_2_0` (`49758c4b`), which put `env/` together with the second `rifle`
merge (Ross-Li BRDF, `MAXBRDF_IDX` = 21): `env/Makefile` has `BUILD_THIRDPARTY_RT=yes` (`4e5155c4`), so
`make configure` passes `-DBUILD_LIDORT=ON -DBUILD_VLIDORT=ON -DBUILD_TWOSTREAM=ON`.

* `make -C env configure BUILD_TYPE=Debug` on frenchpeas made `../framework-build/pixi-env` from the lock and
  configured `../framework-build/build-debug` (ABSCO from `$MUSES_ABSCO_DIR`, `/data2/smythdata/Absco`). cmake
  finds the conda `lidort`, `vlidort` and `twostream` and then reports "Building ... from source" for each.
  It also warns that `CMAKE_INSTALL_LIBDIR` is not used by the project.
* `ninja all && ninja install && ninja test_all` under `env -i`: no errors.
* **C++ unit tests** (`ninja unit_test`, `CTEST_PARALLEL_LEVEL=12`): **204 suites, 203 pass, 1 skipped**
  (`unit/absco_coeff`), 263 s. `ross_li_lidort`, `ross_li_vlidort`, `twostream_driver` and the
  `vlidort_driver_*` suites, which need the new `thirdparty/`, pass.
* **Python tests** (`ninja python_test`): **113 passed, 17 skipped**, 125 s.
* Not looked at: why `absco_coeff` skips here (the earlier run on `rifle` had 199 of 199 passing); the 17
  python skips are the same count as on `rifle`. Both belong to FT0's list of expected skips per machine.

## 2026-12-06: work starts; rebuild on the current tree; the "Before starting" review

The maintainer said to start working through the plan (sub-agents where useful, the cheaper model where it
fits; a separate session, `refractor-framework-ac`, for reviews of decisions). `maintain_1.28` (a misnamed
branch pushed here from rifle) renamed `maintain_1.12` and fast-forwarded to JPL `master`'s `a4d71eea` (PR
#128); §1 has the rule for later `master` changes; plan sync committed (`edff502b`).

* **Rebuild of `build-debug` on `edff502b`** (incremental from 2026-11-24, `pixi-env`, frenchpeas, 12 cores;
  `ninja all` 5 min 16 s, then install, so the tests load the new library): **C++ 212 of 212 suites pass**
  (`ninja unit_test`, `CTEST_PARALLEL_LEVEL=12`, 135 s, the longest `first_order_rt_lambertian` 135 s; the
  multi-view suites are new since 2026-11-24); **python 118 passed, 19 skipped** (77 s; 2026-11-24: 113 and 17).
  3,771 `warning:` lines, but from an incremental build, so not a baseline.
* **The installed `librefractor.so` is not byte-identical to the build directory's** even right after install:
  CMake rewrites the RPATH on install (same size, padded). The libraries carry no build ID (the link has no
  `--build-id`), so the review's proposed `cmp -s` guard can't work as written: it needs `-Wl,--build-id` and a
  comparison of the build IDs (`readelf -n`).
* **Read-only inventory** of tests that never run, skips and files written (sub-agent, sonnet):
  `ft0_test_inventory.md`. Four `*_test.cc` files are in no `TEST_SOURCES`; several silent passes.
* **"Before starting" review of FT0 to FT8** by the separate session: `ft_before_starting_review_2026-12-06.md`.
  Its main finding: `test_all` (DT_RPATH with the environment first) and the SWIG module load the *installed*
  library, so build directories sharing an environment test whichever was installed last. Applied to the plan
  (FT0 "Revised 2026-12-06"); found bug 3 (`ABSCODIR`). A8 answered by the maintainer: JPL's `master` is pushed
  to a local `jpl_master` (created at `a4d71eea`); the stale local `master` (`4519caea`, contained in `origin/master`)
  was deleted.
* **One environment per build directory**: `env/Makefile` names both after the build (`pixi-env-debug` and
  `build-debug`, `VARIANT=` for asan and coverage); `env/README.md`, `AGENTS.md`. The old `build-debug` is now
  `build-debug-2026-11-24` with the old `pixi-env`, kept until the new ones are checked.

## 2026-12-06: the "before" record (FT0 step 1)

Tree `edff502b` plus the uncommitted `env/Makefile` change (one environment per build); frenchpeas, 12 cores;
environments `pixi-env-release` and `pixi-env-debug` created from `env/linux/pixi.lock` (python 3.13, pytest
<8.2), build directories `build-release` and `build-debug` built clean. Script and outputs:
`../framework-build/logs/before_record.sh`, `../framework-build/logs/before/` (`<type>-unit.xml` from ctest
`--output-junit`, `<type>-python.xml` from pytest `--junitxml`, build logs). These junit files are what every
later FT0 group is compared with, test by test.

| | Release | Debug |
|---|---|---|
| `ninja all` (clean, 12 cores) | 13 min 34 s | 12 min 1 s |
| `warning:` lines | 304 (292 of them doxygen's obsolete `DOT_MULTI_TARGETS`) | 5,411: `-Wignored-qualifiers` 5,024 (2,697 `spurr_interface_types.h`, 1,472 `lidort_interface_types.h`, 855 `vlidort_interface_types.h`: generated), `-Woverloaded-virtual=` 75, `-Wcast-function-type` 5, `-Wheader-guard` 2, `-Wsign-compare` 1 |
| C++ suites (`ctest -R ^unit/ -j 12`) | 212 of 212 pass, 59 s wall, 593 s summed | 212 of 212 pass, 131 s wall, 1,106 s summed |
| Longest suites | `first_order_rt_lambertian` 57 s, `pca_rt` 51 s | `first_order_rt_lambertian` 130 s, `first_order_rt_coxmunk_plus_lambertian` 81 s, `pca_rt` 80 s |
| python | 118 passed, 19 skipped, 49 s | 118 passed, 19 skipped, 74 s |
| installed library | same size and time as the build's | same |

* Release gets almost none of Debug's warnings: the warning flags come with the Debug flags
  (`DEBUG_CXXFLAGS`), so F1 step 3 puts project-owned flags on the library target for every build type.
* **The 19 python skips** (the expected list, frenchpeas): 12 unconditional (`swig_interface_test.py` 5,
  `lua_test.py` 2, `nlopt_constrained_test.py` 2, `scipy_constrained_test.py`, `solar_absorption_and_continuum_test.py`,
  `director_example_test.py:279`); 3 "Lua support not compiled in"; 2 "ABSCO ... test file not found" (bug 3);
  **2 "VLIDORT built with fewer viewing geometries than the test uses"** (`vlidort_multi_view_test.py:38,58`): the
  default `VLIDORT_MAX_USER_VZANGLES` is 1, so these need a build configured with more, which no build does today
  (F0 step 5's "every option gets a configuration").
* ctest's 212 "passed" include the disabled `solar_absorption_gfit_file/basic` that ends on a Fortran stop with
  status 0, and the long and timing tests that return early (review A2): this is the "before" state the pass
  expression will change.

**Per test case** (`../framework-build/logs/before_cases.sh`: each suite of `test_all` run once more with Boost's
JUnit logger, 12 at a time; `merge_cases.py` keeps each file's own suite, since Boost lists every unselected test
unit as skipped): **676 C++ test cases pass in Release and in Debug**, the same ids, in `before/release-cases.xml`
and `before/debug-cases.xml`; plus `solar_absorption_gfit_file/basic`, which crashed in both (bug 4). These two
files, with `<type>-python.xml`, are the comparison baseline; `script/compare_pytest.py` (copied from geocal,
extended for ctest's `status` attribute) compares them.

## 2026-12-06: FT0 group A2, the python test side (sonnet sub-agent)

* `python/test/test_support/approx.py`: no private pytest import; a small local `ApproxBase` (expected, rel, abs,
  nan_ok, the repr, `__ne__`, unhashable) under the eight comparators, which still compare with the public
  `pytest.approx`. Checked by hand that a value off by 10 %, a wrong unit and a different `ArrayAd` compare
  unequal (§1 rule 4). The `pytest <8.2` pin can go (group D, the environment change).
* Bug 3 fixed (`abscodir`, then `ABSCODIR`).
* `test/pytest_wrap.sh.in`: `-p no:cacheprovider` (no `.pytest_cache` in the source tree; the old one deleted),
  `"$@"` for `$*`, `OPENBLAS_NUM_THREADS`/`OMP_NUM_THREADS` 1 unless set (written with `printenv`, since
  `configure_file` expands `${VAR:-1}`).
* `pytest.ini`: `filterwarnings = ignore::DeprecationWarning` removed (§1 rule 11). It was hiding 4 warnings:
  `observation_director_test.py` (a test class with `__init__`, a test returning 0) and two jsonpickle 5.0
  deprecations from `swig_shelve.py` lines 108 and 170. Left for FT (test fixes) and F5 (`swig_shelve.py` goes).
* **Result** (Debug, against `before/debug-python.xml`): 120 passed, 17 skipped; the only changes are
  `absco_aer_valid_range_test` and `absco_coeff_test`, skipped to passed (bug 3). Junit:
  `../framework-build/logs/groupA2/debug-python.xml`.
* `script/compare_pytest.py` (from geocal, reads ctest's `status` too) and `script/merge_boost_junit.py` (per
  suite Boost JUnit files to one) committed with this group.

## 2026-12-06: FT0 group A1, the C++ test wiring (opus sub-agent)

Design reviewed twice by the separate session before it was handed over (its replies in the conversation; the
choices below follow them).

* **Tests found at ctest time**: `test/unit_tests.cmake.in`, in `TEST_INCLUDE_FILES`, runs `test_all
  --list_content` and makes `unit/<suite>` per suite with an enabled case; disabled cases excluded with
  `--run_test=<suite> --run_test=!<suite>/<case>` (tried on `absco_coeff`). A sentinel test `unit/test_all_list`
  fails when `test_all` is missing or can't be listed (checked by hiding it). `test/unit/boost_suite_name.sh` and
  the configure-time list are gone, so a new suite is a test without reconfiguring.
* **`test/run_suite.sh.in`** runs each suite (geocal's form): passes only on status 0 **and** Boost's "*** No
  errors detected", or 77 when every case skipped (`SKIP_RETURN_CODE 77`); output in `test/log/<suite>.log`, per
  case JUnit in `test/junit/<suite>.xml` on every run; `srcdir`, `abscodir`, `LUA_PATH`, one BLAS thread as
  defaults, so a plain `ctest` works. Seen failing three ways: a failing check (status 201), an `exit(0)` in a case
  (139 under the wrapper's logger; with no logger option, status 0 and the "No errors detected" rule failed it),
  a null write (Boost's "memory access violation", 201).
* **Skips by name**: `REFRACTOR_SKIP_UNLESS` (geocal's `GEOCAL_SKIP_UNLESS`) in `unit_test_support.h`, the skip
  record in `global_fixture`, geocal's `main()` in `test_all.cc` (skip summary, 77 when all skipped). Converted:
  the 24 `is_*_test()` uses (macros removed), `absco_coeff`'s "Test Skipped." returns, the RT geometry skips
  (each reason names the variable). Left: 69 `if(!have_serialize_supported()) return;` in 32 files (F0 step 7
  deletes the guards). `script/test_suites.py skips` compares the SKIPPED lines with
  `test/unit/expected_skips/<config>.txt`: `default.txt` (34) and `L2_FP_TIMING_CHECK.txt` (29) written from runs;
  the long ones not yet (the long run is FT0's baseline item). Seen failing: the timing run against `default.txt`.
  `script/merge_boost_junit.py` marks skipped cases.
* **Build-ID guard**: `-Wl,--build-id` (`add_link_options`, not on Apple; `cmake_minimum_required` 3.13);
  `test/check_build_id.sh` compares the Build ID of the library `ldd` resolves with the build's; ctest test
  `unit_installed_library` (`FIXTURES_SETUP`, every suite requires it) and `pytest_wrap.sh` for `_swig_wrap.so`.
  Seen failing after a real library change without install (the suites then "Not Run"). **The prefix rpath is
  stripped from `test_all`'s link** (`test/CMakeLists.txt`): it loads `build-*/lib/librefractor.so` now, the RT
  libraries from the environment; the guard then passes trivially for `test_all` and still matters for Python.
* **Every `*_test.cc` built or listed**: ctest test `unit_test_files_built` (`test/check_test_files.cmake`)
  against `test/unit/tests_not_built.txt` (`<file> <condition> <reason>`: 2 Lua, 2 OSS, 4 "not in TEST_SOURCES;
  FT2 decides"); fails on an unlisted file, a stale entry, or a condition that disagrees (checked with a dummy).
  175 on disk, 167 built.
* Three files the tests left behind now cleaned up (`add_file_to_cleanup`).
* **Result** (Debug, against the before record): ctest 213 tests (211 suites and the two checks), 205 passed, 8
  skipped (suites whose every case skips), 128 s; cases 642 passed, 34 skipped (22 long/really long/timing, 12
  VLIDORT multi-view, each with its reason), no other difference; `unit/solar_absorption_gfit_file` has no test
  (bug 4). Python 120 passed, 17 skipped, with the guard. Bug 5 (`fluorescence_effect/timing`) found by the
  first timing run. Logs: `../framework-build/logs/groupA1/`.

## 2026-12-06: FT0 group B, build fixes (sonnet sub-agent)

* Bug 1: `PYTHON_INSTALL_DIR` from `sysconfig` (the skeleton's form); `setup_fp_env.sh` and `RefractorConfig.cmake`
  byte for byte the same before and after.
* Bug 2: both `pip install` calls with `--no-deps --no-build-isolation`; the source tree's package is installed
  from a fresh copy (`setup.py`, `CMakeLists.txt` for the version, `python/`) in `<build>/bindings/python/pip_src`,
  so nothing is built in the source tree (the stale `<src>/build` and egg-info deleted, not recreated); an editable
  install still uses the source tree. The install log has no "Collecting"/"Downloading". `future`, `nlopt`,
  `progressbar33`, `six` removed from `setup.py` (nothing in `python/refractor` imports them). Proven in this
  environment only, which still holds them: group D's recreated environment is the proof.
* `FindVlidort`, `FindLidort`, `FindTwostream` require the module file next to the library (`vlidort_pars_m.mod`,
  `lidort_pars_m.mod`, `twostream_lps_master_m.mod`): an existence check, which can't see a version mismatch.
* `thirdparty/lidort-3.8/lidort.cmake`, `thirdparty/vlidort-2.8/vlidort.cmake`: the second
  `-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}` removed, so `THIRDPARTY_BUILD_TYPE` takes effect. **In the Debug build
  LIDORT and VLIDORT were Debug sub-builds (`-O2 -g`) and are now Release (`-O2 ... -O3`), as 2stream already was
  and as `AGENTS.md` says they should be;** the Release build is unchanged. No numeric test moved.
* **Result** (Debug, against groups A1 and A2): ctest 213, 205 passed, 8 skipped; python 120 passed, 17 skipped;
  `test_suites.py skips` matches `default.txt` (34). Logs: `../framework-build/logs/groupB/`.
* Code review of group A1 by the separate session: `ft0_a1_code_review_2026-12-06.md` (no wrong result; seven
  findings, fixed in group A1b).

## 2026-12-06: FT0 group A1b, the review's findings on group A1 (sonnet sub-agent)

All seven findings of `ft0_a1_code_review_2026-12-06.md` and its small items:
* `VARIANT=multiview` in `env/Makefile` (`VLIDORT_MAX_USER_VZANGLES=5`, `VLIDORT_MAX_USER_RELAZMS=5`, the values every
  multi-view test needs, and a `REFRACTOR_TEST_VARIANT` cache string the skip check reads), so the 12 C++ and 2
  python multi-view tests run in some build.
* `ninja unit_test` runs `^unit[/_]` (the test-file check included) and then the skip check (`test/skip_check.sh.in`;
  skipped with a note when `RUN_TESTS` is set); `all_test` too.
* Discovery parses stderr only; an unrecognised line or a top-level unit with no cases fails the sentinel.
* Each suite's log starts with its `L2_FP_STATE`; `test_suites.py` refuses logs from another configuration, and
  several variables at once unless `<A+B>.txt` exists; `--variant multiview` is given, never inferred.
* `merge_boost_junit.py` takes the suites from `ctest -N` and writes an error case for a suite with no XML or no
  log.
* `pytest_wrap.sh` also compares the installed `_swig_wrap.so` with the build's (`check_build_id.sh --same`).
* `run_suite.sh` prints a hint for a non-zero status with no Boost report (an `exit()` or Fortran `STOP`, as bug 4).
* The guard test renamed `unit_library_build_id` (it checks the build's own library since the rpath strip).
* Each failure path seen once (a bad listing line, a disagreeing state, a missing XML, a `_swig_wrap.so` mismatch
  against another file, the hint with a stand-in `test_all`).
* **Result**: cases 642 passed, 34 skipped, as before; ctest 205 + 8, the rename the only difference; `ninja
  unit_test` 213 of 213 and the skip check green. Logs `../framework-build/logs/groupA1b/`.

## 2026-12-06: the multiview build (VLIDORT with 5 viewing geometries)

`make -C env configure BUILD_TYPE=Debug VARIANT=multiview` (`pixi-env-debug-multiview`, `build-debug-multiview`),
clean build 12 min 18 s; script and logs `../framework-build/logs/multiview.sh`, `logs/multiview/`.
* **The 12 VLIDORT multi-view C++ cases run and pass** for the first time in any build (`vlidort_driver_multi_view`
  and `_vector` 4 each, `vlidort_rt_multi_view` and `_vector` 2 each): cases 654 passed, 22 skipped (the long,
  really long and timing cases), against Debug's 642 and 34, with no other difference.
* **Python 122 passed, 15 skipped**: the two `vlidort_multi_view_test.py` tests run and pass.
* `test/unit/expected_skips/multiview.txt` (22) written from this run (`test_suites.py skips --variant multiview
  --write`).
* So every C++ and python test that is built runs in at least one build today, except the long, really long and
  timing cases (FT0's long run), the Lua tests (compile-only, §15) and the disabled `solar_absorption_gfit_file`
  case (bug 4).

## 2026-12-06: FT0 group C1, `operator<<` and the sanitizer and coverage options (opus sub-agent)

* `Exception::operator<<` is a free function over a member `append` (geocal's form, `exception_operator_vptr_note.md`),
  so the sanitizer build doesn't take hours on long `e << ...` chains. lib/ has no class derived from `Exception`
  and no `Exception(...) <<` on a temporary (that form no longer compiles; none existed). New cases
  `fp_exception/long_chain`, `fp_exception/derived_chain`.
* `REFRACTOR_SANITIZERS` (ON = address,undefined, or a list; link check) and `REFRACTOR_COVERAGE` (`-O0 -g
  --coverage`) in the top `CMakeLists.txt`, through `add_compile_options`/`add_link_options` for C and C++ only:
  **no Fortran gets the sanitizer** (the RT libraries are ExternalProjects that only see `THIRDPARTY_Fortran_FLAGS`;
  lib/'s Fortran is mostly vendored RT code; Debug Fortran already has `-fcheck=all`); coverage reaches lib/'s
  Fortran and the SWIG wrapper, not `thirdparty/`. No `-DBZ_DEBUG` under `undefined`/`vptr`. The SWIG module gets
  ASan only. `script/lsan.supp` (no active entry: the skeleton's and geocal's name their own tests) and
  `script/ubsan.supp`; the sanitizer environment goes into `run_suite.sh`, `pytest_wrap.sh` (with `LD_PRELOAD`) and
  the discovery's `--list_content` run, only in a sanitizer build.
* Both options off: `ninja -t commands` identical for `librefractor.so`, `test_all`, `_swig_wrap.so`. Tests against
  group A1b: cases 644 passed, 34 skipped (the two new cases the only change); ctest 205 + 8; python 120/17; skip
  check green. Logs `../framework-build/logs/groupC1/`.
* Seen in the compile lines: the C++ is compiled as `-std=gnu++14` today (F0 step 3 is the C++23 switch).

## 2026-12-06: the first sanitizer run and the coverage build (FT0, FT1's input)

`VARIANT=asan` (`-DREFRACTOR_SANITIZERS=ON`: ASan and UBSan, no `BZ_DEBUG`) and `VARIANT=coverage`, each in its own
environment; script `../framework-build/logs/asan_coverage.sh`, logs `logs/asan/`, `logs/coverage/`.

* **The first attempt found bug 6**: both builds' `librefractor.so` had an undefined symbol
  (`GroundRossLi::NUMBER_PARAMS`), so nothing could run. Fixed; rerun.
* **Sanitizer run** (Debug, ctest 6 at a time): **2 hours 5 minutes** (7,492 s of test time; under ASan the
  configuration fixtures load so slowly that suites whose cases all skip still take 7 to 15 minutes, the longest
  suite 36 minutes). **210 of 213 pass; 3 fail: bugs 7 (a leak in `CostMinimizerGSL`), 8 (a heap overflow in a
  test) and 9 (uninitialized `bool`s in a test).** No ASan or UBSan report in the library's own code paths
  otherwise. Per case: 641 passed, 34 skipped, the two suites that aborted (8, 9) as errors. **Python under ASan:
  120 passed, 17 skipped** (6 min 13 s), no sanitizer report. These three are the expected failures of the
  sanitizer run until F0 step 9 fixes them.
* `script/merge_boost_junit.py` now records a suite whose JUnit file was cut off by an abort as an error, instead
  of stopping.
* **Coverage build** (`-O0 --coverage`): every test passes (ctest 205 + 8, 30 min; cases 644 passed, 34 skipped;
  python 120 passed, 17 skipped, 13 min 34 s). Its `.gcda` files are FT1's first numbers.

## 2026-12-06: FT1, the first coverage numbers (sonnet sub-agent)

`script/coverage.sh [--cpp-only|--python-only] <coverage build>` (from geocal's, for the CMake build: no
configure or install, zeroes the counters before each run, checks the installed library's Build ID before the
python run) and `script/coverage_summary.py`. Numbers and tables: **`ft1_coverage_2026-12-06.md`**.

* **Hand-written C++ in `lib/`: 67.4% from the C++ tests alone, 70.3% with the python tests** (22,546 lines, 611
  files, 58 files at 0%). By directory, alone / with python: Interface 62.6 / 67.2, Implementation 61.8 / 63.7,
  RadiativeTransfer 75.5 / 79.4, StateMapping 65.7 / 71.5, Support 74.8 / 77.2, Example 85.9 / 94.5.
* Separately: the generated RT interface 57.5% (28,436 lines); lib/'s own Fortran 42.1% (9,857 lines); the SWIG
  wrapper 10.5% of 1.2 million lines from the python tests.
* **The python package `refractor.framework`: 43.7%** (4,471 statements); `output` 22%, `config` 31%, `executor`
  35%, `factory/creator` 47%, `director` 74%, `factory` 79%; the largest gaps `muses_osp.py`,
  `factory/creator/forward_model.py`, `retrieval.py`, `absorber.py`.
* geocal before its Phase T, for scale: 57% C++ (62% with python), 59% python. FT8's starting criteria are 80%
  for both.
* Not yet measured (FT1's other two numbers): how many of the 312 serializable classes round-trip in a test, and
  what fraction of wrapped methods the python tests call. They come with FT3(a) and (d), which build exactly those
  tables.

## 2026-12-06: FT0 group D, the pytest pin, the recreated environment, `env/minimums`

* `env/linux/pixi.toml`: `pytest = "<8.2"` dropped (group A2 removed the private import), the stale `setuptools`
  comment rewritten (it is the build backend under `--no-build-isolation`). Applied with `pixi update pytest` in
  `pixi-env-debug`: **`pixi list` before and after differ by pytest only (8.1.2 to 9.2.0)**
  (`../framework-build/logs/pixi_list_debug_{before,after}_pin.txt`); lock copied back with `make update-lock`.
  Python tests under pytest 9: 120 passed, 17 skipped, the same 4 warnings (xdist reports the collection warning
  once per worker).
* **`pixi-env-debug` and `build-debug` recreated from the lock** (`make recreate-env`, then a clean build and every
  test; `logs/groupD/`): the install downloaded nothing, and `future`, `nlopt`, `progressbar` are absent (`six` is
  conda's, a dependency of `gdb`), **so bug 2's fix is proven in an environment that never had them**. Against
  group C1: cases 644 passed, 34 skipped; ctest 205 + 8; python 120 / 17; the skip check green. No difference.
* **`env/minimums/`**: `env/linux`'s manifest and lock as they are now (python 3.13, gcc 16, Boost 1.92), its own
  header and name; `make -C env configure ENV_NAME=minimums` gives `pixi-env-debug-minimums`. Its lock is byte for
  byte the one `pixi-env-debug` was just recreated from, so the run above is the minimums baseline; the
  environment is built when a minimums check is next needed. `env/linux` moves to python 3.14 next.

## 2026-12-06: `env/linux` to the newest packages (python 3.14), against `env/minimums`

`../framework-build/logs/py314.sh`: the minimums Debug build first (`make configure ENV_NAME=minimums`:
`pixi-env-debug-minimums`, `build-debug-minimums`, kept as the previous environment), then `pixi-env-debug`
recreated unlocked from the new manifest (python `3.14.*`, `exclude-newer` 2026-11-29, Boost unpinned; gcc 16 kept
for the RT packages' `.mod` files), the lock copied back, the same clean build and tests. Logs `logs/minimums/`,
`logs/py314/`.

* **What changed** (`pixi list` before and after, 275 packages, 38 changed, `pkgconf` gone): **python 3.13.18 to
  3.14.10** (with `libpython`, `python_abi`, `python-gil`); `cmake` 4.5.0 to 4.5.1; the rest are packages framework
  doesn't call (aws, qt6/pyside6, libpq 18 to 19, openldap, lxml, fonttools, ruff, coverage, llvm 23.1.5 to 23.1.6,
  certificates). **Unchanged: Boost 1.92 (still the newest on conda-forge), GSL, HDF5, Blitz, Eigen, OpenBLAS,
  gcc/gfortran 16, numpy, scipy, h5py, netCDF4, swig.** So the release-notes reading of the procedure
  (`env_update_third_party_checks.md` step 2) is python 3.14's alone.
* **Python 3.14 for framework**: `multiprocessing` defaults to `forkserver`; framework's python has no
  `multiprocessing`, `concurrent.futures` or `fork` (grep of `python/`, `bin/`, `support/`). refractor-muses does
  (`refractor_retrieve.py:213`, a `Process` given the retrieval object): added to §9 for refractor-muses.
* **Results, the same in both** (py314 against minimums, test by test): cases 644 passed, 34 skipped; ctest 205 + 8;
  python 120 passed, 17 skipped, the same 4 warnings; the skip check green; 5,411 warning lines in each build.
  At FT0 only test results exist to compare between environments (no outputs are compared yet: the numerical
  baselines are F0 step 8).
* Adopted: `env/linux` is the default on python 3.14; `env/minimums` keeps python 3.13. `pixi-env-release` and
  `build-release` are still the old lock (python 3.13): recreated when next needed (`make recreate-env
  BUILD_TYPE=Release`); likewise the asan, coverage and multiview environments.

## 2026-12-06: the per-suite timing and warning baselines (FT0)

From the junit files already recorded (no new run).

* **Timing** (wall time per suite, ctest `-j 12`, frenchpeas): Release 212 suites, 593 s summed, 59 s wall
  (`before/release-unit.xml`); Debug (python 3.14) 213 suites, 1,097 s summed, about 130 s wall
  (`py314/debug-unit.xml`). Ten suites are half the time in Release and 57% in Debug: `first_order_rt_lambertian`
  (57 s Release, 131 s Debug), `first_order_rt_coxmunk_plus_lambertian` (33, 82), `pca_rt` (51, 78),
  `first_order_rt_coxmunk` (29, 72), `l_rad_rt_lambertian` (31, 62), `atmosphere_standard` (13, 52),
  `l_rad_rt_coxmunk` (24, 46), `absorber_absco` (19, 45), `twostream_driver` (29, 32), `optical_properties` (27 Debug);
  123 of 213 Debug suites take under a second. The RT suites dominate, as the plan expected for the serialized
  configuration fixtures (30 test files load one per case). Under ASan the same suites took 2 hours (the
  sanitizer entry above). Not optimized now; FT3 adds to these suites, so their fixture cost is worth a look then.
* **Warnings** (Debug, clean build, python 3.14, the same in minimums): 5,411 `warning:` lines. By flag:
  `-Wignored-qualifiers` 5,024 (all from the generated `spurr_interface_types.h` 2,697, `lidort_interface_types.h`
  1,472, `vlidort_interface_types.h` 855: F1 step 2a regenerates them), `-Woverloaded-virtual=` 75 (54 in
  `lib/Interface/problem_state.h`, 9 `spectrum_effect_imp_base.h`, 8 `spectrum_effect.h`, 2 `cost_func_state.h`),
  `-Wcast-function-type` 5 (the SWIG wrapper `swig_stdPYTHON_wrap.cxx`), `-Wheader-guard` 2
  (`boost_rational_serialize_support.h`), `-Wsign-compare` 1 (`swig_rules/lib/swig_to_python.h`), and 292
  doxygen lines (`DOT_MULTI_TARGETS` obsolete in `swig_rules/doxygen_single.cfg`). Release: 304, nearly all the
  doxygen ones, since the warning flags come with `DEBUG_CXXFLAGS` (F1 step 3). This is the baseline F1 step 3's
  `check_all.sh` compares against; counted by line, as each warning is reported once per including file.

## 2026-12-06: the long tests and the files tests write (FT0's last runs)

`../framework-build/logs/long_files.sh`, in `build-debug` (python 3.14); logs `logs/long_files/`.

* **`L2_FP_LONG_CHECK`** (21 min): 210 of 213; **`L2_FP_REALLY_LONG_CHECK`** (20 min): 210 of 213. These cases had
  never run. The same three suites fail in both: bugs 10 (`lsi_rt`), 11 (`connor_cost_function`), 12
  (`standard_forward_model`), all as numbers past their tolerance, none a crash. Expected skips written:
  `test/unit/expected_skips/L2_FP_LONG_CHECK.txt` (20), `L2_FP_REALLY_LONG_CHECK.txt` (17). With
  `L2_FP_TIMING_CHECK.txt` (29, bug 5's case fails there) every configuration now has its file.
* **Files tests write** (each suite once in its own empty directory, 12 at a time): four files left behind,
  `absorber_absco.xml`, `test.txt` (`lidort_driver_lambertian_solar`), `test_compress.txt.gz` and
  `test_uncompress.txt` (`fstream_compress`): now `add_file_to_cleanup`, checked (nothing left). No two suites write
  the same name, so per case run directories (geocal's) aren't needed. One suite failed only in this form: bug 13.
* Bug 14 (a test that can't fail) found reading these logs.

## 2026-12-07: review of the plan, the architecture and the API (plan §13.10; no library code changed)

Asked by the maintainer: review the plan; what did geocal miss and find later; is the architecture sound, are
there fat interfaces; how did geocal change its API; how does refractor-muses use framework; update the plan.

* **How:** eight read-only sub-agents on the stronger model, one area each, with written briefs (two on
  geocal's notes, four on framework's design by area, one on the Python package, one on refractor-muses'
  source at `maap_work` `7ea4414f`). No build was run by any of them. Their reports are saved unedited in
  `claude_notes/design_review_2026_12/` (taken from the sub-agents' transcripts, since a sub-agent's report
  comes back as a message). The lead then checked the key fact of each recommendation: the review note's §2
  lists what was run, what was read and what is one reviewer's claim. There was no separate verifier pass.
* **Result:** `claude_notes/architecture_review_2026-12-07.md`. The architecture is sound. 37 design items
  (DR1 to DR37) as proposals for the FT2 sitting; the plan got Phase FD and the changes listed in its §13.10.
* **Run by the lead** (the Debug environment `pixi-env-debug` for the C++ probe, the Release SWIG build
  `pixi-env-release`, python 3.13, for the Python one; both programs now in `script/bug_hunt/`):
  * `matrix_close_probe.cc`: `max(abs(A - B)) < tol`, which is `BOOST_CHECK_MATRIX_CLOSE_TOL`. Without
    `BZ_DEBUG` (`-O2`): a NaN in B passes (max 0), all NaN passes (max `-1.79769e+308`), two empty arrays
    pass, 3 elements against 5 and 5 against 3 pass (max 0), 3 against empty is a segmentation fault. With
    `-Og -DBZ_DEBUG`: the first three pass, a shape mismatch aborts in `blitz/bounds.h:94`. Bug 15.
  * `value_type_probe.py`: 877 names in `refractor.framework`; `str(DoubleWithUnit(1, "m"))` is `'1 mh'`;
    `DoubleWithUnit == DoubleWithUnit` is `False`; `DoubleWithUnit * 2` a `TypeError`; `ArrayAd[-1]` returns
    `1.5e-323` and `ArrayAd_double_2[5, 5]` on a 2x2 returns `0.0` (reads outside the array); `ArrayAd[3]` on 3
    elements raises `IndexError` (the one check there is); a 3 value with a 5x2 Jacobian is accepted;
    `SpectralRange.copy()` has an uncertainty of shape `(0,)` where the original has `(2,)`; a 4 element
    uncertainty for 2 data points is accepted; `rf.Pressure.DECREASING_PRESSURE` is an `int`; the name
    `StateMappingInerpolateLinearLinear` that `creator/mapping.py` calls doesn't exist; `rf.np`, `rf.os` and
    `rf.plt` do. Bugs 16 to 20.
* **Read by the lead:** every non-test `clone()` call in `lib/` (all inside other `clone()` bodies, apart from
  the value types'), the seven wrong `clone()` bodies (bug 21), `ForwardModelSpectralGrid` and its Python
  subclass (bug 22), `AtmosphereStandard`'s caches (the order in `optical_depth_wrt_rt`: a suspicion for FB,
  not a row), the refractor-muses lines the plan's §3.3 and §9 now cite.
* **Counts repeated by the lead on refractor-muses' source:** 187 `.py` files and 79.1k lines under `python/`;
  `import refractor.framework as rf` in 80 files (101 with `tests/`); 116 distinct `rf.` names (136); 34
  direct subclassings of an `rf.` class under `python/`, 8 in `tests/`; framework's factory and config layer
  used only by `omi/config/` (13 files) and its two tests (`tests/unit/raman_effect_test.py`, `config_test.py`).
* **Not done:** nothing fixed (bug 15 is the next work item, before FT3); the plan's changes are staged, not
  committed, for the maintainer's reading; the reviewers' scratch scripts for the counts were not kept.
* **`clone()`, looked at again the same day at the maintainer's question, and decided: removed in 2.0** (plan
  §0; the review's §3.2a). Counted by the lead: 40 pure virtual declarations; 123 implementations (52 in
  `.cc` files, 71 inline in headers); 106 lines in 101 `.i` files; in `lib/` outside tests 44 calls, each
  inside another `clone()` body (plus four value-type `.clone()` calls); 47 calls in seven C++ test files
  (`atmosphere_standard_test.cc` 29, `pca_rt_test.cc` 7, `first_order_rt_test.cc` 7, one each in
  `ground_ross_li_test.cc`, `fluorescence_effect_test.cc`, `altitude_hydrostatic_test.cc`,
  `atmosphere_fixture.cc`); no Lua registration and no `.lua` file names it; one call in framework's Python
  tests; none in refractor-muses, which has nine `def clone`. History: in the first commit (`807d312e`, the
  2015 import); its consumer in OCO's `level_2` of 2015 (`../Level2`, read for this) was
  `lib/RegisterOutput/*_output.cc` (`pfreeze = p->clone()` for the a priori values in the output file), which
  left framework in `31c2c55b` and `f0636cae` (2019-05-20). Found while checking the replacement:
  `SubStateVectorObserver` serializes `pstart` and `notify_add` throws unless it is -1, so a serialization
  copy of an attached object can't be attached to a second state vector (F1 step 2b says what the tests do
  instead). When it is done was not chosen, so it stays at F1 step 2b. Nothing deleted today.

## 2026-12-07: the FT2 sitting, by round (plan "Current state"; no library code changed)

The maintainer asked to be taken through the open questions of the plan (§12) and of the review (§4 of
`architecture_review_2026-12-07.md`). They are taken in seven rounds (the plan's "Current state" has the
table); each round's rulings go to the plan's §0 and §12, to the step they change, and to the tables' last
columns. Staged, not committed.

* **Round 1, how the work is organized.** Q35: yes, Phase FD after review pass 1 and before F2, with a review
  of its changes at its end. Q33: yes to both, Phase FR as written and its readers also read refractor-muses'
  usage. Q32: (b), every public function in the installed headers whose non-const arguments are results.
  Q25: a last commit in the old `rt_interface_generation` repository pointing to framework, **at the end**:
  the old repository is maintained until all the 2.0 changes are merged to `master`; the step is outside the
  plan and follows it (a reminder at the end of the plan's §5, in "Current state" and in §0). Added by the
  session as a consequence, not ruled on: until then a commit made in the old repository is brought into
  framework's copy with `git subtree pull` (F1 step 2a), and Q32's list is counted again after F1 step 2b's
  deletions.
* **Checked before round 2** (grep on refractor-muses' source and on framework, for the delete candidates):
  no reference in refractor-muses to the Connor classes, the GSL solvers, `MaxLikelihood`, `xgas` and the
  other `AbsorberAbsco` reporting methods, the C++ OSS classes, `AsciiTableFile`, `GenericObjectMap`,
  `FdForwardModel`, `AtmosphereLegacy`, framework's executor and output modules. Three corrections recorded:
  the `Ils` setter `high_res_extension` has one caller there (`tests/refwrapper_lite/simulation.py:396`; the
  review's DR4 row had none); `connor_solver_map` has a `.i` and a Python creator (the triage table's B7 said
  no `.i`); refractor-muses' live code uses no framework solver at all, `NLLSSolverLM` being in its
  `omi/config` only (the triage table's D2).
* **From geocal's session, the same afternoon:** its review of its own plan is committed (geocal `48ffc157f`);
  what applies to framework is §10 of its `code_quality_followup_lessons_for_framework.md`. Not read yet; a
  row in the plan's "Current state" says what it is said to hold and that it is read before round 5.
* **Round 2, as far as ruled on 2026-12-07** (item by item; the tables' last columns have each):
  `h5diff_git_wrap` and `compare_hdf` deleted, a `textconv` summary driver in their place (tried in a scratch
  repository by a sonnet sub-agent, the key diff repeated by the lead); `create_solar_tables.py` replaced by a
  program that takes band ranges, with an entry point and a test (tried on a scratch copy by a sonnet
  sub-agent: five patches, 6.8 s; bugs 23 and 24 found); `SolarAbsorptionGfitFile`, `Level1bCache`,
  `Level1bScaleRadiance`, `MerraAerosol`, the four initial guess classes, `AbsorberAbsco`'s reporting methods
  kept; **the Connor solver, the GSL solvers and the whole solver framework kept** (DR2, DR3, DR19: leave);
  **a `Heritage` directory** for kept-but-unused code (`lib/Heritage`, the `heritage` Python subpackage,
  `rf.heritage` under nanobind; `lib/Lua` stays): plan §0, F1 step 2c, F5 step 5a. Open in round 2: the C++
  OSS classes (the maintainer is reading them), and the block (DR4, the first part of DR5, DR6, the first
  half of DR7, DR9, `atmosphere_legacy`, B6, the rest of B9, the dead `support/utils` scripts).
* **The maintainer, the same day:** use sub-agents to keep the main session's token use down, sonnet or opus
  as fits.
* **Round 2, continued (2026-12-07):** the C++ OSS classes kept and to be made testable against
  refractor-muses' `liboss` (triage D1 has the comparison and the F0 step); DR4 item by item, each described
  and checked by a sonnet sub-agent: `spectral_domain_type_preference` deleted with a fix (an empty band's
  `SpectralDomain` gets the instrument's unit), the `Dispersion` alias deleted, both `high_res_extension`
  setters deleted with a units argument on `IdentityIls`. Open in DR4: `band_name`, `NoiseModel`,
  `Level1bInfo`, `LRadRtFixedStokesCoefficient`, `rt_driver_compare`/`_scenario`.
* **Round 2, the checks of DR5, DR6, DR9 and triage B5, B6, B9, E** (two sonnet sub-agents, 2026-12-07; each
  item described, its users searched in framework, its Lua and Python, and refractor-muses). Confirmed without
  a user: `state_used()`, `reset_timer`, `AtmosphereStandard`'s `rh` and `constant`, the `Ils`/`Instrument`
  observer chain (and nothing is stale when the dispersion changes: no class caches the grid), the
  `NamedSpectrum` vector notification, `fp_type_index.h` (its twin in `swig_rules/lib` is the one used),
  `fd_forward_model`, `Perturbation`. Tests only: `OpticalPropertiesWrtInput`, `AtmosphereLegacy` (four test
  files, not three), `fstream_compress`, `closest_point.h`, `ascii_table_file` (the three xsec tests read
  their expected data with it). **Not as claimed:** `generic_object_map` holds the eight `.bin.gz` fixtures
  (`SerializedConfigurationFixture` reads a `GenericObjectMap`; about 36 test files) and can't go; the two
  unused `*_wrt_state_vector` functions are the subject of two long finite-difference tests; `rh` and
  `constant` are constructor arguments at 8 test sites, the creator, 4 active Lua calls and 2 refractor-muses
  sites; `np_to_array_ad` has a second, broken user (bug 26); `apply_instrument_units` has an unreferenced
  creator; `hdf_constant` is a stub that returns -1 for every value; `BadSampleNoiseModel` has nothing to do
  with `Perturbation`. Bugs 25 and 26 found. The four dead `support/utils` scripts are installed
  (`CMakeLists.txt:311`) and fail at import: deleted by the maintainer's ruling.
* **Round 2, the check of DR7** (a sonnet sub-agent, 2026-12-07). The executor stack, `output/`, `plot.py`,
  `safe_matplotlib_import.py` and the three `bin/` programs have no user in refractor-muses, the tests or the
  supplement (confirmed). **Not as the review said:** all of them load on `import refractor.framework`
  (`__init__.py:22-24` star-imports `executor` and `output`, whose `__init__` files glob their directories), so
  matplotlib, pyplot and netCDF4 are imported and the matplotlib backend is switched at package import;
  `from refractor.framework import creator` works only because `configuration_interface.py` imports it;
  `write_optical_properties.py` is broken too (`progressbar`, the old import path); `executor/config.py` is
  live (the fixture generators use it). Creators: 139 classes (134 concrete); the fixtures and example
  configurations need 74 with base classes (the review: 63), refractor-muses' `omi/config` 56, 20 of them
  only it; 46 referenced by nothing (the list is in the sub-agent's report, kept in this session only: redo
  the count with a script in `script/` when the row is carried out). Seven `rf.` names in the creators don't
  exist (bug 20's four, bug 26, and `rf.OssRetrievalFlags`, `rf.OssForwardModel` without an OSS build).
* **Round 2 closed (2026-12-07).** The last rulings: DR9 (the Stokes vector notification kept with a test; the
  `Ils`/`Instrument` chain decided with DR24); DR5 (`state_used`, `reset_timer` deleted; `rh`, `constant` kept;
  two items deferred to DR15 and DR16; `AtmosphereLegacy` deleted at the end of FD, as the oracle until then);
  DR7's first half (the executor, `configuration_interface.py`, `output/` and `run_rf_config.py` kept in
  `heritage` with an end-to-end test; `testing.py`, `plot.py`, `safe_matplotlib_import.py`,
  `construct_config_diagram.py`, `write_optical_properties.py` deleted; nothing of it loaded at package
  import); `FdForwardModel` kept with a test, the `Perturbation` family deleted; `hdf_constant` deleted (a
  stub), `ApplyInstrumentUnits` kept with a test; DR6 (three deletions, `closest_point.h` kept,
  `ascii_table_file` to test support, `generic_object_map` stays); **all Ruby leftovers go** (the list is in
  the review's DR6 row). Each ruling is in the last column of the review's table or of the triage table. Not
  yet carried into the plan's steps (F1 step 2b's list, FT's test list, F0's OSS step): done when the sitting
  ends, from the two tables.

## 2026-12-07: the FT2 sitting, round 3 (interfaces): the checks before the rulings

Two opus sub-agents, read-only, one for DR11 to DR14 and Q38, one for DR15 to DR18 and DR20. Their reports
are in the session only; what a later step needs is here.

* **DR15 to DR18, DR20 (atmosphere), checked 2026-12-07:**
  * `RtAtmosphere`: 11 pure and 7 defaulted virtuals, no director (a Python atmosphere is impossible today),
    implementers `AtmosphereStandard` and `AtmosphereLegacy` only. Through the base: `spurr_rt.cc`,
    `l_rad_rt.cc`, `radiant_driver.cc` call the three `*_wrt_rt` functions and `intermediate_jacobian`; nobody
    calls `optical_properties` or `column_optical_depth` through the base (LSI, PCA, Raman, Fluorescence,
    Chapman hold or cast to `AtmosphereStandard`). In `AtmosphereStandard` the `*_wrt_rt` route calls
    `fill_cache` and then the same `OpticalPropertiesWrtRt` object, so it constructs the same thing and costs
    three more map lookups and one deep copy into `total_od_cache` per new wavenumber. So DR15 adds no cost per
    wavenumber (read, not timed). The one refractor-muses call
    (`old_py_retrieve_wrapper/muses_py_forward_model.py:1026`) is on an `AtmosphereStandard`: no change there
    if the functions move to that class and are not deleted. `RtAtmosphere` and `AtmosphereStandard` archives
    don't change.
  * **The stale-cache suspicion of the review's §5 is real by reading, not reproduced:**
    `optical_depth_wrt_rt` returns a `total_od_cache` hit without `fill_cache`, the only place that notices a
    change of sensor, and `SpurrRt` asks for the optical depth first (`spurr_rt.cc:146,209`);
    `column_od_cache` has the same flaw and ignores `spec_index`. A bug fix that doesn't need DR15.
  * `OpticalProperties`: seven classes, every step virtual inheritance; `Lsi` and `Pca` differ in 81 of 335
    lines; three members of `ImpBase` are serialized and never set; eight accessors have no caller outside
    the family. The "four copies of the chain rule" (`spurr_rt.cc:302-306`, `l_rad_rt.cc:431-434`,
    `radiant_driver.cc:218-224`, `rt_atmosphere.cc:57-148`) index the Jacobian three different ways, so one
    helper needs a layout argument. **No stored archive holds an `OpticalProperties`** (the review's "archives
    change" is wrong).
  * `Absorber`: `total_air_number_density_layer` has one C++ caller (`raman_sioris.cc:266`) and refractor-muses'
    legacy subclass overrides it for that; `gas_number_density_layer` is used by `output/atmosphere.py` and by
    refractor-muses (`muses_optical_depth.py:78,98,135`). Every `AbsorberAbsco` construction passes `Absco`
    objects; the typed vector needs a new SWIG vector template and Lua registration.
  * `AtmosphereStandard`: six C++ constructors, four Lua, six creator branches; the full constructor already
    accepts null aerosol, ground and surface temperature (`initialize()` checks only absorber, pressure,
    temperature, altitudes). Both refractor-muses calls use the 8-positional form, whose order differs from
    the full one. Not checked: whether luabind passes `nil` as a null pointer.
  * `Aerosol`: of the four casts the review listed, the new function removes only the LSI and PCA ones; the
    other two are in `attach_children_to_sv` (test callers only) and need other accessors.
* **DR11 to DR14, Q38 (forward model, RT, instrument), checked 2026-12-07:**
  * `RadiativeTransfer`: 5 pure virtuals, no director. Through a base pointer, non-test code calls only
    `reflectance` (`standard_forward_model.cc:75`, `director/oss_forward_model.py:59`, refractor-muses
    `irk_forward_model.py:341`); every `stokes*` and `number_stokes` call is on a more derived type.
    refractor-muses' two Python RTs raise `NotImplementedError` in `stokes` and `stokes_and_jacobian`
    (`muses_radiative_transfer_vlidort.py:246-260`, `_oss.py:233-245`) and define neither count; neither is
    attached to a state vector. `reflectance_ptr` exists because SWIG can't return a `Spectrum` by value
    from a director, so **it can't go before F5**. The change is about 12 files and 5 `.i` (the review: 6
    and 2). Every Lua `*_create` returns a `shared_ptr<RadiativeTransfer>`, so OCO-style C++ that wants
    Stokes from it would cast (OCO not checked).
  * What `reflectance()` returns: sr^-1 reflectance for the solar RTs; the same label with thermal emission on
    (bug 27); a transmittance from `ChapmanBoaRT`; a radiance in W/(cm^2 sr cm^-1) from refractor-muses' OSS
    RT, whose docstring says so. A rename touches about 60 lines in framework (45 of them in 7 test files)
    and 3 in refractor-muses.
  * `ForwardModelSpectralGrid` (bug 22): **latent, not live**. No C++ code receives the Python grid (the one
    hand-off, `apply_spectrum_corrections`, is commented out of `OSSForwardModel.radiance`), so "it fixes
    tropomi's OSS grid" doesn't hold. Going virtual changes internal dispatch too (`high_resolution_grid`
    calls `low_resolution_grid`; `interpolate_spectrum` calls `high_resolution_interpolated_grid`).
  * `setup_grid()`: from 2015, when the grid was cached and could depend on the state vector; since
    `637b1cb8` (2015) the grid is recomputed on every call, so the reason is gone. Called from Lua
    (`config_common.lua:327`), two creators, six tests and the OMI fixture script; refractor-muses has 8
    calls and 5 Python definitions. A constructor-built grid goes stale only through the three pointer
    setters of `StandardForwardModel`, which nothing calls. The Python `OSSForwardModel` loads its training
    data in `setup_grid`.
  * `SampleGrid`: `sample_grid()` has no caller but is the function implementers override
    (`SampleGridSpectralDomain`, the Python `SpectralFitSampleGrid._v_sample_grid`); the cheapest form makes
    `pixel_grid` the pure one (2 C++ and 1 Python implementer, 4 `.i`, no call site). `IlsFastApply` from
    `IlsImpBase` saves four trivial members and would add the observer edge DR24 looks at.
  * `jpl_master` is fully merged; James McDuffie's work of 2026-11-30 to 12-03 (multi-view, thermal) is inside
    `SpurrRt` and the drivers and touches none of these base classes.
  * Bugs 27 and 28 found.
* **Round 3 ruled (2026-12-07):** "yes to all your recommendations", after both checks. The rulings are in
  the review's table, rows DR11 to DR18 and DR20 (DR19 was ruled with DR2), and Q38 in the plan's §12. In
  short: DR11, DR12, DR13 (with a no-op `setup_grid()` for one release), DR14 (the name only), DR15 (moving
  the functions to `AtmosphereStandard`), DR16 (the smaller version), DR18: do; DR17: two parts in FD, two at
  F5; DR20: leave; `reflectance` keeps its name. Phase FD's steps FD4 and FD5 are rewritten from these when
  the sitting ends.

## 2026-12-07: the FT2 sitting, round 4 (state vector): the checks before the rulings

* **DR21 to DR23, checked 2026-12-07** (an opus sub-agent, read-only; its report is in the session only):
  * Layout today: `notify_add` sets `pstart = Sv.observer_claimed_size()` and advances the counter by `plen`
    (`sub_state_vector_observer.h:59-65`); the counter has a public setter bound to Python
    (`state_vector.h:129`, `state_vector.i:42`). A component never attached keeps its constructor values with
    no derivative and nothing notices. Attaching pushes nothing: derivatives arrive with the next
    `update_state`, which also overwrites the values. `remove_observer` doesn't lower the counter; its
    `keep_state_when_removed_` flag is sticky and has no user.
  * refractor-muses places each object by saving the counter, writing `pstart` into it, attaching, and
    restoring it (`muses/current_state.py:664-670`; a second copy in
    `muses_py_fm/current_state_uip.py:561,610-616`), and sets the total size first
    (`current_state.py:700-701`): **the total can include elements no object consumes, so an explicit size
    stays**. `add_fm_state_vector_if_needed` has 27 call sites. The five `update_state(state)` lines:
    `cost_function_creator.py:156`, `refractor_fm_object_creator.py:1064`,
    `muses_oss_fm_object_creator.py:482,650,743`. `fm_sv.add_observer(atm)` attaches the atmosphere, which
    holds no state but turns on its cross-channel cache in `notify_add`.
  * Framework's creators attach in sorted dictionary order and build the initial guess and covariance in the
    same order; the Lua full tests' expected layout comes from attach order.
  * `blocks()` can be computed from the observers (each has `pstart`, `plen`), with no registry and no
    archive change.
  * The "everything reachable is attached or fixed" check: `subobject_list()` is on about 37 classes and has
    holes (the ILS and dispersion aren't reachable, refractor-muses' Python forward models don't implement
    it, observations aren't under the forward models); refractor-muses leaves holders unattached every step
    on purpose (elements not retrieved in that step), so do framework's excluded components and the
    children of `SubStateVectorProxy`. Both would fail the check today unless they mark such objects.
  * `StateMapping`: of nine implementations only `StateMappingAtIndexes` keeps state between calls
    (`mutable full_state`; `mapped_state` writes into it and returns an alias). A hazard, no live bug: the
    one path that would go wrong (`MaxAPosterioriSqrtConstraint`'s constructor calling
    `retrieval_state(zeros)` on one) has no user. The full change (an `x0` member in `SubStateVectorArray`)
    changes the archive of every state-holding class, not one. refractor-muses: one subclass
    (`state_mapping_update_array.py`), eight wrappings in `retrieval_array.py`, three classmethods patched
    onto `StateMappingBasisMatrix` (`:186,207,234`), the mapping kind tested by name in six places.
  * `SubStateVectorArray2`: differs from `SubStateVectorArray` in the observable base only; one
    instantiation (`ObservationSvImpBase`); the merge is 5 files, the Python name and archive key can stay.
* **DR24, DR25 and Q36, checked 2026-12-07** (an opus sub-agent, read-only; its report is in the session only):
  * Notification: `notify_update_do` calls the typed observers and then the cache-invalidation list
    (`observer.h:264-277`), and `AtmosphereStandard::invalidate_cache()` re-notifies its own observers, so a
    cache edge can run code too. About 25 of 40 `notify_update` overrides ignore their argument.
    **Duplicate edges, all in `AtmosphereStandard`:** absorber (`.cc:239` and `:240`), aerosol (`:255`,
    `:256`), and pressure (`:258`, `:243`; the review missed it); the RT observers are notified twice per
    change. Hand-written stale flags: seven, not four (also `AbsorberAbsco::cache_tau_gas_stale`,
    `AerosolOptical::cache_is_stale`, the `*_spec_index_cache = -1` of `SpurrRt`, `LRadRt`, `RadiantDriver`).
  * Eager handlers: `twostream_driver.cc:673`, `first_order_driver.cc:43`, the multi-scatter driver (`:99`)
    and `pca_rt.cc:83` read `number_layer()` and `ground()->spurr_brdf_type()` inside the notification, and
    the atmosphere is attached before its children in the fixtures and in Lua, so they read a pressure not
    yet updated. No wrong number found: the pressure's own notification repairs it afterwards, **and with
    `AbsorberXSec` only the duplicate cache edge does, so the duplicates can't be dropped before the eager
    reads move.** Bugs 29 and 30 found.
  * The `SampleGrid` to `Ils` to `Instrument` chain: only forwards, nothing caches at its end, no Python
    observer. `Observable<Ils>` and `Observable<Instrument>` can go; `Observable<SampleGrid>` and
    `Observable<InstrumentCorrection>` stay while the mixin stays (`SubStateVectorArray` calls
    `Observable<Base>::notify_update_do`).
  * Observable with no observer anywhere: `Instrument`, `StokesCoefficient`, `Pcloud`, `ScaleCloud`,
    `SurfaceTemperature`, `SpectrumEffect`, `Observation`, `GenericState`, `RadiativeTransferRetrievable`,
    `CloudFraction`. refractor-muses has no typed component observer and already uses the cache channel
    (`muses_refractive_index.py:22-25`, `muses_altitude_pge.py:59-61`).
  * The mixin, counted: 20 direct derivations of `SubStateVectorArray<...>`, **53 C++ classes** transitively,
    17 instantiations, `init()` in 33 files (the review: about 40); C++ constructors are real and call
    `init()`, so the two phases show mainly to Python subclasses. **refractor-muses has 9 direct Python
    subclasses, not 6** (`CloudExtState`, `EmisState`, `MusesObservation`, the two RTs, `MusesRaman`, three in
    `old_py_retrieve_wrapper`) and about 16 indirect ones. The interfaces are `StateVectorObserver`s for
    `sv.add_observer(*pressure)` through the interface (13 Lua overloads), not because of the mixin.
  * The nanobind risk: the rules library says never to declare a virtual base as a nanobind base
    (`cxx_python_rules/nanobind/README.md:106-108`), and its diamond sample binds with no base, so
    `PressureSigma`, virtual at every level, would get no Python base and `isinstance(..., rf.Pressure)`
    would be false. **Not sampled anywhere:** the skeleton's `SubStateLike<Base> : public Base` is
    non-virtual (`sub_state_sample.h:66`), so it shows the template director, not framework's shape.
  * FD0 needs `std::shared_ptr` across `Pressure`'s closure (state vector, mappings, observers, `ArrayAd`)
    and a nanobind target in framework: scaffolding that F5 reuses and that is most of the work. A cheaper
    first look: a skeleton sample with framework's real `virtual public Base, virtual public Observer`
    shape, about a day.
* **Round 4 ruled (2026-12-07):** DR24 in three steps with the `Ils`/`Instrument` chain kept and tested (the
  maintainer: the forwarding is there so a registered class can be told the instrument changed; the check
  had found it harmless); then "yes to your recommendations" for DR21, DR22, DR23 and DR25/Q36. In the
  review's table and the plan's §12.

## 2026-12-07: the FT2 sitting, rounds 5 to 7: the checks before the rulings

Reports in the session only; what later steps need is here.

* **DR26 to DR31, Q39, Q40 (an opus sub-agent; probes run on the Debug SWIG build):**
  * Copies today: `ArrayAd` copy construction shares storage, assignment copies; `ArrayAdWithUnit` shallow
    both; `ArrayWithUnit` deep both; `SpectralDomain` deep but `sindex_` shared; `SpectralRange` and
    `Spectrum` copy construction shallow (defaulted), assignment deep. **Code depends on `ArrayAd`'s shallow
    copy**: three `apply_effect` bodies write into the spectrum through a by-value copy
    (`raman_sioris.cc:293`, `cloud_3d_effect.cc:41`, `instrument_doppler.cc:75`), and caches return `ArrayAd`
    by value per wavenumber (`atmosphere_standard.cc:436`). So a "deep copy" rule can't include `ArrayAd`.
    Bugs 31 and 32.
  * `ArrayAd`'s Python `read`, `write` and `__getitem__` are `%extend` functions in `array_ad.i`, so an index
    check there costs nothing in C++; the bug list's "in the C++ read/write" is wrong on where they are.
  * Enums: 19 `enum` lines, one a constant (`number_base_unit`), two pairs of duplicates; `ParamIndex` values
    are array indexes; **three of the "18 `int surface_type` signatures" take LRad's own `BrdfType`, where
    COXMUNK is 2, not `SpurrBrdfType`, where it is 9** (`l_rad_rt.cc:307-325`). refractor-muses: 28 lines in
    13 files.
  * Names: `int spec_index` 107 and `int Spec_index` 110 declarations in 53 headers (113 virtual) against 35
    `int sensor_index`; none in Lua, `thirdparty/` or the generated interface files; two serialized members
    carry the name (`empirical_orthogonal_function.cc:14`, `fluorescence_effect.cc:16`), so a scripted rename
    pins their archive names. **SWIG already exposes keyword names** for functions that aren't overloaded
    (4,927 named against 3,149 `*args` in the proxies; `u.is_commensurate(Units=...)` works), against the
    plan's line 1481; no caller in framework or refractor-muses uses one, so they are still free to change.
    About 44% of C++ parameter names are capitalized. `num_channels`: 9 declarations, 122 lines in
    refractor-muses with 12 `_v_num_channels` overrides; an alias can't redirect a virtual call to a Python
    override under the other name.
  * Exceptions: one class; 463 `throw` statements and 186 `range_check` calls; Python gets a `RuntimeError`
    whose message is 28 to 36 lines with the backtrace. **refractor-muses catches no framework exception.**
    The backtrace out of the message is already planned (F1 step 6 takes the skeleton's `Exception`); only
    the subclasses and their mapping are open. geocal's §10: its review recommends reopening its exception
    and keyword-name decisions "before either library freezes its API", with classes that derive from
    `RuntimeError`; the mapping is `register_exceptions` in `cxx_python_rules_nb.h`.
  * Operators today (run): `Unit / 2.0`, `2.0 / Unit`, `Unit ** 0.5`, `DoubleWithUnit * 2`, `-d`, `abs`, `<`,
    `float`, `2.0 / AutoDerivativeDouble` fail; `DoubleWithUnit == ` is identity though C++ has `operator==`;
    `AutoDerivativeDouble ==` compares the value only. `np_to_array_ad` converts an object array of
    `AutoDerivative`, a different job from an `ArrayAd(value, jacobian)` factory (refractor-muses' 37 calls
    are the latter form).
* **Round 6, the items that depend on James McDuffie (an opus sub-agent):**
  * Multi-view: finished for its scope (LIDORT, VLIDORT, 2stream; tested at driver, RT and Python level;
    `doc/vlidort_multi_view.md`); single view and multi-view are two parallel sets of driver functions and
    two pairs of `SpurrRt` bodies; thermal emission throws in a multi-view call (doublet mode). **The
    review's reason for DR37 is wrong: refractor-muses never calls multi-view; its IRK runs on its Python
    OSS RT**, which is thermal, so multi-view wouldn't serve it.
  * Of the rulings, DR15 touches his newest code (`spurr_rt.cc:394-398, 441-446`) and DR1 his
    `GroundRossLi::clone` (`ground_ross_li.h:97`, `.cc:126-131`, tests `ground_ross_li_test.cc:68-78`,
    `python/test/ground_ross_li_test.py:62-63`); the others don't touch files he changed since October.
  * `omi/config` in refractor-muses: 13 files, nothing imports it, every commit there is the maintainer's
    (it arrived by a repository merge, 2024-01-04); two unmarked tests use it, and
    `tests/unit/raman_effect_test.py` is a real check of `RamanSiorisEffect` against MUSES Ring output.
    refractor-muses has its own `osp_reader.py` and `gmao_reader.py`; the plan's note on a `QV` slice bug
    there is stale (`gmao_reader.py:87`).
  * Creators, recounted: 149 classes, 4 of them helpers; 82 used by framework's configurations and tests, 57
    by `omi/config`, 15 only by it; **44 unreferenced, and every one wraps a C++ class that exists and was
    kept**. `GroundRossLi`'s creator is used (a direct import in its Python test). Six need a fix (the four
    misspelt mapping names, `LsiRt`, `AtmosphereDictCreator`).
  * `rt_driver_compare`/`_scenario` would not compile (four errors by reading) and are superseded by
    `thermal_jacobian_check.h` and the consistency and multi-view tests of 2026-10 and 2026-11.
* **DR10, DR32 to DR36, Q37 (an opus sub-agent; probes run on the Debug SWIG build):**
  * Directors: **51** in 46 `.i` files. By an AST scan of Python subclasses (chains followed): 19 used by
    refractor-muses, 4 only by framework's Python (`ForwardModelSpectralGrid`, `SampleGridImpBase`,
    `SpectrumEffectImpBase`, `Observer<IterativeSolver>`), 5 only by framework's tests or examples
    (`DirectorExample`, `LuaCallback`, `Observation`, `PressureImpBase`, `IlsImpBase`), **23 by nobody**
    (`Absorber`, `AbsorberVmrImpBase`, `AerosolExtinctionImpBase`, `AerosolPropertyImpBase`, `GasAbsorption`,
    `Pressure`, `TemperatureImpBase`, `XSecTable`, `XSecTableImpBase`, `GenericObjectWithCloudHandling`,
    `Ils`, `IlsFunction`, `Instrument`, `InstrumentCorrection`, `SubStateVectorArray<InstrumentCorrection>`,
    `Level1b`, `SampleGrid`, `StateVectorObserver`, `Observer<NamedSpectrum>`, the vector `NamedSpectrum`
    observer, `OutputDouble`, `OutputBlitz1d`, `OutputBlitz2d`). Wrong in the review: `StokesCoefficientImpBase`
    is not a director; `Absco` is subclassed (refractor-muses' test support). `Ground`, `Rayleigh` and
    `SolarModel` are not directors today. The three hard binding shapes are all used by refractor-muses, so
    they are built whatever the rule. One trampoline is about 4 lines per virtual plus a test (geocal has 9;
    its §10 asks for a minimal Python subclass of each, printed and pickled).
  * Constructors: no keyword argument works today on a constructor; defaults work by position; bug 33. The
    options struct would break 3 refractor-muses call sites (`refractor_fm_object_creator.py:939-940,
    990-992`, `tests/refwrapper_lite/simulation.py:344-345`), not 5. The flag names differ per class
    (`do_solar_sources`, `do_solar`).
  * Properties: 1,364 `%python_attribute*` uses in 178 `.i` files. `spectral_fit.py:13-14` is a correct
    comment, not an instance; the live instance is bug 34. The check must cover only trampoline-dispatched
    `_v_` names (`director/oss_forward_model.py:50` defines a non-virtual property under the plain name, and
    tropomi uses that class). `sub_state_identifier`: refractor-muses defines it under the plain name in two
    classes and a test; SWIG doesn't dispatch it at all today, so how nanobind binds it decides whether the
    check breaks them.
  * Namespace: 887 names on the Debug build, no `__all__`, no `__version__`; import takes 0.76 s and loads
    1,318 modules (matplotlib, scipy, netCDF4, PIL, jsonpickle, sqlite3). refractor-muses reaches, beyond
    the bound classes: `rf.cross_section_filenames`, `rf.cross_section_file_conversion_factors`, `rf.director`
    (live code); `rf.write_shelve`, `rf.load_config_module`, `find_config_function`, `process_config`,
    `refractor.framework.test` (tests); `creator`, `refractor_config`, `read_shelve`, `strategy_list`,
    `MusesUipSimConfig` (`omi/config`). `__all__` alone breaks nothing; dropping the star imports removes
    these unless re-exported.
  * Stubs: refractor-muses' stub package is 347 files made by `stubgen` and hand-fixed on 2026-10-01, already
    stale (14 modules missing, 2 that no longer exist). geocal generates its stubs at build time.
  * Shelves: the sqlite path is used only by `swig_shelve_test.py`, the json path by nobody, and no
    `extra_python_init.py` exists in either repository. geocal's §10: ECOSTRESS and EMIT rely on that file,
    so it is decided per library.
  * geocal's §10 also lists defects in the shared rules library, none checked in framework's copy: `None`
    inside a list argument, a member returned by value reaching Python as a view, a writable view from a
    `const vector<shared_ptr>&` getter, an unbound trampoline override name, an `int*`/`double*` output
    buffer bound directly, a Blitz member shared between copies. For F5's rehearsal.
* **Round 7, the triage rows not yet ruled (a sonnet sub-agent; nothing built or run):** the corrections are
  in the triage table's section H (B3, B4, B10, A4, A8, A9, A11 to A14, C6, C11, D7, D8). Confirmed as they
  stand: B2 (`RadiantDriver` is constructed nowhere), A1 to A3, A5 to A7, A10, A17, D5, C1 to C3, C7 to C9,
  section F (175 test files on disk; four never built, four built on a condition). **Bug 14 closed as not a
  bug**; bug 35 holds the three cases that really check nothing. The unnumbered questions: no typemap for
  `blitz::Array<std::string, N>` (11 bound declarations, ten of them the output argument of
  `state_vector_name_sub`; Python gets an opaque object) and none for `Array<AutoDerivative<double>, N>`
  (rank 1 a proxy class; ranks 1 to 4 only as arguments of four `ArrayAd` constructors); 53 classes with
  more than one base in the `.i` files (the plan: 52); `sizeof(AutoDerivative<double>)` is 72 bytes, 8 of
  them the vtable pointer and 56 the Blitz gradient (by `gdb ptype` on the library), and no timing baseline
  says what share of a run is `AutoDerivative` arithmetic.
* **How geocal uses `mkinit`, looked at for DR34 at the maintainer's request (a sonnet sub-agent, 2026-12-07):**
  geocal's `python/geocal/__init__.py` has a hand-written head (`__private__`, `__ignore__`, then
  `from geocal_cxx import *` first so Python modules can replace C++ names), the generated block between
  `# <AUTOGEN_INIT>` and `# </AUTOGEN_INIT>` (explicit `from .module import (names)` lists taken from each
  module's `__all__`; no `__all__` of its own), and a hand-written tail (modules with an empty `__all__`,
  star imports of the modules whose `__all__` grows with an optional package, one function re-imported
  because a module of the same name hides it). Command (`python/Makefile:27-43`):
  `mkinit . --nomods --relative --noall -w`, then `ruff format`; `--noall` because the compiled module's star
  import sits beside the block. Run by hand (`make update-init`), the file committed; `make init-check`
  (`mkinit --dry | ruff format - | diff`) is a step of `check_all.sh`, and `python/tests/unit/init_test.py`
  has six tests (up to date, every module imported, every `__all__` name exported, a C++ function not
  hidden, no module or standard-library name in a star import). `mkinit` is on PyPI only
  (`[pypi-dependencies]`, with `ubelt`). 71 of geocal's modules have `__all__`. **geocal did not fix import
  cost** (`import geocal` still loads matplotlib; its review of 2026-12-07 lists it as open). refractor-muses
  runs `mkinit . -w --black --nomods --relative` per package directory, with a generated `__all__`, no
  check and no test. **Framework: 58 `.py` files, 2 with `__all__`**; nine `__init__.py`, three of them the
  same glob-and-`exec` loop (top level, `executor/`, `output/`).
* **How geocal handled shelves, looked at for DR36 at the maintainer's request (an opus sub-agent,
  2026-12-07):** geocal's `python/geocal/cxx_shelve.py` (202 lines) handles `.xml`, `.bin`, their `.gz`
  forms and `.json`; any other name is a `ValueError` (`.xml.gz` used to be misread as a sqlite name).
  **sqlite: removed** (deprecated `0d8974c71`, removed `0533d810b`, 2026-11-17), a `file:key` name raises with
  how to convert. **json: kept and hardened** (`keys=True`, list-like bound classes that were written empty,
  atomic write). **`extra_python_init.py`: kept, always run**, now in the current directory; its review
  finding PY23 is open (`exec` inside a function uses the wrong namespace and runs on every read).
  **`chdir`: gone** (`a9d7d06e6`): a per-thread archive base directory set by `read_file`
  (`serialize_function.cc:487-489`) and a write directory with `archive_save_path`; classes that reopen a
  file on load hold an `ArchivePath`; a pickle made with no write directory stores absolute names. Writes
  go through a temporary file and a rename; a missing or damaged file gets one message; the XML end tag is
  checked first (a missing one used to end the process). Directors in archives keep the class name
  `SwigDirector_<Name>`, and `serialize_shared_ptr.h` keeps `boost::shared_ptr`'s archive format, so old
  archives load. The maintainer ruled for geocal (2026-11-29) that archives are trusted input: no checks in
  `load`. **The skeleton is behind geocal** (last synced 2026-11-21: the write directory, the end-tag check
  and a NUL padding fix are in geocal only), and the shared `cxx_shelve.py.sample` still has the sqlite
  shelf and a `chdir`. Framework today: `swig_shelve.py` has `os.chdir` and the C++ side has `DirChange`
  (`swig_rules/lib/serialize_function.cc:150-175,374,395`); `HdfFile`, `AbscoHdf`, `AbscoAer` and
  `SolarAbsorptionTable` reopen files on load, and the fixtures store names with `${abscodir}` and
  `${abs_top_srcdir}`, not names relative to the archive; refractor-muses uses `read_shelve` once and
  `write_shelve` once.
* **Round 5 ruled (2026-12-07):** the first half "yes to your recommendations" (DR26 to DR31, Q39, Q40); then
  item by item: DR10 (the maintainer asked how else a Python class is told of a state vector change and how
  else an `ImpBase` family could be extended: for `Temperature`, `AerosolExtinction` and `AerosolProperty`
  not at all, so the rule became "every `ImpBase`", with three new ones; `Observer<NamedSpectrum>` deleted),
  DR34 (`mkinit` as geocal, `__all__` in every module, nothing heavy at import), DR32, DR36 (eight answers:
  the init file opt-in as an extension route, the path class copied from geocal, the skeleton to be brought
  up to geocal later), DR35, DR33. Each is in the review's table.
* **Round 6 ruled (2026-12-07):** DR37 left; DR8: the MUSES files deleted from framework **and `omi/config`
  removed from refractor-muses** (the maintainer's ruling; the session's recommendation had been to move
  them there as test support); the creators kept under one rule; `rt_driver_compare` and `rt_driver_scenario`
  deleted. The list for James McDuffie is `james_mcduffie_list_2026-12-07.md` (twelve things to tell, six to
  ask), written for the maintainer to send. A consequence noted there and in the review's DR8 row:
  refractor-muses' Raman check against MUSES Ring output is built on `omi/config`.
* **Round 7 ruled (2026-12-07):** "yes to all the recommendations"; in the triage table's last column. B4
  had no recommendation, was asked again, and is deleted (the triage table). With that the sitting's seven rounds are through. **Not done
  yet: carrying the rulings from the two tables into the plan's steps** (§0's row, F0's bug and OSS steps,
  FT's test list, F1 steps 2b and 2c, Phase FD's steps, F5 step 5a, §9, §12's Q34, Q41 and Q5).

* **The rulings carried into the plan's steps, and checked (2026-12-07).** An opus sub-agent rewrote the
  steps from the two tables (about 85 edits; the plan went from 4,176 to about 4,850 lines; only the plan was
  touched), and reported where the sources disagreed. A second opus sub-agent, which wrote none of it,
  checked about 90 rulings against the plan and read the whole diff: no ruling reversed; F1 step 2b's list
  matches the deletions exactly; Phase FD and F5 match the rulings. It found a rule stated more widely than
  the maintainer had put it ("unused but kept goes to `Heritage`": narrowed to what he named), a count (13
  classes get no trampoline; the lead had said 12 of a list of 13), a ruling's alternative dropped (DR18's
  argument order), two places that disagreed on when the Python 2 operator names go (F1 step 2b), names
  listed as contract names though `omi/config` is removed, and stale sentences from before the sitting; all
  corrected by the lead the same day, with the status of bugs 14, 16, 20, 24, 25, 26 and 28 brought in line
  with the rulings. **The last rulings, after the pass:** `MerraAerosol`, the old Connor solver's creator,
  and the four initial guess classes with `L2FpConfiguration` move to `Heritage`; for the last the test
  fixtures first store the initial guess, a priori and covariance as plain arrays (F1 step 2c). The
  handoff to the session that continues FT is `ft_handoff_2026-12-07.md`.

## 2026-12-07: bug 15 and the fixture check (plan FT "From the 2026-12-07 review", F0 step 6a brought forward)

Session c920bace, from `ft_handoff_2026-12-07.md`'s queue, items 1 and 2. Debug build (`build-debug`,
`pixi-env-debug`).

**Bug 15.** `BOOST_CHECK_MATRIX_CLOSE(_TOL)` now calls `FullPhysics::UnitTestDetail::matrix_close`, geocal's
function (`afb2883a5`) rewritten for C++14 (overloads in place of `if constexpr`). It fails, saying why, on a
shape or base mismatch, on two empty arrays, on NaN or infinity in either array, or on a difference not below
the tolerance. The `ARRAYAD` forms compare the Jacobians with `jacobian_close`: two with no columns and the same
shape are equal (an `ArrayAd` without derivatives). Result: no test site newly fails. Default run 214 of 214
suites; `L2_FP_REALLY_LONG_CHECK=1` (which turns on the long cases too) fails `lsi_rt` (lines 42, 120, 158),
`connor_cost_function` (44, 48) and `standard_forward_model` (146), the FT0 baseline's three (bugs 10 to 12),
now with the largest difference and where it is in the message. geocal had 5 empty sites; framework has none in
the default and long runs. Not rerun: the multiview build (its environment is still on the 3.13 lock; FT8).

**Bug 23 and the generator scripts.** Run from copies in the session's scratchpad that write to a scratch
directory (the tracked files untouched):
* before the fix: `serialize_config_fixtures.py` fails on the first configuration (`TypeError` from
  `LidortRt`); `serialize_uv_atmosphere.py` runs;
* after the fix: all eight configuration fixtures and `uv_atmosphere` are written.
* `serialize_omi_forward_model.py` was not run: it reads a MUSES run directory (`/home/smyth/output_py/omi/...`)
  and refractor-muses' UIP; it belongs with refractor-muses' fixtures, not framework's.

**Compared with the committed fixtures**, as XML with Boost's `class_id` numbers removed:
* the albedo initial guess was about 5e-24 in place of 0.114, 0.102, 0.081 (bug 36, fixed; after the fix the
  state vectors are identical);
* `ConnorSolver`'s `gamma`, `gamma_last_step` differ, garbage in both (bug 38, fixed);
* the fluorescence fixture holds a pickled Python `SpectrumEffectNone` where the committed one has a null
  pointer (bug 37, open, for the maintainer);
* the observer bookkeeping of the first object differs: an observer the committed fixtures keep in the
  object's `colist` is in its `olist` and the other way round further down (about 15 lines per file). Same
  objects, same values; `test_all` loads both. Not looked into further;
* `uv_atmosphere`: observer lists that were empty now hold one entry, the first the atmosphere itself, the
  others expired observers (a `weak_ptr` written as a null pointer): objects that registered as observers and
  were destroyed before the write, which the list doesn't prune. Harmless when read back; noted for FD's look at
  the observer plumbing.

**Do the regenerated fixtures work?** The regenerated files were put in place for one `ctest -R ^unit` run and the
committed ones restored from git right after (`test_all` always points `abs_top_srcdir` at the source tree, so
a scratch tree can't stand in): 213 of 214 pass; `fluorescence_effect` fails all three cases with
`unregistered class` (bug 37). So **seven of the eight configuration fixtures and `uv_atmosphere` can be
regenerated today; the fluorescence one waits for bug 37**. Nothing was regenerated into the repository: the
first regeneration is F1 step 2b's or Phase FD's, not FT's.

## 2026-12-07: the "probe first" bugs (plan F0 step 8b, brought forward)

Two opus sub-agents, one probe each in `script/bug_hunt/` (headers give the run line and the output), run on
the installed Debug package; **every probe was rerun by the lead and printed the same numbers**. All four
suspicions are confirmed (bug rows 27, 29, 31, and 39, new, for the optical-depth caches); `ChapmanBoaRT`'s part of
27 couldn't be reached from Python. Each gets a strict `xfail` test beside its class (FT tests the code as it
should be; the fix is the row's owner). What changes for FT: no test is written that relies on the thermal unit
label, on `RamanSiorisEffect` following the temperature, on a spectrum effect's derivative from a spectrum
without a Jacobian, or on the optical depth when the sensor changes at a shared wavenumber.

Noticed by the sub-agents, not checked (for F0 step 9 / FB):
* `StandardForwardModel::apply_spectrum_corrections` probably never passes a domain with a Jacobian, so the
  Doppler derivative (bug 31) may be lost in every real run;
* with `can_cache_channel` false, `optical_depth_wrt_rt` still inserts into `total_od_cache`, and
  `std::map::insert` keeps the old entry, so the returned value may be stale after a state change;
* `RamanSiorisEffect::load` recomputes the layers but doesn't call `add_observer` on the pressure;
  `apply_raman_effect` is said to be split out for a Python override but isn't virtual;
* `StateVector.remove_observer` keeps the state size while the names drop the element; re-adding gives a
  size that `update_state(sv.state)` rejects;
* the thermal forward model warned that the last pixel's ILS runs past the high-resolution grid (index 811,
  [2.07835, 2.08115] against [2.04623, 2.08113]); fixture or the probe's own setup, not known.

## 2026-12-07: FT5, the factory, the creators and an end-to-end retrieval

A sonnet sub-agent, on the installed Debug package (no build). Bug rows 40 to 55, each a strict `xfail`; the lead
checked rows 40, 41, 43, 47, 51, 52, 55 in the code. Files: `python/test/factory_creator_<module>_test.py` (20
modules), `factory_param_test.py`, `executor_config_test.py`, `executor_retrieval_test.py`,
`shelve_xml_bin_test.py`, `input_paths_test.py`, additions to `generic_object_extend_test.py` and
`oss_forward_model_test.py`; `python/test/test_support/creator_support.py`; `script/list_creators.py` (lists
each `Creator` subclass, who uses it, and whether a test names it).

* **Creators**: 139 `Creator` subclasses by the script (abstract bases included; the plan's 145 was counted
  differently); 9 MUSES and GMAO ones deleted (DR8) and untested; the other 130 each have a test that builds the
  object or checks its error (65 of them are used by framework's configurations). `OssForwardModel`'s creator
  is tested only up to `create()`, which needs OSS files not in the repository (F0 step 2a's variant).
  Bug 28 (attributes C++ never sees) has no direct test yet.
* **End-to-end** (DR7): `test_run_rf_config_retrieval_lowers_the_cost` wraps the lambertian example with
  31-sample windows, `ConnorSolverMAP`, 2 iterations, runs `run_rf_config.py`'s `main()`: cost 56838 to 2734,
  "Accepted iteration #1", netCDF output with a 31-point radiance and a 31x47 Jacobian. 92 s in Debug; it
  doesn't converge in 2 iterations, so it tests the path, not convergence. The unmodified example is too slow
  in Debug (over 5 minutes per forward model) and its solver isn't captured (bug 55). There is no long-test
  marker for pytest.
* Noticed, not tests: `AbscoCreator`'s "does not exist" branch is unreachable for a glob that matches
  nothing; `AerosolOptical.aerosol_name_arr` returns an unusable `SwigPyObject`; a string `table_scale` gets
  past the `Choice` check; `read_shelve("a.xml:key")` falls through to the deleted sqlite path; `ParamError`
  derives from `BaseException`; `OSSForwardModel` defines `__init__` twice.

## 2026-12-07: FT3 (d), (g), (h): every wrapped class, arrays and vectors across the boundary

A sonnet sub-agent, on the installed Debug package (no build). Bug rows 56 to 76 (and tests for 16 and 17), each
a strict `xfail`, or a subprocess test where it crashes; the lead checked 60, 65, 67 in the code. Files:
`python/test/swig_smoke_test.py`, `swig_array_test.py`, `swig_vector_test.py`;
`python/test/test_support/swig_class_table.py` (parses `lib/**/*.i` at test time: classes, `%python_attribute`,
`%pickle_serialization`, constructors, `%template(vector_*)`) and `swig_smoke_table.py` (how each class is built,
the exception table with reasons, a walk of the eight configuration fixtures for instances). 1564 passed, 105
xfailed, **no skips** (the abstract classes are left out of the per-class tests at collection and checked by
`test_abstract_classes`), 74 s.

* **(d)** 498 names in the `.i` files: 11 templates (covered by (g), (h)); 13 not in this build (7 OSS, 5 Lua,
  and `PressureImpBaseCache`, bug 58); 153 abstract; 309 constructed, printed, pickled where the `.i` asks for
  it (about 255), attributes read (1236 of 1341; the rest belong to 17 classes with no instance, a committed
  list); 12 in the exception table (four deleted in F1 step 2b, `AsciiTableFile` moved, two without a concrete
  collaborator, one with arguments the wrapper can't build, four abstract classes whose constructors SWIG
  refuses). `test_every_class_accounted_for` fails on a class that is in none of these.
* **(g)** The input typemap does `np.asarray(obj, dtype)`: C and Fortran order, strided, negative strides and
  read-only arrays are all accepted, and setters copy. A wrong rank is a `TypeError`. **A wrong dtype is
  converted silently**: complex loses its imaginary part (a warning), float to int truncates, NaN or out of
  range becomes `INT_MIN`, int64 to int32 wraps, an object array with `None` becomes NaN. Returned arrays are
  read-only views; from Python-owned objects they outlive the object safely, from the Fortran structures they
  don't (bug 68). `blitz::Array<AutoDerivative<double>, N>` has no numpy typemap
  (`ArrayAutoDerivative_double_1` proxy; `np_to_array_ad` converts in Python). Recorded for F5's casters.
* **(h)** 34 `vector_*` types; 26 have no wrapped C++ function that takes or returns them. The SWIG container
  gaps (bugs 69 to 74, 76) are recorded for F5, not fixed in SWIG code F5 deletes.

## 2026-12-07: FT3 (a), (b), (c): every serializable class round-tripped and printed, derivatives against finite differences

An opus sub-agent, sole user of `build-debug` (`ninja test_all` only). Bug rows 77 to 87; the lead read the code
of 81, 85, 86 and ran the new suites (8 of 8 pass, 25 s). Files: `lib/Implementation/serialize_all_instances.h`
and `serialize_all_instances*.cc` (the table, geocal's design), `serialize_all_test.cc` (suites
`serialize_all`, `serialize_all_rt_interface`), `derivative_all_test.cc` (five `derivative_all*` suites),
`lib/Support/derivative_test_support.h` (geocal's `check_jacobian`, `check_derivative`,
`check_derivative_array`, plus `check_state_vector_jacobian`), `lib/Support/expected_failure_support.h`.

* **(a), (b)**: 190 classes in the table, each written, read, written again and the archives compared byte for
  byte, printed before and after; two more inside other archives: **192 of the 312 `FP_IMPLEMENT` classes**.
  Not covered: 107 interfaces, abstract bases and mixins (written only as the base of a derived class); 4 caches
  with no accessor; 3 internal helpers; 3 that crash (bug 84, and `SolarAbsorptionGfitFile`, bug 4);
  `OpticalPropertiesPca` (needs a PCA setup); `Perturbation` (deleted in F1 step 2b); `TestObserver` (a test
  class). `first_order_interface_serialization.cc`'s 7 classes and `FirstOrderDriver` are round-tripped (triage
  A14). `fixture_classes_in_table` checks that every class named in the 10 serialized test files has an entry.
  The print check is "not empty and names the class", **relaxed for many classes** to accept a description or
  the base's name (the 13 state mappings print "StateMapping", and others; the report's list is in the test
  file): F0 step 9 or FD may tighten it. Known bugs shown as expected failures: the four print overrides that
  don't override, the "blah" seed, `ChapmanBoaRT` adding 3 null cache observers per round trip.
* **(c)**: the lambertian fixture's state elements (pressure, temperature, both VMR classes, altitude,
  `AbsorberAbsco`, aerosol, Rayleigh, ground, the atmosphere's optical depth and single scattering albedo),
  `TwostreamRt`, `LidortRt`, `FirstOrderRt`, `VlidortRt`, both `LRadRt`, the dispersion, ILS instrument,
  solar model, `InstrumentDoppler`, `FluorescenceEffect`, and about 25 classes built by hand (every ground,
  cloud, radiance scaling, EOF, the 11 state mappings). Left out: `RamanSiorisEffect` (bug 29), the grid RTs
  (`ChapmanBoaRT`, `PCARt`, `LsiRt`), `StandardForwardModel` (too slow here; FT4).
  **Not called a bug, worth a look:** the gas optical depth's Jacobian with respect to the surface pressure
  agrees with the finite difference only to 5e-4 (the single scattering albedo 1.4e-3), every other column to
  1e-6; the tolerance there is 1e-3 (2e-3).
* **`expected_failures(N)` in Boost passes a case with fewer failures than N** (it only prints "has fewer
  failures than expected"), so a fixed bug would go unnoticed. Each new expected-failure case ends with
  `check_expected_failures(N)` (`expected_failure_support.h`), which fails it unless the count is exact. The
  older `expected_failures` cases in the library don't have it yet (FT4).
* Run time: about 63 s for the seven suites in series in Debug (over the minute aimed at); split so ctest runs
  them side by side.

## 2026-12-07: FT6, the downstream contract suite

A sonnet sub-agent; `python/test/downstream_contract_test.py`, 86 passed, 2 xfailed, 22 s (rerun by the lead); it
never imports `refractor.muses`. Bug rows 88 to 91.

* **Names**: refractor-muses' `python/` uses 116 distinct `rf.` names, its `tests/` 20 more: 112 + 20 exist, 2
  removed on purpose (`MusesUipSimConfig`, `strategy_list`; and `creator`, `refractor_config` imported by
  name), 2 appear only in comments (the plan's "119" counted them). The lists are in the test file with the
  grep commands that made them. `refractor.framework.test` imports as a submodule but `rf.test` isn't an
  attribute of `rf`.
* **20 subclassed bases**, each with a muses-shaped subclass (a Python mixin first and second, `ABCMeta`,
  `_v_` overrides), called from C++ where a C++ caller exists, deep-copied and pickled. Every contract of FT6's
  list is there, including `observer_claimed_size` as refractor-muses really uses it (size set, `update_state`,
  then each object attached at its offset: attaching pushes no values and seeds no Jacobian until the next
  `update_state(sv.state)`). The four patterns that go away on purpose (DR21's counter setter, DR22's
  monkeypatch, DR13's `setup_grid`, DR4's `IdentityIls` setter) are tested as they behave today, each saying
  so; their replacements get tests when FD makes them. Bug 34 is a strict xfail;
  `sub_state_identifier` under its plain name is callable from Python but C++ sees the base default (DR33:
  left that way, asserted).
* Not reproducible without refractor-muses: its real object creator, readers, OSS/VLIDORT calls. The reported
  segfault at exit with `PythonFpLogger` on didn't reproduce (three clean exits).

## 2026-12-07: FT7, failure paths from Python

A sonnet sub-agent; 169 passed, 25 xfailed, 105 s (rerun by the lead). Bug rows 92 to 104; bug 33 gets 20
subprocess tests. New files beside their classes in `python/test/` (`double_with_unit_test.py`,
`spectral_domain_test.py`, `state_vector_test.py`, `hdf_file_test.py`, `absco_hdf_test.py`,
`pressure_sigma_test.py`, `absorber_absco_test.py`, `connor_solver_test.py`, `lidort_rt_test.py`,
`twostream_rt_test.py`, `none_argument_test.py`), additions to `shelve_xml_bin_test.py`, `solver_test.py`,
`atmosphere_standard_test.py`; `test_support/crash_support.py` runs a snippet in a fresh interpreter.

Mostly right: wrong types are `TypeError`s; wrong sizes, unparseable units, missing or non-HDF files, truncated
and garbage archives, out-of-range sensor indexes in the atmosphere and RT, streams and moments outside the
build's maxima are `RuntimeError`s with a usable message. No Fortran `STOP` was reached. Wrong: what the rows
say. Accepted without complaint and recorded, not called bugs: NaN through `Unit` conversions, an empty
`SpectralDomain`, NaN in a `StateVector` with no observers (with the fixture an all-NaN update reaches the
components), an update longer than the state (the state grows), a negative sample index, NaN in the
covariance, `ConnorSolver` with a negative or NaN gamma, GSL and LM with 0 or negative call limits or
tolerances (they return unconverged), a `.bin.gz` missing its last 1 to 4 bytes (the gzip trailer) still loads,
`LidortBrdfDriver` with 0 or negative streams.

## 2026-12-07: FT3 (e), (f): every kept director, the observers

A sonnet sub-agent; `python/test/swig_director_test.py`, `observer_test.py`,
`test_support/swig_director_table.py` (parses `%feature("director")` at test time; the DR10 lists; a committed
coverage table). 183 passed, 19 xfailed, 47 s (rerun by the lead). Bug rows 105 to 111.

* **(e)** 51 directors in the `.i` files; 14 lose their trampoline under DR10 (the 13 named and
  `ObserverNamedSpectrum`), 37 keep it; the 19 refractor-muses subclasses (found by a scan of its source) come
  first. 36 of the 37 have a scenario: a Python subclass called from a real C++ caller (a small linear
  retrieval through `MaxAPosterioriSqrtConstraint` and `NLLSSolverLM`; a `StandardForwardModel` on an 11-point
  identity-ILS instrument; fixture pieces), with four generic tests each: every override called from C++, a
  Python exception coming back through C++ as itself, pickle (28 round-trip with class and attributes; the 5
  `Observer*` directors raise `TypeError`), kept alive by C++ after Python drops it. `GasAbsorption` has none:
  its only C++ user, `AbsorberAbsco`, refuses anything but `Absco`.
* **(f)** registration from Python, in constructors, in `load()` after a pickle; removal on destruction (no
  crash); the serialized observer lists (written with its observer the link survives; a state vector written
  alone keeps its claimed size but no observer). The two chains kept on purpose: the `NamedSpectrum` vector
  (an observer on the fixture's `LsiRt` receives `stokes_I`, `_Q`, `_U` equal to `stokes()` and their
  Jacobians), and `SampleGrid` to `Ils` to `Instrument` (a dispersion offset changed through the state vector
  reaches cache observers innermost first).
* Noticed, no test: `IlsGrating.apply_ils` with a constant `ArrayAd` aborts on a Blitz precondition; a Python
  `IlsFunction.ils` must fill the `out` argument (returning a value aborts); after an exception from an
  override mid-solve, rerunning the same solver gives a Jacobian shape error (not a crash).

## 2026-12-08: FT4 part 1, triage section A

An opus sub-agent, sole user of `build-debug`. Done: A1, A10, A2 with A3, A4 with B3, A5, A6, A9, D5, A7, A8. **Not
done: A14 (mostly covered by FT3: `FirstOrderRt` and `FirstOrderDriver` round-trip, `FirstOrderRt`'s Jacobian
against finite differences) and A13**: to part 2. Bug rows 112 to 118; the lead read 114, 118 and the set_state
code of 113, and ran the whole C++ set (228 of 228). Skip check: 34 skipped cases, as `default.txt` expects.

* **A1**: `MaxAPosterioriStandard`, `MaxAPosterioriSqrtConstraint`, `ModelMeasureStandard` on a small linear
  problem against hand values (header-only test doubles, `model_measure_test_double.h`): stacking of two
  forward models with unit conversion, the three Jacobian branches, a state-dependent measurement, the
  a-posteriori quantities, `NLLSMaxAPosteriori`'s residual Jacobian against finite differences, and the
  square-root constraint used as refractor-muses uses it. Not tested: serialization.
* **A10** Connor: the MAP answer of a linear problem, the outcomes (band not OK, too many iterations, too many
  divergent steps), `save_test_data` and `test_do_inversion`, `ConnorConvergence` branches.
* **A2, A3** L_rad at the driver level on a made-up 3-layer atmosphere: nstokes 1 against 3 agree to 1e-11 for
  surface types 1 to 4 in the regular, enhanced and plane-parallel modes; Jacobians against finite differences;
  a low sun for `geometry_pool`; single scattering against the analytic formula for one Rayleigh layer. The
  second-order d/dtau columns of the regular and enhanced modes are left out (0.26%, bug 87).
* **A4, B3** PCA: five eigensolver variants against the generic one; the C++ 3M/2M correction's derivatives
  against `pca_correction_plus.f90`'s Jacobians to 3e-9. Noted for the maintainer, no test: `PCARt`'s Jacobian
  (`pca_rt.cc` around 409) is corr * (J_2S + J_FO), ignoring d(corr)/dx, which these routines provide.
* **A5** EOF, **A6** `StandardForwardModel` (a 3 cm⁻¹ A-band window with a stand-in RT: the real RT costs 100 s
  per finite difference in Debug; albedo Jacobian to 1e-6, dispersion to 2% since the radiance is piecewise
  linear in the offset), **A7** cloud handling, **A8** `AbscoAer` (no float test file, so its float path is
  untested), **A9**, **D5** `IlsFastApply` against a direct circular convolution, `IlsTable` against its table.
* Noticed, no row: a Blitz list assignment to a strided slice (`A(Range::all(), 2) = a, b, c`) writes memory in
  order, not the slice (no such use found in `lib`); `IlsTable` extrapolates linearly outside its range on
  purpose (negative responses possible); `IlsFastApply` holds raw GSL pointers with an implicit copy
  constructor (a double free if copied; not probed).

## 2026-12-08: FT4 part 2: the never-built tests, the kept classes, the design rulings, tests that checked nothing

An opus sub-agent, sole user of `build-debug` (this time with `ninja all` and `ninja install`, for the one
library-side change). Bug rows 119 to 124. The lead reran everything: **ctest 237 of 237 (C++ and pytest)**; skip
check: 36 skipped cases as `default.txt` expects.

* **Never-built files** (triage F): `state_vector_test.cc` and `nonuniform_lsi_rt_test.cc` are in
  `TEST_SOURCES` (the first needed its test class to implement `sub_state_vector_values`; the second's cases,
  behind the really-long switch, fail: bug 124; listed in `expected_skips`); `SpectrallyResolvedNoise` is built
  with a `.i` (B1, DR4: the one library-side change), its test rewritten around small base models. Three
  entries left `test/unit/tests_not_built.txt`.
* **Kept classes**: `SolarAbsorptionGfitFile` (the disabled `basic` stays; `no_fortran` covers constructor,
  print, serialization; `absorption_real_path` checks the conditions of the Fortran `STOP` before calling it and
  passes at 2e-3, the 1e-4 check is the expected failure of bug 24); `Level1bCache`; `Level1bScaleRadiance`;
  the initial guess classes; `MerraAerosol`; `FdForwardModel` (against the analytic Jacobian of the A-band small
  window, `small_window_forward_model_fixture.h`); `ApplyInstrumentUnits`.
* **Design rulings**: DR4's empty band comes back in cm⁻¹ where the instrument works in micron (expected failure);
  DR24's "one input changed" test is bug 30, confirmed: `TemperatureLevel` reads 287.5 and 325 K where 225 and
  250 K are expected after the pressure alone changes (expected failure; the control with both attached
  passes); DR26's shallow copy documented (`array_ad/shallow_copy`).
* **Bug 35 closed**: `fp_logger/basic` checks the labels, verbosity filter and flush; `absco_aer/read_o2` (the
  O2 test table is all zeros) checks the broadeners and VMR grid; `absco_aer/full_wn_range` runs on the H2O
  table (the CO2 one isn't in the test data).
* Every older `expected_failures` case already ends with `check_expected_failures`.
* A13 (most of the small state-vector classes; `TemperatureLevelOffset` not done), A14 (`FirstOrderRt`'s
  accessors and print). Two test bugs fixed: `nonuniform_lsi_rt/stokes` used band 0 for every band;
  `first_order_rt_lambertian/psuedo_spherical_no_deltam` ran plane-parallel.
* FT4's general list, partly: C++ `StateVector` and observer cases; `blitz_array_serialize_support_test.cc`
  (every declared type at ranks 1 to 5, strings, `AutoDerivative` arrays, layouts, `boost::rational`,
  `optional`, `boost::array`). **Not done**: `Exception`, `Printable`, `weak_ptr` serialization, `HdfFile` and
  the output classes, `fp_gsl_matrix` and the solver wrappers, the RT drivers' argument passing (FT8 decides
  from the coverage numbers).
* Noticed, no row: `blitz_array_serialize_support.h` declares float, unsigned, short array types but never makes
  them `SPLIT_FREE`; the include guard of `boost_rational_serialize_support.h` is misspelt
  (`BOOST_RATIOANL_`); `operator<<` on `ApplyInstrumentUnits` and `CompositeInitialGuess` is ambiguous (two
  `Printable` bases); `Level1bScaleRadiance` and `ApplyInstrumentUnits` scale the radiance but not its
  uncertainty; `StandardForwardModel::radiance(i, true)` still returns a 47-column Jacobian;
  `SubStateVectorObserver` ignores `sv_name`.
* **A test that depended on what ran before it**: the end-to-end retrieval (FT5) read the costs from the
  solver's log on stdout and failed in a full run after a test that turns a logger on; it now runs
  `run_rf_config.py` in its own interpreter (the lead's change).

## 2026-12-08: FT8, coverage measured; the new tests made independent of the ABSCO tables and the build

Coverage (`ft8_coverage_2026-12-08.md`, `build-debug-coverage` on the current lock): hand-written C++ 80.3% by
the C++ tests alone (FT1: 67.4%), 81.0% with python; generated RT interface 76.9% (57.5%); `lib/` Fortran 68.1%
(42.1%); the python package 73.2% (43.7%), about 84% without the files F1 step 2b deletes.

**The coverage build showed 8 new tests that passed only here**: `build-debug` is configured with the full
ABSCO tables (`/data2/smythdata/Absco`), the coverage build (like every other machine and the recipe) with the
reduced tables in the repository, and at -O0 a subprocess that loads a fixture takes 34 s. An opus sub-agent
fixed them in the tests (no library change), checked with both table sets in `build-debug` and in the coverage
build: wavenumbers on both grids (`observer_test`), the reduced tables' values and `valid_range`
(`absco_aer/read_o2`, `two_broadeners`), `AbscoCoeff` in the serialization table only when its file exists, the
end-to-end retrieval on the A-band samples both table sets hold (13141 to 13148 cm⁻¹; costs 19001 to 260 with
either, 30 s). **Crash tests**: the signal differs by build (gcc 16 turns on `_GLIBCXX_ASSERTIONS` at -O0;
Blitz checks only with `BZ_DEBUG`); in a Release build 27 of the subprocess crash tests failed (exit 0 with
garbage, a `RuntimeError`, or another signal). `crash_support.py` now has `assert_crashed` (any signal or a
sanitizer report), `skip_unless_blitz_checks` and `skip_unless_c_asserts` (decided from the installed
`_swig_wrap.so`'s symbols, not from a bug still being there), and a 900 s default timeout; the cases that are
undefined behaviour without checks skip with that reason. Bug 101's xfail had an 8 s timeout that included the
package import (longer than 8 s at -O0): the clock now starts after the import. Release: the 19 crash tests
give 28 passed, 16 skipped, 1 xfailed. **When writing a test, run it with the reduced tables too** (`abscodir`
set after sourcing `setup_fp_env.sh`, which sets it unconditionally).

`build-debug` afterwards: ctest 237 of 237.

## 2026-12-08: FT8, the sanitizer run; the unconditional python skips

**Sanitizer run** (`VARIANT=asan`, ASan and UBSan, no `BZ_DEBUG`; environment recreated on the current lock;
reduced ABSCO tables; script in the session's scratchpad, logs `../framework-build/logs/ft8_asan/`). Build, then
ctest 6 at a time: **93 minutes; 230 of 235 suites pass**. The five that fail are four known bugs: 7 (the
`CostMinimizerGSL` leak), 8 and 9 (the two test bugs FT0 found), and **116** (`EmpiricalOrthogonalFunction`'s
uninitialized members, which UBSan stops in two suites: its own test, and `serialize_all`, which serializes such
an object). No other ASan or UBSan report, in the library or in the 2,000 lines of new tests. These are the
sanitizer run's expected failures until F0 step 9 fixes them. **Python under ASan**: 2338 passed, 38 skipped,
180 xfailed, 2 failed (35 minutes); both failures were the tests, fixed and rerun under ASan (147 passed, 5
skipped, 14 xfailed for the two files):
* bug 68's use-after-free test expects a crash; under ASan freed memory stays in quarantine and the read goes
  through numpy, which ASan doesn't instrument, so nothing happens: `skip_under_asan` (`crash_support.py`);
* `test_read_corrupt_file[g.bin]`: a garbage `.bin` makes Boost ask for an absurd string length (bug 94);
  without ASan that is `std::bad_alloc`, but ASan's throwing `operator new` reports out-of-memory and ends the
  process whatever `allocator_may_return_null` says (tried, reverted): that one case skips under ASan.

**No unconditional skips** (an FT8 criterion): 12 python tests carried a bare `@skip` from before FT. Deleted,
since what they test no longer exists: the five `HeritageFile` tests of `swig_interface_test.py` and
`lua_test.py::test_read_and_write` (`HeritageFile` was removed long ago);
`solar_absorption_and_continuum_test.py` (`HeritageFile`, `Level1bHeritage`, `PrecomputedNoiseModel`, all gone;
the class is covered in C++ and by FT3's tables); `scipy_constrained_test.py` and `nlopt_constrained_test.py`
(examples on a hard-coded run; nlopt left `setup.py` in FT0). `lua_test.py::test_config` now skips only without
Lua, like its neighbours. `director_example_test.py::test_director_example_weak_ptr` passes and is no longer
skipped. What skips now is conditional on the build (Lua, the multiview VLIDORT, Blitz checks, C asserts,
ASan) or on the data (the ABSCO coefficient table). The C++ skips were all conditional already (long, timing,
multiview; `expected_skips/`).

**Not done in FT8**: the multiview build was not rebuilt and rerun after FT3 to FT7 (its environment is still on
the old lock; FT0 ran it); the long and timing runs were not repeated beyond the really-long run after bug 15.

## 2026-12-08: FT9 steps 1 to 3 (change-detection coverage)

Plan step FT9, the maintainer's request after FT8; evaluation and handoff `ft9_coverage_extension_2026-12-08.md`.

* **Step 1**: the multiview environment recreated on the current lock; `script/test_build.sh <build name>`
  (build, install, `unit_test` with the variant's skip check, pytest) in `env/README.md`; multiview passes, and so
  does Debug through the script. Fixed on the way: the expected-skip files may hold `? ` lines (absco_coeff's two
  cases skip with the reduced tables, which made the skip check fail on every machine without the full ones);
  `swig_array_test.py` assumed the default VLIDORT shapes.
* **Step 2**: the snapshot helper, C++ (`lib/Support/snapshot_test_support.h`) and python
  (`python/test/test_support/snapshot.py`), the same file format under `test/unit/data/expected/snapshot/`,
  self-tested.
* **Step 3** (an opus sub-agent): 19 `<case>_quick` cases beside the long ones (`atmosphere_standard_jac` 3,
  `l_rad_rt_lambertian` and `_coxmunk` 2 each, `lsi_rt` 5, `nonuniform_lsi_rt` 2, `standard_forward_model` 3,
  `connor_cost_function` 2), 3 to 10 s each in Debug, on samples both ABSCO table sets hold (4820 cm⁻¹, an exact
  grid point of both; the A band 13141 to 13148 cm⁻¹); 46 snapshot files (720 KB) written with the reduced tables;
  pass with both table sets in `build-debug`. Finite differences on a few elements where the long case had them;
  snapshots named for bugs 10 to 12, 87, 124 where those bugs show. The `serialization_quick` cases use binary
  archives (the long ones XML). Noticed: `SimpleFixedSpectrumSampling` ignores the pixels and extension it is
  given (the long `nonuniform_lsi_rt` cases run 12927 to 13214 cm⁻¹ for that); asked outside the reduced tables,
  `AbscoHdf` says "does not interpolate in wavenumber direction" rather than out of range; the phase function
  moments' Jacobian (1000 x 19 x 6 x 47) is snapshotted as a slice.

## 2026-12-08: FT9 step 4e (the error paths read) and step 4a (Support, StateMapping, Example)

* **4e**: two opus readers, no build, read all 345 `throw` and range-check sites no test reaches
  (`ft9_error_paths_2026-12-08.md`, every line marked): bugs 126 to 153 and the cause of bug 92 (`expandvars` on an
  empty expansion). The lead read the code of 126, 127, 129, 130, 141, 142 and 92's cause. About one real problem
  per twelve sites; the worst are conditions, not messages (141, 142, 127, 129, 130, 131).
* **4a** (a sonnet sub-agent): 117 of the worklist's 120 functions in `lib/Support`, `lib/StateMapping`,
  `lib/Example` called and checked (exact values, or snapshots made with the reduced tables); 3 skipped (two empty
  or unreachable `serialize` bodies, `Observer<NamedSpectrum>::serialize`). 4 new StateMapping and 12 new Support
  test files; `string_vector_to_char_test.cc` built (it was in `tests_not_built.txt`). Bugs 154, 155. `ninja
  unit_test` 253 of 253, skips as expected. Noticed: `SubStateVectorObserver::state_vector_name` ignores `sv_name_`
  (already noted in FT4 part 2).

## 2026-12-08: FT9 step 4b (lib/Interface)

A sonnet sub-agent: 199 of the worklist's 205 Interface functions called and checked (fixture objects, qualified
calls for base-class defaults, small doubles for the `ImpBase` classes); 6 skipped (`Level1bInfo::print`, bug 78;
five `serialize` functions with no registered concrete class in the library, or a big HDF setup). 12 new test
files in `lib/Interface/` and a test-only helper `observer_count_test_support.h`. Bugs 158 to 160; bug 141
reproduced. `ninja unit_test` 264 of 264, skips as expected; the touched suites pass with both table sets.

## 2026-12-08: FT9 step 4f, the bugs the error-path reading found, fixed

An opus sub-agent, sole user of `build-debug` (library changes; `script/test_build.sh debug` ok: C++, the skip
check, pytest 2365 passed). Fixed: 92 (`expandvars`), 126 to 150, 152 to 154, 158 to 160; 151 without a test;
153's message, not its condition (a survey of the 170 callers: they need the maximum excluded). Each fix has a
test beside the class that failed first or crashed first (`// Origin: plan FT9 step 4f, bug list row NNN`);
siblings fixed with them (`ArrayAd::operator=` with 150, `first_order_driver.cc`'s missing capacity checks with
152, the `reference_point()` getters with 137, `OpticalPropertiesPca` with 146). New test support:
`CHECK_THROW_EXCEPTION_CONTAINS`; new `fm_nlls_problem_test.cc`. Two snapshots changed by the fixes (158's print
text), and bug 92's python xfail became a normal test. **The same code is on `maintain_1.12` for every one**:
backport candidates. One fix is generic: `SubStateVectorArray::update_sub_state` restores the coefficients and
covariance when the hook throws (138), for every state-vector class (one small copy per update). Not split one
commit per bug: the fixes came from one sub-agent's working tree; the commit message and this entry list them.
New rows 161 to 163.

## 2026-12-08: FT9 steps 4c and 4g, lib/Implementation a to l

A sonnet sub-agent. **4c**: 139 of the worklist's 178 functions in these files called and checked; 39 skipped:
27 in `AbscoCoeff` (only the full tables have its coefficient file; checks added to its full-table case), 4
`AbscoAer` float paths (no float test file), 3 constructors only `clone()` calls (deleted in 2.0), 2 serialize
instances, `CostMinimizerGSL::print_state` (prints a GSL state to stdout), and `Absco::interpol`, private with no
caller (dead code: for F1 step 2b's list). Heritage: `ConnorSolverMAP` (a full solve), `ConnorIterationLog`,
`LogTiming`. 4 new test files, 22 snapshot directories (reduced tables; pass with both). **4g**: 62 error sites
get a triggering test (or were already tested by 4f); the rest are plain index `range_check`s, need a crafted
HDF file, or can't be reached (failures of `gethostname`, GSL's FFT, checks an earlier check guards). No new bug.
`ninja unit_test` 270 of 270, skips as expected.

## 2026-12-08: FT9 steps 4c and 4g, lib/Implementation m to z

A sonnet sub-agent. **4c**: 70 of 78 functions called and checked; 8 skipped (bug 164's branch, four comparison
lambdas behind known bugs or the full tables, two constructors only `clone()` calls). Heritage `OutputHdf`,
`OutputHdfIteration`, `SolverIterationLog` tested. 6 new test files. **4g**: 40 error sites tested (3 already by
4f); 7 can't be reached (an earlier check fires first, a value that can't be negative, a type that can't hold
the bad shape). Bug 164. `ninja unit_test` 277 of 277, skips as expected; touched suites pass with both tables.

## 2026-12-08: merges of `rifle` (notes) and `jpl_master` (PR #129)

* `rifle` `838330a6`: the maintainer's notes that the JPL issues were filed: #130 (bug 86), #131 (bug 87), #132
  (bug 156). Merged (`ed7c9d51`).
* `jpl_master` at `87ebc1d9`: James McDuffie's PR #129, geometry given in the call to the Spurr RTs (LIDORT,
  2stream, VLIDORT), RT objects without a default geometry, the spectrometer index of the calls without angles
  checked; `doc/vlidort_multi_view.md` renamed `rt_multi_view.md`. Merged (`dd37c5f5`) without conflicts
  (`vlidort_rt.cc` and its test auto-merged with FT's changes); `script/test_build.sh` on Debug and multiview ok
  (C++ 280 of 280, skips as expected, pytest). `maintain_1.12` fast-forwarded to `87ebc1d9`. Bug 86 (his VLIDORT
  b1 sign) is untouched by it.



## 2026-12-08: the JPL GitHub issues reviewed

The maintainer asked for the open issues on `github.jpl.nasa.gov/refractor/framework` to be reviewed (on rifle,
through the API). Of 53 open, 35 were closed with a comment giving the evidence: 19 done or no longer relevant
(checked against `develop_2_0`), #27 as bugs 11 and 12, the rest not planned (old renames, macOS, OSS,
doxygen). The 18 left, with where the plan touches each, are in `github_issues_open_2026-12-08.md`, since
frenchpeas can't reach the JPL repository. That list suggests and decides nothing (maintainer): a change it
suggests is a new row for the maintainer. When a step closes one of them, the entry for that step names the
issue number, so it can be closed on GitHub. The likeliest are #63 (FD1, derivatives seeded on attach), #83
(with bug 122), #11 and #10 (F1 step 2b, DR4), #47 (DR11) and #70 (FD1's `blocks()`).

## 2026-12-08: the old JPL issues reviewed against the plan

`refractor-framework-ac` (read only) checked `github_issues_open_2026-12-08.md`: mostly right; ten corrections,
nine questions for the maintainer, four possible bugs (rows 165 to 168). Record: `github_issues_review_2026-12-08.md`.
The steps that close issues are noted in the plan's open-items table.

The maintainer accepted the review's nine recommendations (2026-12-08): carried into F1 step 2b (#11, #10), FD1
(#63), FD4 (#83, #39), the open-items table (#47 and #9 to close, #34's test), James McDuffie's list (#59, #33).
New plan §17: a session on `rifle` files, updates and closes the JPL issues from what the plan's sessions record;
the actions waiting for it are in `github_issue_actions.md`.

## 2026-12-08: FT9 steps 4d and 4g (lib/RadiativeTransfer; 4g also Support, Interface, StateMapping)

A sonnet sub-agent. **4d**: 69 of RadiativeTransfer's 74 functions called and checked (5 `serialize` instances
nothing registered can write); the default build runs the multi-view functions through one-geometry calls and
a test double; VLIDORT with more geometries stays with the multiview build's cases; its thermal multi-view branch
can't be reached (multi-view calls refuse thermal). 3 new test files. **4g**: 148 of 208 sites tested
(Interface 27, RadiativeTransfer 55, StateMapping 8, Support 58), and one thorough test of `range_check`,
`range_min_check`, `range_max_check`; the 60 skipped are message-only HDF5 and allocation guards, Fortran-reported
failures, NaN from a driver, sites that need a class of their own, unreachable ones. Bug 169 (latent). Message
typos pinned, not changed: "preserver" (`OpticalPropertiesLsi`/`Pca`), "need  to" (`linear_interpolate_ad.h`).
`ninja unit_test` 283 of 283, skips as expected; touched suites pass with both tables. **Step 4 is done.**

## 2026-12-08: FT9 step 5, the python package

A sonnet sub-agent on the installed Debug package. New: `version_util_test.py` (git and a fake svn in tmp_path:
14 of 125 lines left, python 2 fallbacks and OS errors), `output_test.py` (each output class driven with small
fakes), `executor_configuration_interface_test.py` (all lines), `spectral_fit_sample_grid_test.py`; additions to
the retrieval, shelve and creator tests; the end-to-end retrieval is a module fixture shared by the log test and
a new check of its output file (snapshot of every variable); an in-process simulation file snapshotted. Left:
the OSS creator (F0 step 2a), raise-only lines, a few creator remainders. Bugs 170 to 174 (strict xfails). Noted,
not called bugs: dimension names use the 0-based step for the atmosphere and 1-based for the state vector and
solver; `set_string_variable` rewritten with a narrower string keeps stale characters. Whole suite: 2425 passed,
6 skipped, 184 xfailed.

## 2026-12-08: FT9 step 6, re-measured; FT9 done

Hand-written C++ 92.3% by the C++ tests alone (FT8 80.3%), 93.7% without the code 2.0 deletes; the python
package 82.6% (73.2%), 96.7% without the files F1 step 2b deletes; the generated RT interface and `lib/`'s Fortran
unchanged (76.9%, 68.1%: FT9 targeted the hand-written C++). Measured with the multiview dimensions in the coverage
build. Details and the remaining gaps: `ft9_coverage_extension_2026-12-08.md`. FT8's two criteria met only as
measured (the maintainer: "look at this again after FT9") are now met plainly.

## 2026-12-08: F0 starts (the maintainer: "go ahead and start F0")

**Step 1**: `REFRACTOR_MAJOR_VERSION` is 2.0.0 on `develop_2_0` (the only other mention of 1.12.0 is a comment in
`ground_ross_li.h`); the README says which branch serves what. `maintain_1.12` exists (cut 2026-11-22, fast-forwarded
with each `jpl_master` merge). The `.db` (sqlite shelf) uses: framework's `python/test/swig_shelve_test.py` and
`shelve_xml_bin_test.py`; none in refractor-muses' source. The `DOWNSTREAM_PAT` token
(evaluation §4.1): **nothing to do** (the maintainer, 2026-12-08: JPL's CI is managed by someone else and its tokens
expire regularly, so the exposed one has already lapsed).


**Step 2** (an opus sub-agent; nothing in the library changed):
- **Canary** `env/newest/pixi.toml`: linux's manifest without a lock or `exclude-newer` (gcc ≥16, python ≥3.14).
  Solved 2026-12-08: 33 packages differ from `pixi-env-debug` (python 3.15.2, clang 23, gsl 2.9; gcc 16 and Boost
  1.92 the same). `script/test_build.sh debug-newest`: C++ 283 of 283, python 2425 passed. New: about 300
  `_POSIX_C_SOURCE redefined` warnings (python 3.15's `pyconfig.h` against HDF5's CMake target). The canary is
  solved when its environment is made: `make -C env recreate-env ENV_NAME=newest` to look again.
- **Lua compile check** `VARIANT=lua` with its own manifest and lock `env/lua/` (linux's plus lua 5.5.0 and the
  supplement's luabind 0.92; nothing else changed). The library builds with `HAVE_LUA` (`vlidort_rt.cc` included);
  C++ 285 of 285 including the Lua suites; python 3 failures, all Lua from python: bugs 175 and 176, and
  `swig_smoke_test.py`'s `NOT_IN_MODULE` lists the five Lua classes a Lua build has (a test fix, F0 step 9). §15.6
  asks only for the compile. The luabind package pins Boost 1.92.
- **`thirdparty/README.md`**: each vendored piece, its version and the matching conda package. The RT libraries
  differ from their packages (7, 11, 6 files since v1.12.0); blitz 1.0.3 against conda-forge's 1.0.2; lua 5.2.2
  against 5.5. Fixed: luabind under CMake 4 (`CMAKE_POLICY_VERSION_MINIMUM`) and its install prefix; lua, luabind and
  blitz declare `BUILD_BYPRODUCTS` (Ninja's "no known rule"). Recorded, not fixed: `lua.cmake` uses the system
  libtool and gcc and gives a wrong soname; `FindFirst_order.cmake` is unused.
- **Clean build in an empty directory** works. With `BUILD_THIRDPARTY_RT=no` the Fortran compiles from the
  packages' `.mod` files, but those have `MAXBRDF_IDX` 16 and 19 against kernels 20 and 21 in
  `spurr_brdf_types.h`: the stale packages again (the supplement's rebuild, outside the repo).
- Not done: hooking the canary and the Lua check into `ci_local.sh` (step 5 writes `check_all.sh`).

**Step 3, C++23** (2026-12-09):
- **Numerical baseline** `script/numerical_baseline.py`: radiances, Jacobians and wavenumbers of each of the 8
  configuration fixtures, recorded in Release (C++14) in `../framework-build/numerical_baseline/release-cxx14`
  (the full ABSCO tables, `setup_fp_env.sh`'s `abscodir`; "reduced" here before 2026-12-09 was wrong). A second run of the same build: difference 0. **The C++23 build: difference 0** (bit
  identical). Release took 491 s for the 8.
- **The switch**: `CMAKE_CXX_STANDARD 23`, extensions off, the global `-Wno-deprecated-declarations` removed (no
  warning without it: Release 0 warnings, Debug the same 10,394 as the C++14 builds, all `-Wextra` kinds for F1).
  Fixed: `output_hdf_iteration.cc:52` (fill `T()`, not 0); `AutoDerivative`'s `operator>` ambiguous under C++20's
  rewritten comparisons (`<=`, `>=` members, `totally_ordered<AutoDerivative>` dropped, tested); **the Lua build**
  (luabind can't take a `noexcept` member function: `std::vector`'s `size` and `pop_back` through two helpers, seven
  sites, a Lua test).
- **`boost::regex` gone**: `std::regex` in `log_timing.cc` and `output_hdf.cc`; `ends_with(".gz")` in
  `fstream_compress.cc` and **`swig_rules/lib/serialize_function.cc`** (the plan's count of 4 files missed it; the
  skeleton's rules already do this); `IfstreamCs` with a line filter, its comment start plain text (a test that
  failed first, `RELEASE_NOTES_2.0.md` started). Boost's `regex` component dropped; no `boost::re_detail` in
  `librefractor.so`.
- **Import-order test** `python/test/import_order_test.py`: numpy, scipy, h5py, netCDF4 each before and after
  framework, pass; onnxruntime and `py_retrieve.pyoss` skip (not in framework's environment; they are in
  `muses-env`).
- Results: Release, Debug and the Lua build pass (Lua: python's 3 known failures, bugs 175, 176 and the smoke test's
  list). Bug 116's probe skips in optimized builds (the compiler drops the memory fill it needs).
- **ReleaseFast (`-Ofast -march=native` for C++, C and Fortran) is broken, before and after C++23**:
  - with the vendored LIDORT, VLIDORT and 2stream at `-Ofast`, **12 RT suites spin forever** (11 hours before they
    were seen) and the python suite hangs. With the RT libraries at the normal flags (as Debug gives them; now in
    `thirdparty/CMakeLists.txt`) nothing hangs;
  - then 8 C++ suites fail: 7 with SIGFPE in code that handles NaN on purpose (the global fixture traps invalid
    operations; `-ffast-math` speculates them), and `ross_li_lidort`'s Lyapustin kernel 1.3e-6 off the paper's
    formulas (tolerance 1e-9); 7 python tests fail, all NaN checks the compiler removed (`-ffinite-math-only`);
  - the numerical baseline: 7 fixtures within 2.5e-9 of Release, `two_broadener` a LIDORT error; **no faster than
    Release** (7 fixtures 474 s against 453 s).
  - Question for the maintainer (below the step's end): what ReleaseFast should be.
- **Lessons** (AGENTS.md): watch long jobs against an estimate (`script/watch_jobs.py`, the maintainer); ctest
  timeouts (1 hour per C++ suite, 4 hours python); keep frenchpeas' load near 12 (`ninja -j 11`, ctest 11).
- **ReleaseFast deleted** (the maintainer, 2026-12-09: "treat this as an unmaintained experiment", option 1 of
  three; documented in `RELEASE_NOTES_2.0.md`). History: Sebastian Val, PR #109 (April 2022), with `-fno-stack-arrays`
  added two weeks later; no user now (the supplement, refractor-muses and the CI don't mention it). In 2022 the RT
  libraries were built at `-Ofast` too and presumably worked, so the hang is new (gcc 16 or the RT code since; from
  late 2022 to 2026-11-23 the RT libraries came from conda at normal flags, which would have hidden it). Not
  investigated further. The CMake block, `thirdparty/CMakeLists.txt`'s case, and the mentions in AGENTS.md,
  `env/Makefile` and the plan removed; `../framework-build/{build,pixi-env}-releasefast` deleted.

## 2026-12-09: F0 step 4, the CMake baseline

- `cmake_minimum_required(3.27)` (top and `thirdparty/`, which reset the policies to 3.12 in its scope); the explicit
  CMP0060/CMP0068 settings dropped (3.27's defaults). The forced `CMAKE_C(XX)_COMPILER_ID GNU` dropped.
  `compile_commands.json` was already exported.
- **Warnings:** `REFRACTOR_WARNINGS` (`-Wall -Wextra`) on `refractor` and `test_all`, C++ only, in every build type;
  before they came only from conda's `DEBUG_CXXFLAGS`, so Release had none. `REFRACTOR_WERROR` (off) adds
  `-Werror`; it fails today (Debug 10,699 warnings, 10,159 of them `-Wignored-qualifiers`; Release 7,990, 9 of
  them `-Wmaybe-uninitialized`), the step 5 baseline and F1 take them down.
- **Debug:** `_GLIBCXX_ASSERTIONS` (C++ only); every C++ and python test passes with it, no assertion fired. The
  Debug compile line has no `-DNDEBUG` (its flags are conda's `DEBUG_CXXFLAGS`: `-Og -g -Wall -Wextra`), and
  `-DBZ_DEBUG`. The skeleton's `-Og` fallback for a Debug build whose flags carry `-O2` is copied (it does nothing
  under conda, whose `DEBUG_CXXFLAGS` have `-Og`). Blitz comes through `FindBlitz.cmake`, not pkg-config, so
  `blitz.pc`'s `-DNDEBUG -O2` don't reach the compile lines (checked).
- **Found: the system Lua on every compile line.** `find_package(Lua)` found `/usr/include/lua5.4` in builds
  without Lua support (no luabind), and its include directory went onto every compile line as `-isystem`. The
  library didn't link it (not `NEEDED`). Now the Lua paths are added only when luabind is found or built.
- **Found for step 4a:** framework's Release has no `_FORTIFY_SOURCE`: conda puts it in `CPPFLAGS`, which CMake
  doesn't read (geocal's autotools does). Release has `-fstack-protector-strong` and `-z relro -z now`.
- Results, each configured from clean: Debug, Release pass everything; the Lua build passes C++ and has python's 3
  known failures (bugs 175, 176, the smoke test's list).
- Release note: CMake 3.27, the warnings and `REFRACTOR_WERROR`, `_GLIBCXX_ASSERTIONS` in Debug.


## 2026-12-09: F0 step 4a, the hardening flags measured

- Four Release builds by `script/flag_cost/configure_builds.sh` (`../framework-build/{build,pixi-env}-release-<name>`),
  flags on C and C++ only (the Fortran unchanged): `base` (`-O3 -DNDEBUG` after conda's `CXXFLAGS`, which have
  `-fstack-protector-strong`; no `_FORTIFY_SOURCE`, see step 4), `assert` (`-D_GLIBCXX_ASSERTIONS`), `hardened`
  (`-fhardened`) and `hardrest` (`-ftrivial-auto-var-init=zero -fstack-clash-protection -fcf-protection=full`).
  All four build without new warnings (the counts differ only in repeats of the same Blitz and Boost header sites)
  and pass every test; no assertion fired.
- Measured by `script/flag_cost/measure.py`, round robin with the order rotating, load about 1.5 before each run.
  Medians against `base` (fewer rounds than the plan's 10: the spread was already small):

  | workload | rounds | base | assert | hardened | hardrest |
  |---|---|---|---|---|---|
  | C++ unit suites, serial | 3 | 480.7 s (sd 0.3%) | −0.60% | +1.07% | +2.19% |
  | timing tests (4 cases, not bug 5's) | 5 | 17.0 s (sd 0.7%) | +0.76% | +1.59% | +1.59% |
  | 2 configuration fixtures, radiances and Jacobians | 5 | 85.3 s (sd 0.6%) | −0.83% | +0.71% | −0.22% |

  The fixtures matched the C++14 numerical baseline exactly (largest relative difference 0) in every run of every
  build. The variant runs' spread reached 5% in two cells (single slow runs).
- **Decided by the plan's rule:** `_GLIBCXX_ASSERTIONS` in every build type (within the noise; geocal +0.3%), as the
  cache option `REFRACTOR_GLIBCXX_ASSERTIONS` (on); `-fhardened` not taken (+0.7 to +1.6%, geocal 1 to 1.5%),
  `hardrest` neither (+2.2% on the unit suites). Release note updated.
- Open for the maintainer: `_FORTIFY_SOURCE=2` in Release (conda means it to be there; `-fhardened`'s cost includes
  it, so alone it costs less). Not measured on its own.

## 2026-12-09: environments to the supplement's rebuilt RT packages

The supplement's channel (`0417036`, 2026-12-09: the recipes' `libgcc-ng` dependencies dropped) replaced every
package build framework's locks named: lidort 3.8 `_4` → `_5`, lidort-twostream 2.4.1 `_3` → `_4`, vlidort 2.8.3
`_1` → `_2`, luabind 0.92 `_0` → `_1` (the old files are gone, so the locks couldn't be installed from scratch).
Done as `env_update_third_party_checks.md` says, with conda-forge's `exclude-newer` kept at 2026-11-29:
- old locks and `pixi list` of each environment kept in `../framework-build/env_update_2026-12-09/`;
- `update-env PIXI_LOCKED=no` for Debug (`env/linux`), the Lua variant and `env/minimums`: **only those
  packages changed** (`pixi list` diffs); the locks differ in them and their dependency lists only;
- the recipes build the RT libraries from framework's `v1.12.0` tag, whose `thirdparty/` LIDORT, VLIDORT and
  2stream differ from `develop_2_0`'s by about 990 lines (24 files: new BRDF kernels, the linearized setups),
  though the exported symbols are the same. framework's builds build the three from `thirdparty/`
  (`BUILD_THIRDPARTY_RT=yes`), so the packages reach no test today; the trial with the packages
  (`BUILD_THIRDPARTY_RT=no`) is queued;
- Debug built and tested: every C++ and python test passes. `env/linux/pixi.lock` updated; the Lua and minimums
  locks follow their builds' test runs.
- The supplement now also has `muses-oss-1.05` `_3` without python, which unblocks F0 step 2a (the OSS variant).

## 2026-12-09: F0 step 6, the golden archives

Written by an opus sub-agent (XML first, then reworked as binary at the maintainer's request: "yes, rework it as
binary"), built, run and fixed by the lead.
- **Layout:** `test/unit/data/expected/golden_archive/`: `member/` (39 archives: each Blitz element type, rank and
  storage order serialized, column-major included, `boost::optional`, strings, vectors), `class/` (167: an entry
  of the `serialize_instances` table each, but those whose archive is inside another entry's or that have a
  recorded round trip bug), `python/` (a director shelf of a Python subclass, written with the SWIG bindings by
  `test/unit/serialization/write_golden_shelves.py`, and one `.json` shelf of a C++ object), and a `PLATFORM`
  file. **18 MB, `.bin.gz` in LFS.** The 8 configuration fixtures are their own golden files.
- **Tests** (`lib/Implementation/golden_archive_test.cc`): `golden_archive/fresh_write` (a fresh instance written
  byte for byte equal to the committed file; Linux x86_64 only; 22 class entries skip it as machine dependent:
  a LAPACK result, an optical property calculation, a Fortran record image, and keep the rewrite test),
  `rewrite_identical`, `no_orphan_files`, and `golden_archive_fixture/rewrite_same_content`. On a difference both
  archives are written as XML to `$TMPDIR/refractor_golden_archive/` and the first differing line named.
  `ninja golden_archive_check` runs them; `ninja golden_archive_generate` (with `REFRACTOR_GOLDEN_FILTER`) writes
  the files; the Python side is in `swig_shelve_test.py` (15 pass). `script/golden_numeric_diff.py` compares two
  XML archives numerically.
- **Found on the first run: bug 116** (`EmpiricalOrthogonalFunction`'s archive differed run to run: uninitialized
  members), fixed in its own commit with the sibling in `clone()`. Bugs 177 and 178 (latent, found by the
  sub-agent): rows above.
- **The committed fixtures don't rewrite byte for byte, all 8, and that is harmless:** the committed archive and
  its rewrite give the same XML (75 MB each, identical). The fixtures were written in 2022 by an older Boost
  (archive version 18, now 20), which numbered classes and objects differently from about byte 40,000. The test
  checks the content (XML) of each and expects exactly 8 byte differences; it fails, to be updated, when F1 step
  2b regenerates the fixtures (F0 step 6a found the generator scripts work).
- **XML copies of the fixtures** (step 6 asks for them, so the 2022 binaries can be inspected after SWIG is gone):
  about 9.8 MB each gzipped, 78 MB for the 8. Not committed (the size); written to
  `../framework-build/golden_fixture_xml_2026-12-09/` for now. Question for the maintainer.
- **Under the sanitizer build** (`build-debug-asan`, ASan and UBSan): every archive is the committed one (no
  uninitialized memory left), no sanitizer report. That build uses the reduced ABSCO tables, so the `AbscoCoeff`
  entry (needs the full tables) isn't in its table: 144 class entries compared there, 145 in Debug. **Found:**
  under `run_suite.sh`'s `ASAN_OPTIONS=fast_unwind_on_malloc=0` the `golden_archive` suite took over ctest's 1 hour
  limit (archive loading allocates a lot, and each allocation unwinds the whole stack); with the default fast
  unwinding it takes 10 minutes. Run by hand that way; for step 5's asan configuration.
- Debug built and every C++ and python test passes with the golden suites in.
- (2026-12-10) The Lua and minimums builds on their updated environments: C++ passes in both; python has the Lua
  build's 3 known failures (bugs 175, 176, the smoke test's list), and in minimums **the director golden shelf
  differed**: it holds a pickle of a Python subclass, and minimums has Python 3.13 (the default 3.14). The
  shelves now record the Python version they were written with (`python/PYTHON_VERSION`), and a shelf holding a
  pickle is compared byte for byte only under it (skipped in minimums, which still loads it and checks the
  values). Lua and minimums locks updated.

## 2026-12-10: F0 step 5, the checking tools

Scripts written by a sonnet sub-agent from the skeleton's and geocal's, run and fixed by the lead:
`script/check_all.sh` (build, install, warnings against a baseline, `unit_test`, python with a junit file, golden,
then once: format and clang-tidy placeholders that fail when their configuration file appears, ruff),
`script/compare_findings.py`, `script/compare_pytest.py`, `script/api_snapshot.py` (`--names`: 16,166 lines),
`script/run_clang_tidy.sh`, `script/ci_local.sh` (default, release, multiview, minimums, lua, style, newest;
asan and coverage by hand).
- **First run, `--clean --update-baseline debug release`:** both pass everything (Debug 2438 python tests passed,
  194 skipped; Release 2422 and 210). Baselines in `script/check_all_baseline/`: Debug 94 kinds of warning in
  466 places, Release 30 in 355 (a "place" is a file and message, line numbers left out, a header's warning
  counted once), ruff 526 kinds in 827 places over 196 files (the programs without `.py` included).
- **Broken on purpose** (`fp_gsl_matrix_test.cc`: an unused variable and `BOOST_CHECK_EQUAL(1, 2)`), incremental
  run: the warnings step failed with 1 new, `unit_test` failed, everything else ok; the file restored.
- **Fixed in the scripts:** the golden step (now: both `unit/golden_archive*` suites passed in `unit_test`); ruff run
  through `xargs`, whose exit 123 for "findings" read as "ruff didn't run"; **`compare_findings.py` stripped the
  source directory's basename anywhere in a path**: run as `/data2/smythdata/framework/...` (the symlink), it
  made `python/refractor/framework/__init__.py` into `__init__.py`, so the ruff keys depended on the directory it
  ran from (now only a whole leading directory; same keys from three directories; the warning baselines were
  not affected); an incremental run's "N in the baseline are gone" now says "not seen (gone, or in files this
  run didn't compile)". The ruff findings in this session's new files were fixed rather than baselined.
- Not done: the clang configuration (step 5's clang items); `ci_local.sh`'s multiview and newest configurations
  not run this time.
- **Questions for the maintainer from the option table** (each CMake option gets a configuration or a reason):
  1. a configuration without the Python bindings (`BUILD_PYTHON_BINDING=OFF`): add one, or say why not;
  2. `PIP_DEVELOP_MODE`: no configuration uses it; keep it, or delete it;
  3. `BUILD_THIRDPARTY_RT=no` (the conda RT packages): today they come from framework's `v1.12.0` and differ from
     `thirdparty/`; a configuration once the packages are rebuilt from `develop_2_0`?
  4. `THIRDPARTY_DEBUG` and the LIDORT/VLIDORT dimension cache variables: a configuration each, or a line;
  5. OSS (step 2a, now possible with `muses-oss` `_3`) and Gperftools (no package in the environment).

## 2026-12-10: F0 step 5, the clang configuration

The last open part of step 5 (opus sub-agent). Copied from the skeleton's `env/clang16` and its `clang16`
configuration: the idea (clang 22 on conda gcc 16's libstdc++, C++23, Blitz's llvm header forwarded to the gnu
one, `CC`/`CXX` kept away from conda's pkg-config wrapper); changed: no wrapper scripts and no `PKG_CONFIG_LIBDIR`.
- **`env/clang16/`**: `linux/`'s manifest plus `clang` and `clangxx` 22; the lock made from `linux/`'s with a
  non-frozen `pixi install`. `pixi list` against `pixi-env-debug`: 9 packages added (`clang`, `clangxx`,
  `clang_impl_linux-64`, `clangxx_impl_linux-64`, `compiler-rt`, `compiler-rt_linux-64`, `libcompiler-rt`,
  `llvm-openmp` 23.1.6, `binutils` 2.46.1 (the metapackage; `binutils_impl` was already there)), none changed or
  removed. `make -C env configure VARIANT=clang16` (`VARIANT_ENV_clang16`, like `lua`): `pixi-env-debug-clang16`,
  `build-debug-clang16`.
- **No wrapper script.** The `clang`/`clangxx` packages install `x86_64-conda-linux-gnu-clang(++)`, which read a
  `.cfg` beside them (sysroot, `-isystem <env>/include`, `-L` and rpath of `<env>/lib`) and select
  `<env>/lib/gcc/x86_64-conda-linux-gnu/16.2.0` (checked with `-v`: gcc 16.2's libstdc++ headers, conda's `ld`);
  a one-word name, so CMake takes them as `CMAKE_C_COMPILER`/`CMAKE_CXX_COMPILER`. `CC`/`CXX` stay conda's gcc:
  for a triplet name the pkg-config wrapper runs `$CC -print-sysroot`, which clang refuses ("unknown argument"),
  and would then add the system's `.pc` directories.
- **HDF5 and GSL are the environment's** (`CMakeCache.txt`):
  `HDF5_DIR:PATH=<env>/lib/cmake/hdf5`, `FIND_PACKAGE_MESSAGE_DETAILS_HDF5:INTERNAL=[hdf5-shared;hdf5_cpp-shared][<env>/include][found components: C CXX ][v2.2.0()]`,
  `GSL_LIBRARY:FILEPATH=<env>/lib/libgsl.so`, `GSL_CBLAS_LIBRARY:FILEPATH=<env>/lib/libgslcblas.so`,
  `GSL_INCLUDE_DIR:PATH=<env>/include` (`<env>` = `pixi-env-debug-clang16/.pixi/envs/default`), as in
  `build-debug`. `build.ninja` names no `/usr/lib` or `/usr/include` outside the conda sysroot; `ldd` of the
  installed `librefractor.so`: libhdf5, libhdf5_cpp, libgsl, libblitz, libstdc++ all from the environment;
  its `.comment` says clang 22.1.8. (Lua is found in `/usr` as in the gcc builds, unused without luabind.)
- **Traps met:** (1) conda's `DEBUG_CFLAGS`/`DEBUG_CXXFLAGS` have gcc's `-fvar-tracking-assignments`, an *error*
  for clang: `FindThreads` (called from HDF5's `hdf5-config.cmake`) failed every try-compile and configure
  stopped. `CMakeLists.txt` now drops that flag when the compiler is clang. (2) `blitz/llvm/bzconfig.h` missing
  (conda-forge `libblitz` 1.0.2 `_3`): `CMakeLists.txt` writes `<build>/blitz_clang_shim/blitz/llvm/bzconfig.h`
  (`#include <blitz/gnu/bzconfig.h>`) when the compiler is clang and the package has none, as a system include
  of this build only (not in the installed `RefractorConfig.cmake`); chosen over patching the package in the
  supplement because it needs nothing outside framework and switches itself off when a package has the header.
  (3) `-Wno-c2y-extensions`: not needed here: 0 `c2y` warnings in the whole build (`-Wall -Wextra`, no
  `-pedantic`); `run_clang_tidy.sh` keeps passing it for the lint. (4) No `-Werror` build, no lint from it.
- **One file first:** `lib/Support/linear_algebra.cc` and `linear_algebra_test.cc` with their compile lines: the
  Blitz header error, then with the shim both clean (no warnings, 9 s).
- **`check_all.sh --clean --update-baseline --no-style debug-clang16`** (27 min in all): build 1150 s (897 files,
  the RT Fortran from `thirdparty/` with gfortran included), install 19 s, `unit_test` 136 s: 286 of 286 ctest
  tests, 38 skipped cases as `default.txt` expects, golden archives pass; python 341 s: 2572 passed, 125 skipped,
  0 failed. Baseline `script/check_all_baseline/debug-clang16_warnings.txt`: 155 kinds in 523 places.
- **Warnings by flag (places: file and message, a header once)**, C and C++ from clang: `-Winconsistent-missing-override`
  32 (raw 636 lines), `-Woverloaded-virtual` 19 (raw 253; gcc 6), `-Wsometimes-uninitialized` 13 (all in SWIG
  wrappers: `result` "uninitialized" after `Swig::DirectorPureVirtualException::raise`, which throws but isn't
  marked `[[noreturn]]`: false positives), `-Wunused-variable` 6 (an unused `blitz::Range ra = Range::all()` in five
  files, one test variable; gcc doesn't warn on a variable with a non-trivial constructor), `-Wcast-function-type-mismatch` 5 (SWIG runtime; gcc's `-Wcast-function-type` 5),
  `-Wignored-qualifiers` 3 (raw 10,159: `const bool` return types in the generated `lidort/vlidort_interface_types.h`,
  repeated in every file that includes them; gcc 3 too), `-Wsign-compare` 3, `-Wdelete-non-abstract-non-virtual-dtor`
  2 (`Lidort_Pars` and `VLidort_Pars` have virtual functions and a non-virtual destructor and are deleted
  through `boost::shared_ptr` of their own type: not a bug today, an F1 item), `-Wmissing-field-initializers` 1
  (`derivative_all_test.cc`, 36 places in one file), `-Wunused-parameter` 1. The Fortran (gfortran) warnings are
  the gcc build's. New to clang: the override, overloaded-virtual and sometimes-uninitialized groups; no new
  bug rows (none of the findings is a wrong result).
- **`script/ci_local.sh clang16`**: in `OPTIONAL_CONFIGS` (by hand, with asan and coverage), `--no-style`.
- Not done: lint from this build's own (native clang) `compile_commands.json`; `run_clang_tidy.sh` still lints from
  the gcc build's converted commands.

## 2026-12-10: F0 step 7, the serialization guards removed

`script/remove_serialization_guards.py` deletes each `#ifdef FP_HAVE_BOOST_SERIALIZATION` and its `#endif`,
keeping the guarded code, and drops an `#else` branch with its body. Run over `lib/`: 253 guards in 253 files,
512 lines deleted, including `lib/Support/generic_object.h`'s `#else` no-op serialization macros.
`fp_config.h` still defines the macro (with a comment why: code outside framework, and the shared rules files
the skeleton and geocal keep guarded, may still test it). Release note added.
- `check_all.sh --no-style debug` (incremental, 846 of 898 files compiled): 0 new warnings (the 124 baseline
  places not seen are in Fortran files that weren't recompiled, and 5 in the SWIG runtime wrapper), `unit_test`
  ok, 2438 python tests passed, golden archives passed and unchanged (`git status test/unit/data/expected`
  empty).
- `test_build.sh debug-lua`: builds, `unit_test` ok, python only its 3 known failures (`lua_test.py`
  `test_config`, `test_callback`; `swig_smoke_test.py` `test_every_class_accounted_for`).

## 2026-12-10: F0 step 8, the SWIG-era results recorded

In `script/check_all_baseline/swig_era/` (its README says what each file is and how to compare), from
`develop_2_0` after step 7, Release and Debug (`env/linux`), both `check_all.sh` clean (0 new warnings):
- **Per test:** the python junit files of Release (2422 passed, 210 skipped) and Debug (2438, 194); the C++
  suites merged into one junit (1170 cases, 39 skipped; the 20 cases marked as expected failures, known bugs,
  are "failed" in Boost's junit while their suites pass, and compare the same each run).
- **API:** `api_snapshot.py --names` (16,166 lines) and the full snapshot (25,511), from the Release install;
  the same on a second run.
- **Tests of SWIG itself:** `swig_only_tests.md`, 37 tests that won't carry over (`swig_vector_test.py`'s
  container tests, `swig_smoke_test.py`'s `.i` tables, the director-count tests, the typemap messages, two
  `'self' is not a director` aborts) and 49 with a SWIG-specific part (`rf.vector_*`, `_v_*` names,
  `framework_swig` modules, typemap behavior). A sonnet sub-agent's reading, spot-checked by the lead.
- **Numbers:** `numerical_baseline.py` over the 8 configuration fixtures matches the C++14 record exactly
  (largest relative difference 0) after C++23, `_GLIBCXX_ASSERTIONS` and step 7; recorded again as
  `numbers/*.npz` (6.7 MB, LFS).
- **Timing:** new `script/timing_baseline.py` and a C++ timing case, `standard_forward_model_timing/timing`
  (the lambertian fixture's forward model, radiance and Jacobian of every channel; added to the four
  expected-skip lists). Best of 5, Release, load average about 3 (not quite idle):

  | workload | best | spread |
  |---|---|---|
  | `ils_instrument_timing/timing` | 4.14 s | 4.14–4.66 |
  | `atmosphere_standard_jac/optical_depth_timing` | 5.78 s | 5.78–6.02 |
  | `absco_hdf/timing` | 0.49 s | 0.49–0.54 |
  | `l_rad_rt_lambertian/l_rad_timing` | 9.01 s | 9.01–9.26 |
  | `standard_forward_model_timing/timing` (C++, process wall time) | 42.24 s | 42.24–43.81 |
  | `python_fm` (the same from Python, from `read_shelve`, import left out) | 41.16 s | 41.16–42.22 |
  | `python_calls` (200,000 rounds of three cheap calls) | 1.83 s | 1.83–1.89 |

  The C++ forward model's time includes starting `test_all` and its fixture, so it isn't faster than Python's
  here; the two are compared with themselves later, not with each other.
- **Left for before F4** (the plan says so): the local tag `swig-final` on the last SWIG commit and a build of it
  kept in its own prefix.

## 2026-12-10: F0 step 8a, the causes of bugs 10 to 12, 24 and 124

An opus sub-agent, in its own worktree, build and environment at HEAD (`b26b1b30`, Release, the full ABSCO
tables), half the machine; no old commit had to be built. All five failures reproduced with the bug list's
numbers. The lead checked the two code claims by reading (`48356a2d`'s message and diff; the comment and the
grid in `solar_absorption_gfit_file.cc:62-81`).
- **Bugs 10, 11, 12: `48356a2d`** (2026-11-22, J. McDuffie: the single scattering albedo limit in
  `MultiScattRtDriver::setup_optical_inputs`, `setup_linear_inputs` and `TwostreamRtDriver` from
  `where(ssa > 0.999, 0.999999, ssa)` to 0.9999999). With the old expression put back in those three places and
  nothing else, `lsi_rt/err_est`, `lsi_rt/stokes`, `connor_cost_function/all_pixels` and
  `standard_forward_model/radiance_and_jacobian` pass. So the 2017 and 2022 expected values still agree with
  today's code apart from a deliberate fix: step 9 regenerates `expected/lsi_rt/lsi_expected`, `.../stokes`,
  `expected/connor_cost_function/all_pixels` and `expected/standard_forward_model/radiance_and_jacobian`
  with that reason (and checks `lsi_rt/stokes_and_jacobian`, the serialization cases and `lsi_all_stokes`, which
  read the same values and weren't run).
- **Bug 24: a code bug of `f93363c0`** (2020-10-28), one grid step: `fzero = min(wn)` is given to `solar_pts`,
  whose points are fzero + i*grid for i = 1..NCP, and the C++ interpolates them at fzero + i*grid from i = 0.
  The result against the expected file: 9.9e-4; shifted by one point: 1.6e-12; asked one grid step lower:
  1.7e-12. The line list hasn't changed (same blob). Step 9 fixes the grid and keeps the expected file
  (`script/bug_hunt/solar_absorption_gfit_shift_probe.py`).
- **Bug 124: the test, not the code.** No expected file: it compares LSI on the uniform grid with LSI on the
  nonuniform one where they share wavenumbers. Not the SSA change (same 3.28e-3 with it undone). The low stream
  alone agrees exactly; the LSI correction differs by 2.5e-3; every second uniform point against all of them
  differs by 5.4e-3, worse than the nonuniform grid. LSI's correction depends on the set of wavenumbers it is
  given (its bins). A question for the maintainer: a tolerance LSI meets (about 6e-3 for the A band), the low
  stream only, or the same bins for both calls (`script/bug_hunt/nonuniform_lsi_rt_grid_probe.patch`, `.log`).
- Left on disk: `../framework-build/bisect/` holds only logs and the scripts copied here; the worktree, build and
  environment were removed, nothing left running.

## 2026-12-10: F0 step 10, the rules from the skeleton's `277b657`

An opus sub-agent compared file by file and edited; the lead built and tested. framework's `swig_rules/` was the
skeleton's `0bb6df8` (the commit before ST.1) plus the `.gz` fix `277b657` also has, so nothing framework-only
lived in it (the CMake files, `SWIG_TYPE_TABLE=refractor`, `SWIG_MAPPER_NAMESPACE` and `fp_common.i` are outside it
and unchanged).
- **Taken:** every `include/*.i` (ST.3: the by-value and director-return array typemaps stop after a bad input
  instead of going on with a null object, bug 180; `boost::optional` bad input a `TypeError`; the `std::array` and
  `std::optional` typemaps; `import_array1(-1)` for SWIG 4.4), `serialize_function.{h,cc}` (ST.5's stale marks,
  bug 181; `std::filesystem`), `serialize_shared_ptr.h` (Boost #319 workaround, its body under
  `SWIG_HAVE_BOOST_SERIALIZATION`), the type mapper, `swig_to_python.h`, the weak pointer and python helpers
  (`override`, `nullptr`, `<=>` for `boost::totally_ordered`), the `.sample` files, `swig_rules.am`, `py.typed`.
- **Merged into framework's own files:** `fp_config.h` now defines `SWIG_HAVE_BOOST_SERIALIZATION` (it was only on
  the library's and the wrapper's compile lines, so the newly guarded header would have been empty in `test_all`
  and in code outside framework); `fp_serialize_support.h` always includes `boost/serialization/array.hpp`;
  `generic_object_map.h`'s `keys()` with `std::views::keys` (test `generic_object_map/keys_in_order`).
- **Kept framework's:** `doxy2swig.py` (the new one drops the C++ signature line from every docstring: two tests read
  it, and every line of step 8's `api_full.txt` would change; F5 replaces the docstrings anyway, so it waits for
  F5), `doxygen_single.cfg` but its obsolete `DOT_MULTI_TARGETS`, `printable.h` (the `"blah"` fix is step 9's
  ST.7 row; the skeleton's `PrintableObject`/`std::formatter` is a feature, not taken), the Blitz serialization
  (the rank-generic fix came after `277b657`: step 9's Blitz row), `generic_object*`, `fp_common.i`.
- **Found while testing, bug 179:** the wrappers didn't depend on the `.i` files they include, so the first build
  regenerated only `swig_array`'s wrapper, and the new tests still crashed. `SWIG_USE_SWIG_DEPENDENCIES` in
  `bindings/python/CMakeLists.txt`; after it, touching `swig_rules/include/swig_array_inc.i` schedules 297
  modules (was 1). Every build directory made before this commit holds wrappers from older rules until it is
  reconfigured.
- **Tests:** `swig_array_test.py::test_wrong_input_to_an_array_by_value_is_a_type_error` crashed the old build (run
  against the installed one, before the rebuild). `swig_director_test.py::test_override_returning_a_bad_array_is_a_type_error`
  was written calling `nlls.cost()`, a property, so its `TypeError` came from calling a float; the lead made it read
  the property and match the typemap's message (the old typemap, read in `HEAD`, went on to `to_blitz_array` after
  setting the error). Not ported: the skeleton's sample-class tests and its `skip_weak_ptr` test (framework has
  no such classes, and nothing calls `skip_weak_ptr_handling`).
- **Results:** Debug `check_all`: 0 new warnings, `unit_test` ok, 2442 python tests pass (the 3 new ones
  included), golden archives unchanged. Release `check_all`: 0 new warnings, `unit_test` ok, 2426 passed and 210
  skipped (the baseline's 2422 plus the 4 new cases), golden unchanged. `debug-lua`: build and `unit_test` ok,
  python only its 3 known failures (`lua_test.py` `test_config`, `test_callback`;
  `swig_smoke_test.py::test_every_class_accounted_for`).
- **Settled here, the sub-agent's questions** (none changes behavior; for the maintainer to overrule): the new
  `doxy2swig.py` at F5, not now; no `std::formatter` in `Printable` now; geocal's `swig_boost_array.i` (a
  `RuntimeError` on a wrong length) not needed, framework wraps no `std::array` member; no
  `-Wno-cast-function-type` for `swig_wrap` (its five warnings are in the baseline, F1 step 3); the now redundant
  `SWIG_HAVE_BOOST_SERIALIZATION` compile definitions stay until F1's CMake targets step.

## 2026-12-10: F0 step 9, batch 1 (the Python creators)

A sub-agent (opus) on build `build-debug` (`pixi-env-debug`). Rows 20, 26, 34, 40 to 54, 168, 170 to 174: one
commit each (`1e140a06` to `5682e1bb`), each row updated in its commit (status `fixed (F0 step 9...)`, backport
`candidate`: every one of these is the same code on `maintain_1.12`). Row 55 is a question (below). Every test
failed first: the strict xfails' markers were taken off and all 32 cases run against the unfixed install before
any fix, each failing with the error the row names (the one listed for each bullet). Where a test only checked
"no exception" it now checks a value.

- **20** (`1e140a06`) `rf.StateMappingInerpolate*` misspelt in the four interpolating mapping creators. Fixed
  name and docstrings. Test: each builds its own class (failed: `AttributeError`). Sibling scan: every `rf.X`
  attribute in the package exists (the OSS ones only with OSS).
- **26** (`8c123e08`) `rf.array_ad.np_to_array_ad` -> `rf.np_to_array_ad` (failed: `AttributeError`). Fixing it
  showed a sibling in the same closure: the grid was cached once whatever the sensor, so every sensor got the
  first one's grid (new test `test_atmosphere_dict_creator_alt_grid_per_sensor` failed with 5e-8 relative); the
  cache is a dict by sensor. The call still moves to the `ArrayAd` factory at F5 (DR31).
- **34** (`9469e4d6`) `SpectrumEffectNone.name` -> `_v_name`. Test moved from `swig_director_test.py` (strict xfail)
  to `spectral_fit_sample_grid_test.py::test_spectrum_effect_none_name` (failed: `.name` a bound method). The
  general case keeps its xfail in `downstream_contract_test.py` for DR33. Sibling scan of every package class
  deriving from a SWIG class: one more method under a `_v_` property's name, `OSSForwardModel.spectral_grid`
  (question 2).
- **40** (`a94a2147`) `return param.ParamError(...)` -> `raise` (failed: DID NOT RAISE). No other returned
  exception (grep).
- **41** (`59df6123`) `check_filenmae` -> `check_filename` (failed: "HDF ABSCO filename does not exist" for the
  matched file). The test also checks the file read is the one matched.
- **42** (`ca1f2c5a`) the base `absco_object` takes the subclasses' arguments (failed: `TypeError` on
  `cache_size`); the test covers the per-channel table scale path too.
- **43** (`39958685`) `BrdfIndexes.weight_indexes` makes a `BrdfIndexes` of the type (failed: `NameError`).
  ruff F821 over the package: this, 48, 51 and three outside the batch (question 3).
- **44** (`0b9c93b4`) a window not in sample indexes was converted twice (failed: `AttributeError`). Test in
  microns and in wavenumbers, with the expected grid points {1, 25, 37, 38}.
- **45** (`9246666b`) the "grid insufficient" check also catches a grid wholly below or above a window (failed:
  DID NOT RAISE below; a numpy `ValueError` from the empty index list above). The old condition is kept, so
  nothing refused before is accepted now.
- **46** (`ef612e9d`) the `scale_uncertainty=False` branch returns its object (failed: `None`).
- **47** (`4b213a32`) the unused `self.desc_band_name()` line deleted (failed: `AttributeError`).
- **48** (`f6aa218e`) `ParamError` -> `param.ParamError` (failed: `NameError`).
- **49** (`1d7a0f5c`) the creator makes the cloud ground the C++ takes since `bc9a5d8b` (2023): a not retrieved
  `GroundLambertian` of the fixed albedo in each channel, as `serialize_omi_forward_model.py` does; it now reads
  `num_channels`, `band_reference`, `desc_band_name` (the example configurations' common store). Tests: the surface
  parameters with and without the cloud in each channel, no state vector element; the atmosphere creator (both
  failed: `TypeError`).
- **50** (`5605dd5c`) the OSS creator's ground flags start empty (failed: `UnboundLocalError`); the creator's
  other three flag functions are right.
- **51** (`67175e65`) `attr_name` -> `param_name` (failed: `NameError`).
- **52** (`5a6fa244`) `np.issubdtype` in `Array` and `ArrayWithUnit` (failed: `ParamError` for a float64 array
  with `dtype=np.float64`); the test checks other types are still refused. No user passes a dtype today.
- **53** (`d465b062`) `ExtendedFormatter` returns the base's conversion (failed: `!r` did nothing).
- **54** (`aa550f50`) the OSS director sets `oss_spectral_grid = None` in its constructor and tests `is None`
  (failed: `AttributeError`, all three functions).
- **168** (`10bc926c`) `reference_wn` is `Scalar(float)` (failed: `ParamError` for a float set). New
  `factory_creator_test.py::test_creator_defaults_pass_their_check` (every default of every creator against its
  own check) failed on it and a sibling, `CrossSectionTableAscii.conversion_factor` (`Scalar(float, default=1)`),
  now `1.0`.
- **170** (`3f841efd`) `and` -> `or` (failed: `AttributeError`); also a problem that isn't MAP.
- **171** (`c8dbfb5f`) a simulation gives the spectrum output no solver (failed: no `Simulation/Step_1/Spectrum`).
  **Output layout change** (release notes): the snapshot's six spectrum files moved from
  `Retrieval/Step_1/Initial/Spectrum` to `Simulation/Step_1/Spectrum`, byte for byte the same values.
- **172** (`2991cf20`) the check uses `iteration_index`, the name created (failed: NetCDF "name in use"). Layout
  unchanged; every other check-then-create pair in `output/` uses one name.
- **173** (`530f13d6`) `clone()` passes `sensor_name` (failed: `TypeError`).
- **174** (`5682e1bb`) the `LegacyConnorSolver` solve wrapper passes its three arguments on, by position or keyword
  (failed: `TypeError`, the wrapper took keywords only and passed none); a wrong count is a `TypeError` with the
  old message.

**Questions for the maintainer:**
1. **Bug 55** (not fixed; its strict xfail stays). Probed: the lambertian example's `LegacyConnorSolver` makes a
   `ConnorSolver`, not an `IterativeSolver`, so `ConfigurationCreator` captures `None`; and capturing it would not
   be enough: the output classes are `Observer<IterativeSolver>` (attaching one to a `ConnorSolver` is a SWIG
   `TypeError`), and `ConnorSolver` has no `problem` or `num_accepted_steps`, which `initial_guess`, `a_priori`
   and the outputs read. Options: (a) the example configurations use `ConnorSolverMAP`, as the executor test's
   configuration does (touches every test built on them); (b) `ConfigurationCreator` refuses a `ConnorSolver`
   with a message that says to use `ConnorSolverMAP`; (c) make the executor and outputs take a `ConnorSolver`
   (the most work; `LegacyConnorSolver` is the legacy path).
2. `OSSForwardModel.spectral_grid` (`director/oss_forward_model.py:52`) is a method where `StandardForwardModel`
   has the property `spectral_grid` (`_v_spectral_grid`): on this class `fm.spectral_grid` is a method, on the
   others a value. Not a dispatch bug (the C++ `spectral_grid()` isn't virtual, so C++ never sees the OSS grid:
   bug 22). Renaming would change what `fm.spectral_grid()` means for its callers (the class's own `radiance`,
   the tests; none found in refractor-muses' source); left for DR33 and DR12.
3. ruff F821/F811 found, outside this batch (no row yet): `config/muses_simulation.py:227` `atmosphere_column`
   undefined (a `NameError` on that path); `muses_osp.py:456` `cbase_dir` undefined in an error message (the
   `NameError` hides the intended exception); `plot.py:41` `uncert` undefined (`show_residual=True` is a
   `NameError`); `swig_shelve.py:44,52` `buffer` (a Python 2 branch); `director/oss_forward_model.py:13` a first
   `__init__` (no arguments) that the second one replaces, dead code. Also `factory/param.py:7`: `ParamError`
   derives from `BaseException`, so `except Exception` doesn't catch it (by design or not?).

**Full python run** (Debug, `ninja python_test`, serial, after the last fix): 2476 passed, 10 skipped, 156 xfailed, none failed (the baseline 2442 passed, plus the 32 cases of the strict xfails fixed here and the new tests). ruff on the changed files: no new finding. A first try with `pytest -n 11` ran the machine out of memory (11 workers of 2 to 3.5 GB resident each, 51 GB of swap, workers in I/O wait for 15 minutes) and was killed; run alone, the batch's new and changed tests stay under 230 MB, and the largest file, `factory_creator_test.py`, peaks at 3.6 GB because it builds the eight example configurations, as before this batch. So `-n 11` on this 31 GB machine is at the edge whatever the batch; the serial run kept swap flat.

## 2026-12-10: F0 step 9, batch 2 (serialization)

A sub-agent (opus) on build `build-debug` (`pixi-env-debug`). Bug rows 60 to 64, 77, 81, 82, 93 to 95, 177, 178 and the
plan's serialization rows of step 9's table (new rows 182, 183, 185 to 188; 184 and 189 are open rows found on the
way). One commit each (`fc7336ac` to `e42ec579`; the Blitz row and bug 177 share one, as the plan's Blitz row ties
them), each row updated in its commit. Every test failed first, against the unfixed install or a test build without
the fix; how is in each row. Port sources: geocal's Phase 0 step 9 commits (`84414fa0e`, `6ad2566d5`/`fbfdf5bca`,
`9132d908a`, `a89754093`, `4dcd20a60`, `8980d3dc5`), which apply almost unchanged to framework's `swig_rules` (step
10 made them the same `277b657` code), and the skeleton's `277b657` (S5) and `b3b9802` (P2).

- **182** jsonpickle `keys=True` (`fc7336ac`). jsonpickle here does warn (`DeprecationWarning`, default changes in
  5.0.0). The golden `pressure_sigma.json` is unchanged; a shelf in the old form still reads.
- **178** the rational header's guard (`ccc4b23a`); **183** `serialize_shared_ptr.h` `#pragma once` (`6c275ea8`).
  Sibling scan of every header: three test fixtures without a guard, fixed and tested the same way; no other
  mismatched guard.
- **93** archive writes (`5c96e422`): T2 (`CheckedSink`, `close()` after the archive) and R3.3's open check. Before:
  the opens "succeeded", small archives on `/dev/full` "succeeded", large `.gz` ones hung until the test's 300 s
  timeout. Tests: the FT7 strict xfails, 8 `/dev/full` cases in subprocesses, two C++ cases.
- **60** `Time.__reduce__` reads `pgs_time` (`e7119844`). **61** `FdForwardModel` serialize (`24220045`). **62**
  `SolarDopplerShiftDistanceVelocity` serialize and `%pickle_serialization` (`7bbb6d50`); the sibling scan found
  about twenty more classes with no serialization under a serialized interface: **bug 184**, open.
- **63** (`220700a2`): the row's claim was wrong, `TemperatureImpBaseCache` *is* a `GenericObject`; its
  `serialize()` names `CalculationCache` as the base, which has no `serialize()` of its own, so no cast to
  `GenericObject` was registered. Sibling `PressureImpBaseCache` (not exported to Python, bug 58: C++ test).
- **64** (`0ca0f534`): `FmNLLSProblem`'s `.i` declared no base; it now derives from `NLLSProblem` in Python
  (`%feature("notabstract")`). API change, release notes.
- **77** (`daf226fb`), **82** (`18bb68c3`): the entries lose their `known_round_trip_bug`, so they get golden files:
  three **new** golden files (`class/Return1Point_double_double`, `LinearInterpolate2Point_double_double`,
  `StokesCoefficientFraction`), written with `REFRACTOR_GOLDEN_FILTER`; no existing golden file changed. **81**
  (`80aeec92`) `split_member`; the two entries now have a value check.
- **185** nested writes, F1.1 (`4c151a5a`): reproduced from Python first (a `GenericStateImpBase` subclass holding
  a `PressureSigma`, written before a state vector and its observer: the observer link was lost in bin, xml and
  string), then in C++ with a test-only nested writer; the two-thread test (no mutex now) passes.
- **94** read errors (`fc030a0c`) and **95** shelve names (`6e509f39`): as the skeleton's R3.3 messages; a
  `pathlib.Path` is now a shelve name. Release notes for both.
- **186** S5 (`696c96a5`): latent in framework's classes, test-only classes in `observer_test.cc`. **188** R1.2
  (`5ad6cf49`): the trial build found only `ChapmanBoaRT` (caches now `unique_ptr`, registered one by one) and the
  SWIG setters of the two `cache` members (`%immutable`). No class needed a copy constructor of its own.
- **187 and 177** Blitz (`25007226`): the skeleton's sample with `FP_` names and `fp_blitz_serialize_types.h`; all
  golden archives byte for byte the same. The nonzero-base throw was **not** taken (question 1).
- **189** (`e42ec579`): the `ChapmanBoaRT` expected failure is not the copies or the double registration (both
  fixed, it is unchanged) but null entries of unserialized caches plus re-registration in `load()`; open.

**Results** (Debug, `check_all --no-style`): build ok, `unit_test` ok (golden archives ok), python 2508 passed and
150 skipped or xfailed (batch 1's 2476 passed and 166 skipped or xfailed: the 16 strict xfails fixed here now pass,
and 16 new cases). Warnings (`check_all --clean --no-python`, 897 files): 0 new, one in the baseline gone; `unit_test` ok again. ruff on the changed Python: no finding new against the
batch's start. Not done: the clang build the plan suggests after taking the Blitz file.

**Questions for the maintainer:**
1. **Nonzero-base Blitz arrays.** The skeleton (and geocal) throw when saving one, since the base isn't in the
   archive. framework's golden `member/blitz_double_1d_base_3` is written today (base lost), so the throw would
   change behavior and that golden entry; kept as today. Take the throw (and drop the entry)?
2. **Bug 184**: which of the ~20 classes with no serialization under a serialized interface should be serializable
   (`ApplyInstrumentUnits`, `SpectrallyResolvedNoise`, `Level1bAverage`, `Level1bScaleRadiance`, `IlsFastApply`,
   `AerosolPropertyRhHdf`, `ChisqConvergence`, `RadiantDriver`, ... the NLLS test problems, the OSS classes)?
3. **Bug 189**: serialize `ChapmanBoaRT`'s caches (its archive format changes), drop null entries when an
   Observable is written (every archive with an unserialized observer changes), or accept?
4. Bug 95 now accepts a `pathlib.Path` as a shelve name (it reached SWIG and failed before); keep?

## 2026-12-10: F0 step 9, batch 3 (observers and state)

A sub-agent (opus) on build `build-debug` (`pixi-env-debug`). Bug rows 59, 111, 112, 113, 117, 119 to 123; 165 and 166
left (below). Every test failed first against the unfixed library (the converted expected failures with their marker
taken off, run on a test build before the fix; the Python ones against the unfixed install); how is in each row. Seven
commits, `06866f14` to `39641f66`: 111 and 123 share one (123's row said "with bug 111"; both are `add_observer_do`/
`notify_update_do` in `observer.h`), 117 and 122 share one with 122's siblings (122's row said "with 117"). Neither
geocal nor the skeleton had fixed 123 (the skeleton's `add_observer_do` still pushes before `notify_add`); 111 is the
skeleton's `277b657` copy.

- **111** (`06866f14`): `notify_update_do` walks copies of `olist` and `colist`. Sibling: `StateVector::state_vector_name()`
  had the same loop. Tests: the Python subprocess test (failed first SIGSEGV), two C++ cases (memory access violation).
  A side effect of the copy, as in the skeleton: an observer removed by another one during the same notification still
  gets that notification.
- **123** (`06866f14`): both `add_observer_do` overloads take a refused observer out again and rethrow; every
  `add_observer` override goes through them. Failed first: x(0) 7 for 1; three refused observers notified.
- **112** (`c8bf1e6d`): the cause is `uncert_weighted_jac_inner_product()`, built from K while its own documentation
  says the inner product of `uncert_weighted_jacobian()` (K - K_meas); fixed there, so `averaging_kernel()` follows.
  Known value from numpy and the identity I - S_post Sa⁻¹. Behavior change for a state-dependent measurement (release
  notes); no other caller in framework or refractor-muses' source (its averaging kernel is its own Python).
- **59** (`6c0df53d`): `assert_parameter_set()` in each of the eight `MaxAPosteriori` functions that use X. Failed
  first: abort -6 (Blitz assertions) in the subprocess test, SIGABRT in C++. The smoke table `CRASH_ATTRIBUTE` is now
  `UPDATE_FIRST_ATTRIBUTE` (still kept out of the attribute walk: after an update they run the forward model).
- **113** (`dc132dbf`): `measurement_eval` fills Se from the observations when the measurement is set without it
  (`ModelMeasureStandard::measurement_error_cov_eval()`). No signature changes, nothing for refractor-muses to change;
  its `cost_function.py` TODO about Se now describes a gap that is closed (question 2).
- **117, 122** (`7a96a266`): `mapped_state()` in `CloudFractionFromState` (and the setter through `retrieval_state`) and
  `FluorescenceEffect`. The sibling search (an opus sub-agent, the three calculation claims checked by the lead in the
  code) found `GroundCoxmunk::windspeed()` (the RT's surface parameter, so a wrong radiance with a log mapping),
  `RamanSiorisEffect`'s scale factor and `Cloud3dEffect::offset()/slope()`: fixed, each with a log-mapping test (the
  Raman one against the linear effect and its Jacobian times the scale factor). New open rows: **190** (ten more
  `clone()`s that map twice or drop the mapping; with bug 21, deleted at F1 step 2b), **191** (`DispersionPolynomial`:
  a constructor ignores its mapping, and the output accessors use the retrieval view, wrong with the Lua `AtIndexes`
  mapping), **192** (`GroundPiecewise`'s loop by retrieval size). The sub-agent also flagged
  `AerosolExtinctionImpBase::aerosol_parameter()` (returns the retrieval view, as does its uncertainty; its doc is
  ambiguous): left, question 3. Linear-mapping results are unchanged.
- **119** (`c7032668`): a new array for the scaled uncertainty. **121** (`39641f66`): `initial_sv` is a copy; no other
  library code keeps `state()` across an update. **120** (`2987f94b`): `add_aerosol` throws once `aerosol()` has been
  made (the Lua caller adds first); release notes.
- **Left:** 165 (its status: with FD1) and 166 (its status: a question for the maintainer). Not touched.
- Backport: every fixed row is `candidate`, the same code is on `maintain_1.12`.

**Results** (Debug, `check_all --no-style -j 11 debug`): build ok, `unit_test` ok (golden archives ok), python 2508
passed and 150 skipped or xfailed, the same as batch 2 (the converted tests were C++ expected failures or Python tests
that asserted a crash, so the counts don't move). No expected-value file or golden archive changed. Warnings: 0 new,
but `check_all` saw only the 24 files compiled in its incremental run; the full rebuild before it (`observer.h`
changed) gave no warning on a line this batch wrote (the four in its files, `spectrally_resolved_noise.cc`'s sign
compares and `observer.h`'s hidden `cache_valid_flag`, are older). ruff on the changed Python: no new finding.

**Questions for the maintainer:**
1. **Bug 166** (`Skip_jacobian` passed only to the RT; JPL #83) and **bug 165** (Jacobian widths, with FD1): left as
   their rows say.
2. **Bug 113**: refractor-muses' `CostFunction.get_state` docstring (`cost_function.py:161-170`) has a TODO describing
   the Se gap, which is now closed in framework without a change there. Remove the TODO in refractor-muses (not
   touched here)?
3. `AerosolExtinctionImpBase::aerosol_parameter()` returns the retrieval view (its uncertainty too, from the retrieval
   covariance); its doc says "the coefficients used to generate the aerosol extinction". For the log subclass that is
   log(AOD). Intended (the state vector's view, documented so) or the same bug as 117 (left as it is)?
4. **Bug 191** (`DispersionPolynomial`): should `dispersion_offset()`/`spacing()` and their uncertainties report the full
   polynomial (mapped values, and a covariance mapped through the Jacobian), as the output expects?
5. **Bug 120**: `add_aerosol` after `aerosol()` now throws. The alternative, dropping the kept `AerosolOptical` so the
   next `aerosol()` builds a new one, would leave holders of the old one (the atmosphere) behind silently; throwing
   was chosen. Agree?

## 2026-12-10: F0 step 9, batch 4a (RT and Jacobians)

A sub-agent (opus) on build `build-debug` (`pixi-env-debug`, the full ABSCO tables). Bug rows 10, 11, 12, 24, 31,
39, 83, 85, 86, 114, 115, 118, 125, 169 fixed; 157 understood and left for the maintainer to accept; 27 left for FD4.
Every fix's test failed first against the unfixed library (the C++ tests built with the fixes held back as
patches; the Python ones were strict xfails); how is in each row. Twelve commits, `a1aa9e44` to `a4992447`
(10 to 12 share one: one cause, four expected files). New row: **193**.

- **24** (`a1aa9e44`): `solar_pts` numbers its points from 1, so it is given the point one grid step below the
  first wavenumber. The expected file kept (step 8a); `absorption_real_path` at 1e-10, no longer an expected failure
  (failed first: 9.9e-4).
- **125** (`10c8f530`): the coxmunk loop starts at 0 (126 checks, all pass); both `jac_first_order` cases reset the
  state before each mode (sibling: the Lambertian one).
- **10, 11, 12** (`58e24942`): step 8a's cause confirmed (the failures reproduced in Debug with the bug list's
  numbers); the four expected files regenerated with HEAD's code, written back in the files' old layout (Blitz's
  print format has changed since, which would have rewritten every line). Sizes: `lsi_expected` 1.0e-5 relative,
  `lsi_rt/stokes` 9.4e-6, `connor_cost_function/all_pixels` residual 8.8e-5 and Jacobian 4.1e-6 of the largest
  element (Se unchanged), `standard_forward_model/radiance_and_jacobian` radiance 2.2e-5, Jacobian 4.4e-5. After all
  of this batch's fixes the long cases pass (`lsi_rt/err_est`, `stokes`, `stokes_and_jacobian`,
  `connor_cost_function/all_pixels`, `serialization`, `standard_forward_model/radiance`, `radiance_and_jacobian`,
  `serialization`): none of the fixes moved them. `maintain_1.12` has the same limit and the same files (backport
  candidate). There is no `lsi_all_stokes` case (the brief's name).
- **83** (`374ac345`): `nummom + 1 > rows`. Failed first: Blitz SIGABRT at nummom 3 of 3 rows.
- **39** (`a4aa11a9`): `check_cache_sensor` called by both getters and `fill_cache`. Sibling: `AtmosphereLegacy`'s
  column optical depth with a cache set. Failed first: sensor 0's values for sensor 1 (3.1e-9, column 4.7e-8
  relative).
- **85** (`fa891686`): the interpolation's pressures carry their derivatives (`TemperatureLevel`;
  `TemperatureOffset` through a protected virtual `pressure_profile_ad()`, overridden by `TemperatureLevelOffset`;
  `TemperatureMet` keeps fixed levels). Against finite differences; failed first with the 12 errors.
- **86** (`6cae650c`): `num / pf_in`, as ruled (no view from James McDuffie recorded). Against finite differences;
  failed first with the 11 errors. JPL issue #130 can be closed (not done: no push from here). The sibling search
  found **193**: for nstokes 4 the b2 element goes into both greek slots with the same sign, where VLIDORT's own
  F-matrix supplement documents -b2 in GREEKMAT 12; read only, convention not checked.
- **114** (`4825a305`): five Fortran writes under `nstokes > 1`. The `l_rad_driver` tests now run every surface with
  nstokes 1; failed first with the Fortran bounds error at `l_surface.F90:611`.
- **115** (`12acc0c9`): `logical(c_bool)`; and the hard-coded 5 aggregates (the same row): the albedo and black
  body means read from their own columns. Failed first: guard bytes overwritten; with 3 aggregates a bounds error.
- **118** (`d3c91a24`): the cache test the right way round in the four functions; `read_float_2b` uses the float
  bounds. Failed first: Blitz SIGABRT at a block end. The float forms are tested with floating point traps off
  (HDF5's double to float conversion of the double test tables raises them); `full_wn_range`'s last point, left
  out for this bug, passed before the fix too.
- **169** (`9cc137d7`): `double dom_wn`. Failed first with 2.3e-4 (value) and 0.023 (Jacobian) with an albedo slope.
  The snapshot `pca_rt/full_calculation_and_accessors/stokes_and_jacobian_jacobian` recorded the bug: only its
  column 36 (the A band albedo slope) moved, by up to 0.0225 of 6.65, at the 11 non-integer wavenumbers.
- **31** (`a4992447`): Raman works on a reference to the spectrum's data; Doppler assigns a new `SpectralDomain`.
  The first version of the Doppler fix passed the empty sample index to the constructor that requires one of the
  data's size, and `check_all` caught it (six C++ suites, four Python tests and four errors: "Data and Sindex must
  be the same size"); corrected before the commit. Siblings looked for: the other `resize_number_variable` callers
  in spectrum effects (`FluorescenceEffect` already holds a reference; the others resize their own arrays).
- **157** (no commit of code; probe `script/bug_hunt/surface_pressure_fd_probe.py`): not the step (forward and
  central differences agree from 1 Pa to 0.01 Pa and the difference stays: 4.8e-4, 7.7e-4, 1.0e-4 in the three
  bands). `AbsorberAbsco::tau_gas_der` differentiates the exact layer integral (Leibniz at the layer edges), the
  finite difference Simpson's rule on sublayer points that move with the surface pressure; more sublayers shrink
  the difference (160: 1.2e-4, 2.4e-4, 1.5e-5), slowly, as kinks of the tables' pressure interpolation inside
  sublayers would. A property of the discretization, not a coding error. Row left open for the maintainer to accept.
- **27** left for FD4 (row updated): needs every RT's source switches and two decisions (below).

**Forward model numbers expected to move** (for the numerical baseline): none of the normal configurations' radiances
or Jacobians should move. The long cases, which run the Lambertian configuration's full forward model with its
Jacobian, are unchanged by every fix (they pass at their tolerances after it). Possible movers: 85 (only with a
`TemperatureLevel`/`TemperatureLevelOffset` and the pressure levels in the state; the fixture uses `TemperatureMet`),
86 (`VlidortRt` aerosol Jacobian, Q/U by up to 100x, I 0.6 to 2%; no baseline configuration uses `VlidortRt`, to my
knowledge), 169 (`PCARt` albedo-slope Jacobian up to 0.3%), 39 (only configurations whose bands share wavenumbers),
31 (a Jacobian that was missing, not a changed one), 114 and 118 (results that read past arrays). 24 changes
`SolarAbsorptionGfitFile` (up to 1e-3), which no configuration uses.

**Results** (Debug, `check_all --no-style -j 10 debug`): build ok, `unit_test` ok (golden archives ok), python
2512 passed and 146 skipped or xfailed (batch 3: 2508 and 150; the four strict xfails of bugs 31 and 39 now pass).
C++ expected failures 41 to 18 (bugs 85 and 86). Warnings: `check_all`'s run was incremental (nothing to compile);
the builds before it gave no warning on a line this batch wrote. ruff on the changed Python: nothing new (the three
test files have the same findings as before; the new probe none). Expected-value files changed: the four of bugs 10
to 12 and the PCA snapshot of bug 169, nothing else.

**Questions for the maintainer:**
1. **Bug 157**: accept the 5e-4 surface pressure mismatch as understood (the derivative of the exact integral, not of
   the quadrature)? If the Jacobian should be the derivative of what is computed, the edge terms would need the
   Simpson weights' dependence on the edges; a design choice, not done.
2. **Bug 27** (for FD4): (a) the mixed solar and thermal result, refuse or document? (b) `ChapmanBoaRT` labelled as a
   transmittance (dimensionless) is refused by `SolarModel::apply_solar_model`, which accepts only sr^-1: let the
   solar model take a transmittance too, or keep sr^-1 for Chapman and document it?
3. **Bug 193**: the b2 sign for nstokes 4, for James McDuffie with item 7, or a benchmark run?
4. **Bug 86**: close JPL issue #130 (the plan says F0 step 9 closes it)?
5. Bugs 10 to 12 are backport candidates only as test data: `maintain_1.12` has the same SSA limit and the same
   four expected files, so its long cases presumably fail the same way (not run there).

## 2026-12-10: F0 step 9, batch 4b (input checks)

A sub-agent (opus) on build `build-debug` (`pixi-env-debug`, the full ABSCO tables). Bug rows 7, 8, 9, 98, 99, 100,
101, 102, 103, 161, 162, 163, 164 fixed, one commit each (`e9111604` to `c98c76a6`); 97 left for the maintainer.
Every fix's test failed first: the C++ tests were built and run before the fixes were applied, the Python ones
against the installed unfixed library (crashes run in-process, so the failure was pytest's abort); how is in each
row. Two exceptions: bug 9 (a test bug only UBSan sees; no sanitizer build was used) and `absorber_absco/
spectrometer_index_out_of_range` (C++, added after bug 100's fix for the `_nder` form, which Python doesn't bind).
No new rows. A follow-up commit (`6866a4a0`) for bug 102, found by `check_all`: an FT7 test pinned a NaN
`update_state` going through without an error; it now raises (question 3).

- **7** (`e9111604`): the GSL minimizer and step vector held by `unique_ptr`s; the last line called
  `gsl_multimin_fminimizer_name` where `_free` was meant. Heap growth test (`mallinfo`): 225 kB over 200 solves
  before, under 2 kB after. Siblings (`NLLSSolverGSL`, `NLLSSolverGSLSM`) already free theirs.
- **8** (`b69d156d`), **9** (`5b97eca5`): test bugs. 8: valgrind showed 5 invalid writes before, 0 after; the test
  now checks all five indexes (it checked two). 9: the whole flag array set.
- **98** (`2a028ac6`): `TwostreamRtDriver` checks the number of layers. The row's "LIDORT's does" was wrong: the
  LIDORT/VLIDORT `setup_height_grid` and `FirstOrderDriver` (constructor, `notify_update`, height grid) aborted the
  same way; all check now. The subprocess crash test is gone (its case is refused at construction).
- **99** (`7ec0dda0`): `column_optical_depth` refuses an unknown gas (named) and range-checks the sensor; sibling
  `AtmosphereLegacy` (gas). Batch 4a's bug 39 fix hadn't covered it.
- **100** (`fe2f7343`): `AbsorberAbsco` range-checks the sensor in the three functions every public one goes
  through; sibling `AbsorberXSec`'s two density functions.
- **101** (`4297aa06`): `NLLSSolverLM::iterate` returns `ERROR` on a residual or Jacobian that isn't finite
  (`std::isfinite`; Eigen's `allFinite` computes x - x and traps on inf). Siblings probed with NaN and inf: the four
  GSL solvers and `CostMinimizerGSL` return; `ConnorSolverMAP` read only.
- **102** (`b2519246`): `PressureSigma` refuses a level that isn't finite (constructor or state vector); sibling
  `PressureWithCloudHandling` refuses a NaN cloud level (infinities kept: they mean all or no levels).
- **103** (`c98c76a6`): the absorbers refuse a wavenumber that isn't finite (an error rather than NaN out); sibling
  `AbsorberXSec`, which extrapolated for inf. Two FT7 tests that pinned NaN results now expect the error.
- **161** (`dc71d14f`): `IlsGrating::integrate` and `AerosolOptical::pf_mom` don't slice an absent Jacobian.
- **162** (`036a259d`): the aerosol portion and the total have their own cache sizes, set after a successful
  computation; `clear_phase_function_caches()` used by the subclasses' initializers.
- **163** (`8eeebad7`): new `range_check_inclusive` (NaN refused with `!=`, no floating point trap); taken now:
  interpolation value 1, latitude +-90, solar zenith 90 and azimuth 360 in the Doppler shift, dropf 1, the RTs'
  azimuth 360. Kept: the RTs' solar zenith < 90 (LIDORT refuses 90), viewing zenith < 90 (question 2).
- **164** (`98a7a292`): `RectDomain(lower, dt.shape() - 1)`.
- **97** left (no code): refractor-muses builds `LidortRt` with 4 streams and 2 moments (then sets Rayleigh-only)
  and `PCARt` with 4 streams and 3 moments (then turns delta-M off) (`refractor_fm_object_creator.py`), which
  LIDORT accepts with those flags; a constructor check of moments >= 2 x streams would break both. LIDORT's own
  check depends on flags set after construction. Row updated; question 1.

All of these are backport candidates (the same code on `maintain_1.12`) except the test bugs 8 and 9.
Release notes: a line each for 98 to 103, 161 to 164.

**Forward model numbers expected to move**: none. 162 changes only a stale cache hit that the RTs (which ask for the
total with fixed sizes) don't meet; 163 only takes values that were refused; the others refuse input that crashed,
hung or gave a wrong constant.

**Results** (Debug, `check_all --no-style -j 11 debug`, after the last fix): build ok, `unit_test` ok (golden
archives ok), python 2529 passed and 138 skipped or xfailed (batch 4a: 2512 and 146; the eight strict xfails of bugs
98, 101, 102 and 103 now pass, and new tests). The first `check_all` run had one failure, the FT7 state vector test
above. Warnings: none new (the incremental run compiled nothing; the builds before it gave none on a line this
batch wrote). ruff on the changed Python: nothing new (one ISC004 in bug 102's new test fixed; the import-order
findings were there before). Expected-value files and golden archives: unchanged.

**Questions for the maintainer:**
1. **Bug 97**: refractor-muses relies on constructing `LidortRt`/`PCARt` with fewer moments than twice the streams and
   then changing LIDORT's flags. Leave the check to LIDORT (with bug 96 putting its reason in the exception), or
   check at calculation time from the flags then set?
2. **Bug 163**: the RTs refuse a viewing zenith of 90 (LIDORT and VLIDORT accept [0, 90]). Left: framework code
   (first order, LRad) may divide by its cosine; allow it only after a test at 90?
3. **Bug 102's consequence**: `StateVector.update_state` with NaN now raises from inside the notification (an
   observer makes the pressure grid), after some observers have been told and before others. A finite update
   afterwards restores everything (tested). Acceptable, or should the state vector refuse a non-finite state before
   notifying anyone?
4. **Bug 103**: an error for a wavenumber that isn't finite, chosen over NaN out; the same in `AbsorberXSec`, which
   gave NaN. Agree?
5. **Bug 101**: `NLLSSolverLM` returns `ERROR` (no exception) for a non-finite residual or Jacobian, as for a problem
   error, and as the GSL solvers return. Agree, or throw?

## 2026-12-10: F0 step 9, batch 5 (bindings and small items)

The last batch: bug rows 16, 17, 18, 19, 22, 25, 32, 67, 78, 79, 80, 91, 105, 155, 167, 175, and the plan's step 9
rows "`print` overrides that don't override" (new row 195) and "`blah` seed" (new row 194). F0 step 10 had done none
of these. Each test failed first (how, in its row).

- **175** (`6022268a`): `LuaCallbackWrap` uses `inspect.getfullargspec`; the same block's 6-argument call (`oj6`),
  10-argument call (`obj9.cast_type().` then `obj10`) and two `raise "string"` fixed. `lua_callback_test.py` runs
  the `%pythoncode` block with stand-ins, so it runs without Lua; not run in the `debug-lua` build.
- **155, 194** (`74339e62`): plain `std::ostringstream` in `print_to_string`, `print_parent` (the pad destroyed
  before the string is taken) and `Exception`. The row's other two parts were already right (the copy constructor
  streams the message in, now tested; `what()` since FT9 step 4f). The `printable/print_parent` snapshots held
  "blah" (labelled): they now hold the padded text, the bug being fixed.
- **78** (`28c55690`): `Level1bInfo : Printable<Level1bInfo>`, `print` public, `ExampleLevel1bInfo` prints its
  name. The test failed first by not compiling.
- **91** (`75f9d52f`, test `5a30a02c`): `apply_raman_effect` checks the temperatures against the atmosphere's
  layers. The test aborted first.
- **79, 195** (`22c26b96`, `6d4d9b23`): `print(std::ostream&, bool) const override` in `InstrumentDoppler`,
  `FluorescenceEffect`, `RamanSiorisEffect`, `Cloud3dEffect`, `SolarModel`, `SolarAbsorptionAndContinuum`,
  `SolarReferenceSpectrum` (and their `.i` files); `raman_sioris.i` declares it too so its director doesn't hide it.
  The 6 expected failures of `serialize_all` are plain checks.
- **80** (`1486e149`): the spelling.
- **17** (`217c9367`, `943e5efa`): `ArrayAd(value, jacobian)` throws when the jacobian's first extents aren't the
  value's, unless it has no variables. `optical_properties_pca/aerosol_object_needed` built such an `ArrayAd` on
  purpose to reach `OpticalPropertiesPca`'s own check: it now checks `ArrayAd`'s refusal (the class's check is
  unreachable through `ArrayAd`, kept).
- **67** (`d8f0856e`): `object` for `np.object`.
- **16** (`51cb6e7a`): by DR27, the `%extend` `read`/`write` check each index and the count, `IndexError`. A
  negative index is refused (question 1).
- **19** (`e52abafe`): the two constructors with an uncertainty and the setter `data_ad`.
- **18, 32** (`9ea7c77c`): `copy()` of the four spectral types is a `%extend` calling `clone()`; it returns the C++
  class (no Python subclass of these exists in framework or refractor-muses). 32's `copy.copy`/`deepcopy` of
  `AutoDerivativeDouble` stays for F5 step 5a (the ruling); row 32 "partly fixed".
- **25** (`419af90c`): `__rtruediv__` in `unit.i` and `auto_derivative.i` (the two with `__rdiv__`); C++ has no
  number / `DoubleWithUnit` or `ScalarWithUnit`, so nothing to add there.
- **105** (`3f8b51ac`): the name in `%python_export`.
- **22** (`f9cb835c`): the five grid functions and `number_spectrometer` virtual (header and `.i`).
  `forward_model_spectral_grid_test.py` checks DR12's pairs. The `swig_director_test` scenario (a strict xfail)
  could not have passed: its run called `setup_grid()`, which replaces the grid with a new C++ one, and the grid had
  no parts; corrected. New `script/director_virtual_check.py`: the other leads it lists are not overrides
  (`init`, accessors, `SpectralWindow::apply`, `StandardForwardModel::notify_spectrum_update`,
  `RamanSiorisEffect::apply_raman_effect`, which refractor-muses' `MusesRaman` calls, not overrides).
- **167** left: its status gives it to FB (only 168 of that group was this step's, done earlier).

**The other `-Woverloaded-virtual` sites**, left: `ModelState::set` and its siblings (`CostFuncState`,
`ProblemState`, `NLLSProblemState`) overload on purpose; the SWIG directors of `SpectrumEffectImpBase` and
`RadiativeTransferImpBase` (`%sub_state_virtual_func` declares `print(std::ostream&)`) and of
`CacheInvalidatedObserver` (`cache_valid_flag`) are warnings in generated code that no print reaches. Removed: every note naming
`SolarModel`, `FluorescenceEffect`, `RamanSiorisEffect`, `InstrumentDoppler` or `Cloud3dEffect`, and the baseline kind
"`SpectrumEffect::print` was hidden"; the clean build's `-Woverloaded-virtual` notes now name only the `set` family.

**refractor-muses would notice**: `str()`/`print_parent()` text of the six spectrum effects and anything holding
them; `apply_raman_effect` (`MusesRaman`) now raises if `ray_info.tbar()` isn't one temperature per layer; an
`ArrayAd`, `SpectralRange` uncertainty or `data_ad` of a mismatched size now raises (read, not run: each use found
passes matching sizes); `copy()` of the spectral types returns the C++ class.

**Results** (Debug, `check_all --clean --no-style -j 11 debug`, after the last fix): build ok, warnings 0 new (4
baseline kinds gone: the `SpectrumEffect::print` one, and three from earlier steps), `unit_test` ok (golden archives
ok), python 2557 passed and 130 skipped or xfailed (batch 4b: 2529 and 138: the strict xfails of 17, 67, 105 and the
director scenario of 22 pass, and new tests). The incremental run before it failed only
`optical_properties_pca/aerosol_object_needed` (bug 17's consequence, above). ruff on the changed Python: nothing new.
Expected-value files and golden archives: unchanged, except the two `printable/print_parent` snapshots, which held
the bug. All fixes are backport candidates (the same code on `maintain_1.12`).

**Questions for the maintainer:**
1. **Bug 16**: a negative index into an `ArrayAd` from Python raises `IndexError`. Count it from the end instead, as
   Python and numpy do (slices of an `ArrayAd` already do, through numpy)?
2. **Bug 18/32**: `copy()` of the spectral types returns the C++ class, as the ruling's `clone()` gives; the old
   Python `copy()` kept a Python subclass (`self.__class__`). None exists today; acceptable?
3. **Bug 175**: fixed and tested without Lua only; rerun `lua_test.py::test_callback` in the `debug-lua` build.
4. **Bug 22**: `OSSForwardModelSpectralGrid.high_resolution_grid` now reaches any C++ code given that grid. refractor-muses'
   tropomi path uses `rf.director.OSSForwardModel`, which builds its own grid; check its results are unchanged when
   refractor-muses is next run.
5. **The director warnings left** (`SpectrumEffectImpBase`, `RadiativeTransferImpBase` and
   `CacheInvalidatedObserver` directors): make `%sub_state_virtual_func` declare the two-argument `print` for the
   classes whose base has it (as `raman_sioris.i` now does), or leave them to F5's nanobind binding?

## 2026-12-10: F0 step 9 closed, the lead's checks

- Five batches by opus sub-agents, one at a time in `build-debug`, each reviewed by the lead (library diffs read,
  refractor-muses' source searched for each API it could notice). The commit column of each fixed row now has
  its hashes (`e068b093`).
- Release `check_all` after the batches found two failures the Debug checks couldn't (`936dbcdf`): `test_all`
  didn't link (an inline `ConnorSolverMAP::print`, devirtualized at `-O3` to a virtual thunk that
  `-fvisibility-inlines-hidden` hides), and `observer_test`'s nested-write case wrote into a `test_out` it didn't
  make. Then: build ok, `unit_test` ok, 2551 passed and 136 skipped, golden unchanged. **Lesson: a batch that
  changes a header used everywhere is checked in Release too, not only Debug.**
- Numerical baseline after batch 4a (Release, full ABSCO tables): the 8 fixtures' radiances and Jacobians
  unchanged (largest relative difference 0).
- `debug-lua`: build and `unit_test` ok; python 2 failures, `lua_test.py::test_config` (bug 176) and
  `swig_smoke_test.py::test_every_class_accounted_for` (no row yet); `test_callback` passes since bug 175.
- Batch 1's full `pytest -n 11` ran frenchpeas out of memory (AGENTS.md now says so).


## 2026-12-10: F0 step 9a, the fix-now rows

The triage's (`bug_triage_2026-12.md`) fix-now rows 4, 5, 13, 96, 107, 108, 176, 191 (the constructor), 192, the
dead `OSSForwardModel.__init__` (new row 196) and the Lua build's smoke-test failure (new row 197), and its factual
cleanups. One commit per bug; each test failed first (how, in its row). The rows' commit column says "F0 step 9a";
the hashes are below.

- **4** (`57a9d692`): `solar_pts` returns a status in place of its three `stop`s; the C++ throws with the file and
  the reason, and refuses fewer than 2 points. The test runs each bad line list in a child process (`fork`): before
  the fix the child exited 0 after the Fortran's message, or on a Fortran runtime error, or a Blitz assertion. The
  disabled `basic` case deleted (`absorption_real_path` has the real file). Left: a malformed record inside a
  well-sized file still ends in a Fortran runtime error (`posnall`, the main `read`).
- **5** (`73dc66a9`): a test bug, twice: the timing case's spectrum had a W-based unit while the configuration
  retrieves in `ph / s / m^2 / micron sr^-1`, and a fixed Jacobian width of 114. Runs in about 50 s (Debug).
- **13** (`015a3487`): the case sets its own variables. It could not fail under `test_all` as run today (the
  global fixture sets `abs_top_srcdir`); shown failing by unsetting it in the process.
- **96** (`483f07b4`): the six `run()` of the LIDORT and VLIDORT masters put the status into the exception (no
  more stderr). **A hand edit of generated files**, recorded in plan §6.6's table: F1 step 2a carries it into
  `templates/lidort_masters.h` and `templates/vlidort_masters.h`. Tested for all six masters. 2stream already did
  this. Found beside it: the BRDF supplement masters never read their status (new row 203, open).
- **107** (`66127b7a`): `absorber_vmr_imp_base.i` declares `vmr_grid`; the scenario's strict xfail gone, a test
  overrides `vmr_grid`. Sibling scan (every director class against the virtuals of its header chain, a script
  run once, not committed): leads of the same kind in `TemperatureImpBase`, `PressureImpBase`, `Absco`,
  `Observation`, `StandardForwardModel`, `RadiativeTransferImpBase`, `Level1bSampleCoefficient` (row 107 lists
  the names); not run (question 2).
- **108** (`56897e35`): the `double` constructor gone from `ils_grating.i`; a number is a `TypeError`.
  refractor-muses' one call passes a `DoubleWithUnit`.
- **176** (`7ea58c56`): a stale expected value since `7bad7fc5` (2017): the test Lua configuration's surface
  pressure is the example met file's, 102911.609375; 96716.6249 was the old OCO-2 test configuration's.
- **197** (`14211ad0`): the Lua (and OSS) classes are "not built" only when they aren't; otherwise
  `NOT_SMOKE_TESTED`. `lua_test.py` and `swig_smoke_test.py` pass in `debug-lua` (1257 passed, 2 xfailed, with
  `lua_callback_test.py`; `test_callback`, bug 175, passes).
- **191** (`2f88b61e`): the `Unit` constructor passes its mapping; `print` ends with the mapped array's last
  element. No other constructor drops its mapping. The accessors stay question 11 of the triage.
- **192** (`7a996827`): `GroundPiecewise` loops over the mapped values and refuses a mapping of the wrong size;
  tested for both piecewise classes. No other ground class pairs by the retrieval size.
- **196** (`3711a1fa`): the dead `__init__` deleted; an `ast` test that each class defines a method once.
- **198, 199** (`adebaea3`, `1a98d3a4`): batch 1's ruff findings that were one-line: `cbase_dir` (and the
  climatology message's missing species), `uncert`. The files still go at F1 step 2b (DR7, DR8).
- **Cleanups** (`67383145`, `f3c02cbb`): row 35 closed (FT4, `6f24c7fa`); the owners of 66, 84 (F1 step 2a),
  104 (F5 step 8), 166 (FD4); new rows 200 (`muses_simulation.py`'s `atmosphere_column`: also a wrong argument
  count, not one line; DR8 deletes it), 201 (`swig_shelve.py`'s `buffer`, dead; F5 step 8), 202 (`ParamError`,
  question), 203 (BRDF status); the comments of `derivative_all/l_rad_rt` (the ruling, JPL #131) and
  `temperature_level/pressure_changed_alone` (FD3); `nonuniform_lsi_rt`'s skip reason says it fails when run
  (bug 124; the expected skips files follow); `downstream_contract_test`'s xfail names DR33 and F5 step 5a;
  `xfail_strict = true` in `pytest.ini` (no xfail passed in the full runs below).
- Not done, as asked: the triage's "accept" and "delete" outcomes; row 87's and 156's status ("accepted") is the
  maintainer's to set.

**Expected-value files and golden archives:** unchanged. The one expected value changed is `lua_test.py`'s, which
recorded the bug (176).

**refractor-muses would notice:** a LIDORT/VLIDORT failure's message is longer and nothing goes to stderr;
`IlsGrating(grid, fn, number)` is a `TypeError` (its call passes a `DoubleWithUnit`); its `AbsorberVmrImpBase`
subclasses can now be reached through `vmr_grid`.

**Results:** `check_all --no-style -j 11 debug` (incremental): build, install, warnings (0 new), `unit_test` (golden ok) ok; python 2572 passed, 125 skipped or xfailed (before: 2557 and 130). `check_all --no-style -j 11 release`: all ok, 2566 passed, 131 skipped or xfailed (before: 2551 and 136). `test_build.sh debug-lua`: build, `unit_test`, python ok: 2576 passed, 6 skipped, 115 xfailed, no failure (before: `test_config`, bug 176, and `test_every_class_accounted_for`, 197). `fluorescence_effect/timing` with `L2_FP_TIMING_CHECK` passes (Debug). No xfail passed under `xfail_strict`. ruff on the changed Python: nothing new (three findings of the new tests fixed in the last commit).

**Questions for the maintainer:**
1. **Bug 191's accessors** (the triage's question 11): `dispersion_offset()`/`dispersion_spacing()` and their
   uncertainties give the retrieval view; the same kind of indexing in `GroundLambertian::albedo_covariance` and
   `GroundEmissivityPolynomial`'s covariance (mapped offsets into the retrieval covariance). Report the full
   polynomial (mapped values, covariance mapped through the Jacobian)?
2. **Bug 107's siblings**: the director classes whose `.i` doesn't declare a computed virtual of their interface
   (row 107 lists them). Probe and fix them now, or leave them to F5 step 4's trampolines?
3. **Bug 203**: the BRDF supplement masters' status is never read. Check it in the template at F1 step 2a, or in
   the drivers now (and is there an input framework gives that makes them fail)?
4. **Bug 202** (`ParamError` derives from `BaseException`, the triage's question 3): intended, or `Exception`?
5. **Bug 96's message** streams the whole status print (blank entries left out): about 15 lines plus the
   backtrace. Shorter (the messages only), or as it is?

## 2026-12-10: F0 step 2a, the OSS build variant

A sub-agent session (opus), the lead's brief; commits `c6b1d18c`, `a2997ed5`, `42fe84e6` and the record.

**The build.** `FindOSS.cmake` needs only `liboss` and `oss_ir_module.mod`; `libfoss`, `libcoss` (older OSS
distributions) and `libgfortran` are added when found, and line 38's missing `$` is fixed. The OSS classes are
looked for only with the new option `REFRACTOR_OSS` (OFF): `thirdparty/CMakeLists.txt` did call
`find_package(OSS)` in every build (the 2026-12-08 note said nothing did; it was there, but could never succeed),
and with the libraries optional it would have found `liboss.so` in the supplement's `muses-env` and started
building the OSS code there. `OSS_DATA_DIR` (a cache path) goes to `global_fixture_default.cc`, `ctest_wrap.sh` and
`setup_fp_env.sh`. `string_vector_to_char_test.cc` was already built and run in every build (FT9 step 4a,
`11a7a826`), so nothing was left to do for it here.

**The environment.** `muses-oss` 1.05 **build 3** (`hef52022_3`, 2026-12-09, in the supplement's channel) has no
python dependency (the recipe dropped `python` and `mpi4py`); its `liboss.so` is byte-identical to build 2's in
`muses-env` (same md5). `env/oss` is `env/linux`'s manifest plus `muses-oss = ">=1.05"`, its lock made from
`linux/`'s by `pixi install` (not frozen): `pixi list` against `pixi-env-debug` (which matches `linux/pixi.lock`)
shows two packages added, `muses-oss 1.05 hef52022_3` and `netcdf-fortran 4.6.4 nompi_h52816da_102`, and none
changed; the lock's diff is 36 added lines. `make -C env configure VARIANT=oss` gives `build-debug-oss` with
`-DREFRACTOR_OSS=ON -DOSS_DIR=$CONDA_PREFIX -DOSS_DATA_DIR=... -DREFRACTOR_TEST_VARIANT=oss`
(`OSS_DATA_DIR` defaults to `../refractor_test_data/OSP/OSS_FM`); `ci_local.sh` runs `oss` in its default set
(a question below); `test_suites.py` knows the variant; `test/unit/expected_skips/oss.txt` is `default.txt`'s.
The old OSS code compiled without change (gcc 16, C++23); one `-Wreorder` in `oss_interface.h` was fixed.

**The tests.** The reference is refractor-muses' own code: `script/make_oss_reference.py` runs in `muses-env` with
`../refractor-muses/python` first on the path and calls `MusesOssHandle.oss_init`, `oss_channel_select` and
`oss_forward_model` on a plain mid-latitude atmosphere (50 levels, six gases, Jacobians for H2O and O3, a
42-point emissivity grid, a four-point cloud) with the AIRS files of `refractor_test_data/OSP/OSS_FM`
(`AIRS/2017-07`, 215 MB lut, the smallest of the three instruments). It writes the input
(`test/unit/data/in/oss/oss_airs_input.h5`, 13 kB) and the reference
(`test/unit/data/expected/oss_interface/oss_airs_reference.h5`, 254 kB): every OSS channel's wavenumber (2378),
and for two "sensors" (every 20th channel, 119 each, the second offset by 10) all eight outputs, plus a clear-sky
case with the cloud input `OssForwardModel` passes. Two runs give identical files. The TES cases and their two
expected files (72 MB, input on no machine here) are deleted.
* `oss_interface` (C++, `OssMasters`): `matches_refractor_muses` (both sensors, all eight arrays, tolerance 1e-6
  of each array's largest value), `surface_grid_size`, `gas_name_padding`, `reinitialize`, `input_sizes_checked`.
* `oss_forward_model` (C++): `radiance`, `OssForwardModel` from framework objects (top first, as framework's
  configurations hold them) with retrieval flags for three temperature levels, the skin temperature, every H2O
  level, two O3 levels, one emissivity and one reflectivity point; the outputs against the clear-sky reference
  and each Jacobian column against the reference's column at the matching level.
* python (DR7): `test_oss_forward_model_creator_builds` builds the creator's object, sends it the retrieval
  components and compares the radiance (every 20th channel) and Jacobian columns with the reference; skipped
  without `rf.OssMasters` and the OSS files (one more skip in every other build).

**The three checks of the step.**
1. `xk_em`/`xk_rf`: a bug, **205**. `cppwrapper.mod` (gfortran's module file, readable with `zcat`) declares
   `c_xkem(n_sfgrd, n_channel)`, `n_sfgrd` being the forward call's surface grid; framework allocated
   `(num_chan, num_surf_points)` from the initialization. The test failed first (52 columns where 42 were
   written).
2. One `cppinitwrapper` call: a bug, **204**. Reproduced with refractor-muses itself first
   (`--single-init`): one initialization against two differs by 1.2e-5 in the radiance (relative to the largest
   value), 2e-4 in the temperature Jacobian, 1.6e-3 and 1.4e-2 in the cloud Jacobians. The C++ case failed first
   on seven of the eight arrays; with two initializations the first time in a process (as refractor-muses) every
   array matches.
3. Gas name padding: **not a bug**. framework pads to the longest name (3 here), refractor-muses to 6 (liboss's
   `lenMol`); liboss trims the names, and the outputs with either padding are the same (`gas_name_padding`).
   A name longer than 6 would be cut by refractor-muses and not by framework; no OSS name is longer.

**Found on the way** (each test failed first; the VMR one by putting the old order and level index back in a
build that had the other fixes: 63 failed checks, a radiance 1e16 off): **206** `OssForwardModel` passed the VMR
upside down and took the Jacobian columns at OSS's level index; **207** the creator's `bisect` put each retrieved
level one too high; **208** the creator gave a retrieved ground the index 1 for every point (bug 50's test had it
as the expected value, now `range(n)`); **209** with channel domains `spectral_domain` gave every channel and
`radiance` threw; **210** the constructor's non-const vector made the creator unable to build anything. Open:
**211** the gas Jacobian columns are derivatives with respect to log VMR whatever the absorber's state is (owner:
the maintainer, with the question whether `OssForwardModel` is to be used in a retrieval). Every row is a
backport candidate: the code is the same on `maintain_1.12`.

**Results.**
* `check_all.sh --clean --update-baseline --no-style -j 11 debug-oss` (16:54 to 17:21, 27 minutes): build 966 s,
  install 28 s, warnings baseline written (`script/check_all_baseline/debug-oss_warnings.txt`, 97 kinds, 500
  places, 906 files compiled), C++ 288 of 288 ctest tests (286 suites, the two OSS suites among them; 40 skipped
  cases as expected) in 203 s, python 447 s, golden ok. That configure had no `ABSCO_DIR` (`env -i` drops the
  shell's `MUSES_ABSCO_DIR`, and there is no `env/Makefile.local` here), so seven python tests of `AbscoCoeff`
  skipped; configured again with `ABSCO_DIR=/data2/smythdata/Absco`, `script/test_build.sh debug-oss`: C++ 288 of
  288 (38 expected skips), python **2573 passed, 10 skipped, 115 xfailed** (the Debug baseline's 2572 and 125,
  plus the creator test).
* The default build, `check_all.sh --clean --no-style -j 11 debug` (the top CMake files changed; 17:33 to 18:01,
  27 minutes): build 972 s, install 29 s, warnings ok (462 findings, **0 new**; 4 baseline places not seen, none in
  a file of this step: `spectrum_effect.h` `-Woverloaded-virtual`, two `pca_eigensolvers.f90` `-Wc-binding-type`,
  `swig_to_python.h` `-Wsign-compare`), C++ 286 of 286 ctest tests (284 suites, 38 expected skips) in 182 s, python
  **2572 passed, 126 skipped/xfailed** (the baseline's 125 plus `test_oss_forward_model_creator_builds`, skipped
  without OSS) in 456 s, golden ok.

**Questions for the maintainer.**
1. `oss` is in `ci_local.sh`'s default set (a full Debug build and test run, about 27 minutes), as `lua` is. Or
   by hand, as `clang16`?
2. The TES expected files (`radiance_and_jacobian`, `multi_sensor_radiance_and_jacobian`, 72 MB) are deleted with
   the cases they belonged to; their input was on no machine here. Keep them (in `Heritage`?) instead?
3. Bug 211: convert the gas Jacobian (chain rule through the absorber's VMR Jacobian), or is `OssForwardModel` not
   meant for retrievals (refractor-muses uses its own `MusesRadiativeTransferOss`)?
4. `GlobalFixture::oss_run_dir()` and the `ossdir` variable (`OSS_DIR`) were for the TES `tape5_nc4.nc`; nothing
   reads them now. Delete at F1 step 2b?
5. The reference comes from refractor-muses' source at the time of writing; when refractor-muses' OSS handling
   changes, rerun `script/make_oss_reference.py` (in `muses-env`) and compare. Is a check against a newer
   refractor-muses wanted somewhere (FR?), or is the committed reference enough?

## 2026-12-10: F0 ends, the sanitizer run's findings

**The run** (`script/ci_local.sh -j 6 asan`, `build-debug-asan` with `pixi-env-debug-asan` brought to the lock
that day, reduced ABSCO tables): python 2558 passed; C++ 279 of 286 suites passed. The seven that failed:

* **UBSan, "load of value 99, which is not a valid value for type ..."** in `pca_binning`, `linear_interpolate` and
  `cost_func`: FT9's tests cast 99 to an enum to reach the "unknown value" branch, undefined behavior for an enum
  without a fixed underlying type. The branches are reachable from Python (SWIG casts an int unchecked). **Bug 212.**
  Fix: the 16 public enums get `: int` (headers and the `.i` files that repeat them): `HdfFile::Mode`,
  `LogImp::log_level`, `Pressure::TypePreference` and `PressureGridType`, `SpectralDomain::TypePreference`,
  `IterativeSolver::status_t`, `CostFunc::message_t`, `FitStatistic::OUTCOME`, both `InterpolationType`s, both
  `BehaviorOutOfRange`s, `PCABinning::Method`, `LRadDriver::PsMode`, `LRadRtBase::BrdfType`, `SpurrBrdfType`.
  Left as they are: `GroundBrdf`/`GroundRossLi::ParamIndex` (index constants, never a parameter), `Unit`'s
  anonymous enum (a constant), a test's local enum. Sibling scan: no other test casts a number to an enum, and no
  python test passes an out-of-range int to an enum parameter. The other defensive branches got tests:
  `cost_func/cost_func_and_diff` (message), `hdf_file/unknown_mode`, `l_rad_driver/unknown_ps_mode_is_detect`
  (failed under UBSan first), `fp_logger/unknown_level` (passed before too: UBSan checks only an enum loaded from
  memory, and the level arrives in a register). `HdfFile`'s unknown mode error now names the mode. The enums with
  no such branch have no test: there is no defined behavior for a bad value to check, only the absence of
  undefined behavior. Serialization writes an enum as an int either way; the golden archive suites pass
  (Debug, Release, ASan), so the archives are unchanged.
* **LeakSanitizer** in `hdf_file` (31 bytes) and `lsi_rt` (3 bytes): `HdfFile` never freed HDF5's copy of the
  variable length strings it read. **Bug 213.** Every read path had it: `read_field<std::string, D>` whole and
  by hyperslab, and `read_attribute<std::vector<std::string> >`; `read_attribute<std::string>` goes through
  HDF5's C++ `std::string` overload, which frees. Fix: `HdfVlenStrings` (in `hdf_file.h`), a buffer that
  reclaims the strings with `H5Treclaim` in its destructor (so also when copying throws), and reads a null
  pointer (an element never written) as an empty string. The sibling, **bug 214**: the vector attribute read put a
  *fixed length* string attribute into an array of `char*` (a heap overflow under ASan, a crash in Debug); it is now
  read into a character buffer. Tests: `hdf_file/variable_length_strings_freed` measures the heap with
  `mallinfo` around 200 reads (glibc builds without ASan; ASan's LeakSanitizer otherwise): **15.7 MB grown before
  the fix in Debug**, 14 MB of leaks reported under ASan; `fixed_length_string_vector_attribute` (crashed before);
  `variable_length_string_never_written` (added after the fix, not run against the old code; libstdc++ throws
  `logic_error` for a `std::string` from a null pointer). **Why it showed now**: LeakSanitizer is conservative;
  `hdf_file/write` alone (or with `read` and `bad_data`, the suite of 2026-12-06 and of FT8's run on 2026-12-08)
  reports nothing, while `write` followed by `write_scalars_and_int64` (FT9 step 4a, after FT8's run) reports
  the 18 bytes: stale copies of the pointers left in memory hid them before. HDF5 was 2.2.0 in all three runs
  (build 102 on 2026-12-06, 103 since). `maintain_1.12` has the same code (backport candidates).
* **Timeouts**: `first_order_rt_lambertian` (6229 s on 2026-12-06) and `golden_archive` passed ctest's one hour.
  Fix: a suite's limit is `REFRACTOR_UNIT_TEST_TIMEOUT` (top `CMakeLists.txt`), 3600 s, 14400 s with sanitizers
  (first_order_rt_lambertian runs 40 times its Debug time); the golden archive suites run with ASan's fast
  unwinder (`test/run_suite.sh.in`; the full one, for leak stacks to match `lsan.supp`, made them pass the hour).
  Debug and Release keep 3600 s and their options.
* **ci_local.sh's asan configuration** defaults to `-j 6` unless `-j` is given (11 suites used 30 of 31 GB and
  swapped); AGENTS.md's memory bullet says so. **The asan warning baseline** didn't exist: the 18:10 clean build's
  log had been overwritten by a later incremental build (`check_all_build.log` holds only the last build), so it
  was made by `ci_local.sh --clean --update-baseline asan`: `script/check_all_baseline/debug-asan_warnings.txt`,
  90 kinds, 462 places, 897 files compiled.

**Verification.** Under ASan, before the fix, the new and FT9 tests failed as described (UBSan in five, the
leak, the heap overflow). Debug (`check_all.sh --no-style -j 11 debug`): 286 C++ suites ok, python 2572 passed
126 skipped, golden ok, warnings 0 new (incremental, 639 of 898 files). Release: 286 ok, python 2566 passed 132
skipped, golden ok, 0 new warnings. **ASan, clean** (`ci_local.sh --clean --update-baseline asan`, -j 6): build
2195 s, **286 of 286 C++ suites passed** in 8975 s (`first_order_rt_lambertian` 4307 s, `golden_archive` 613 s,
`golden_archive_fixture` 491 s, `lsi_rt` 1471 s, `hdf_file` 8 s); python 2558 passed, 140 skipped (2161 s), golden ok; whole run 13391 s (3 h 43 min), all ok.

## 2026-12-10: F0 ends, rulings 4 to 8

The maintainer's rulings of 2026-12-10 on bugs 97, 124, 187 and 189 (`bug_triage_2026-12.md`, "Ruled 2026-12-10";
ruling 7, bug 184, is not in this step). Carried out 2026-12-11 (F0 step 9a) by a sub-agent in `build-debug`.

* **Bug 187's follow-up (ruling 6), done** (`2deebc4b`). Saving a Blitz array with a nonzero base throws, the
  message naming the rank and base ("lbound(1) = -2"), as the skeleton's and geocal's `row_major` do; the
  `reindexSelf` that wrote such an array as its values is gone. The test `blitz_array_serialize_support/nonzero_base`
  **failed first** (no exception for base 3, (0,-2), a `fortranArray` (1,1) and an `AutoDerivative` array with base
  1; a view of a base 0 array keeps base 0 and still saves), and the offset part of `layouts` moved into it. The
  golden entry `member/blitz_double_1d_base_3` is removed with its file (`no_orphan_files` would otherwise flag
  it). **No real class trips the throw**: `golden_archive`, `golden_archive_fixture`, `serialize_all`,
  `serialize_all_rt_interface` pass, and the python tests matching shelve/pickle/serial (325 passed, 3 xfailed).
  Release note.
* **Bug 97 (ruling 4), closed** (`32bda504`, test only). The strict xfail became
  `test_fewer_moments_than_twice_the_streams_refused_by_lidort_at_first_calculation` (8 streams with 10, 8, 3
  moments): the constructor takes them, the first `stokes_single_wn` raises with "LIDORT Error" and "Bad input:
  Fewer than 2N ... Expansion coefficients" in the message. It passed as written (bug 96 already did the work); the
  old form xfailed as recorded. `lidort_rt_test.py` 37 passed.
* **Bug 189 (ruling 8), tried and not committed; back to the maintainer** (`5a60935d`, the record). Dropping null
  entries in `Observable::merge_loaded` (every Observable, via `FP_OBSERVER_SERIALIZE`'s load) does what it says:
  `observer/null_entries_dropped_on_load` **failed first** (both the text and the binary rewrite still had the two
  null entries) and passed. But it breaks the invariant the round trip checks rest on, "written again after reading
  equals the first write": an object written alone whose observers are outside the archive (an atmosphere, a
  pressure, an absorber) has null entries in its first write and none after, so 37 `serialize_all` round trips
  (`round_trip_chapman_boa_rt` itself: 1141524 bytes then 1141308; it grew by 6 before) and 33 golden
  `rewrite_identical` checks failed; regenerating can't help, since a fresh write has the null entries.
  `script/bug_hunt/observer_null_entries_probe.py`: the atmosphere alone 1141236, 1141218, 1141218, 1141218 bytes
  over three round trips (stable after the first); the forward model, which holds its observers, unchanged. The
  change and the test are in `script/bug_hunt/observer_drop_null_on_load.patch`, the failures in `.log`.
  Choices for the maintainer: (e) also leave out, when writing, an entry whose observer isn't marked as written
  (`is_ptr_serialized`), so no null entry is written at all (archive bytes change, the golden files are
  regenerated; old archives still load, their null entries dropped); (f) keep (d) and compare the second and third
  writes in the round trip and rewrite checks (weaker); (g) accept. The expected failure stays.
* **Bug 124 (ruling 5), done as ruled; the Jacobian tolerance back to the maintainer** (`61e5a310`, test only).
  `nonuniform_lsi_rt`'s long cases check the low stream part exactly (`low_stream_exact`: values, and in
  `stokes_and_jacobian` the Jacobian rows, at every point of the nonuniform grid against the same wavenumber of
  the uniform one) and the LSI result at 6e-3, with a comment giving the reason; still behind
  `L2_FP_REALLY_LONG_CHECK`. Run once (Debug, full ABSCO tables, 20 m 49 s): the low stream exactly equal in all
  three bands; the reflectance 3.28e-3, 6.5e-4, 5.1e-4, so `stokes` **passes**; in `stokes_and_jacobian` 20 Jacobian
  columns are over 6e-3 (up to 3.4e-2 in the A band, 2.9e-2 and 2.4e-2 in the others), so it **still fails** and its
  skip reason says so. The 6e-3 came from the reflectance (the uniform control of F0 step 8a measured no Jacobian).
  Numbers in `script/bug_hunt/nonuniform_lsi_rt_ruling5.log`. Before: both cases failed at 1e-3.

Checks after the four commits (`check_all.sh --no-style -j 11`): Debug: build, install ok, warnings 0 new
(incremental: the changed files were compiled by the step's own builds; their logs show no warning in a touched
file beyond the baseline's `serialize_all_instances_support.cc` one), unit_test ok, python 2576 passed 123 skipped,
golden ok. Release: build (617 files), install ok, warnings 0 new, unit_test ok, python 2570 passed 129 skipped,
golden ok. Ruff: no new finding in a touched python file (`lidort_rt_test.py` 2 before and after; the new probe
script none).

## 2026-12-11: F0 ends, rulings 1 and 7

The maintainer's rulings 1 (bug 55, with the fixture ruling of 2026-12-11) and 7 (bug 184)
(`bug_triage_2026-12.md`, "Ruled 2026-12-10" and "Ruled 2026-12-11"). Carried out 2026-12-11 (F0 step 9a) by a
sub-agent in `build-debug`, then checked in `build-release`.

* **Bug 55 (ruling 1), fixed** (`ac3d9c90`). The examples (`example_base_config.py`) use `ConnorSolverMAP` (the
  old parameters and `max_cost_function_calls` 10, an upper bound only: `ConnorSolverMAP::solve` stops on its
  convergence check and never reads it). `ConfigurationCreator` also captures a `ConnorSolver` and raises a
  `TypeError` naming `ConnorSolverMAP` after `process_config` (after, so the creators' global registry is
  left clean); `LegacyConnorSolver` still makes one. `test_configuration_creator_refuses_connor_solver`
  **failed first** ("DID NOT RAISE TypeError"); the strict xfail `test_example_configuration_solver_is_captured`
  passes without its marker. The executor, creator and Connor tests (`executor_*`, `factory_creator_test.py`
  with the eight example builds, `factory_creator_retrieval_test.py`, `connor_solver_test.py`,
  `none_argument_test.py`): 108 passed. Release note.
* **The fixtures keep Connor.** `serialize_config_fixtures.py` puts `LegacyConnorSolver` back with the old
  parameters, with the reason, and takes an output directory as its first argument. **Reproduction:** run into a
  scratch directory, it writes the eight fixtures byte for byte (uncompressed) as the writer at `3493e06b` did
  (run the same way); so the change leaves the fixtures' objects alone. Against the *committed* fixtures (XML,
  class and object ids removed) the differences are the ones F0 step 6a recorded (2026-12-07 entry): `gamma`,
  `gamma_last_step` (bug 38: garbage then, set now), the observer bookkeeping at the top of each file (an entry
  in `colist` that is in `olist`, plus one expired entry), the fluorescence fixture's pickled Python
  `SpectrumEffectNone` where the committed one has a null pointer (bug 37: its ruling, that the writer write
  null pointers, isn't carried out in the script yet), and one not listed then: in `coxmunk` and
  `coxmunk_lambertian` a `StateMappingAtIndexes`' cached `full_state` holds a 42 (48) column Jacobian where the
  committed one is a constant. The committed `.bin.gz` were not changed. Moving `ErrorAnalysis` and the fixtures
  to the MAP solver is FD's (bug row 55).
* **Bug 184 (ruling 7), group 1 fixed** (`1fdd1bf3`): `ApplyInstrumentUnits`, `SpectrallyResolvedNoise`,
  `Level1bAverage`, `Level1bScaleRadiance`, `IlsFastApply`, `AerosolPropertyRhHdf`, `ChisqConvergence` (held
  through `ConvergenceCheck` by `ConnorSolver` and `ConnorSolverMAP`), and the sibling `BadSampleNoiseModel`.
  `serialize_all` entries with value checks **failed first** (all eight "unregistered class"), and four
  `test_pickle` cases likewise; eight new golden files, no existing one changed. `Level1bAverage` and
  `Level1bScaleRadiance` were abstract in Python (no `number_spectrometer` in their `.i`), now constructible and
  in the smoke table. `RadiantDriver` not serialized (bug 216); groups 2 to 4 recorded in row 184 with their
  reasons; a rescan found `HdfConstant`, `AtmosphereLegacy`, `PCAEigenSolver` and the `Output` templates
  without serialization too (row 184, for the maintainer). Release note.
* **Bug 217, fixed** (`fa4a2488`), found by `check_all` after bug 55: the processed example's pressure now has
  47 derivatives (`ConnorSolverMAP`'s creator sets the state vector), and `StateMappingGaussian` sized its result
  for the coefficients' derivatives alone, so `test_aerosol_optical_reference_wn` (a new, not retrieved
  `AerosolShapeGaussian` on that pressure) threw. The result takes the larger count;
  `state_mapping_gaussian/pressure_with_derivatives` failed first with the same exception.
* **New rows:** 215 (`Level1bAverage::radiance` changes a `Level1bCache`'s radiance, reproduced by
  `script/bug_hunt/level_1b_average_aliasing_probe.py`; open) 216 (`RadiantDriver` broken by reading; open) and 217 (above, fixed).

Checks after the three commits (`check_all.sh --no-style -j 11`): **Debug**: build, install ok, warnings 0 new
(incremental: the changed files were compiled by the step's own builds, whose logs show no warning in a touched
file beyond the baseline's `spectrally_resolved_noise.cc` sign comparisons), unit_test ok, python 2588 passed 122
skipped, golden ok. (The first Debug run, before bug 217's fix, had 2587 passed and 1 failed: that bug.)
**Release**: build (31 files), install ok, warnings 0 new, unit_test ok, python 2582 passed 128 skipped, golden ok.
Ruff: no new finding in a touched python file (the bug 55 files 38 before, 37 after: an unused `sys` import in
the fixture writer is now used; `swig_smoke_table.py` unchanged; the new probe none).

**For the maintainer:** bug 216 (`RadiantDriver`: test and fix, or remove); bug 215 (open, a one-line fix);
row 184's rescan (`HdfConstant`, a stub; `AtmosphereLegacy`; `PCAEigenSolver`; the `Output` templates); bug 37's
ruling (the fixture writer to write null pointers for the fluorescence fixture) isn't in the script; ruling 8 of
2026-12-11 (bug 189 (e)) and ruling 5's measurement (bug 124) were not part of this step.

## 2026-12-11: F0 ends, bugs 215, 189 (e) and 124

Bug 215 (fix now), the maintainer's ruling (e) of 2026-12-11 on bug 189, and ruling 5's measurement for bug 124
(`bug_triage_2026-12.md`, "Ruled 2026-12-11"). Carried out 2026-12-11 (F0 step 9a) by a sub-agent in `build-debug`,
then checked in `build-release`.

* **Bug 215, fixed** (`bb51180c`). `Level1bAverage::radiance` summed into the first `Level1b`'s array; the sum now
  starts from a copy. `level_1b_average/first_level_1b_not_changed` (a `Level1bCache` first, the average asked
  twice in each band) **failed first** in all three bands: the cache's radiance changed and the two calls
  differed (the first call matched the mean). Siblings: `Level1bScaleRadiance` makes a new array (it passes the
  uncertainty through unscaled, as its test expects); no other `Level1b` wraps another; the callers of
  `Level1b::radiance` (C++ and Python) only read it; `Level1bCache` still hands out its storage. Release note
  (changed results).
* **Bug 189, fixed by ruling (e)** (`56707b5f`). `FP_OBSERVER_SERIALIZE`'s save (every Observable) writes only the
  observer list entries whose observer is written in the same archive (`observer_entries_to_write` in
  `observer_serialize_support.h`: the same `is_ptr_serialized` test the `weak_ptr` save makes; an expired entry is
  left out too). `Observable::merge_loaded` drops null entries, so old archives still read. Tests that **failed
  first**: `observer/observers_outside_archive_not_written` (an observable with an outside observer, an outside
  and an expired cache observer writes the archive of one with none, text and binary) and
  `observer/null_entries_dropped_on_load` (reads `test/unit/data/in/observer/observable_null_entries.xml`, written
  by the code before the change with 3 null entries; written again it equals the archive of no observers), and
  `golden_archive/archive_with_null_observer_entries_reads` (the committed `class/PressureSigma` from before, kept
  as `test/unit/data/in/serialization/pressure_sigma_null_observer_entries.bin.gz`, reads and rewrites to the new
  golden file; failed before the regeneration). `serialize_all/round_trip_chapman_boa_rt` passes without its
  expected failure, and `ChapmanBoaRT` joined the `round_trip_rt` table and has a golden file.
  `observer_null_entries_probe.py`: the atmosphere 1141218 bytes on every write. Release note (archive format).
  **The golden diff.** The generator, run into a scratch directory, changed 34 files and added `ChapmanBoaRT`; the
  other 182 were byte for byte the same. Each changed file was decoded to XML (`script/bug_hunt/golden_xml_decode.py`:
  the committed one with `build-release`, still the old code, which keeps the null entries when reading; the new
  one with `build-debug`) and compared (`script/bug_hunt/golden_observer_xml_compare.py`: remove the null `olist`
  and `colist` items from the old, fix the counts, ignore class numbering). 32 differ only by the null entries
  (from 1 in `DispersionPolynomial` to 22 in `AbsorberXSec`, 275 in all); the new files have none. Two more,
  `OpticalPropertiesWrtRt` and `OpticalPropertiesWrtInput` (machine dependent entries), also differed in
  `surface_blackbody`, an uninitialized member (new **bug 218**: 4.65e-310 and 6.01e-154 committed, 12700.7 and
  0.989 fresh): for these two the new golden file is the committed one read and written again
  (`script/bug_hunt/golden_rewrite_committed.py`), and then they too differ only by 13 null entries each (301 in
  all). The configuration fixtures were not regenerated and still read (`golden_archive_fixture`, still 8 byte
  differences, the same XML); the python shelves are unchanged.
* **Bug 124, measured; no tolerance picked** (`d01822e4`, test comment and skip reason only). A probe
  (`script/bug_hunt/nonuniform_lsi_rt_jacobian_grid_probe.patch`, Debug, full ABSCO tables, 11 m 44 s) compared the
  LSI Jacobian on the uniform 0.01 cm^-1 grid with every second point of it (a uniform 0.02 cm^-1 grid) using
  `jac_compare`'s measure:

  | band | Jacobian, every second point | Jacobian, nonuniform | reflectance, every second point | reflectance, nonuniform |
  |---|---|---|---|---|
  | A (0) | 9.7e-4 (0 columns over 6e-3) | 3.4e-2 (5) | 5.4e-3 | 3.3e-3 |
  | 1 | 2.1e-3 (0) | 2.9e-2 (10) | 1.05e-2 | 6.5e-4 |
  | 2 | 3.2e-3 (0) | 2.4e-2 (5) | 2.5e-2 | 5.1e-4 |

  The Jacobian moves 10 to 35 times less between two uniform grids than between the uniform and the nonuniform
  grid, although the reflectance moves more. So grid noise doesn't justify a tolerance that covers the nonuniform
  grid's Jacobian: as the brief said for this case, `stokes_and_jacobian` keeps its skip, and its reason (test and
  `expected_skips/*.txt`) and the test's comment give the numbers. Log:
  `script/bug_hunt/nonuniform_lsi_rt_jacobian_grid_probe.log`.

Checks after the three commits (`check_all.sh --no-style -j 11`): **Debug**: build, install ok, warnings 0 new
(incremental, 1 file; the step's own full build of 467 steps after the observer header change, compared with
`compare_findings.py`, 0 new), unit_test ok, python 2588 passed 122 skipped, golden ok. **Release**: build (624
files), install ok, warnings 0 new, unit_test ok, python 2582 passed 128 skipped, golden ok. Ruff: the three new
`script/bug_hunt` python scripts have no findings; no other python file touched.

**For the maintainer:** bug 124's tolerance (the measurement above: grid noise is about 3e-3, the nonuniform
grid's Jacobian 3.4e-2); bug 218 (`surface_blackbody_` uninitialized and serialized: set it or stop writing it,
either changes two golden files); `Level1bScaleRadiance` scales the radiance but not its uncertainty (by its test's
design; whether that is intended wasn't checked).

## 2026-12-18: F1 before starting (the light items)

The maintainer's "proceed" of 2026-12-18 after every question of the F0 handoff was answered: F1's "Before
starting" list. A geocal session was building and testing on frenchpeas (`make -j 12`, load 15 to 35) the whole
time, so item 1 (the phase-end checks) and T28 (the backports) wait; the light items were done.

* **The triage's accept and delete rows** (`0f330f3d`): rows 87, 156 and 157 read "accepted"; the reason is in
  `LRadRt`'s and `PCARt`'s class comments (JPL #131, #132), in `AbsorberAbsco::tau_gas_der`'s comment and beside
  `derivative_all`'s tolerance. Row 75 stays for FD7; the delete rows (21, 56, 190 at step 2b; 104 at F5 step 8)
  already named their steps.
* **Item 4, the tools** (`1b2fdb7a`): `fparser`, `jinja2`, `ubelt` (conda-forge) and `mkinit` (PyPI: not on
  conda-forge) in `env/linux`. `pixi list` of `pixi-env-debug` before and after differ only by additions (with
  fparser's `setuptools-scm` and `vcs_versioning`). The other environments take the lock at their next
  `update-env`.
* **Question 52, the fixtures regenerated.** `serialize_config_fixtures.py` swaps in a writer-local
  `SpectrumEffectListWithNull`: each channel's `vector_spectrum_effect` is made from its real effects and
  `resize()` adds the null entries, which must be the last effects of a channel (they are: fluorescence is
  appended last; anything else raises). Tried first and dropped: assigning `v[i] = effect` hits SWIG's `own`
  assertion (bug 73's kind); printing a vector with a null element segfaults (bug 33's kind), so the writer never
  prints one. The eight fixtures written into a scratch directory were compared with the committed ones as XML
  (both read and written by today's library, Boost's ids removed): the only differences are bug 38's `gamma`
  and `gamma_last_step` (garbage before, 10 and 0 now), the observer bookkeeping (an
  `olist`/`colist` entry moved at the top of each file, and one new `colist` entry: the atmosphere registered as a
  cache observer of its absorber, which the 2022 code didn't do; first misread here as an expired entry, because
  the comparison's normalization also removed `object_id_reference`), and in
  `coxmunk` and `coxmunk_lambertian` the `StateMappingAtIndexes`' cached Jacobian (42 and 48 columns where the
  committed one was a constant). The pickled `SpectrumEffectNone` is gone: the fluorescence fixture's effect list
  is the committed one. Each new fixture reads and writes again **byte for byte**, so
  `golden_archive_fixture/rewrite_same_content`'s `known_byte_differences` is 0 (was 8, the 2022 Boost).
  Checked (Debug, `ninja -j 2`, beside geocal's job): `unit/golden_archive_fixture`, `fluorescence_effect`
  (fails with `unregistered class` on the writer before this change), `connor_solver`, `error_analysis` pass;
  the python tests that read the fixtures (`atmosphere_standard`, `downstream_contract`, `connor_solver`,
  `swig_director`, `shelve_xml_bin`, `observer`, `none_argument`, `swig_smoke`,
  `factory_creator_forward_model`): 1655 passed, 1 skipped, 15 xfailed. **Missed by those checks** (found by the clang16 run
  below): `unit/golden_archive` builds its fresh instances of nine classes from these fixtures, so their archives
  gained the same `colist` entry (`AtmosphereStandard`, `ChapmanBoaRT`, `FirstOrderRt`, `FluorescenceEffect`,
  `ForwardModelWithCloudHandling`, `HresWrapper`, `LRadRtFixedStokesCoefficient`, `PCARt`, `VlidortRt`); the nine
  regenerated (`ninja golden_archive_generate` with a filter, Debug), each differing only by it (XML, ids kept).
  `golden_archive` and `golden_archive_fixture` pass in Debug and clang16 after. The whole C++ and python runs come with
  item 1's phase-end checks, which run on this tree. FD regenerates again with its move to `ConnorSolverMAP`.

**Item 1, the clang16 check** (`ci_local.sh --clean clang16`, 2026-12-18 20:21 to 20:45, the machine shared
with geocal's session by turns, agreed between the sessions): build ok, 521 warning places, 0 new (2 of the
baseline gone), python 2588 passed and 122 skipped, C++ 285 of 286: `unit/golden_archive` failed, the nine
archives above, fixed by their regeneration (suite run again, passes). No clang-only failure.

**Item 1, the minimums check** (`ci_local.sh --clean minimums`, 22:03 to 22:31): build, C++ (golden included) and
python ok (2586 passed, 124 skipped); the warning step failed only for want of a baseline (none had been written
for this build). Written from this clean build's logs with `compare_findings.py extract`, as `--update-baseline`
does: 90 kinds, 462 places, every kind also in Debug's baseline (Debug has 4 more: a hidden `print`, two
`-Wc-binding-type` in `pca_eigensolvers.f90`, one sign comparison in `swig_to_python.h`).

**Item 1, the multiview check** (`ci_local.sh --clean multiview`, 22:45 to 23:14; its environment first brought to
the lock, question 54: only the three RT package builds of 2026-12-09 and today's tools changed): build ok, python
2582 passed and 128 skipped, C++ 285 of 286. The warning baseline was missing, as for minimums: written from this
clean build (90 kinds, 462 places, the same kinds as minimums'). **`unit/golden_archive` fails: bug 219** (new
row): the golden suite (F0 step 6) had never run in this build; the committed archives holding a VLIDORT BRDF
supplement master can't be read with 5 geometries, and the failed Fortran read exits the process, so the rest of
the suite doesn't run. How the golden suite should treat builds with other RT dimensions: handoff question 66. The
coverage build uses the same dimensions, so its golden step will fail the same way until that is settled. (A
by-hand rerun meant to run one suite started a whole ctest run, because `source ctest_wrap.sh` runs ctest; stopped
after a few minutes, nothing left running.)

**Item 1, the newest check** (the canary, `ci_local.sh --clean newest`, 2026-12-18 23:53 to 2026-12-19 00:21, its
environment as solved before, not again): build, C++ (golden included) and python ok (2586 passed, 124 skipped);
the warning baseline was missing as in the other two, written from this clean build: 91 kinds, 463 places, the
minimums kinds plus one, `'_POSIX_C_SOURCE' redefined` from python 3.15's `pyconfig.h` (a header include order
to look at when the default environment moves to 3.15, not before).

**Item 1, the coverage check and F1's coverage baseline** (2026-12-19 00:48 to 05:24; environment first brought to
the lock, question 54, the same changes as multiview's). `ci_local.sh --clean coverage`: build ok, python 2582
passed and 128 skipped (95 minutes serially at -O0; the serial pytest process grew to 8.7 GB, worth a look for what
holds memory across the session), but the C++ step registered no suite: `ninja clean` leaves a coverage build's
`*.gcda`, libgcov's checksum warning about them went into `test_all --list_content`, and `unit/test_all_list`
couldn't parse it. `script/coverage.sh` (which deletes the counters itself) then ran the C++ suites and stopped at
its first gcovr call: gcovr 8.8 refuses a function placed on two lines by different translation units
(`Printable<T>::desc`); `--merge-mode-functions=separate` added. The first report (88.9%) was wrong: 244 objects
and their `.gcno` of an old test layout (`test/CMakeFiles/test_all.dir/__/lib/...`, 2026-12-08), which no target
builds and `ninja clean` doesn't know, were read with their old line numbers, so comments in headers counted as
unrun lines (`fp_exception.h` 56%, Support 82.6%). They were deleted (by mistake `test_all.cc.o` with them, rebuilt
at once; the library untouched, same Build ID), the python half's report regenerated from its counters and the C++
half run again. **`check_all.sh --clean` now deletes `*.gcda` and `*.gcno` after `ninja clean`.**

**Result** (`coverage_f0_end_2026-12-19.md`, the summary): hand-written C++ **92.1%** by the C++ tests alone (92.7%
with python; FT9 92.3%), the python package **84.0%** (FT9 82.6%; pytest under `-n 2`: 2582 passed, 17 skipped,
111 xfailed), the generated RT interface 77.0%, `lib/` Fortran 68.1%, the SWIG wrapper 18.2%. By directory (C++
alone): Interface 97.3%, Implementation 90.6%, RadiativeTransfer 91.8%, StateMapping 92.9%, Support 93.2%,
Example 96.8%. C++ suites: 285 of 286, `golden_archive` ended by bug 219 (question 66). No warning baseline was
written for the coverage build (its warnings were not compared).

**Handoff question 69, the memory of a serial pytest run** (2026-12-19; probes in `script/bug_hunt/`:
`pytest_rss_plugin.py`, `absco_aer_memory_probe.py`, `smoke_ctx_memory_probe.py`, `fixture_load_memory_probe.py`,
`fixture_reload_memory_probe.py`). Not a coverage effect: Debug's serial run grew from 40 MB to 9.4 GB too. What
it was, in order of size:
* **Bug 220** (test support, fixed): the smoke test's shared context, 4.6 GB at collection, for the session, in
  every process. After the fix collection takes 281 MB and the run ends at 4.1 GB.
* **glibc keeps freed memory**: deleting the eight fixtures freed every object but the resident size stayed
  (4.57 GB) until `malloc_trim(0)` (230 MB); reading the same fixture five times, deleting it each time, stays at
  787 MB, so the freed memory is reused. Not a leak; it is why a process's size only goes down at a trim.
* **What stays in use at the end** (2.5 GB after a trim): the session-scoped `lam` fixture of the creator tests
  (the Lambertian configuration, about 585 MB, on purpose), and the frames of the last failing test, kept by
  pytest's `sys.last_traceback` (a strict xfail such as `thermal_rt_test.py::test_lidort_thermal_only_units`
  holds about 700 MB until the next failure); each file run alone gives back everything else. Bounded, left.
* **No C++ leak found**: an `AbscoAer` built, queried and deleted three times, and a fixture read and deleted five
  times, keep a flat size.
* **The symptom worth a decision: `LinearInterpolate`'s storage.** One configuration fixture (5 MB gzipped, 75 MB
  as XML) takes about 575 MB in memory, the test ABSCO tables only 29 MB. massif on one fixture read (peak about
  510 MB of heap plus 82 MB of malloc bookkeeping): `IlsTable::create_delta_lambda_to_response`'s
  `LinearInterpolate<AutoDerivative>` 182 MB, `SolarAbsorptionTable::init`'s `LinearInterpolate<double>` 77 MB
  plus 38 MB of per-segment `shared_ptr<LinearInterpolate2Point>` and about 160 MB of `std::map` nodes. Each
  interval of a `LinearInterpolate` is a heap object behind a `shared_ptr` in a `std::map`, every point is
  serialized, and each `AutoDerivative` point carries its own gradient array. Every configuration a retrieval
  builds pays it (memory, construction and archive size). Handoff question 70.

**Item 1, the asan check** (`ci_local.sh -j 6 asan` on `596da784`, 2026-12-19 09:02 to 12:28, then paused while
another project's session had the machine; finished 2026-12-20). Build ok, 462 warning places, 0 new; python 2574
passed and 136 skipped; golden ok; C++ 284 of 287:
* `unit/blitz_array_serialize_support`: heap-use-after-free in `Exception::what()`, **bug 221** (new row), fixed.
* `unit/lidort_interface_masters` and `unit/vlidort_interface_masters`: bug 219's new tests leak the master Boost
  allocated when its `load()` throws (about 9 MB per failed load), the load error path `script/lsan.supp` already
  described; suppressed by test name, and `fortran_record_image.h` says so.
After the fixes (2026-12-20): Debug rebuilt, C++ 287 of 287; asan rebuilt (`-j 6`), the three suites and
`fp_exception` pass. The full asan C++ run (two hours) wasn't repeated: the change makes `what()` free less, the
Debug run covers its behaviour, and the next phase end runs asan again.

**T28, the backport list** (`85c06e42`, `backport_t28_2026-12-19.md`): the 152 rows sorted into A (108, the default
batch, bug 221 included), B (39, for the maintainer one by one), C (1) and D (5); handoff question 71. The ports wait
for the maintainer's answers.

Left in "Before starting": T28's ports (heavy; after question 71). Item 5 goes with step 4.

## 2026-12-25: T28, the backports to `maintain_1.12`

Handoff question 71 answered; the ports made and tested the same day, committed on `maintain_1.12`, **not pushed**:

| Commit | What |
|---|---|
| `5ce4e887` | Test support without pytest's private `ApproxBase` (no Python test ran with today's pytest) |
| `a39cd1da` | Bug 23's missing `()`, not in the ruled list: the example configurations and the creator tests need it; alone, so easy to drop |
| `8b45e025` | Python: creators, directors, executor, output (24 rows) |
| `6a74f5ba` | C++: crashes, hangs, leaks, missing checks |
| `815b6809` | FT9 step 4f's commit without row 158 |
| `d1aa5e3a` | Changed numbers: Jacobians, mappings, caches |
| `f951001b` | Pickling, archive files, wrappers, the solar line list |
| `1ca1d97e` | D's test-only rows 5, 176, 10 to 12 |
| `6ee937a1` | `RELEASE_NOTES_1.12.md`, new (127, 131 and 169 named) |

**119 of the 120 rows ported.** Row 119 isn't: 1.12 never compiles `SpectrallyResolvedNoise` (2.0 added it to the
build in `6f24c7fa`) and refractor-muses doesn't use it. Each row's commit is in the bug list's backport column.

**Results.** Worktree `../refractor-framework-1.12`, build `framework-build/build-debug-1.12`, environment
`pixi-env-debug-1.12` (made by this branch's `env/Makefile`), Debug, full ABSCO tables. Before: C++ 215 of 215, Python
119 passed and 19 skipped. After, on `6ee937a1`: C++ 230 of 230, Python 252 passed and 17 skipped. The new tests were
run on the unfixed code first and failed, but for a few controls and 116's constructor test, which can't show it in
this build (its `clone_keeps_members` does). Rows 10 to 12: the long cases failed with 2.0's differences; 1.12's own
values equal 2.0's regenerated files to about 1e-13 relative, so the files are 2.0's; the seven cases pass.
Not run: a Release build, an OSS or Lua build (176's test is ported unrun; 175's runs from the `.i` file's text), the
sanitizers, and refractor-muses against this branch.

**Found on the way:**
* `AbscoInterpolator`'s new check (131) stopped 1.12's `absco_aer/read_o2`, which gave one broadener for a table of
  two; it takes 2.0's version (bug 35).
* `state_vector_test.cc` was never built on 1.12 and is now. `string_vector_to_char_test.cc`,
  `nonuniform_lsi_rt_test.cc` and `spectrally_resolved_noise_test.cc` still aren't.
* **Bug 222** (new row): a small steady difference left in `VlidortRt`'s aerosol Jacobian.

**For the maintainer:** 54 other rows, bug 222 not counted, still say "undecided" in the backport column (some are
open or concern 2.0 only); they were never in the T28 list. An example is 36, the initial albedo 5e-24 instead of 0.11.

**The 54 rows, ruled the same day.** Nine ported: 1, 2 (the pip options), 6, 36, 38 in `c7bcddee`; 29, 55 (the
examples), 179, 180 (the checks) in `58cd57cf`. Left out: 21, 27, 33, 68, 75, 87, 97, 156, 157, 167, 181, 184, 189, 190,
200, 212, 216, 218. The other 26 "decide when fixed on 2.0", but 165, which is looked into here first, with 222. Bug
23's commit stays. Bug 29 was open here too: fixed on both branches (`apply_effect` calculates the layer
temperatures, `a8901ce0` here). After `58cd57cf`: C++ 230 of 230, Python 261 passed, 17 skipped. Here, with bug 29's
fix: `unit_test` passes (287 suites, the expected skips), Python 2590 passed, 11 skipped, 109 xfailed. All Debug.

**`jpl_master` is current** as far as this machine knows: GitHub's `master` (`67d447a0`, 2026-11-22) is 31 commits
behind it (`87ebc1d9`, 2026-12-08), and both branches contain it.

**The review of `maintain_1.12`** (plan, F1 "Before starting" item 2), 2026-12-25: four readers on Fable and a
separate checker (`claude_notes/review_1.12_2026_12/`). No high finding, no fix ported wrongly, six medium ones. The
maintainer ruled on findings 1 to 15 the same day; all are done, in `4d2060fa` there and in this branch's commit of
that day: bugs 223, 224, 226 to 228 fixed on both branches, 225 and 229 recorded as open here and as known problems of
1.12. Results: 1.12 C++ 230 of 230, Python 273 passed, 17 skipped; here `unit_test` 287 suites (5 skipped), Python 2601
passed, 11 skipped, 109 xfailed (Debug; `shelve_xml_bin_test.py` and `connor_solver` run again after a correction to
the tests). The Release build of 1.12 at `58cd57cf`: C++ 230 of 230, Python 261 passed, 17 skipped.

**refractor-muses against 1.12** (its committed source `dabd7645`, `py-retrieve` from the supplement's channel, an
environment of its own, `framework-build/muses-env-1.12`, Release): with and without the ports 382 passed, 2 failed,
224 skipped. The two (`test_retrieval_strategy_airs_omi`, `test_retrieval_strategy_cris_tropomi`) don't match their
stored expected results without the ports either; not looked into. The ports change some retrievals a little, and all
of it is row 169, `PCARt`'s wavenumber: 1.12.0 with that fix alone gives the same bytes as the branch (114 of 114
product files of the three tests that change). In `test_two_tropomi` ozone moves by at most 0.02%.

**Run afterwards on 1.12** (2026-12-25): the **address sanitizer** (Debug, instrumentation checked in the three
binaries; 1.12's `CMakeLists.txt` replaces `CMAKE_CXX_FLAGS` in Debug, so the flags go in `CMAKE_CXX_FLAGS_DEBUG`),
230 C++ suites and the Python tests: no memory error in the library. Four failures, none of them the library's: bug
8's overflow in `state_mapping_at_indexes_test.cc` (now fixed there too), the two leaks of `script/lsan.supp` (both
suites pass with it), and `test_read_corrupt_file_message[g.bin]`, which the sanitizer ends at the impossible
allocation (2.0 skips it there). A **Lua build** didn't compile, in 1.12.0 already (`VlidortRt`'s constructor, one
argument more than luabind takes): 2.0's fix is ported. With it 232 C++ suites pass, and in Python 276 passed, 13
skipped, 1 failed: `lua_test.py::test_config` needs `LUA_PATH`, which `ctest_wrap.sh` sets and `pytest_wrap.sh`
doesn't; with it set `lua_test.py` passes. Both in `cc70cf05`. An **example retrieval** through `run_rf_config.py`
(2.0's shortened `executor_retrieval_test.py` run against 1.12's installed Debug build) passes; the full example was
stopped at 25 minutes with the cost down from 202227 to 11919.

## 2026-12-25: F1 step 2b, the deletions

`jpl_master` had not moved since 2026-12-08 (the maintainer), so no merge came first. One commit per row,
`4f71918b` to `ff144c14` and the `hdf_band_name` commit after it; what each removed is in its message and in
`RELEASE_NOTES_2.0.md`, "Removed". Not here: `create_solar_tables.py` (step 12b) and the HDF5 diff driver (12a).
Added to the list by the maintainer that day: the old build files (`environment.yml`, `Dockerfile`, `configure.sh`,
`python.sh`, `requirements.txt`, `.travis.yml`, `conda_recipe/`, `.dockerignore`). Bugs 21 and 56 close as "code deleted".

**`clone()` (DR1).** What the plan didn't foresee:
* `clone()` was the only pure virtual of `StateMapping` and `GenericState`. Without it they were concrete, Boost writes
  a pointer to a concrete class differently, and no fixture could be read (105 C++ suites failed). Their destructors are
  pure virtual now, and no archive changes. (Of the 113 classes in the changed headers, probed with `std::is_abstract`
  before and after, only these two changed; the template `StateMappingInterpolate` wasn't probed.)
* It also hid incomplete `.i` files: `CloudFraction` (a constructor C++ doesn't have), `AbsorberVmrScaled` and
  `GroundPiecewise` didn't declare their other pure virtuals. The three aerosol extinction classes need their
  `notabstract` because of `model_short_name`, not of `clone()` as the comment said.
* `AtmosphereFixture`'s cloned atmosphere had a wrong Jacobian: the absorber had a pressure and a temperature of its
  own, so the surface pressure and temperature offset columns missed its part. The copy (`deep_copy.h`) shares them;
  `deep_copy_object/detached_atmosphere_jacobian` checks both columns by finite difference. The `pca_rt` snapshot held
  the wrong ones: its two columns changed.
* `XSecTableImpBase`'s protected constructor from interpolators stays: a Python subclass can call it.

**`hdf_band_name` (JPL #11)**, everywhere, the constructor argument included (the maintainer, the same day), and
`IlsImpBase::band_name` (DR4). `IlsFastApply`, `IlsTable`, `IlsGaussian` and `IlsImpBase` have class version 1 and read
version 0, so archives of 1.x load: `ils_table/read_version_0` reads four written before (`in/ils/version_0/`), and
`omi_underlying_forward_model.xml` needed no regeneration.
**Regenerated once for the step:** the eight configuration fixtures and six golden archives (`IlsGaussian`,
`IlsTableLog`, `IlsFastApply`, `IdentityIls`, `ForwardModelWithCloudHandling`, `GenericObjectMap_retrieval`), by reading
and writing the committed ones with the new library, not by running the configurations again. Contents equal as XML;
each configuration is 92 bytes shorter, the three `hdf_band_name` strings (44) and the six empty ones of `IlsImpBase` (48).

**The wrappers of deleted `.i` files** stayed in a build directory (`ninja clean` doesn't know them), were installed again,
and `import refractor.framework` failed: seen in `build-debug`, cleaned by hand, and in Release after `ci_local.sh --clean`
(every Python test module failed to import). `bindings/python/CMakeLists.txt` now deletes them when it configures and copies the
installed Python files afresh, so no build directory needs anything by hand.

**Checked** (Debug, all commits): C++ 286 suites, 5 of them skipped, none failed; Python 2597 passed, 11 skipped, 109
xfailed. Public Python names lost: the deleted ones and names that had leaked in through imports.
The Lua configuration (`ci_local.sh lua`) builds and its C++ tests pass; its warnings step has never had a baseline
(`debug-lua_warnings.txt`), so the script reports it failed. **Release** (clean build; its environment brought to the lock first): no new warning, the C++
tests pass, Python 2592 passed, 16 skipped, 109 xfailed, run by hand after the wrapper fix. The sanitizer, clang and other
configurations have not been run since step 2b: that is for the end of the phase.

## 2026-12-26: F1 step 2c, the `Heritage` directories

**(a) The fixtures and tests stop using the old solver and the initial guess classes.** The generator
(`serialize_config_fixtures.py`) builds the retrieval without a solver and writes the initial guess, a priori and
covariance as `ArrayWithUnit` (a `GenericObjectMap` holds objects, not arrays). `ConfigurationFixture` has three
arrays (`config_initial_guess`, `config_a_priori`, `config_covariance`) and no `config_solver`; what tests the old
solver makes one (`SolverFinishedFixture`, `test_support/connor_support.py`), with the parameters the fixtures' had.
The eight fixtures were regenerated: every other object is the same as before, compared as XML, and the arrays equal
the old initial guess exactly. The serialization table's entries of these classes are in
`serialize_all_instances_heritage.cc`; `ConnorSolver` has a golden archive of its own (with the result of a
retrieval in it, and no forward model, which would make it 5 MB), since the fixtures were its golden file before.

**(b) `ErrorAnalysis` without the old solver.** `ConnorErrorAnalysis` derives from it and overrides the five functions
that read the solution (residual, the two covariances, averaging kernel, reduced chi squared); the solver's tests and
snapshots moved with it unchanged. Only the constructor of the `MaxAPosteriori` side had been tested, so every value of
it is now checked on a problem done by hand. Found on the way: `config_common.lua` called `ErrorAnalysis` with three
arguments of four when a configuration has an `iter_solver`; fixed, not tested (no configuration here takes that branch).

**(c) `lib/Heritage`.** The classes of the plan's list with their tests and `.i` files, `ConnorErrorAnalysis`,
`SolverFinishedFixture` and the serialization entries; `ConnorConvergence` stays active (`ConnorSolverMAP` uses it).
Nothing outside the plan's list had to move. The `vector_level1b` template went from `level_1b_info.i` to `level_1b.i` (`Level1bAverage`
needs it). The check that
active code uses nothing of it is `script/check_heritage_includes.py`, a row of `check_all.sh`; it was seen to fail on
a planted `#include`, `%base_import` and Python import.

**(d) `refractor.framework.heritage`.** The strategy executor, `configuration_interface`, `output/` and the
`LegacyConnorSolver` creator; their tests are `python/test/heritage_*_test.py` (names and snapshots moved, contents
unchanged). `heritage_test.py` checks the package doesn't import it. `rf.creator` and `rf.process_config` had been public only because
the executor imported them; refractor-muses uses both, so `framework/__init__.py` imports them itself until step 14 (DR8).

**Missed at step 2b:** Gperftools (question 45, item 5) is deleted now: `FindGperftools.cmake`, the find and the unused
`Gperftools_FOUND` definitions. No environment had it, so no build changes.

## 2026-12-26: F1 step 2a, the RT interface generator

**The generator is `script/rt_interface_generation`**, a subtree merge of `../rt_interface_generation` at `5223b2d`
with its history. First it was made to run with the maintained `fparser` (its old interface, `fparser.one`), which gave
a baseline; then it was ported to `fparser.two`: `fortran_model.py` reads the parse tree into the generator's own small
model, and all 30 output files stayed byte for byte the same. `python/test/rt_interface_generation_test.py` tests the
model and that nothing imports the old parser. Comment lines are dropped before parsing: they took most of the parser's
time (a run of the five scripts is 24 s, it was 55 s).

**The hand edits are in the templates and the scripts' options**, and the files in `lib/RadiativeTransfer` are the
output. What changed in them besides layout, the header line and the final newline:
* `lisparse_scaled_idx` and `rossthick_scaled_idx`, in the Fortran since the scaled RTLS kernels were added, are now in
  `Lidort_Pars`, `VLidort_Pars` and their base.
* VLIDORT's `.i` files got the edits LIDORT's had (`%shared_ptr`, `print_parent`), and the stray `/` before
  `%shared_ptr(FullPhysics::Lidort_Pars)` is gone. `print_to_string` is `Printable`'s everywhere.
* 2stream: `nlayers(int)` and `ntotal(int)` are `const int&` like the other setters.

`script/check_rt_interface.sh` regenerates and compares (a row of `check_all.sh`, seen to fail on a changed template);
`--write`, or `ninja rt_interface`, writes the files. The first order script no longer writes a serialization file.

**The rulings of 2026-12-13 that waited for the templates:**
* **31 (bug 203):** the BRDF supplements' `run()` (LIDORT, VLIDORT, 2stream) throws when the supplement reports a
  failure. It is reachable: LIDORT's and VLIDORT's refuse a total white-sky albedo that is not above 0 or is above 1
  (when it is asked for or used for scaling).
* **32 (bug 96):** a LIDORT or VLIDORT failure's exception has the check messages with their actions, or the
  calculation's message and traces, and nothing empty (`spurr_failure_message.{h,cc}`, hand-written, one function for
  both solvers). The full status stays in the master.
* **35:** every abstract class has a virtual destructor (54 classes: the types, `Spurr_Pars_Base`, the masters), with a
  generated test, `spurr_interface_types_test.cc`. Only `Spurr_Pars_Base` lacked one; the others had it from
  `GenericObject`, and now say so themselves.
* With them, for step 3: an accessor that returns a copy has no `const` on the returned type (`-Wignored-qualifiers`).

The input readers (`read_config`) also give a status that nothing reads (`*_inputstatus`); framework doesn't call them.

## 2026-12-26: F1 step 3, warnings

Measured first with all the plan's flags at once (`-fsyntax-only`, gcc 16, 554 files): 5,047 places, 1,970 of them in
library code, none in other projects' headers. `-Wsuggest-override` 2,809 (1,583 in the generated RT interfaces),
`-Wold-style-cast` 1,020, `-Wsign-conversion` 943, `-Wdeprecated-copy-dtor` 84, `-Wshadow` 72, `-Wconversion` 63,
`-Wfloat-conversion` 20, the others below 10. No wrong result found in the groups below.

* **Question 56**: `UNUSED(x)` converted by script to `[[maybe_unused]]` (580 places), both macros deleted. No sibling
  project uses them. In three files the script put the attribute into a comment above the variable (`-Wunused-but-set-variable` told).
* **`-Wshadow`**: renames only. Constructor parameters got framework's capitalized form (`Do_solar_sources`), so the
  keyword names of F5 don't change. `swig_type_mapper_base.h`'s one also belongs in the skeleton.
* **`-Wsuggest-override`**: at gcc's positions by script (1,226); the generated files by a last step of the generator,
  `mark_overrides.py`, which compares all the headers, because only the abstract interface's script knows what the
  two codes share.
* **`-Wdeprecated-copy-dtor`**: defaulted copies in `GenericObject`, `DoubleWithUnit`, `Spectrum`, `SpectralBound`,
  `IlsFunction`. The generated Fortran type classes can't be copied any more: a copy of one that owns its Fortran type
  would have freed it twice. Two tests copied one that doesn't own it.
* **`-Wcast-qual`**: `Printable` cast away `const`, which hid that `print` of `Spectrum`, `NamedSpectrum`,
  `RelativeHumidity`, `Logger`, `LogImp` and `LogTiming` wasn't `const`; it is now.
* **`-Woverloaded-virtual`** (ruling 34, the places read): `set` of the problem state classes hid each other's and
  nothing overrides one, so it isn't virtual any more. The `Observer` ones (a class overrides the overloads it needs)
  are by design, and only level 2 of the flag reports them; `-Wall` has level 1.
* Read on the way: `LRadDriver` allocated an array on every call because half of a comparison was missing. With it
  right, the path that sizes the same array for no Jacobian has to use Fortran order too.
* **`-Wold-style-cast`**: 962 casts by script (all `static_cast`), ten by hand, the generated ones in the templates. gcc's
  SARIF range for a cast is only its last token, so the script finds `(type) expression` on the reported lines.
* **`-Wconversion`, `-Wsign-conversion`**: 920 ranges by script with geocal's method, 17 by hand; 31 loop counters
  that only index a container are `std::size_t`. No bug found. New for the method: on a line with a tab, gcc's SARIF
  columns count the tab to the next multiple of 8, so a script must convert them (42 of 1,007 ranges were off).
  For a conversion inside a macro's arguments the range is the macro name's first letter, and the first version of the
  script put a cast around it (`static_cast<std::size_t>(B)OOST_FOREACH`, 325 places; it doesn't compile, undone). The
  text output has the right column there. Always compile after such a script, before going on.
  Adopted now, so `-Wconversion` needs no owner at the end of F2; `bugprone-narrowing-conversions` goes with step 5.
* Speed: the measurement compiles only the files with warnings and one source for each such header (106 to 140 of 554
  files, under two minutes in place of over six). The step ends with a full build all the same.
* **Bug 231** came out of the first full build: the SWIG interface had copy constructors for the Fortran types.
* **Done**: an incremental build of all of framework's files (904 steps over three builds) has no warning in framework's own code; the
  three `-Woverloaded-virtual` notes left are in SWIG's director code. 288 of 288 C++ suites, Python 2610 passed, 11
  skipped, 109 xfailed, no names lost. The warnings baselines are refreshed with step 4's build, which compiles everything.

## 2026-12-26: F1 step 4, clang-format

* The skeleton's `.clang-format` unchanged; `.clang-format-ignore` for `thirdparty/`, `bindings/`, `swig_rules/` (the
  shared rules' copy) and `lib/Support/boost/`. 918 of 937 files changed (72,000 lines), under a second to run.
* Checked that it is layout only: white space removed, every file is as before, except that clang-format sorts
  adjacent `using` declarations (two tests). `git diff --stat -- thirdparty` empty.
* The Lua registrations (145 files, one group each) are inside `// clang-format off`: formatted, `REGISTER_LUA_END()`
  ended up behind the last `]` and the next class was indented under it.
* `script/format.sh [--check]`, `ninja format`, `ninja format-check`, a real `format` row in `check_all.sh`; the RT
  interface generator formats its output, so `rt-files` still compares byte for byte.
* `.git-blame-ignore-revs` names the formatting commit (`git config blame.ignoreRevsFile .git-blame-ignore-revs`).
* **Clean build** (`check_all.sh --clean --update-baseline debug`, 888 files): 288 of 288 C++ suites; Python 2606 passed and
  7 failed, all `swig_smoke_test.py` on `IlsFunction`: the test helper took the copy constructor step 3 gave that abstract
  class for one with arguments, in the docstrings only a clean build writes again. Helper corrected, with a test; that file
  then gives 1259 passed, 2 xfailed (only it was rerun). **A header change needs a clean build before "done"**: step 3's incremental builds hid it.
* The debug warnings baseline is 118 places: Fortran, SWIG's own code, three `-Woverloaded-virtual` in director code and
  three in `lib/Support/boost/backtrace.cpp` (step 6 deletes it). The other configurations' baselines are refreshed at the
  phase end.

## 2026-12-26: F1 step 5, clang-tidy

* **Commits**: `235e07f5` (Support), `9ccaf9e5` (Interface, StateMapping), `ec6a4738` (Implementation), `0fe25983`
  (Heritage, Example), `edfbf03e` (RadiativeTransfer, the interface generator), `99721837` (the build area setting),
  `c9cf8261` (bug 234, range-for in place of `BOOST_FOREACH`), and the last round below with `.clang-tidy`,
  `script/lint.sh`, `ninja lint` and `check_all.sh`'s `clang-tidy` row. `maintain_1.12` is at `9e5d08bc` (bugs 230 to
  234 ported), not pushed.
* clang-tidy's `readability-redundant-string-cstr` fix is wrong where `.c_str()` cuts a string at its first NUL (HDF and
  Fortran text): five put back with a NOLINT.
* The first full build failed only on two `explicit` constructors that callers rely on, `Unit(string)` and
  `SpectralDomain(array)`: implicit again, with the reason in the header.
* **The last round**: the first run of all checks had 451 findings (`emplace` 220, designated initializers 91, member
  initial values 69, special member functions 32). About 390 by clang-tidy's fixes, the rest by hand. Classes that
  own a resource (`IlsFastApply`, `HdfFileGenerating`, `OutputHdfIteration`, `GlobalFixture`, ...) have deleted copies:
  nothing copied them. `NamedSpectrum::print` and `ExampleMetFile::print` hid their base's; they override it now. The
  ABSCO classes' private `swap`, which reads a table block, is `read_block`.
* Two traps: `modernize-use-default-member-init` leaves `Foo() {}`, which `use-equals-default` reports in the next run,
  so lint twice; and a nested class whose constructor is a default argument of the enclosing class (`NLLSSolverLM`,
  `NLLSSolverLM::Options`) can't have it defaulted (compile error).
* A lint started through the `../framework` symbolic link found no files, because the compile commands have the real
  path: `script/lint.sh` resolves both. `check_all.sh --style-only --lint` runs the style checks and the lint, no build.
* The C++ in `.i` files has `NULL` and two `typedef`s of the old kind; left, since F5 replaces the files.
* **Done**: clean build (890 files), 290 of 290 C++ suites (5 skipped), Python 2616 passed, 11 skipped, 109 xfailed; warnings
  baseline unchanged; `lint.sh` on 551 files: no findings; format, heritage, rt-files and ruff ok. Checks that wait are in
  `.clang-tidy`'s header: two for step 6, the others for F4 and F5.

## 2026-12-26: F1 step 6, `Exception` and `Printable`

* `fp_exception.{h,cc}` and `printable.h` follow the skeleton's. framework's own parts kept: "Must be less than" for an
  excluded maximum (bug 153), `range_check_inclusive` refusing a NaN, `no_gsl_abort`, `print_parent` (Python uses it).
* Derived classes (DR30): `TypeError`, `IndexException` (the skeleton's names), `ValueException` and `FileException`, each with
  the constructor from a string. The range checks still throw `Exception`: many check a value, not an index; F5 step 5a
  decides with the mapping to Python.
* `what()` has no trace; `stacktrace()` is bound to Python in the meantime (`FpException`). An exception the library throws
  reaches Python as a `RuntimeError` with the message only, so its trace can't be seen from Python until F5 step 5a.
* `lib/Support/boost` deleted. DR6's "double free when printing in Ruby" workaround isn't in the code any more: nothing to do.
* `std::stacktrace` with `-lstdc++exp`, `--exclude-libs` (no `__glibcxx_backtrace` symbol exported);
  `-DREFRACTOR_STD_STACKTRACE=OFF` forces Boost.Stacktrace (tried on a small program only, not a full build: phase end).
  The first trace in the debug build from Python: 1.6 s and 170 MB, nothing after (geocal: 200 ms, 59 MB). It is only paid
  when the text is asked for.
* `Observable`'s constructor is protected, not private: `T` is what the observers are told about, not always the derived class.
* The full run found two tests that needed the old text (`planck_test.cc` matched the empty line before the trace).
* **A formatting fault of step 4**: the first function after a Lua registration was indented as if it continued it, in 98
  files. `StatementMacros: [REGISTER_LUA_END]` cures it; a commit of its own, layout only.
* **Done**: clean build (890 files), 290 of 290 C++ suites (5 skipped), Python 2616 passed, 11 skipped, 109 xfailed, every row of `check_all.sh debug` ok.

## 2026-12-26: F1 step 7, the configuration header

* `refractor_config.h` was a symbolic link to `fp_config.h`; it is the one real file now (the SWIG module's start-up code
  needs `<module>_config.h`), and `fp_config.h` is gone. refractor-muses uses neither. It defines `SWIG_MAPPER_NAMESPACE`,
  `SWIG_HAVE_BOOST_SERIALIZATION` and the rules library's two names for them; the definitions on the two targets' compile
  lines and the copies in three files are gone.
* `HAVE_FEENABLEEXCEPT` and `HAVE_LUA` stay on the compile lines (step 9 has the directory-wide definitions). No `HAVE_*`
  selects SWIG modules here, so geocal's trap (modules dropping out silently) doesn't apply.
* `FeDisableException` was inline in an installed header and tested `HAVE_FEENABLEEXCEPT`, so outside framework it did
  nothing: moved into the library, with a test. `CXX_PYTHON_RULES_NB_PACKAGE` comes with the extension module (F5).
* **Done**: clean build (892 files), 291 suites, Python 2616 passed, 11 skipped, 109 xfailed, every row of `check_all.sh debug`
  ok; a program outside framework compiles against the installed headers without a definition, links and runs.

## 2026-12-26: F1 step 8, the serialization macros

* `script/serialize_macros.py` (the skeleton's): 674 changes in 486 files, the RT generator's templates included (the generated
  files then come out the same as converted). By hand: `FP_OBSERVER_SERIALIZE`, `state_mapping_basis_matrix.h`, three
  test classes in `observer_test.cc`.
* `script/check_engine_names.py` with framework's list of ten files that may name Boost; a row of `check_all.sh`
  (`engine-names`, with the quick checks).
* **Golden archives byte for byte** (`fresh_write`, `rewrite_identical` and the eight fixtures). The docstring files are the
  same but for one entry of a private `serialize`.
* **Done**: clean build (892 files), 291 suites, Python 2616 passed, 11 skipped, 109 xfailed, every row of `check_all.sh debug` ok.

## 2026-12-26: F1 steps 9 and 9a, CMake targets and the C++ SDK

* **Targets:** `refractor`, `refractor_test_objects` (now made in `lib/`, where its sources are),
  `refractor_build_options`, `refractor_sanitizers`, `refractor_wrapper_sanitizers`, `refractor_thirdparty`,
  `refractor_lua`; no directory settings or `PARENT_SCOPE` lists but `swig_rules/`'s own (shared, F5 deletes it).
  Imported targets for all but the RT libraries, which stay library files behind `refractor_thirdparty`.
* **Shown to change nothing:** each of the 893 objects has the same flags (but `-fno-openmp`, now Fortran's only; Python's
  and numpy's headers as system headers; an unused include directory), and the 60,410 exported symbols, the libraries
  each binary needs, and the 883 SWIG output files are identical.
* **Not `FILE_SET HEADERS`** (the plan asked for it): installing one puts `include/refractor` itself on the user's
  include path, against question 64's `refractor/x.h`.
* **`test/sdk_consumer`** found, each fixed: 78 files including framework's own headers as `<x.h>`; installed headers
  that need test-only headers; three that only compile in a SWIG wrapper (now in `share/refractor/swig`); no way for the
  linker to find LIDORT and libgfortran (`-rpath-link` in the package; conda's `LDFLAGS` hide it). It fails on a package
  without `find_dependency(GSL)`, with `include/refractor` exported, and with an absolute path. It passes with clang.
* `check_all.sh` rows `sdk` (every build) and `editable` (question 45 (2)); `ci_local.sh nobindings` (45 (1)); the options
  with no configuration have their reasons in `ci_local.sh` (45 (3), (4)).
* **Checks:** debug clean, every row ok (892 files, 291 suites, Python 2616). clang16: SDK, Python (2612) and golden ok; one
  C++ test failed, `fp_exception/range_check_caller` (gcc and clang differ on the line of a macro's argument; the test
  fixed), and new warnings since step 2b (Boost.Test's `__COUNTER__`, off for clang; two deprecated copies, fixed in step
  10; one shadowed name). nobindings: C++, SDK and golden ok, its first warnings baseline written.

**Question 43, `_FORTIFY_SOURCE=2` in Release, timed** (best of 5, the Dec 25 library against one with steps 9 and 10):
the forward model +0.5%, Python -1.0%, `absco_hdf/timing` +3.4%, `ils_instrument_timing/timing` +3.0%, the rest within
1.5%. Then the same source with and without the option, run in turn: `absco_hdf` 0.0% (12 each), ILS +1.3% (8 each; the
ranges overlap), forward model +0.5% (3 each, inside the spread). `absco_hdf`'s 17 ms were
not a slowdown: the Dec 25 source (`6574d03b`) built again and run in turn with the new one gives +0.7% (3 ms, 2 of them the
program's start), ILS +2.3% (of which the option about 1.3). Runs of short tests taken an hour apart differ by 3%:
compare them in turn. Whether the option stays is with the maintainer.

## 2026-12-26: F1 steps 10 and 11, class design idioms and thread safety

* **`#pragma once`** in every header of `lib/` and the RT templates (`swig_rules/`'s are shared and keep their guards).
* **Rule of zero:** 370 `~X() override = default;` removed, and the empty bodies in the Lua and OSS classes. Kept where the
  class has its own copy operations. The script that did it missed the four class templates among those (`ArrayAd`,
  `ArrayAdWithUnit`, `ArrayWithUnit`, `AutoDerivative`); clang-tidy's special-member check found them, put back.
* **The Blitz copy rule** pinned by `array_ad/swap_by_value`. Nothing in `lib/` sorts, swaps or erases array holders by value.
* **`GenericObject`'s copy is protected** (the skeleton's form). **`[[nodiscard]]`** on `serialize_read*`, in the shared
  `swig_rules/lib/serialize_function.h` as the skeleton has it; two tests ignored the result.
* **`const_cast`:** `Observable`'s lists are `mutable`, the Absco grid pointers `const double*` (`wn_extent` too, a virtual
  function: release note), `AbscoInterpolator` holds a `const Absco`. What is left goes to GSL, `std::stacktrace` and
  Fortran functions that take non-const pointers, and two tests.
* **`namespace std` overloads:** the reason is at the top of `auto_derivative.h`.
* **Step 11:** "Thread safety:" in the four classes with a static timer, `AccumulatedTimer`, `Logger`, the two Connor solvers
  (`rcond` is static but never changed), `SpurrRt` and `RayleighGreekMoment`; "Threads" in the README. Bug 235 found.

## 2026-12-26: F1 steps 12, 12a, 12b and the first 12c, packaging and programs

* **`pyproject.toml.in`** at the top and in `bindings/python`, filled in by CMake in the build directory, where pip then
  installs from; both `setup.py` deleted. The setuptools backend can't read the number from `CMakeLists.txt` by itself, so
  the file is generated, not `dynamic`. An editable install has a link to the source's `python/` there.
  `refractor.framework.__version__` added.
* **Licences** in the `.dist-info` and `share/licenses/refractor-framework` (`thirdparty/` in it: VLIDORT's, the first order
  code's, LAPACK's and the GPL 3, for the RT codes a build installs). LIDORT's and 2stream's sources name a GNU licence but
  have no text of their own; `l_rad_fortran` has none.
* **`librefractor.so.2`** (`SOVERSION`).
* **Programs:** `run_rf_config` (module in `heritage`), `create_solar_tables` (new subpackage `programs`). `bin/` and
  `support/` are gone.
* **`create_solar_tables`** (12b): bands on the command line. The old script's SOLSPEC value was right and its unit wrong
  (the file is W/m^2/micron). The absorption's lines are
  where `l2_solar_model.h5` has them, but some depths differ by up to 0.04: that file was made from
  `solar_merged_20160127.108`, which isn't in framework. Without "planck", which was a stub. The table now ends at the last measured point.
* **`script/hdf5_summary.py`** (12a), git's textconv driver, `make -C env git-hdf5-diff`. Also tried: a netCDF file, and a commit
  whose LFS object can't be fetched (git stops; `--no-textconv` is the way out). h5py, not netCDF4.

## 2026-12-26: F1 steps 12c (directory names) and 13, data in the package

* **`python/test` is `python/tests`** (the notes keep the old name; `env/*/pixi.toml`'s comments change with step 14's
  environment update). `support/` went with step 12b.
* **Data:** `input/common/input` and `input/cross_sections` are installed by pip as `refractor/framework/data`, so
  `pip uninstall` removes them. `refractor.framework.input.paths.input_path()` finds them (`REFRACTOR_INPUT_PATH` first);
  the absorber creators take the name from there. An editable install makes links in the source's
  `python/refractor/framework/data` (ignored by git), since the package is there.
* The loop over `input/{fts,gosat,oco}` went: those directories don't exist.
* The supplement's activation script still sets the variable to the old directory: §9 has the row.

## 2026-12-27: F1 step 14, the package's namespace

* **`__all__`** in every module; the `__init__.py` blocks are generated: `script/update_init.sh`, `make -C env update-init`,
  `--check` as `check_all.sh`'s step `init` and in `python/tests/init_test.py`. `mkinit` doesn't look into subpackages, so
  the top level's names from `director` and `input` are in its tail by hand; the tests compare them with the modules.
* **Namespace:** 827 names before, 779 after, none new but `__private__`, no other type or defining module changed. Gone: the
  configuration layer's names (in their subpackages), leaked modules and loop variables, `VersionError`, `source_version`,
  `binary_version` (`version_util`), `input_path` (`input.paths`). `import refractor.framework` loads 884 modules (950) and
  none of netCDF4, matplotlib, scipy, h5py. `rf.director`, `rf.input` stay.
* `load_config_module`, `find_config_function` and `process_config` are reached from refractor-muses only by
  `tests/unit/raman_effect_test.py`, which goes or is rewritten with `omi/config` (DR8, §9).
* **`read_shelve(f, run_init=False)`** (DR36's F1 part). The key has the file's size too: a file changed twice within the
  clock's tick kept its modification time in the test.
* **`script/no_optional_packages`**, `check_all.sh`'s step `no-optional`: blocks matplotlib, netCDF4, scipy, h5py, jsonpickle.
  `LoadValuesFromHDF` imports netCDF4 when it runs, so the factory does without it.
* `ruff.toml` (new) only allows the imports in the package's `__init__.py`; the rules are F7's.
* The comments in `env/*/pixi.toml` that named `setup.py` and `python/test` are corrected; each environment takes them at
  its next `update-env`.

## 2026-12-27: F1, the phase-end checks

* **The installed CMake package of a Lua build** didn't link: the Lua headers it installs use luabind, which the exported
  target doesn't name (`check_all.sh`'s `sdk` step, added after the last Lua build). `RefractorConfig.cmake` now finds Lua and
  Luabind (`FindLuabind.cmake` installed beside it) and adds them.
* The Lua build has a warnings baseline: 385 kinds, 274 of them in `lib/Lua` (kept compile only).
* **The buffer checks (`_FORTIFY_SOURCE=2`) stay in Release builds** (the maintainer, 2026-12-27; handoff question 43).
  Measured: `ils_instrument_timing` +1.3%, `absco_hdf` 0.0%, the full forward model +0.5%, within the spread between runs.
* **Rulings of 2026-12-13 that no numbered step held**, found by the plan review and carried out: handoff questions 29,
  30, 36 (the function casts), 38, 40, 48, 50 and 57, triage T11, T12, T16, T19, T20 and T22, and bugs 66 and 84 (step 2a's).
  Written and tested in a separate working copy, as the checks were running here.
  - Bug 211: `OssForwardModel`'s Jacobian by the state vector agrees with finite differences for the temperature, the skin
    temperature, the emissivity (`xk_em - xk_rf`), the reflectivity and O3, linear and logarithmic. By H2O OSS's own derivative
    differs from its radiance's by up to 4% at a few channels (the test allows 5%); the cause was not looked for.
  - Bug 193: VLIDORT's own `vfzmat` and the driver agree in every slot but (3,4), where the driver had the wrong sign. Fixed.
  - Question 30: C++ reaches a Python override for the leads tested. Not routed: `Absco`'s three size functions and
    `stacked_pixel_range`, all calculated from functions that are. What did fail is the other way round: a function that
    Python does *not* override, declared only in the `.i` of a base class that isn't a director, calls itself without end
    (bug 236, and the first half of 106). `script/director_virtual_check.py` now checks for this too.
* **The canary `newest`** (Boost 1.93) fails in `golden_archive`, `golden_archive_fixture` and three Python tests: Boost writes
  archive library version 21 in place of 20. The 415 archives that differ are the same as XML, and the old ones read
  correctly (`env_update_third_party_checks.md`).
* **The late fixes** are `b76dbdcc` and `424a0430`. The sanitizer build of them: all C++ suites, 2679 Python tests, no
  report. The new `directors` step can't load a sanitizer build's library and is left out there (`8383207a`).
* **On the final tree** every configuration passes its clean build and tests, but for the canary (Boost 1.93's archive number
  only). Coverage `coverage_f1_end_2026-12-27.md`. `REFRACTOR_STD_STACKTRACE=OFF` builds and passes the exception tests.
  `PIP_DEVELOP_MODE=ON` was run through CMake for the first time and works; so does going back to OFF.

## 2026-12-29: review pass 1, the fixes checked and the backports

* **Configurations** (clean builds, the tree of the batches): Release, OSS, minimums, asan and the style checks pass. Lua and
  multi-view failed in tests only: the Lua configurations calculate the CO2 a priori with the new `frac_year`, the saved ones
  keep the old values (compared to 2e-5 now), and two new Python tests used wavenumbers the reduced ABSCO tables don't have.
  A test meant for every configuration has its wavenumbers in 13139.14 to 13149.13 cm^-1, with the ILS narrowed.
* **Bug 319** was behind the three tests that jumped for a state moved by 4 ulp. The maintainer ruled the nearest row
  (2026-12-29). After it a move of 4e-16 in the dispersion changes the radiances by 8e-12, before by 1e-4.
* **Boost's templated test cases** (`BOOST_AUTO_TEST_CASE_TEMPLATE`) break the ctest list of suites
  (`unit/test_all_list`): write a template function and a plain case that calls it.
* **The approved backports are on `maintain_1.12`**, `2320e65c` and `bf3bc023`, not pushed. 235 of 235 tests pass. 20 of the 25
  new cases fail without the fixes; the other five guard what was right. On that branch `test_all` loads the *installed*
  library: `ninja install` before running it.
* **The review of the backports** (Fable, read only) found the port right and one gap, on both branches: `NLLSSolverGSL` called a
  rejected first step `SUCCESS` when the tolerance was larger than the step. Fixed, with a test. Left on 1.12:
  `PythonFpLogger` raises for a message that isn't UTF-8, and the GSL solvers leak their workspace when the forward model throws.
  Left on both: `AbscoHdf` takes a table whose `Broadener_Index` has two entries as one without a broadener.
* The 12 build directories, environments and the source copy of 1.12 are deleted (the maintainer approved it, for when the backports were done).
* **Review pass 1 was accepted by the maintainer (2026-12-29)**, with the deletion of three unused files:
  `script/usercustomize.py` (added in 2021, never used), `link-absco.sh` (`ABSCO_DIR` does what it did) and the expected
  values `test/unit/data/expected/absorber_absco/config`, which no test reads. Phase FD started the same day.

## 2026-12-29: Phase FD, state at the end of the afternoon (none of it built and tested yet unless said)

* **FD0 is ruled: plain inheritance (form C)**, the maintainer, 2026-12-29. **FD1 (`58a3d7f0`) and this change (`1fdcfdc9`) are
  committed.** Debug build 27 minutes, all C++ suites and Python tests (2767 passed), the SDK, headers, director and style checks. Of the
  regenerated golden archives only the two of `RadianceScalingSv*` differ as XML; the others only in class versions. The 8 configuration
  fixtures stay as archives of version 0 (`known_byte_differences` 8), to be regenerated once, at the end of Phase FD.
* **Written in the scratch worktree** `framework-build/fd0_framework`, one TEMP commit for each step on top of those two (to be carried
  over as real commits, then `git worktree remove`): FD2; the gradient size check and B15 of FD1; FD3 steps 1 to 3; bug 316; `LinearInterpolate`'s
  storage (FD7); the test of a shrinking state (JPL #63). Only syntax checked, but for what follows.
* **The gradient size check** (Release, a small benchmark on a busy machine, best of several): written inline, the error message
  made `a * b + a` up to 30% slower for long gradients; as a cold function that isn't inlined there is no difference to measure.
  A forward model is still to be timed.
* **`LinearInterpolate`**, a million points, Release: 160 MB to 24 MB; construction about 300 to 23 ms; random access about 1400 to 250 ns,
  in order 100 to 41 ns; the same sum. The version 0 archives of its test were written by the old code.
* **`from_x_subset` and the two others** give refractor-muses' matrices exactly (800 random cases against its source).
* **FD3**: `AbsorberXSec` already notifies its observers, bug 29's reading is already in `apply_effect`, and the creators already give the
  profiles the clear pressure (review pass 1, batch 6), so a Gaussian aerosol keeps the clear levels under a cloud.
* **The machine is shared with the MAIA Level1 session** (agreed 2026-12-29): its sanitizer run beside this build; then its end-to-end test
  (most of the 31 GB), which starts when told that this build and its tests are done; then framework's second build when it says it has ended.
* **JPL's `master` hasn't moved since 2026-12-08** (the maintainer, 2026-12-29): `jpl_master` stays at `87ebc1d9`, already merged, and FD4
  and FD5 start from it.

### Written in the scratch worktree after that (2026-12-29, 16:30 to 17:15; syntax checked only)

* **The second run of the touched suites (69) found two faults, fixed in the main tree:** a component detached with
  `Keep_state_when_removed` kept derivatives of the old state's size, which is JPL #63's failure in the way refractor-muses would meet it
  (the values and covariance stay now, the derivatives go); and two tests were wrong (the fixture's atmosphere comes from an archive written when it was in
  both observer lists, so a new one is made; a state vector's destruction leaves its components attached, which attaching again refuses).
* **FD4:** DR13 and DR14; DR11 and Q38's documentation; bugs 27 and 166 (the spectrum effects keep their two arguments, since
  Python classes override `apply_effect`: the Jacobian is dropped before and after each effect); the RT settings in archives (ANALYSIS decision 5).
  **Mixed solar and thermal is documented, not refused** (label sr^-1): the maintainer's to confirm at the phase end.
* **FD5:** DR17; DR15; DR16 (`OpticalProperties` with `WRT_RT` and `WRT_INPUT`; LSI and PCA share `OpticalPropertiesPacked`; initializing twice kept
  the first totals, fixed; A12 (a) fixed); DR18 (Python keeps the form with eight arguments; Lua has `create`, so whether luabind passes
  `nil` doesn't matter); DF12 (one place for `SpurrRt`'s optical inputs; the driver's own `reflectance_calculate`, used by tests, stays).
* **FD7:** DR26, DR28, DC9's test, bug 75 as a documented rule with its test. **DC6:** components archive their own part of the state.
* **FD8:** `script/rename_spec_index.py` with its test; to be run last. With it, ten files at the most critical places compile.
* **Left:** building and testing all of it, the golden archives, the timings (gradient check, DR15, DR16, A5) in Release, the rename,
  `AtmosphereLegacy`'s removal, the fixtures, the phase-end checks and the review. The geometry type (decision 7) waits for James McDuffie.

### The first full run of both groups (2026-12-29, 17:45)

* The first group is committed (`06fdd02c` to `5c561666`, seven commits). The second group's C++ run: 291 of 298 suites; Python: 230 failures,
  nearly all one cause. Found: bug 321; dropping the Jacobian (bug 166) failed without sample indexes; bug 320 before that.
* **SWIG and pure virtuals:** making a function pure in an interface's `.i` file needs its declaration in the `.i` file of every concrete class, or SWIG
  makes them abstract without an error ("Warning 403", "No constructor defined" in Python). After such a change compare the classes
  named by "Warning 403: Class ... might be abstract" in the build's log with those of an earlier log.
* `AtmosphereLegacy`'s values were stored in a run that also compared them with it (1e-10), then it was deleted.

### The second group is committed (2026-12-29, 18:10)

`ec83349c` to `4b3d6017`, sixteen commits, one per step, after a tidy-up commit. Not pushed. Before them:
* C++: 297 of 298 suites, then the last one after its test was corrected (the test's mistakes, not the library's). Python: 2787 passed, two
  tests corrected (`alt_grid` on pure sigma levels doesn't depend on the surface pressure since bug 30's fix; one class less without a
  readable instance) and rerun with their files.
* Golden archives: 65 rewritten; the old one and the new one of each give the same XML when read and written by the new library.
* Only the last commit was built and tested as a whole: the ones between come from the steps' own trees and weren't built one by one.
* `check_all.sh` found a virtual (`StateMapping::copy_if_stateful`) that Python subclasses don't reach. It is recorded as meant in
  `director_virtual_check.py`: a Python mapping is shared, as before.
* A deleted header stays in the environment after `ninja install` and fails the `sdk` step: delete it from `include/refractor` by hand.

### The review, the numbers and the timings (2026-12-29, evening)

* **Review:** `review_fd_2026_12/README.md`; bugs 322 to 327, committed in `160fb2d2` to `ccad7303`. The check of the fixes by a session that
  wrote neither them nor the reviews found five faults in the first version of them.
* **A trap met three times that day:** an empty `ArrayAd` (`ArrayAd()`) has `number_variable() == 1` and isn't constant. Whatever takes the
  size of a Jacobian from an array that may be missing has to look at `rows()` first. Making the default constructor constant would
  end it; not done in this phase (a change of the archives and of a value type), for the maintainer.
* **Numbers:** the radiances and Jacobians of the eight example configurations, full ABSCO tables, Release, before the phase and after the
  rename (before the review's fixes): up to 2e-4 and 1% apart, all of it from `IlsTable`'s nearest row (`72d36e60`, bug 319, whose
  commit is later than the library kept as "before"). With the old choice of the row preloaded over the new library the difference is
  exactly 0 in all eight.
* **Timings** (Release, before and after in alternation, 4 runs, the best; the same test data for both):

  | Workload | Before (s) | After (s) |
  |---|---|---|
  | `standard_forward_model_timing/timing` | 34.20 | 33.71 |
  | the same from Python | 33.97 | 33.53 |
  | `l_rad_rt_lambertian/l_rad_timing` | 8.82 | 8.08 |
  | `atmosphere_standard_jac/optical_depth_timing` | 5.65 | 4.97 |
  | `ils_instrument_timing/timing` | 1.51 | 0.90 |
  | `lidort_rt_lambertian_compare` | 1.41 | 0.80 |
  | `absco_hdf/timing` | 0.47 | 0.47 |
  | `connor_solver` | 0.33 | 0.33 |
  | cheap calls from Python | 1.82 | 1.88 |

  Nothing got slower beyond the noise. The gains of the C++ cases are about the same 0.5 to 0.7 s in every case that uses the fixtures and none in the two that
  don't, so they are in the start, not in the calculation: reading the Lambertian fixture takes 0.62 s and 216 MB where it took
  1.5 s and 576 MB (`LinearInterpolate`'s storage, FD7).
* **The fixtures** are regenerated (`3c25237c`). Against the old ones: the CO2 a priori by up to 1e-5 (review pass 1's tropopause fix), observers no longer
  archived, `m / s` for `Meters Second^{-1}`.
* **The Lua variant** (`87b8bc10`): `AbscoHdf` and `AbscoAer` were held in Lua as `GasAbsorption`, so the shared configuration couldn't make its
  absorber since DR17. All its suites pass now. **Lesson:** a change of an argument's class needs the Lua build's tests, not only its
  compiling. After deleting a header, delete it from the Lua environment as well (the `sdk` step).

### The final checks (2026-12-30, night)

* **Sanitizers** (address, undefined; Debug): 298 of 298 C++ suites, Python 2781 passed, 110 skipped, no report. The `sdk` step failed first:
  the prefix still had the headers of five deleted classes (`atmosphere_legacy.h`, four `optical_properties_*`). The Release prefix had
  the same five, the Debug one four that its build no longer installs. Removed (each is in git's history), and `sdk` run again passes.
* **Clean check** (`check_all.sh --clean debug`): build, install, warnings, `sdk`, 298 C++ suites, Python 2793 passed, the variant without the
  optional packages: ok. Three findings of ruff and clang-tidy in tests written the evening before, fixed; style and lint run again: ok.
* **Long tests** (`L2_FP_REALLY_LONG_CHECK=1`, full ABSCO tables, Debug, 295 of 298): `nonuniform_lsi_rt/stokes_and_jacobian` fails as known (bug 124);
  `standard_forward_model` and `connor_cost_function` differed from expected files of F0 step 9 (`58e24942`). The largest differences, of the largest
  value of each array: radiance 2.1e-4 and Jacobian 1.6e-3; residual 9.1e-3 and Jacobian 2.3e-3. **Told apart, all of it from changes made on purpose before
  or beside the phase:** `IlsTable` without extrapolation (`9176c78e`), its nearest row (`72d36e60`) and the a priori's tropopause fix in the
  renewed fixtures. With the two `IlsTable` changes undone in a preloaded library and the old fixtures, both cases pass against the old files; with only the
  row undone, the program from before the phase and the one after it differ from them by the same numbers. The two expected files are renewed.
* **Lesson:** a change that renews snapshots has to renew the long cases' expected files as well. Review pass 1 (`9176c78e`) didn't, and nothing that runs by default says so.

## 2026-12-30: Phase FD accepted; before F2

* **Rulings:** the plan's §0, two rows of this date (FD's five items; no review added, three lines instead).
* **A miss at Phase FD's end:** §4's phase-end rule names the clang build, and the configurations nobody builds at least once per phase. FD's end had
  Debug, Release (build, numbers, timings), the sanitizers and Lua; clang, OSS, multiview, minimums, nobindings, coverage and newest dated from before it. They run
  now (`ci_local.sh release multiview minimums lua oss clang16 nobindings coverage newest`), before F2 changes anything, as F2's baseline.
* The headers of the five classes FD deleted were removed by hand from every environment: `ninja install` leaves them.
* **F2, "Before starting", counted today** in `lib/`, `bindings/`, the test driver and CMake (lines, includes and comments among them): `lexical_cast` 26,
  `boost::bind` 21, `boost::function` 39, `filesystem` 75 (some already `std::`), `posix_time`/`gregorian` 29, timers 26, `noncopyable` 15, `any` 11,
  `spirit`/`phoenix` 6 (`unit.cc`), `lambda` 3 (`output.h`), `geometry` 4 (`level_1b_info.cc`), `units` 1 (`unit.h`), `M_PI` 9.
* **Drafts of F2's steps** (scratch worktree `../framework-build/fd0_framework`, on `84f22b77`; they come here one library at a time when the
  configurations have ended). Hand-written replacements, for review pass 2's reading list, and how each was compared with Boost's: the unit parser
  (`unit.cc`; 457,000 strings, same units bit for bit and same messages); the spherical distance (`level_1b_info.cc`; 2 million pairs, 8e-15 relative);
  `Time` (`fp_time.cc`; 1 million times, conversions, day and year fractions and text identical; 600,000 strings, never a different time and nothing
  new accepted); `ProgressDisplay` (60,000 displays, same text); `TemporaryFile` (`mkstemp`); `string_util.h`; number parsing in `log_timing.cc`.
* **Ruling (maintainer 2026-12-30), `Time.parse_time`:** what Boost's parser misread silently (a time zone offset, a negative hour, an hour, minute or
  second out of range), month names and separators other than `-`, `/` and `:` are refused with an error that shows the string. Kept: a blank for the
  `T`, no `Z`, text after the `Z` ignored, single digits, no minutes or seconds, `/` in the date, `24:00:00`, second 60.

## 2026-12-30: Phase FD's missed configurations, F2's baseline

`ci_local.sh release multiview minimums lua oss clang16 nobindings coverage newest`, on `84f22b77`, 07:17 to 12:21 (`../framework-build/fd1/ci_rest.log`):

| Configuration | C++ | Python | Other |
|---|---|---|---|
| release | ok | 2790 passed, 101 skipped | ok |
| multiview | ok | 2786, 105 | ok |
| minimums | ok | 2786, 105 | ok |
| lua | ok | (no pytest row in the log) | ok |
| oss | ok | 2789, 102 | ok |
| clang16 | ok | 2788, 103 | 4 new warnings, below |
| nobindings | ok | (no pytest row in the log) | ok |
| coverage | ok | 2786, 105 | no warnings baseline for this configuration (never had one) |
| newest (canary) | `golden_archive`, `golden_archive_fixture` fail | 2784, 105, 2 failed | the archive number of Boost 1.93, as at F1's end |

* `newest`'s two Python failures are `test_golden_shelve_fresh_write` and `_rewrite_identical` for `pressure_sigma.json`, one byte: the same archive number.
* **clang's four new warnings**, all in code changed since the last clang build. Fixed before F2: `SampleGridImpBase` and `ObservationSvImpBase`
  defaulted a copy constructor that can't exist, `InterpolatePoint` didn't declare its copy. Accepted, into the baseline:
  `AerosolOptical::notify_remove` hides the other overloads, as `AtmosphereStandard`'s does.
* coverage's Python tests took 6046 s, 3310 s on average before. Reason not looked into.
* The comparison files of Phase FD in `../framework-build/fd1` are deleted (approved 2026-12-30).
* **Coverage** at Phase FD's end (C++ tests alone, hand-written): **94.6%** of 26,699 lines, 93.0% at F1's end. `coverage.sh` had counted the objects
  of the sources FD deleted (89.9% with them) and stopped on merging an older Python result: it now deletes both. The Python part wasn't measured again.
* **From geocal's session (2026-12-30), for F2's review:** the golden archive tests can pass with Boost 1.92 and 1.93 both if the comparison blanks only the
  archive header's library version (20 or 21), as cxx-python-skeleton's `lib/archive_test_support.h` does (`same_archive`, its commit `ad711f9`, not pushed).
  Here it would serve `golden_archive_test.cc` (`fresh_write`, `rewrite`, the fixtures) and `swig_shelve_test.py`. Not done; the `newest` canary fails until then.
  Also: pixi refuses an environment reached by another path than the one it was made through (matters only if `framework-build` moves).

## 2026-12-30: Phase F2, Boost to `std`

`7e59762b` to `581826de`, one commit per library, each compiled on its own (98 files, 1350 lines in, 612 out, tests included).

* **Replaced:** Spirit, Function/Bind/Lambda, Any, `lexical_cast`, `noncopyable`, Geometry, DateTime, Timer, Filesystem, StringAlgorithms, Range, Assign;
  `M_PI` is `std::numbers::pi`. The hand-written replacements, for review pass 2's reading list, are in the section "Phase FD accepted; before F2".
* **Still Boost, for later phases:** `shared_ptr`/`weak_ptr`, `optional`, `array`, `rational`, `operators`, serialization and archive, iostreams, `core/demangle`,
  stacktrace, test, and `boost::function` in `lib/Lua/register_lua.h`, where luabind needs it.
* **Linked:** `readelf -d librefractor.so` shows only `libboost_iostreams` and `libboost_serialization` (`filesystem` and `timer` before too).
* **Changed for a user:** `Time.parse_time` refuses what it misread (`RuntimeError` with the string); `RELEASE_NOTES_2.0.md` has it.
* **Python API:** the names snapshot is identical; the full one differs only in docstrings (deleted copies, the `std::chrono` type in `Time`).
* **Found by the phase's own checks and fixed** (`581826de`): `Time`'s conversion compared a NaN, which raised a floating point exception; seven clang-tidy findings.
* **`fp_time` with `TZ`** Pacific/Kiritimati, America/St_Johns, Pacific/Pago_Pago and UTC, after that fix: all pass.

### The phase-end checks (on `581826de`)

| Configuration | C++ | Python | Other |
|---|---|---|---|
| debug (incremental; the clean build before the last fix had no new warning) | ok | 2793 passed, 98 skipped | no-optional, format, rt-files, clang-tidy ok |
| release | ok | 2790, 101 | ok |
| lua | ok | (not run in this configuration) | ok |
| clang16 | ok | 2788, 103 | ok, no new warning |
| nobindings | ok | (no bindings) | ok |
| multiview | ok | 2786, 105 | ok |
| minimums | ok | 2786, 105 | ok |
| oss | ok | 2789, 102 | ok |
| coverage | ok | 2786, 105 | no warnings baseline, as before |
| asan (address, undefined) | ok | 2781, 110 | ok, no new warning, no sanitizer report |
| newest (canary) | `golden_archive`, `golden_archive_fixture` fail | 2784, 105, 2 failed | Boost 1.93's archive number, the same four as before F2 |

* **Long tests** (full ABSCO): 300 of 301 suites; `nonuniform_lsi_rt/stokes_and_jacobian` fails as known (bug 124), 20 failed checks before and after F2.
* **Timings** (Release, before and after F2 in alternation on an idle machine, 4 runs, the best, in seconds): nothing got slower beyond the noise.

  | Workload | Before | After |
  |---|---|---|
  | `standard_forward_model_timing/timing` | 33.88 | 33.10 |
  | `l_rad_rt_lambertian/l_rad_timing` | 8.17 | 7.91 |
  | `atmosphere_standard_jac/optical_depth_timing` | 5.07 | 4.86 |
  | `ils_instrument_timing/timing` | 0.93 | 0.94 |
  | `lidort_rt_lambertian_compare` | 0.78 | 0.74 |
  | `absco_hdf/timing` | 0.45 | 0.45 |
  | `connor_solver` | 0.31 | 0.31 |
* **Coverage** (C++ tests alone, hand-written): 94.6% of 26,977 lines; 94.6% of 26,699 at Phase FD's end. The Python part wasn't measured again.
* **Numbers:** radiances and Jacobians of the eight example configurations (full ABSCO, Release), the library from before F2 against the one after: difference
  exactly 0 in all eight.

## 2026-12-31: Phase F2 accepted; Phase F3, `std::optional` and `std::array`

* **Rulings (maintainer, 2026-12-31):** F2 is accepted; the golden archive tests leave out the archive header's library version; the scratch copies of FD and
  F2 are deleted (`fd0_framework`, `fd0_skeleton`, `fd0_skeleton_build`, four local tags, F2's old library; the patch of FD0's sample stays in `framework-build/fd1`).
* **Archives across Boost versions:** `lib/Support/archive_test_support.h` (`same_archive`, from cxx-python-skeleton) in `golden_archive_test.cc`, the same in
  `swig_shelve_test.py`, where the archive can also be inside a pickle or the base64 text of a `.json`. The generator leaves a file alone that differs only there.
* **"Before starting", counted in the tree:** `optional` in 10 files, all of them `stacked_pixel_range` and the RT's progress message, none of them serialized;
  `array` in `Unit::base_unit_powers` (serialized) and `Constant::solar_distance_param`. Missing from the corpus and added with Boost's types first: a set
  `optional<int>` and an array of 11 rationals. No code was unchecked before a dereference.
* **Different from the plan:** the `double` typemap for size 7 isn't needed, `solar_distance_param` isn't in any `.i` file. `Unit.base_unit_powers` gave Python an
  opaque pointer; it is a tuple of `fractions.Fraction` now, by a typemap in `unit.i`, not `std_array.i`, whose elements would have been opaque too.
* `boost::none` stays in `lib/Lua/luabind_object.h`: luabind's own interface returns a `boost::optional`.
* **Debug, clean** (`05292836`): every step ok, 2796 passed and 98 skipped, no new warning, no clang-tidy finding, golden archives unchanged.
* **A miss, found 2026-12-31 when the plan's steps were listed:** FB's first cheap round, due after FT8 and before F0 step 9, has no record as a step.
  Done on the way: the suites under the sanitizers (each phase), the API compared by script (each phase), the review's waiting probes (F0 step 8b), and
  the locale (review pass 1, bug 271, with `*_other_locale` tests). Not found in the notes or `script/bug_hunt`: the skeleton's kit with its planted
  bugs, the suites under valgrind and all of them under a decimal-comma locale, the static tools not yet run, the check that expected values have a
  recorded reason. For the maintainer at F3's review: do these before F4, whose conversion they are to be told apart from.

### The phase-end checks (on `05292836`)

| Configuration | C++ | Python | Other |
|---|---|---|---|
| debug (clean) | ok | 2796 passed, 98 skipped | all other steps ok |
| release | ok | 2793, 101 | ok |
| lua | ok | (not run in this configuration) | ok |
| clang16 | ok | 2791, 103 | ok, no new warning |
| nobindings | ok | (no bindings) | ok |
| multiview | ok | 2789, 105 | ok |
| minimums | ok | 2789, 105 | ok |
| oss | ok | 2792, 102 | ok |
| coverage | ok | 2789, 105 | no warnings baseline, as before |
| asan (address, undefined) | ok | 2784, 110 | ok, no new warning, no sanitizer report |
| newest (canary) | ok | 2789, 105 | ok: the archive tests pass with Boost 1.93 too |

* **Long tests** (full ABSCO): 300 of 301 suites; `nonuniform_lsi_rt` fails as known (bug 124), the same 20 failed checks as at F2's end.
* **Timings** (Release, before and after F3 in alternation, 4 runs, the best, in seconds): nothing got slower.

  | Workload | Before | After |
  |---|---|---|
  | `standard_forward_model_timing/timing` | 33.35 | 33.54 |
  | `l_rad_rt_lambertian/l_rad_timing` | 7.95 | 7.92 |
  | `atmosphere_standard_jac/optical_depth_timing` | 4.90 | 4.85 |
  | `ils_instrument_timing/timing` | 0.94 | 0.94 |
  | `lidort_rt_lambertian_compare` | 0.75 | 0.75 |
  | `absco_hdf/timing` | 0.46 | 0.46 |
  | `connor_solver` | 0.31 | 0.31 |
* **Numbers:** radiances and Jacobians of the eight example configurations (full ABSCO, Release), the library from before F3 against the one after:
  difference exactly 0 in all eight.
* **`.i` files changed by the phase:** `forward_model.i`, `observation_sv_imp_base.i`, `stacked_radiance_mixin.i` (the type's name) and `unit.i`
  (`base_unit_powers`, the one change a Python user sees).

### The last step: an empty `ArrayAd()` is a constant (ruled 2026-12-30)

Missed until the phase-end checks were nearly over, found on reading the plan's open table again. `number_variable()` is 0 and `is_constant()` true
(1 and false before). Four places had relied on it: `operator>>` (it doesn't read the flag; the Jacobian it had read would have been ignored), the
interpolated z matrix in `LRadRtBase`, and the arrays `OpticalProperties::set_wrt_rt` and `OpticalPropertiesPacked` made by setting `value()` and
`jacobian()` one by one. Test `array_ad/default_constructed`, which fails with the old header and without the `operator>>` part. In the release notes.
Golden archives: 38 of the C++ ones and `python/pressure_sigma.json` regenerated, after a comparison as XML: 52 lines differ, each `is_const` from 0 to 1.
The entries that depend on the machine, and the configuration fixtures, keep what they hold (an archive's own flag is read, so they load as before).
Debug, clean, before the regeneration: only those 39 archives failed; no new warning, no clang-tidy finding.
After the regeneration, on `3c98afc3`:

* **Release:** 2793 Python tests passed, 101 skipped; **OSS:** 2792 passed, 102 skipped; the C++ suites pass in both.
* **Numbers:** the eight example configurations against the library from before F3: difference exactly 0 in all eight.
* **C++ coverage:** 94.6% of 27,004 hand-written lines (94.6% of 26,977 before). Measured with the C++ tests alone; the Python part wasn't run again.
* **Sanitizers** (address and undefined behaviour, clean build): C++ suites pass, 2784 Python tests passed, 110 skipped, no report, no new warning.

**F3 ends here and waits for the maintainer's review.** Proposed before F4: the parts of the first cheap bug-hunt round never run (listed above).

# ReFRACtor framework modernization: progress log

What each step of `modernization_plan.md` did, measured and found (§1 rule 9 there). The plan keeps what each
step is for, a one-line status and what is left; this file keeps the record. Newest entries at the end.

## The bug list

One row per bug from the moment it is found (§1 rule 9). Status: open, fixed, accepted, code deleted. Backport:
undecided, yes, no, not applicable.

| # | Bug | Test that shows it | Found in | Status | Fix commit | Backport |
|---|---|---|---|---|---|---|
| 1 | `bindings/python/CMakeLists.txt` asks `distutils.sysconfig` for the python install directory. `distutils` left the standard library in python 3.12, so without `setuptools` (whose shim answers instead) `PYTHON_INSTALL_DIR` is empty, and `setup_fp_env.sh` and `RefractorConfig.cmake` get no python path; configure only prints a traceback | None yet: configure in an environment without `setuptools` | FT0, env (2026-11-24) | fixed (FT0 group B: `sysconfig.get_path('platlib', ...)`; the generated `setup_fp_env.sh` and `RefractorConfig.cmake` unchanged) | this commit | undecided |
| 2 | `ninja install` runs `pip install --prefix ... <source>` (`bindings/python/CMakeLists.txt`) without `--no-deps --no-build-isolation`, so it downloads the build backend into an isolated environment and installs undeclared run-time dependencies from PyPI into the conda environment, outside the lock: `future`, `nlopt`, `progressbar33` (from `setup.py`'s `install_requires`) on 2026-11-24. It also writes `python/refractor_framework.egg-info` into the source tree (ignored by git), which every build directory shares | None yet: `grep Collecting build.log` after an install | FT0, env (2026-11-24) | fixed (FT0 group B: `--no-deps --no-build-isolation` on both installs, the source-tree install made from a copy in the build directory, `future`, `nlopt`, `progressbar33`, `six` out of `setup.py`); to be proven in a recreated environment (group D) | this commit | undecided |
| 3 | The python tests read the ABSCO directory from `ABSCODIR` (`python/test/test_support/test_support.py:17`), but `setup_fp_env.sh.in` and `ctest_wrap.sh.in` export `abscodir` and nothing exports the upper-case name, so `absco_coeff_test.py` and `absco_aer_valid_range_test.py` skip ("not found") under `ninja python_test` and have never run there | The two tests' skip lines in any `ninja python_test` run | FT0, "Before starting" review A3 (2026-12-06) | fixed (FT0 group A2: `test_support.py` reads `abscodir`, then `ABSCODIR`; both tests now pass) | this commit | not applicable (test only) |
| 4 | The disabled case `solar_absorption_gfit_file/basic` points at a wrong path (`<srcdir>/test/unit/data//../input/common/input/solar/solar_merged.108`; the file is under the top `input/`), and the Fortran it calls then ends the process: with status 0 under ctest (2026-11-24 log: "Linelist size not divisible by record length 108", no "Leaving test case", ctest "Passed"), with a segmentation fault (139) when `test_all --run_test=solar_absorption_gfit_file` is run from `build-*/test` (2026-12-06, Release and Debug). Either way the suite reports nothing about the case, and ctest counted it as a pass | `test_all --run_test=solar_absorption_gfit_file` | FT0, "Before starting" review A2 and the per-case record (2026-12-06) | open. Mechanism settled (group A1): `solar_absorption_gfit_file_f.F90:226-228`, `inquire(SIZE=)` gives -1 for the missing file and a plain `stop` ends the process with status 0; the 139 comes from any explicit `--logger`/`--log_sink` option, with which an `exit()` mid-run segfaults in Boost's teardown. The suite now has no ctest test (all its cases disabled) | | undecided |
| 5 | `fluorescence_effect/timing` fails as soon as it runs: "FullPhysics::Exception: Attempt to convert between Units that are not commensurate" after about 50 s. It had never run (a timing test, skipped unless `L2_FP_TIMING_CHECK`) | `L2_FP_TIMING_CHECK=1 ctest -R unit/fluorescence_effect` | FT0 group A1 (2026-12-06), the first timing run | open | | undecided |
| 6 | `GroundRossLi::NUMBER_PARAMS` (`ground_ross_li.h:71`, `static const int` with an in-class initializer, added 2026-11-22 in `df9c3adf`) is odr-used (bound to `const T&` by `Exception`'s `operator<<`, `ground_ross_li.cc:42`) with no out-of-line definition. Optimized and `-Og` builds inline it; the ASan and coverage (`-O0`) builds left `librefractor.so` with an undefined symbol, so `test_all` couldn't start (`--list_content` exit 127) and `import refractor.framework` failed. `ldd -r` found no other such symbol | The ASan or coverage build: `ldd -r lib/librefractor.so` | FT0, the first sanitizer and coverage builds (2026-12-06) | fixed (definition in `ground_ross_li.cc`; an `inline constexpr` after F0 step 3's C++23 switch) | this commit | undecided (the class is on `maintain_1.12` too, from JPL `master`; a one-line fix that changes no result: a candidate under the backport rule) |
| 7 | `CostMinimizerGSL::solve()` (`cost_minimizer_gsl.cc:97`) allocates the minimizer with `gsl_multimin_fminimizer_alloc` and never frees it (no `gsl_multimin_fminimizer_free` anywhere in `lib/`): every solve leaks it (LeakSanitizer: 11,608 bytes in 364 allocations over the suite) | The ASan build: `unit/cost_minimizer_gsl` fails at exit with the leak report | FT0, the sanitizer run (2026-12-06) | open (F0 step 9) | | undecided |
| 8 | Test bug: `state_mapping_at_indexes_test.cc:57-58` (`flags`) assigns 10 values to an `Array<bool, 1>` of size 5: a heap buffer overflow in Blitz's list initializer; in normal builds it writes past the array silently, so the test runs on what it overwrote | The ASan build: `unit/state_mapping_at_indexes` (heap-buffer-overflow, `listinit.h:58`) | FT0, the sanitizer run (2026-12-06) | open (F0 step 9) | | not applicable (test) |
| 9 | Test bug: `twostream_interface_test.cc` (`twostream_l_master`) makes `lambertian_kernel_flag` with 4 elements and sets only element 0 (line 206); the other three are read uninitialized (UBSan: "load of value 190, which is not a valid value for type 'bool'", reached from line 240) | The ASan/UBSan build: `unit/twostream_interface` | FT0, the sanitizer run (2026-12-06) | open (F0 step 9) | | not applicable (test) |
| 10 | The long and really long cases of `lsi_rt` fail against their expected values the first time they are run (2026-12-06): `err_est` 2.4e-6 against a tolerance of 1e-7 (`lsi_rt_test.cc:42`); `stokes` and `stokes_and_jacobian` 1.7e-8 against 1e-8 (lines 120, 158). Never run before (skipped unless `L2_FP_LONG_CHECK`/`L2_FP_REALLY_LONG_CHECK`), so the expected values may be stale rather than the code wrong: to be told apart (FT2/F0 step 9) | `L2_FP_REALLY_LONG_CHECK=1 ctest -R unit/lsi_rt` | FT0, the first long run | open | | undecided |
| 11 | The long cases of `connor_cost_function` (`all_pixels`, `serialization`) fail: residual off by 1.2e14 against a tolerance of 1e12 (about 1e-4 relative; `connor_cost_function_test.cc:44`), jacobian 2.6e21 against 1e20 (line 48). Same question as 10 | `L2_FP_LONG_CHECK=1 ctest -R unit/connor_cost_function` | FT0, the first long run | open | | undecided |
| 12 | The long case `standard_forward_model/radiance_and_jacobian` fails: jacobian off by 0.062 against 1e-5 (`standard_forward_model_test.cc:146`). Same question as 10 | `L2_FP_LONG_CHECK=1 ctest -R unit/standard_forward_model` | FT0, the first long run | open | | undecided |
| 13 | Test robustness: `expandvars_test/basic` builds a `std::string` from `getenv("abs_top_srcdir")`, so without that variable it fails with "basic_string: construction from null is not valid" instead of skipping by name (it passes under ctest, which sets it) | `test_all --run_test=expandvars_test` without `abs_top_srcdir` | FT0, the files-written run | open | | not applicable (test) |
| 14 | A test that can't fail: `error_analysis/basic` (`error_analysis_test.cc:12`) wraps its whole body in `if (false) {`, so it only builds the fixture (5 s) and checks nothing. Last change 2022-01-26 ("Relax some unit test tolerance ...") | read the test | FT0, reading the long run's logs | open (FT2: fix or delete) | | not applicable (test) |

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

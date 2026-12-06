# Phase FT: "Before starting" review (2026-12-06)

Independent read-only review of Phase FT0 to FT8 against the tree at `edff502b`, by a separate session
(`refractor-framework-ac`) at the request of the session carrying out the plan (§1 rule 7, §4 "Before
starting", recommended in §13.9). Nothing was built or run; evidence from `build-debug` as it stood (its
`CMakeCache.txt`, `readelf -d test/test_all`, the ctest `LastTest.log` of 2026-11-24). Saved by the plan's
session; the decisions taken from it are in the plan (FT0) and the progress log.

## A. Findings that change what FT0 does

**A1. `test_all` loads the installed `librefractor.so`, not the build directory's.** `readelf -d` gives a
DT_RPATH (not RUNPATH) of `<pixi-env>/lib : <build-debug>/lib : <pixi-env>/lib`: conda's LDFLAGS come ahead of
CMake's rpath, and DT_RPATH beats `LD_LIBRARY_PATH`. `ninja unit_test` depends only on `test_all`, not on
install. Consequences: counts are for the current tree only if `ninja install` ran first; Debug and Release
install into the one prefix, so a Debug `test_all` against a Release library proves nothing about `BZ_DEBUG`;
the sanitizer and coverage builds have the same problem, and an ASan library installed into the shared prefix
breaks `import refractor.framework` for every other build; the RT libraries (installed into `$CONDA_PREFIX/lib`
at build time) are shared by every build directory of an env too. Proposed: (1) one env directory per build
configuration (`ENV_DIR`, `BUILD_DIR` can be overridden on the make line; 1.7 TB free); (2) a guard in
`ctest_wrap.sh` refusing to run when `$INSTALL_PREFIX/lib/librefractor.so` differs from `<build>/lib/librefractor.so`
(`cmp -s`); (3) in F1's CMake cleanup, take the prefix rpath out of `test_all`'s link so the build tree comes
first. `AGENTS.md`: "one env prefix has one installed build".

**A2. ctest reports "Passed" for tests that didn't run.** (i) The disabled case runs and passes by dying: in the
11-24 log `unit/solar_absorption_gfit_file` enters case `basic`, Fortran prints "Linelist size not divisible by
record length 108" with the path `.../test/unit/data//../input/common/input/solar/solar_merged.108`, the output
ends with no "Leaving test case", and ctest says "Test Passed" (0.40 s): the Fortran ended the process with
status 0 (a STOP). The "crash" is a wrong path (the file is under the top `input/`). Any Fortran STOP mid-suite
passes and drops the rest of the suite. (ii) `SKIP_REGULAR_EXPRESSION "Test Skipped"` is per suite; from memory
(not tried) a match marks the whole test skipped even with a non-zero exit, so one case printing it hides
failures of the others. (iii) `is_long_test()`, `is_really_long_test()`, `is_timing_test()` return and pass (14,
5, 5 uses in 9 files). Proposed: `PASS_REGULAR_EXPRESSION` on Boost's "No errors detected" for every unit test;
geocal's `GEOCAL_SKIP_UNLESS` and "SKIPPED: suite/case: reason" lines (`lib/GeoCalCore/Support/unit_test_support.h`,
`script/test_suites.py`) in place of the regex; break one case on purpose to see each fail; run or list the
really-long and timing tests too.

**A3. The two python ABSCO skips are a variable-name bug.** `test_support.py:17` reads `ABSCODIR`;
`setup_fp_env.sh.in` and `ctest_wrap.sh.in` export `abscodir`; nothing exports the upper-case name. So
`absco_coeff_test.py` and `absco_aer_valid_range_test.py` have never run under `ninja python_test`.

**A4. Test files nobody compiles** (agrees with `ft0_test_inventory.md`): add a check that every `lib/**/*_test.cc`
is in a `TEST_SOURCES` or on a named exception list (the `--list_content` check can't see these). Counts today,
for §3.1 (which says 192 files, 635 cases, 208 suites): 175 `*_test.cc`, 221 `BOOST_FIXTURE_TEST_SUITE`, 696 cases.

**A5. Bug 2 is wider.** Two `pip install` calls (source tree and build directory) both need `--no-deps
--no-build-isolation`. setuptools also builds in the source tree (`<src>/build/lib`, `build/bdist.linux-x86_64`,
hidden by `.gitignore`), shared by every build directory: a `.py` deleted from `python/refractor` stays there and
is installed again. Nothing in `python/refractor` imports `nlopt`, `future`, `six` or `progressbar` (`nlopt` only in
the skipped `nlopt_constrained_test.py`; `past`, `six`, `progressbar` only in `support/utils` and `bin/`;
`support/utils/l2_fp.py` imports `imp`, gone since 3.12). The current env still holds the three PyPI packages, so
the fix is proven only in a recreated env; `--no-build-isolation` keeps `setuptools` in `env/linux` until F1 step 12.

**A6. The FindVlidort item describes a failure that can't happen now.** `env/Makefile` passes `BUILD_VLIDORT=ON`
and the conda package installs `vlidort_pars_m.mod`. The live hazard is the reverse: the thirdparty build
overwrites the conda libraries in `$CONDA_PREFIX/lib` while the conda `.mod` files stay; going back to
`BUILD_THIRDPARTY_RT=no` in that env pairs a new library with old modules, which a `.mod` existence check
accepts. Add the check to all three Find modules for symmetry, and "recreate the env first" to the reminder.
Also: `lidort.cmake` and `vlidort.cmake` pass `-DCMAKE_BUILD_TYPE` twice, the second wins, so
`THIRDPARTY_BUILD_TYPE` does nothing for those two (harmless today, flags still `-O2`).

**A7. Sanitizer and coverage options beyond the skeleton copy.** Use `add_compile_options`/`add_link_options`, not
`CMAKE_*_FLAGS` (`THIRDPARTY_Fortran_FLAGS` comes from `CMAKE_Fortran_FLAGS`, so flags there reach the RT libraries
in the shared prefix). `BZ_DEBUG` is set through `CMAKE_CXX_FLAGS_DEBUG`, so the skeleton's "off under UBSan" block
needs rewriting. Python under ASan needs `LD_PRELOAD` and `ASAN_OPTIONS=detect_leaks=0` in `pytest_wrap.sh.in`;
proposed ASan only (no UBSan) for the SWIG wrapper F5 deletes. The baseline list lacks the sanitizer run "once
on the baseline". The warning baseline (9,082 lines) has no owner in FT0's text.

**A8. "Take master" has no route from this clone.** The only remote is `origin` = github.com:ReFRACtor/framework
(master `67d447a0`, merged); JPL's `a4d71eea` arrived through the rifle branches; local `master` is `4519caea`, 6
behind origin. Say how JPL's master reaches frenchpeas and what local `master` is for.

**A9. Files tests write: list by running, not by grep.** `build-debug/test` holds `absorber_absco.xml`
(`absorber_absco_test.cc:125`), `test.txt` (`lidort_driver_test.cc:101`), `test_compress.txt.gz`,
`test_uncompress.txt` (`fstream_compress_test.cc`), not in the inventory; `l_rad_rt_test.cc:103` writes `driver.xml`.
Run each suite once in an empty directory and list what is left.

**A10. pytest's cache is in the source tree** (`<src>/.pytest_cache`, shared by all builds): `-p no:cacheprovider`
or `-o cache_dir=` in `pytest_wrap.sh`. `python_pytest` is one ctest without xdist (125 s against 12 s with `-n
20`), so the baseline needs `--junitxml` or `-rA`. `pytest.ini` has `filterwarnings = ignore::DeprecationWarning`,
which hides what the python 3.14 move should show (§1 rule 11).

## B. Stale statements in the plan

Header and §0 still say "Nothing else starts yet"/"Wait"; FT0 "from the supplement's committed lock" (it is
`env/linux`'s); "The build directories hold no ctest results now" (there is a `LastTest.log`); "Start the record"
done but not struck; "36 `skip` mentions" (38, 12 of them `@skip`); §4 "No second machine" against FT0's per
machine skips and "check against rifle" (say which machine holds the baseline; `CTEST_PARALLEL_LEVEL=20`
oversubscribes frenchpeas' 12 cores); `env/linux/pixi.toml`'s "the locked environment is the minimums build" goes
stale at the env split.

Checked and correct: the three `disabled()` places and the OSS condition; `--run_test=${suite}`; the suite script;
ten Find modules; the pytest pin; `approx.py`'s private import; no `-DNDEBUG` in Debug; `ABSCO_DIR`. The files to
copy all exist (the skeleton's CMake options, `ci_local.sh`, `lsan.supp`, `make_compile_commands.py` with the
`-Werror` drop, which framework's copy lacks, `numpy_sample_test.py`; geocal's `coverage.sh` at or after
`ee8cc081`, `coverage_summary.py`, `derivative_test_support.h`, `serialize_all_instances*`, the `test_runs`
GlobalFixture, `test_suites.py`). Bug 1: the skeleton's `sysconfig.get_path('platlib', vars={'base': '',
'platbase': ''}).lstrip('/')` returns the same relative path; diff the generated `setup_fp_env.sh` and
`RefractorConfig.cmake` before and after.

## C. Proposed order

1. A real "before" record on the untouched tree and current env: Release and Debug, per-test results (ctest
   `--output-junit`, pytest `--junitxml`), with A1's install check.
2. The small fixes, split: `approx.py` first while on pytest 8.1; drop the pin as a manifest change with `pixi
   list` before and after; recreate the env from the lock so bug 2's fix is proven. Diff against 1 at test-id level
   after each group; the disabled-test filter and the pass expression show as exactly the expected differences.
3. Copy `env/linux` to `env/minimums` after 2's manifest edits, create `pixi-env-minimums` (also "keep the
   previous env").
4. The baseline on minimums; then `env/linux` to python 3.14 (`exclude-newer` forward; `recreate-env`, not
   `update-env`; new build directories), the same runs, every difference explained. At FT0 only test results exist
   to compare in both envs: say so in the log.
5. Take master (once A8 is settled) as its own step before the final baseline run.

## D. Smaller

Generate the suite list after `test_all` links, from `--list_content` (or geocal's committed list with a check);
the `--run_test=<suite>:!<suite>/<case>` syntax is untried; `full/regular/sample`'s run_test is `echo; exit 0` and
`L2_FP_BIN` is set nowhere, so `all_test` is the unit suites, one pytest run and a stub (a test that can't fail);
BLAS thread variables in `pytest_wrap.sh.in` too; FT3's generated tests named by subject.

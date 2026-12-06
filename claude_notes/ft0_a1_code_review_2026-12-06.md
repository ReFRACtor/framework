# Code review of FT0 group A1 (`c08c2658`), 2026-12-06

Read-only review by the separate session (`refractor-framework-ac`) of the C++ test wiring an opus sub-agent wrote.
Verdict: no defect that gives a wrong test result today; the skip conversions change what no test checks
(5 timing + 14 long + 3 really long + 12 multi-view = 34; 642 + 34 = 676; every caller of the two helpers that lost
their internal guard skips first). Fixed in group A1b; decisions in the progress log.

1. **VLIDORT multi-view is tested in no build**: 12 C++ cases and 2 python tests skip because
   `VLIDORT_MAX_USER_VZANGLES`/`VLIDORT_MAX_USER_RELAZMS` default to 1, and the expected-skip check now keeps that
   green. Needs an owner: a build with both at 5 (possible while `BUILD_THIRDPARTY_RT=yes`) as a `VARIANT` with its
   own expected skips, or an accepted gap with its reason.
2. **Two new checks run by nobody**: `unit_test_files_built` has no slash, so `ninja unit_test` (`-R ^unit/`)
   skips it (fix: `^unit[/_]`); `script/test_suites.py skips` and `merge_boost_junit.py` are called by no target.
   Run the skip check from `unit_test` and `all_test` after ctest when `RUN_TESTS` is empty.
3. **Discovery drops lines it can't parse**: a `description()` decorator (untried) or a test case outside any
   suite would lose tests silently. Parse stderr only, make any unmatched non-blank line a sentinel error, and a
   top-level unit with no cases too; the two streams are joined without a newline.
4. **The skip check trusts whatever logs are in `test/log`**: a partial run with another `L2_FP_*` setting mixes in.
   `run_suite.sh` writes the `L2_FP_*` state into each log and the script refuses logs that disagree with
   `--config`; two variables at once refused or named; the expected files' headers say they assume the full ABSCO
   tables and the default RT dimensions.
5. **`merge_boost_junit.py` globs `junit/`**: a deleted suite's file counts for ever, and a crashed suite (no XML)
   vanishes. Take the suites from `ctest -N`; an error entry for a suite with a log but no XML.
6. **The python guard checks half**: it compares the library `_swig_wrap.so` resolves, not `_swig_wrap.so` itself;
   add the installed `_swig_wrap.so` against the build's (stale `.py` files can't be caught this way: say so).
7. **A Fortran STOP reads as a segfault** (139 with the wrapper's logger): `run_suite.sh` prints a hint when the
   status is non-zero and the log has no Boost error report. For Phase FB: `lib/` has 12 `stop` statements in 6
   Fortran files (`solar_absorption_gfit_file_f.F90`, `raman_sioris.f90`, four under `pca_fortran/`), each able to
   end a Python caller's process with status 0.

Small: `check_build_id.sh`'s header and the test name `unit_installed_library` describe the RPATH the same commit
removed; the three reason strings in `unit_test_support.h` could be `const char*`; the 8 `vlidort_driver_multi_view*`
cases now skip before building their scene (those lines ran unchecked before); `oss_*_test.cc` still print "Test
Skipped." (not built); `nonuniform_lsi_rt_test.cc` was converted though nothing compiles it.

Read and found right: `OSS_FOUND`/`HAVE_LUA` visible in `test/`; `main()` returns 77 only on status 0 with every
started case skipped; the wrapper takes the status directly; `add_link_options` before every `add_subdirectory`;
the rpath strip leaves build `lib/` first.

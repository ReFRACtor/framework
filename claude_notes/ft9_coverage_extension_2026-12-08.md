# FT9: extending coverage for change detection (evaluation 2026-12-08, and the handoff while it runs)

The maintainer, 2026-12-08: FT8 met the 80% criterion, but "I am concerned about silent breakage as we modify
code". Exclude code that will be removed and error paths checkable by inspection; cover the really-long-only
code, the multi-view paths and the functions no test calls; expected values may be made from today's code ("did
this change" tests). Python likewise, less urgent. The plan's step is FT9 (after FT8).

## Evaluation (from FT8's coverage data, `build-debug-coverage/coverage/`)

Of 24,244 hand-written C++ lines, 4,777 are not run by the C++ tests:

| Part | Lines | Handling |
|---|---|---|
| Code deleted in 2.0 (F1 step 2b list, `AtmosphereLegacy`, component `clone()`) | ~590 | excluded |
| Error lines (`throw`, messages) in functions that run | ~950 | inspection |
| Functions never called (not deleted, not print): 481 functions, 276 of 1-2 lines, 179 of 3-10, 39 over 10; about 2/3 of the lines in classes that have a `_test.cc` | ~2,100 | step 4 |
| `print` functions never called | ~250 | step 4 |
| `Heritage` classes (kept) | ~220 | step 4 |
| Untaken non-error branches in functions that run | ~510 | step 4 |
| Only run by the long tests (mostly `LsiRt`) | ~190+ | step 3 |
| Multi-view paths (and 12 C++ cases) | ~60 | step 1 |

Expected result: 90-93% of all hand-written lines, over 95% of what stays and isn't error handling (estimate).

Long cases (FT0's really-long run, Debug): `connor_cost_function/all_pixels` 634 s, `/serialization` 562 s;
`standard_forward_model/radiance` 324 s, `/radiance_and_jacobian` 295 s, `/serialization` 252 s; `lsi_rt/stokes_and_jacobian`
287 s, `/err_est` 283 s, `/stokes` 250 s, `/lsi_run_twice` 143 s, `/err_est_jac` 26 s; `l_rad_rt_lambertian/jac_first_order`
203 s, `/jac_second_order` 55 s; `l_rad_rt_coxmunk/jac_second_order` 79 s, `/jac_first_order`; `atmosphere_standard_jac` (3,
about 1 minute); `nonuniform_lsi_rt` (2, about 10 minutes each). They run whole windows and need the full ABSCO
tables, so they can't pass on another machine.

**The multiview build** (`VARIANT=multiview`): `VLIDORT_MAX_USER_VZANGLES=5`, `VLIDORT_MAX_USER_RELAZMS=5`, compile-time
Fortran array dimensions in `thirdparty/vlidort-2.8/vlidort_def/vlidort_pars.f90.in`, which also size
`MAX_USER_STREAMS` and `MAX_GEOMETRIES`. It adds capability and changes no result (FT0). Not the default: the
dimensions must match the VLIDORT library framework links, the conda `vlidort` package
(`../refractor-build-supplement/muses-package/vlidort/recipe.yaml`) is built with the default 1 and refractor-muses
uses it, and the larger work arrays cost memory and probably time in every run (not measured). It needs its own
environment: with `BUILD_THIRDPARTY_RT` the build installs its `libvlidort` into the environment (one
environment, one installed build).

Python: without the files F1 step 2b deletes, 84.9% (3,547 statements, 537 not run, about 34 of them error
handling). The rest: `output/` about 220 (Heritage), `version_util.py` about 100 (configure time), `strategy_executor.py`
about 50, the OSS forward-model creator about 50 (needs OSS data: F0 step 2a).

## Handoff: where FT9 stands (kept current; read this first when resuming)

The maintainer's instruction (2026-12-08): start with the cheap parts, commit as each is done, and wrap up
before the week's usage limit (the session can't see the meter: the maintainer says when). Commit rule as for
the rest of the plan: commit, never push.

| Step | State |
|---|---|
| Plan step and this note | done |
| 1. Multiview in the routine | **done** (`2124374b`): environment on the current lock; `script/test_build.sh <build name>` (build, install, unit_test with the variant's skip check, pytest), in `env/README.md`; multiview passes (C++ 236/236, skips as expected, pytest). Fixed on the way: the skip lists may hold `? ` lines (absco_coeff's two cases skip with the reduced tables); `swig_array_test.py` read the default VLIDORT shapes. Left for step 6: merge multiview into the coverage measurement |
| 2. Snapshot helper | **done** (C++ `lib/Support/snapshot_test_support.h`, python `python/test/test_support/snapshot.py`, both self-tested and committed) |
| 3. Quick versions of the long tests | **done**: 19 `<case>_quick` cases, 46 snapshot files; pass with both table sets (`build-debug`) and in the -O0 coverage build (progress log) |
| 4. Functions no test calls | worklist `ft9_uncalled_functions_2026-12-08.md` (655 functions with print and Heritage: Support 101, StateMapping 12, Example 7, Interface 205, Implementation 256, RadiativeTransfer 74). In parts, one sonnet sub-agent at a time on `build-debug`: **4a** Support + StateMapping + Example (**done**, 117 of 120), **4b** Interface (**done**, 199 of 205), **4c** Implementation in two halves with 4g's triggering tests for the same files (a-l **done**, 139 of 178 and 62 error sites; m-z **done**, 70 of 78 and 40 error sites), **4d** RadiativeTransfer (with its 4g; **done**, 69 of 74, 148 error sites), then 4g for Support/Interface/StateMapping. Each part: commit its tests and snapshots, tick its files in the worklist |
| 4e. Error paths read | **done** 2026-12-08: all 345 sites read by two opus readers; bugs 126 to 153 and bug 92's cause (the lead checked the code of 7 of them); every worklist line marked |
| 4f. Fix bugs 126-153, 92 (with failing-first tests) | **done** 2026-12-08: 92, 126-154, 158-160 fixed with failing-first tests; Debug and multiview pass `test_build.sh`; all backport candidates (same code on `maintain_1.12`) |
| 4g. Triggering tests for logic-bearing error checks | **done** with 4c and 4d: about 250 sites tested, one thorough `range_check` test; the rest skipped with reasons in `ft9_error_paths_2026-12-08.md` |
| 5. Python | **done** 2026-12-08: version_util, output/, executor, spectral_fit covered; bugs 170-174; pytest 2425 passed |
| 6. Re-measure | **done** 2026-12-08 (below) |

Builds: `build-debug` (full ABSCO tables, current lock), `build-debug-coverage` and `build-debug-asan` (reduced
tables, current lock since 2026-12-08), `build-debug-multiview` (current lock, reduced tables), `build-release` (old lock).

Side task (2026-12-08): the maintainer merged rifle's list of old open JPL issues (`github_issues_open_2026-12-08.md`,
`92f6ca19`). `refractor-framework-ac` was asked to check it against the plan (read only) and reply: which steps
close which issue (to note "closes #N" in those steps), questions for the maintainer, possible bugs. Issues
inform, they don't decide. Its reply is to be recorded in the plan and the log by this session.

## Result (step 6, 2026-12-08)

`script/coverage.sh` on `build-debug-coverage`, rebuilt with the multiview VLIDORT dimensions so the multi-view
paths count too (reduced ABSCO tables, -O0). Every test passed (C++ 32 minutes; pytest 2419 passed, 12 skipped,
184 xfailed, 42 minutes).

| | FT1 | FT8 | **FT9** |
|---|---|---|---|
| Hand-written C++, C++ tests alone | 67.4% | 80.3% | **92.3%** (93.7% without the code 2.0 deletes) |
| Python package | 43.7% | 73.2% | **82.6%** (96.7% without the files F1 step 2b deletes) |
| Generated RT interface | 57.5% | 76.9% | 76.9% |
| `lib/` Fortran | 42.1% | 68.1% | 68.1% |

By directory (C++ alone): Interface 97.2%, Implementation 90.9%, RadiativeTransfer 92.2%, StateMapping 92.9%,
Support 93.0%, Example 96.8%. The largest gaps left: `AtmosphereLegacy` (deleted at the end of Phase FD),
`AbscoCoeff` (0% with the reduced tables: its tests run only with the full ones), `HdfFile`'s unused template
instances, `RadiantDriver` (deleted), `AbscoAer`'s float paths (no float test file),
`snapshot_test_support.h`'s own error branches. **FT8's two criteria that were met only as measured are now met
plainly** (C++ alone over 80%; the python package over 80% counting everything).

What FT9 added besides coverage: 46 bugs (rows 125 to 174, of which 31 fixed in step 4f with failing-first
tests), the error-path reading (one real problem per twelve unreached sites), the multiview build in the routine
(`script/test_build.sh`), the snapshot helpers, quick versions of the 19 long cases, and about 1,100 change
detection checks.


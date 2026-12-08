# Phase FT: end of phase, for the maintainer's review (2026-12-08)

Phase FT is done; per plan §0 work stops here until the maintainer has reviewed it. The record of each step is
in `modernization_progress_log.md` (entries of 2026-12-07 and 2026-12-08); the bug list is at its top. The
commits since the FT2 sitting (`8769d582`) are on `develop_2_0`, not pushed (`git log 8769d582..HEAD`).

## What FT did, in one table

| Step | Result |
|---|---|
| Bug 15 | The comparison macro is geocal's `matrix_close` (fails on NaN, empty arrays, shape mismatch); no test site newly failed |
| F0 6a (brought forward) | The fixture scripts run again (bugs 23, 36, 38 fixed); 7 of 8 configuration fixtures and `uv_atmosphere` regenerate and load in `test_all`; the fluorescence one waits for bug 37 |
| F0 8b (brought forward) | The four "probe first" suspicions all confirmed (27, 29, 31, 39), each a strict `xfail` |
| FT3 | (a, b) 192 of 312 serializable classes round-tripped and printed, the rest accounted for; (c) derivatives against finite differences across the state elements, RTs, instrument and effects; (d) every wrapped class: 309 built, printed, pickled, 153 checked abstract, 12 in an exception table; (e) 36 of 37 kept directors called from C++ through a Python subclass; (f) observers and the two kept chains; (g, h) arrays and vectors across the boundary |
| FT4 | Triage section A (the solver core refractor-muses uses, Connor, L_rad, PCA against `pca_correction_plus.f90`, the forward model, cloud handling, `AbscoAer`, ILS), the never-built tests built, the kept classes tested, the design rulings' tests (DR4, DR24, DR26), bug 35 closed |
| FT5 | 130 creators each build their object; factory core, shelve paths, OSS director; an end-to-end retrieval through `run_rf_config.py` |
| FT6 | The downstream contract suite: every `rf.` name refractor-muses uses, its 20 subclassed bases, each contract of the plan's list |
| FT7 | Failure paths from Python; bug 33 gets 20 subprocess cases |
| FT8 | Coverage, the sanitizer run, no unconditional skips (below) |

## FT8's exit criteria

| Criterion (plan FT8) | Result |
|---|---|
| C++ tests alone ≥ 80% of the hand-written library | **80.3%** (FT1: 67.4%); 81.0% with python. Two thirds of what isn't run is in functions never called; about 900 lines are in code 2.0 deletes or moves to `Heritage`; the long tests, the full ABSCO tables and the multiview build run more of it than this number counts (`ft8_coverage_2026-12-08.md`) |
| Every serializable class round-trips | 192 of 312 directly or inside another archive; the other 120: 107 interfaces and abstract bases (written only as a base), 4 caches, 3 helpers, 3 that crash (bugs 84 and 4), 1 needing a PCA setup, `Perturbation` (deleted), a test class. **Proposed: met** |
| Every wrapped class constructed, printed, pickled from python | 309 + 153 abstract + 12 in a table with reasons; a new class fails the test until accounted for. **Met** |
| Every director base exercised by a python subclass | 36 of the 37 that keep a trampoline (DR10); `GasAbsorption`'s only C++ user refuses anything but `Absco`. **Met** |
| No unconditional skips | **Met**: C++ skips are long, timing, multiview; python skips are by build (Lua, multiview, Blitz checks, C asserts, ASan) or data. 12 bare `@skip`s from before FT removed (tests of classes that no longer exist) or made conditional |
| Python package ≥ 80% | **73.2%**; **about 84% without the files F1 step 2b deletes** (FT tests nothing on that list). **Proposed: met, measured on what stays** |
| The whole suite once under the sanitizer build | Done: C++ 230 of 235 (the 5 are bugs 7, 8, 9, 116), python 2338 passed, nothing new from ASan or UBSan |
| The bug list, first complete version | **124 rows: 115 open, 8 fixed, 1 not a bug** (51 found in FT3 to FT7, 13 by the review and the sitting) |

Test counts now (Debug build, full ABSCO tables): ctest 237 of 237; about 2,360 python tests pass, 180 strict
`xfail`s hold open bugs.

## For the maintainer

1. **Bug 37**: the fluorescence configuration fixture can't be regenerated (the creator's Python
   `SpectrumEffectNone` placeholder, which C++ can't load; `None` in its place crashes the binding). A C++
   pass-through effect, or `None` made to work in the binding? Blocks only that fixture's regeneration (F1 step
   2b, Phase FD).
2. **Bug 87**: `LRadRt`'s albedo Jacobian is 2 to 4% off finite differences while the RTs it wraps agree; FT4
   found L_rad's second-order d/dtau 0.26% off in the regular and enhanced modes (plane parallel and first
   order agree to 1e-9). An approximation L_rad makes on purpose, or a bug?
3. **`PCARt`'s Jacobian** (`pca_rt.cc` about line 409) is corr × (J_2S + J_FO) and ignores d(corr)/dx, which
   the PCA routines provide (now tested against `pca_correction_plus.f90`). Design choice or bug?
4. **The gas optical depth's Jacobian with respect to the surface pressure** agrees with finite differences only
   to 5e-4 (single scattering albedo 1.4e-3); every other column to 1e-6. FT3 set a wider tolerance there and
   didn't call it a bug. Worth a look?
5. **Two exit criteria are met only as measured above**: the Python 80% on the code that stays, and "every
   serializable class" with the 120 accounted for. Accept, or say what more you want?
6. **The print check of FT3(b) is relaxed** for many classes that print a description or their base's name (the
   13 state mappings print "StateMapping"). Tighten in F0 step 9 or FD, or leave?
7. **For James McDuffie's list**: bug 86, the sign of `VlidortRt`'s aerosol Jacobian for b1 (his VLIDORT vector
   work of 2026-09).
8. **Backports to `maintain_1.12`** are chosen from the bug list (plan §0). Candidates by effect on users, each
   still to be checked against `maintain_1.12`'s code: 118 (`AbscoAer` reads past its cache; refractor-muses
   constructs `AbscoAer`), 111 (an observer that removes itself during notification crashes), 39 (stale optical
   depth across sensors), 86 (VLIDORT aerosol Jacobian sign), 85 (`TemperatureLevel`'s Jacobian), 121
   (`FdForwardModel`), 93 (archive writes that fail silently), 98 (two-stream layer count unchecked), 114 (L_rad
   out-of-bounds write for nstokes 1), and the already fixed 36 (the albedo initial guess) and 38.
9. **Not done in FT**, for the maintainer to place: the multiview build not rerun after FT3 to FT7; FT4's general
   list in part (`Exception`, `Printable`, `weak_ptr` serialization, `HdfFile` writes, the output classes,
   `fp_gsl_matrix`, the RT drivers' argument passing); `TemperatureLevelOffset` in A13.

## Lessons for the plan (also in the progress log)

* **A test must pass with the reduced ABSCO tables too**: `build-debug` here uses the full tables, every other
  machine and the recipe the reduced ones; eight new tests passed only here until the coverage build showed it.
* **A crash test must not depend on the build**: the signal differs (gcc 16's `_GLIBCXX_ASSERTIONS` at -O0, Blitz
  checks only with `BZ_DEBUG`), and in a Release build an out-of-bounds read may not crash at all;
  `crash_support.py` has `assert_crashed`, `skip_unless_blitz_checks`, `skip_unless_c_asserts`,
  `skip_under_asan`.
* **Boost's `expected_failures(N)` passes with fewer than N failures**: every expected-failure case ends with
  `check_expected_failures(N)`.
* **A test that reads a process-wide logger depends on what ran before it**: the end-to-end retrieval runs in
  its own interpreter.
* Sub-agents' bug claims were spot-checked in the code by the lead (about 25 of the 102 rows FT added) and the
  probes rerun; none was wrong, but one was a known bug reported again (17) and one had its priority lowered
  (113, which refractor-muses already notes in a TODO). The rows not checked by the lead say so.

## The maintainer's rulings (2026-12-08)

1. Bug 37: agreed (`None` in the binding at F5; meanwhile the fixture script writes null pointers).
2. Bug 87: a bug, but today's behaviour is kept and tested; a JPL issue for a scientist
   (`issues_to_file_2026-12-08.md`); nothing waits for it; looked at after the plan. **A behaviour duplicated by the
   modernization is "correct"**; the underlying question is answered later.
3. `PCARt`'s Jacobian (now bug 156): as 2, with its own issue.
4. The surface-pressure column (now bug 157): agreed, understand it in F0 step 9; it may be accepted.
5. The two criteria met "as measured": look again after FT9.
6. The relaxed print check: agreed, leave it.
7. Bug 86: as 2, but on James McDuffie's list instead of an issue (item 7 there).
8. Backports: agreed; **where it isn't too much work, real bug fixes are backported to `maintain_1.12`**. The
   candidates (118, 111, 93, 36, and the list above) are checked against that branch in F0 step 9.
9. Understood (FT9 covers it).


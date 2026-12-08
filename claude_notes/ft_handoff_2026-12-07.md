# Handoff to the session that continues Phase FT (2026-12-07, after the FT2 sitting)

Written by the session that held the FT2 sitting with the maintainer, for the session that carries on with
Phase FT (`AGENTS.md`, "Working practices": a handoff note when work changes hands). The plan
(`modernization_plan.md`) is the authority; this note says where to start and what changed today.

## Where things stand

* **FT0 and FT1 are done** (2026-12-06; the progress log has each step). **FT2 is done**: the maintainer ruled
  on every row of the triage table (`ft2_triage_table_2026-12-06.md`, last column) and of the design table
  (`architecture_review_2026-12-07.md` §4, DR1 to DR37, last column), in seven rounds on 2026-12-07. Before
  each ruling the row's facts were checked by sub-agents; many of the reviewers' claims were corrected (the
  corrections are in the tables and in the progress log's 2026-12-07 entries).
* **The rulings are carried into the plan's steps** (the same day): the header, "Current state", §0, FT3 to
  FT7, F0 (steps 2a, 6a, 8a, 8b, 9), F1 (steps 2b, 2c, 12a to 12c, 14), Phase FD, F5 (steps 5a, 7, 8), §6.4,
  §6.9, §9, §10, §12. That pass was checked by a session that didn't write it.
* **No library code changed today.** Everything of the review and the sitting is notes, plus two probe
  programs in `script/bug_hunt/`. Committed on `develop_2_0`, not pushed.
* **The bug list has 35 rows** (progress log, top). Bug 14 is closed as not a bug. Rows 23 to 35 were found
  during the sitting, most by reading; several say "probe first".

## The queue, in order

1. **Bug 15: the comparison macro** (`BOOST_CHECK_MATRIX_CLOSE_TOL` and its family pass on NaN, on empty
   arrays and on mismatched shapes; 942 uses; `script/bug_hunt/matrix_close_probe.cc` shows it). It becomes a
   checking function **before any new test is written on it**, and every test site that newly fails is
   looked at. geocal fixed the same macro on 2026-12-07 with a `matrix_close` function
   (`../geocal-repo/lib/GeoCalCore/Support/unit_test_support.h`, commit `afb2883a5`): take that one, don't
   write a second (plan, FT, "From the 2026-12-07 review").
2. **Bug 23: can the fixtures still be regenerated?** `creator/rt.py:161` passes a method where a value is
   wanted, the example base configuration uses that creator (`LsiRt`), and `bin/run_rf_config.py` on the
   lambertian example fails there. **Not checked:** whether `test/unit/serialization/serialize_config_fixtures.py`
   and the other generator scripts fail the same way. Run them into a scratch directory, not over the
   tracked `.bin.gz` files (plan F0 step 6a, brought forward). F1 step 2b, Phase FD and FT5's end-to-end
   test rest on regeneration.
3. **The "probe first" bugs** (plan F0 step 8b): the stale optical-depth cache across sensors
   (`total_od_cache`, `column_od_cache`), bug 27 (the unit label of a thermal result), bug 29
   (`RamanSiorisEffect`'s layer temperatures), bug 31 (a derivative dropped in two spectrum effects). Each is
   a reading, not a run. A probe goes in `script/bug_hunt/`; what is confirmed becomes a strict `xfail` test.
4. **FT3 to FT7**, from the plan's lists as rewritten today. New since yesterday, all in the plan:
   * the tests the rulings call for (about twenty: the kept classes that had none, the two observer chains,
     the creators, the end-to-end retrieval, the PCA Jacobians against `pca_correction_plus.f90`, and so on);
   * `state_vector_test.cc` and `nonuniform_lsi_rt_test.cc` go into the build (dropped by accident in file
     moves of 2020 and 2018);
   * FT3(e)'s director list follows DR10 (which classes get a trampoline; 13 get none);
   * FT6's names are the ones refractor-muses reaches, corrected (the progress log has the list).

## What FT does not test

Nothing in F1 step 2b's list (it is deleted before F1 formats anything): among others the component `clone()`
family, the `Perturbation` family, `hdf_constant`, `RadiantDriver`, the MUSES and GMAO files, `plot.py`,
`executor/testing.py`, the sqlite and json shelves. **`AtmosphereLegacy` is not in that list**: it stays
through Phase FD as the independent check and its comparison tests stay. No test of a component `clone()`
is written; a copy through serialization is used where a test needs a copy.

## Rules that came out of the sitting (also in `AGENTS.md`)

* **Kept means built, working and tested.** Code kept for history or compatibility goes to `Heritage`
  (`lib/Heritage`, the `heritage` subpackage) when the maintainer names it; F1 step 2c has the members (the
  Connor chain, `Level1bInfo`, `MerraAerosol`, the initial guess classes with `L2FpConfiguration`, the
  executor with `output/`). That move is F1's, not FT's, but FT writes the tests. One part touches FT's
  fixtures: the configuration fixtures are to hold the initial guess as plain arrays (F1 step 2c), so don't
  build new tests on `config_initial_guess` as an `InitialGuess` object.
* A claim that nothing uses something is checked against refractor-muses' **source** (`../refractor-muses`),
  framework's creators and Lua, on the day.
* A function nothing calls may be an extension point; the maintainer kept several (the Stokes vector
  notification, the instrument observer chain, every `ImpBase` as a trampoline).
* Sub-agents: the cheaper model for routine work, the stronger for reading code for bugs; what a later step
  needs from a report goes into the progress log the same day; briefs say not to search from `/`.

## Builds and environments

From the plan's "Current state": `../framework-build/build-debug` (with `pixi-env-debug`, python 3.14),
`build-release` (the old python 3.13 lock), `build-debug-minimums`, and the variants `-multiview`, `-asan`,
`-coverage` (their environments are still on the 3.13 lock and are recreated when next used). **This
session used none of them** and ran no build; its sub-agents only imported the installed Debug and Release
packages for probes. One build directory has one user at a time. A new variant is planned for the C++ OSS
classes (F0 step 2a: `oss`, with `muses-oss`); it does not exist yet.

## Not the FT session's to settle

1. `james_mcduffie_list_2026-12-07.md`: what to tell and ask James McDuffie. The maintainer sends it. His RT
   work is merged; nothing waits for him.
2. Lower-case keyword names and the exception subclasses are decided for framework and are to be decided
   once with geocal (F5); geocal's review recommends the same.
3. The skeleton is behind geocal for the serialization code and the shelve sample, and lacks geocal's two
   converter fixes; the maintainer sorts that out later (plan, "Current state", reminders).
4. The three long tests that fail on first run (bugs 10 to 12, and 24): F0 step 8a, by building the commit
   that made each expected file. No expected value is regenerated in FT.

## Two sessions, one tree

This session stops editing `modernization_plan.md` and `modernization_progress_log.md` once this note is
committed, unless the maintainer asks otherwise. If both sessions must write to the progress log, each
appends its own dated section.

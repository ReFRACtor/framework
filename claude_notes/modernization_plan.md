# ReFRACtor framework: modernization plan

**Date:** 2026-11-10, last revised 2026-12-31. **Branch:** `develop_2_0` (cut from `master` at `0521a2dd` as `develop_9_0`, renamed on 2026-11-22; the commits since then are this plan and the notes, the merge of the `rifle` branch on 2026-11-20, `d7ddc15c`, and the merge of `master` at release 1.12.0, `4519caea`, on 2026-11-22).
**Status (2027-01-01): Phases F2 and F3 are accepted by the maintainer; the missing parts of the first cheap bug-hunt round (FB) are running, before F4** (progress log, "2026-12-30: Phase F2" and "2026-12-31: Phase F3").
**Status (2026-12-29), kept: Phase F1 is done and accepted by the maintainer; review pass 1 is done and accepted by the
maintainer; Phase FD is running** (`review_pass1_2026_12/ANALYSIS.md`, all 14 decisions ruled and carried out; the results in the progress log, "2026-12-29"). F1's handoff note is
`f1_handoff_2026-12-27.md` (where things stand, the results of the phase-end checks, the queue, the questions). Every
numbered step of F1 is done (each says so in §5); the plan review at the phase end found rulings of 2026-12-13 that
had never been written into a step, and they were carried out then (progress log, "2026-12-27: F1, the phase-end
checks"). **Earlier status (2026-12-12), kept:** Phase F0 ended on 2026-12-11 and waited for the maintainer's review; F1 starts after it
(the handoff note `f0_handoff_2026-12-10.md`: where things stand, the queue, questions 29 to 55 and, from the
phase-end plan review and the sync of 2026-12-12 (§13.11), 56 on). Every F0 step is done but two parts left on
purpose (step 8's tag and kept SWIG build, before F4; bug 124's tolerance, a question). The bug list has 218 rows,
170 fixed. The phase-end plan review (§4) was made on 2026-12-12: "Current state", the F0 status lines, F1's
"Before starting" (the phase-end clang and sanitizer runs on the final tree are still to do, waiting for a free
machine) and §14. **Earlier status (2026-12-08, evening), kept:** FT9 (change-detection coverage, the maintainer's
extension of FT) was done and waited for the maintainer's review: hand-written C++ 92.3% by the C++ tests alone, the python package 82.6%;
the error paths read and 31 bugs they and the new tests found fixed (`ft9_coverage_extension_2026-12-08.md`). The
FT phase-end review was ruled the same day. Before FT9: **Phase FT was done and waited for the maintainer's phase-end review**
(`ft_phase_end_2026-12-08.md`: what FT did, FT8's exit criteria, nine items for the maintainer). FT3 to FT8 ran
on 2026-12-07 and 08: C++ tests alone 80.3% of the hand-written library (67.4% at FT1), the python package 73.2%
(about 84% of what stays), the sanitizer run clean but for known bugs, the bug list at 124 rows. Nothing of F0
starts before the review. **The record of 2026-12-07, kept:** Phase FT was under way: FT0 and FT1 are done, and **FT2 was held on 2026-12-07** (the
FT2 sitting, seven rounds): every row of both tables is ruled, in each table's last column
(`architecture_review_2026-12-07.md` §4, DR1 to DR37; `ft2_triage_table_2026-12-06.md`), and the plan's steps
now say what was ruled (§0's rows of 2026-12-07, F1 steps 2b and 2c, Phase FD, F5 step 5a, §9). Bug 15 and the
fixture check (bug 23) were done the same evening; bug 37 (the fluorescence fixture) is for the maintainer. The "probe first" bugs were
confirmed (27, 29, 31, 39) and are held by strict `xfail` tests. Next: FT3 to FT7 ("Current state", below). The library code changed so far is
FT0's (the test wiring, bugs 1 to 3 and 6, `Exception`'s `operator<<`; progress log).
**Reviewed on 2026-12-07 at the maintainer's request** (the plan itself, the architecture and the API, what
geocal found after its plan ended, refractor-muses read from its source repository): the record is
`architecture_review_2026-12-07.md`. The architecture is sound, but the plan carried the whole 1.x API through
the conversion unchanged, where a 2.0 may break it. Added: **Phase FD, design changes under the old bindings**
(after review pass 1, §5); deletions decided at the FT2 sitting and made in F1 step 2b, so nothing doomed is
tested or converted; the binding-side API items in F5 (step 5a); design reviewers and a verifier pass in every
review; §13.10 (geocal's fresh review of 2026-12-06 afternoon, which §13.9 had not seen). **The design items
were proposals until the maintainer ruled on them**: the table in that note's §4 was the agenda, Q34 to Q41
(§12) the questions. **The first ruled (2026-12-07, §0): the component `clone()` is removed (DR1).** **The
other 36 were ruled at the sitting the same day** (several not as recommended: the last column of the table
wins over its "Rec." column); its rounds and what each settled are in "Current state". Found on the way: bug
list rows 15 to 35 (14 closed as not a bug), among them a test comparison macro that passes on NaN and on
empty arrays (942 uses; fixed before FT3 writes more tests) and a creator bug that may stop the `.bin.gz`
fixtures from being regenerated (bug 23).

**Earlier status, kept as the record.** (2026-11-24) The plan had the maintainer's answers applied (§0), had
been synced with geocal and the skeleton four times (§13) and reviewed twice by fresh sessions, and no library
code had been changed. The first FT0 item was done: framework has **its own development environment**,
`env/` here, separate from `muses-env` (§0, 2026-11-24; progress log). It has the rebuilt `lidort` and `vlidort`
packages (the `rifle` thermal fixes) and FT0's tools. **Those packages are older than `thirdparty/` since the
second `rifle` merge (2026-11-23, Ross-Li BRDF; F0 step 2):** the supplement's build directories build the three
RT libraries from `thirdparty/` for now, and so do `env/`'s (`BUILD_THIRDPARTY_RT=yes` in `env/Makefile`,
2026-11-24; built and tested on frenchpeas the same day, progress log).
**Work started on 2026-12-06** (maintainer: "start working through the plan"; §0). Before that: **nothing else starts yet** (maintainer,
2026-11-24): the plan is being updated, and there is at least one more pass through geocal's notes (§13) before
the rest of FT0 and then Phase FT start, when the maintainer says so. **That pass was made on 2026-12-02
(§13.8)**, after geocal finished its bug finding and bug fixing phases: Phase FB is extended and gets a fix
part, and FT, F0, F5 and F7 have pointers to what applies to them. Its two questions were answered the same
day (§0: the full FB with a fix part, Q30; geocal's backport default, Q31). §12 lists the questions still open. The record of what was done is `modernization_progress_log.md`.
**Synced with geocal's end on 2026-12-06 (§13.9):** geocal's plan did not end with its fix phase. A
from-scratch review of the finished tree and its follow-up (2026-12-03 to 12-06) found what every phase had
missed, and the maintainer counts it as part of the plan. So this plan gets **Phase FR, a review of the
finished work** (after FB2), **F5 step 12, return values in place of output arguments**, and smaller items in
FT, F0, F1, F5, F7 and FB. This was the last pass through geocal asked for before work starts: §13.9 ends
with the assessment of whether the plan is ready.
**The skeleton's prototypes are done (2026-11-23)**, all but P9, which waits for F6 here: §11 has the
results, and the steps they feed (FT0, F0 steps 4, 5 and 9, F1 steps 5 and 8, F5 steps 0, 2, 4, 6a and 11, §6.4,
§6.5, §6.8, §7.1, §8, §9, §16.4) each have a paragraph dated 2026-11-23.
**Synced with geocal again on 2026-11-16** (its Phases 2 to 5, review pass 1 and the start of its Phase 6
are done): §13.5. **Synced with geocal on 2026-11-12** (its Phase T, Phase 0 and Phase 1 are done): §13.1 lists what
changed here; its three proposals were accepted the same day (§0, tenth round). The sync was then reviewed twice
by fresh sessions (§13.2, §13.3), which corrected it in several places.

Companion documents:

* `claude_notes/code_quality_evaluation_2026-11-10.md`: the evaluation this plan follows from (measurements, defects).
* `claude_notes/pip_package_assessment_2026-11-16.md`: the assessment behind §16 (framework as a pip-built
  Python package with an optional C++ SDK).
* `claude_notes/architecture_review_2026-12-07.md`: the review behind Phase FD and the other design items
  (verdict, what was checked and how, **the decision table for the maintainer, items DR1 to DR37**, bugs found),
  with the eight reviewers' reports, unedited, in `claude_notes/design_review_2026_12/`. "DR*n*" anywhere in
  this plan is a row of that table.
* skeleton (`../cxx-python-skeleton`): `claude_notes/implementation_plan.md` (plan of record there, §0 "Notes for
  geocal (and framework)", §2.1 nanobind probes, §2.3 framework survey, §13 decisions), the four reviews and three
  fix plans, `serialization_blitz_plan.md`, `local_ci.md`, `cxx_python_rules/README.md`,
  `cxx_python_rules/nanobind/README.md`, `cxx_python_rules/lib/DirectorNotes.md`, and
  `claude_notes/framework_prototype_plan.md` (2026-11-12: what is prototyped there for framework, steps P0–P10;
  §11 here).
* geocal (`../geocal-repo`, directory renamed `claude_notes/` on 2026-11-11):
  `cpp_modernization_and_library_plan.md` ("the geocal plan"), `modernization_progress_log.md` (what each
  finished step did and found; split from the plan on 2026-11-12), `test_expansion_plan.md` (Phase T),
  `test_expansion_notes.md`. **Since 2026-12-05 geocal keeps finished records in `claude_notes/archive/`**
  (`bug_hunt_final_review.md`, `bug_hunt_fix2_review.md`, `bug_hunt_fix_plan_1.md`, `bug_hunt_p16_decisions.md`,
  `bug_triage_2026-11.md`, `code_review_pass1_2026-11-14.md`, `phase6_intended_changes.md`,
  `test_expansion_notes.md`, `CODE_QUALITY_ANALYSIS_2.0_2026-12-03.md`): a geocal note named here without a
  path that isn't in its `claude_notes/` is there. Its `claude_notes/README.md` is the index. Its Phase 10
  tools (`script/bug_hunt/`) left its tree on 2026-12-05, at tag `bug-hunt-final` (local).

## Current state and open items (2026-12-27, end of F1)

**Phase F1 is done and waits for the maintainer's review** (`f1_handoff_2026-12-27.md`). In short:

* **What F1 changed:** the dead code and what FT2 ruled out deleted (`clone()`, the MUSES files, `RadiantDriver`);
  `lib/Heritage` and the Python `heritage` subpackage; the RT interface generator in the repository; the warning
  options with `-Wconversion`, clang-format, clang-tidy; `Exception` and `Printable` as the skeleton's; one
  configuration header; the serialization macros; CMake targets and an installed C++ SDK; `pyproject.toml`, the data
  files inside the package, generated `__init__.py` imports. `RELEASE_NOTES_2.0.md` has what a user sees.
* **Checks:** `check_all.sh` has rows for the format, the RT files, heritage, engine names, the SDK, the generated
  imports, clang-tidy and the director classes; `ci_local.sh` a `nobindings` configuration, and it reports `oss` as
  skipped where the OSS data files are missing.
* **Coverage** (`coverage_f1_end_2026-12-27.md`): hand-written C++ 93.0% by the C++ tests alone, the Python package 97.3%.
* **`maintain_1.12`** has the backports (T28) and its review's fixes, at `9e5d08bc`, pushed 2026-12-28.
* **The golden files are written with Boost 1.92** (archive library version 20). Boost 1.93, in the canary `newest`,
  writes 21. `golden_archive` failed there though every old archive reads correctly; since 2026-12-31 it leaves that number out, so
  moving the default environment to Boost 1.93 needs no new files (`env_update_third_party_checks.md`).

**Phase FD (2026-12-29, night): every step is done and committed, not pushed** (`58a3d7f0` to the end of the day): FD0 to FD5, FD7,
FD8's rename, `AtmosphereLegacy`'s removal, the fixtures, the review by sessions that made none of the changes
(`review_fd_2026_12/README.md`), the numbers and the timings (progress log, "The review, the numbers and the timings"), the Lua variant.
The sanitizer run, the clean check on the final tree and the long tests are done too (progress log, "The final checks").
**Accepted by the maintainer on 2026-12-30** (§0). The configurations not run on the phase's end (clang, OSS, multiview, minimums, ...)
ran before F2 changed anything and are F2's baseline.

**Phase F2 (2026-12-30): done and committed, not pushed** (`7e59762b` to `581826de`), **accepted by the maintainer on 2026-12-31**. Boost is left where it is
serialized, in the API or needed by luabind (`shared_ptr`, `optional`, `array`, `rational`, `operators`, serialization, iostreams, ...); only its iostreams and
serialization libraries are linked. The results of every configuration, the long tests, the numbers and the timings are in the progress log,
"2026-12-30: Phase F2". The golden archive tests leave out the archive header's library version, so that Boost 1.92 and 1.93 both
pass (geocal's suggestion, approved the same day; `lib/Support/archive_test_support.h`).

**Next** (from §4): review pass 1 is done (2026-12-29); Phase FD (FD0's sample first; no last backport
batch for F1's bugs, ruled 2026-12-28: 66, 84, 106 and 211 stay out of `maintain_1.12`; review pass 1's own backports, ruled
the same day, are decision 1 of `review_pass1_2026_12/ANALYSIS.md`); F2 is done (2026-12-30) and accepted; F3 is done (2026-12-31) and accepted (2027-01-01); then the missing parts of FB's first cheap round (ruled the same day), then F4.

**The record of the end of F0 (2026-12-12), kept.**

**Phase F0 ended on 2026-12-11 and waits for the maintainer's review** (plan review of 2026-12-12, §4; the
handoff note is `f0_handoff_2026-12-10.md`). Phases FT (FT0 to FT9) and F0 (steps 1 to 10, with 2a, 4a, 6a, 8a,
8b and 9a) are done; the progress log has a dated section for each step. Two parts are left on purpose: step 8's
`swig-final` tag and kept SWIG-era build (just before F4), and bug 124's tolerance (handoff question 47). **Since then:** the
value type rulings of 2026-12-15 (§0) and the sync with geocal of 2026-12-18 (§13.12), whose handoff
questions 61 to 65 were answered the same day (§0). In short:

* **Builds** (`../framework-build/`, one environment per build directory, `env/Makefile`): `debug`, `release`,
  and the variants `debug-lua`, `-minimums`, `-clang16` (F0 step 5), `-oss` (step 2a), `-asan`, `-coverage`,
  `-multiview` and the canary `-newest`. `check_all.sh` and `ci_local.sh` with their baselines (warnings, ruff,
  the names-level API snapshot) and the golden archives exist since steps 5 and 6; the SWIG-era results are
  recorded (step 8, `script/check_all_baseline/swig_era/`); the numerical and timing baselines likewise.
* **Last results** (the handoff's table): Debug and Release `check_all.sh --no-style` after the last ruling
  (2026-12-11): every C++ suite, python 2588 passed and 122 skipped (Debug), 2582 and 128 (Release), golden
  archives unchanged, no new warning, the numerical baseline 0 difference. ASan (`-j 6`) on 2026-12-11 before the
  rulings: 286 of 286, 2558 passed. `debug-clang16` last at step 5, `debug-oss` at step 2a, `debug-lua` after 9a.
* **What F0 changed** besides the bug fixes: C++23 (bit-identical numerical baseline), CMake 3.27 and the warning
  options, `_GLIBCXX_ASSERTIONS` in every build type (step 4a), the serialization guards gone (step 7), the
  skeleton's last SWIG-era rules copied (step 10), the OSS variant (step 2a), ReleaseFast deleted (2026-12-09).
* **Coverage** (FT9, 2026-12-08): hand-written C++ 92.3% by the C++ tests alone, the python package 82.6%. Not
  measured since: there is no F0-end baseline yet (F1, "Before starting").
* **The bug list has 218 rows** (counted 2026-12-12 from the table): 170 fixed, 41 open, 2 closed (14, 97), 2
  ruled as today's behaviour (87, 156), 2 partly fixed (32, 191) and 1 confirmed and owned by FD3 (29). Every
  open row names its owner (an F1 step, FD, F5, FB or the maintainer). Every fix has a test that failed first and,
  where a user could see it, a line in `RELEASE_NOTES_2.0.md` ("Changed results" included).
* The maintainer's rulings of 2026-12-10 and 11 on the triage (`bug_triage_2026-12.md`) are carried out, except
  bug 124's tolerance (question 47).

**Next** (read from §4's order): the maintainer's review of F0 and his rulings on the questions (the triage's
T1 to T28; the handoff's 29 to 55, and 56 on from this review and the sync of 2026-12-12, §13.11); the triage's
accept and delete rows closed; the backports if wanted (T28, cheapest before F1 step 2b); then **Phase F1**,
from its "Before starting" list (the phase-end checks F0 left, the rulings that block step 2b), through its
steps; then review pass 1 and Phase FD, then F2.

**The record of FT (2026-12-07 and 08), kept.** FT0 and FT1 were done on 2026-12-06 and **FT2 on 2026-12-07
(the FT2 sitting):** one sitting with two tables, the triage table (`ft2_triage_table_2026-12-06.md`: test,
delete, accept) and the design decisions (`architecture_review_2026-12-07.md` §4, DR1 to DR37: do, consider,
leave), every row ruled in its last column; each row's claims were checked by sub-agents before its ruling (the
progress log's 2026-12-07 entries have what each check found). The rulings are carried into the steps below (§0,
FT3 to FT7, F0, F1 steps 2b, 2c and 14, Phase FD, F5 steps 5a, 7 and 8, §9). FT3 to FT8 ran on 2026-12-07 and 08,
FT9 on 2026-12-08. At the sitting the bug list had 35 rows; FT's "next" list of that day (bug 15, bug 23's
fixture check, the "probe first" bugs, FT3 to FT7) was done by 2026-12-08. FT1's coverage, for comparison: 67.4%
of the hand-written C++ from the C++ tests alone, the python package 43.7% (`ft1_coverage_2026-12-06.md`).

**The sitting, by round** (started 2026-12-07, ahead of bug 15, which it doesn't depend on; rulings in §0
and in the tables' last columns):

| Round | Items | State |
|---|---|---|
| 1. How the work is organized | Q35, Q33, Q32, Q25 | **Done 2026-12-07:** FD before F2; FR confirmed, reading refractor-muses too; return values at scope (b); the old generator repository kept until 2.0 is on `master` |
| 2. What is deleted before a test is written for it | DR2 to DR9, Q5, the triage rows on the same code (B5 to B9, C4, C5, D1, D2, D4, D6, E, H2 to H6) | **Done 2026-12-07**, item by item, each row's claims checked first by sub-agents (several were wrong: the progress log has the list). Kept: the Connor solver, the GSL solvers and the whole solver framework (DR2, DR3, DR19: leave), the C++ OSS classes (to be made testable against refractor-muses' `liboss`), `MerraAerosol` and the initial guess classes, `Level1bCache`, `Level1bScaleRadiance`, the noise model classes, `LRadRtFixedStokesCoefficient`, `FdForwardModel`, `ApplyInstrumentUnits`, `SolarAbsorptionGfitFile`, `AbsorberAbsco`'s reporting methods, `rh` and `constant`, the Stokes vector notification, the executor with `output/` and `run_rf_config.py`. **New: the `Heritage` directories** (§0). Deleted: see the tables' last columns. `AtmosphereLegacy` goes at the end of FD. Deferred: to DR15, DR16 (round 3), DR24 (round 4), DR31 (round 5); to James (round 6): `rt_driver_compare`/`_scenario`, the creators and `omi/config` |
| 3. Narrowing the interfaces | DR11 to DR20, Q38 | **Done 2026-12-07**, each row checked first by opus sub-agents, all ruled as the session recommended after the check: DR11 do (the Stokes functions down in FD, the base merge and `reflectance_ptr` at F5); Q38 the name `reflectance` stays, documented, unit labels fixed; DR12 do; DR13 do, a no-op `setup_grid()` kept one release; DR14 the name only; DR15 do, the functions moved to `AtmosphereStandard`, timed; DR16 the smaller version; DR17 two parts in FD, two at F5; DR18 do, `rh` and `constant` kept; DR19 leave; DR20 leave |
| 4. State vector and mappings | DR21 to DR25, Q36 | **Done 2026-12-07**, each row checked first by opus sub-agents: DR21 the smaller version (`attach(obs, start)`, `blocks()`, seeding, the setter deprecated; the attached-or-fixed check an opt-in diagnostic); DR22 the smaller version (`retrieval_size`, `StateMappingAtIndexes` returns a copy, numpy, `from_x_subset` into framework); DR23 do; DR24 three steps in order (eager reads, bug 29, the duplicate edges), the `Ils`/`Instrument` chain kept with a test; **Q36: a cheap sample in the skeleton first**, FD0 only if it fails |
| 5. Value types, names, the Python surface | DR10, DR26 to DR36, Q37, Q39, Q40 | **Done 2026-12-07**, each row checked first by opus sub-agents, geocal's `mkinit` and shelve work read for DR34 and DR36: DR26 scoped (the spectral types deep, `ArrayAd` stays shallow); DR27 do; DR28 the smaller version; DR29 the rename by script, lowercase keywords for both libraries, `num_channels` left; DR30 with geocal; DR31 at F5, reverse division now; **DR10: a trampoline for every class Python subclasses, every `ImpBase` (three new), four named extension points; 13 of 51 get none**; DR32 keywords and the `None` rule, no options struct; DR33 the rule and the check on dispatched names; DR34 geocal's `mkinit` setup, `__all__` in every module, nothing heavy at import; DR35 stubs shipped; DR36 as geocal, the init file opt-in, sqlite and json dropped |
| 6. What to tell James McDuffie | Q41, DR37, `omi/config` (DR8); from round 2: does he still need `rt_driver_compare` and `rt_driver_scenario` (DR4) | **Done 2026-12-07** (checked first by an opus sub-agent): DR37 left (its reason was wrong; his multi-view work stays as it is); **DR8: the MUSES files deleted from framework and `omi/config` removed from refractor-muses**; the creators: no trimming, kept if the class is kept, fixed and tested; his two unfinished driver files deleted. His work is merged, so nothing waits for him; what to tell and ask him is `james_mcduffie_list_2026-12-07.md`, for the maintainer to send |
| 7. The rest of the triage table | A1 to A17, B1 to B4, B10, C1 to C3, C6 to C11, D5, D7, D8, §12's unnumbered questions | **Done 2026-12-07** (checked first by a sonnet sub-agent; the corrections are in the table's section H): the A rows and D5 test; A11 and A12 into the build (both dropped by accident in file moves); the C rows accept, C11 deleted; B2 and B10 deleted; **B3 kept, with the test that uses it**; D7: find the cause by building the commit that made each expected file, before any value is regenerated; D8 closed (bug 14 was not a bug). The cost of `AutoDerivative`'s virtual base is not measured in this plan. B4 (two PCA binning files never built): deleted |

Q24 (conda package, wheel or both) is in no round: it is answered at the end of F7.

**Open, each with its owner:**

| Item | Owner |
|---|---|
| ~~FT2 decisions: the triage table (test, delete, accept; five questions)~~ | **Done 2026-12-07** (the FT2 sitting; the table's last column) |
| ~~The design decisions DR2 to DR37 and Q34, Q36 to Q41~~ | **Done 2026-12-07**: every row ruled (the review's §4, last column; §0's rows of that day; §12). Phase FD's steps and the DR items in F1 and F5 now say what was ruled |
| The old `rt_interface_generation` repository: a last commit pointing to framework, once the 2.0 changes are merged to `master` (Q25; outside this plan, end of §5) | Maintainer, after the plan; the last phase's handoff note reminds |
| ~~Removing `clone()` (DR1, decided 2026-12-07)~~ **Done 2026-12-25** (`ff144c14`) | F1 step 2b; until then nothing new is written on it (no test of it in FT3 to FT7, no `clone()` for a new class) |
| Telling James McDuffie what the sitting decided that touches his work (`clone()` going, his `GroundRossLi::clone` included; DR11, DR15, DR16, DR18, DR13, DR29; `rt_driver_compare`/`_scenario` deleted; DR37 not taken) and asking him six questions, each with the default taken if he has no view: `james_mcduffie_list_2026-12-07.md` | Maintainer; nothing waits for his answer |
| ~~Bug 15 (the comparison macro)~~ | **Done 2026-12-07**: geocal's `matrix_close`; no test site newly failed (progress log) |
| ~~Bug 23 (the `LidortRt` creator; whether the `.bin.gz` fixtures can be regenerated)~~ | **Done 2026-12-07**: fixed; seven of the eight configuration fixtures and `uv_atmosphere` regenerate and load in `test_all`. Found on the way: bugs 36 (the albedo initial guess, fixed) and 38 (`ConnorSolver`'s uninitialized `gamma`, fixed) |
| ~~The fixture writer's part~~ (**done 2026-12-18**); the rest open: **Bug 37: the fluorescence fixture can't be regenerated** (the creator's Python `SpectrumEffectNone` placeholder is serialized as a SWIG director, which C++ can't load; `None` in its place crashes the binding) | ~~Maintainer~~ **Ruled 2026-12-08** (FT phase-end review): `None` made to work in the binding at F5 step 5 (DR32); until then the fixture script writes null pointers, as the committed fixture holds. In the fixture writer since 2026-12-18 (handoff question 52; it was): F1 "Before starting", before step 2b regenerates the fixtures |
| ~~The "probe first" rows (the stale optical-depth cache of the review's §5, bugs 27, 29, 31)~~ | **Done 2026-12-07**: all four confirmed by probes (the cache is bug 39), each held by a strict `xfail` test; the fixes have the owners their rows name |
| ~~Bugs 10 to 12: are the long cases' expected values stale, or the code wrong?~~ | **Done 2026-12-10** (F0 step 8a found the cause, step 9 fixed: the expected files predated `48356a2d`, regenerated; no code change) |
| ~~Bugs 4, 5, 7, 8, 9, 13, 16 to 20, 22, 24 to 26, 31, 32, 34: open, each with its row~~ | **Done 2026-12-10** (F0 steps 9 and 9a): all fixed but 32, partly fixed; its rest (`copy.copy` and `copy.deepcopy` of `AutoDerivativeDouble`) is F5 step 5a with DR31 |
| Bug 21 (seven wrong `clone()` bodies) | **Closed 2026-12-25** as "code deleted" (DR1, F1 step 2b, `ff144c14`) |
| Bugs 28 (creators that set attributes C++ never sees), 33 (`None` crashes) | F5 steps 5a and 5 |
| Bugs 27, 29, 30 | 27: FD4 (with Q38's documentation; left there by F0 step 9 on 2026-12-10); 29 and 30: FD3 (DR24's second step) |
| ~~Bug 35 (three cases that check nothing), the never-built test files (A11, A12, B1)~~; ~~`string_vector_to_char_test.cc` in the OSS variant~~ | **Done 2026-12-08** (FT4); the OSS one is F0 step 2a, **done 2026-12-10** (`string_vector_to_char_test.cc` was already built everywhere since FT9 step 4a; the OSS suites run in `VARIANT=oss`) |
| ~~**FT's phase-end review**~~ **Ruled 2026-12-08** (the note's last section; two JPL issues drafted in `issues_to_file_2026-12-08.md` for the maintainer to file; bug 86 on James's list; backport real fixes where cheap) (`ft_phase_end_2026-12-08.md`: bugs 37 and 87, `PCARt`'s Jacobian, the gas optical depth's d/dPs, two criteria met as measured, the relaxed print check, James's bug 86, the backport candidates, what FT left undone) | ~~Maintainer, before F0 starts~~ **Done 2026-12-08** |
| **The old JPL issues** (`github_issues_open_2026-12-08.md`; reviewed in `github_issues_review_2026-12-08.md`; **the reviewer's nine recommendations accepted by the maintainer 2026-12-08**): to close now, on rifle: #47 (`number_stream()` stays: `FirstOrderRt`'s driver and `LRadRt` use it) and #9 (the Doppler object is needed for the solar distance). #59 and #33 go to James McDuffie's list. Steps that close one say so when done, with the check; F1 step 2b, FD1, FD4 carry the rulings. **F0 step 9 closes #130** (bug 86; `derivative_all_rt/vlidort_rt` to 0 expected failures). **FD1 adds a test for #63** (state vector shrinking between steps, a holder left unattached; bug 165) and partly answers #70 (`blocks()`). **F1 step 2b** removes the `Dispersion` alias (#10, closed without a rename unless FD8 takes it) and `IlsImpBase`'s `hdf_band_name` (#11 only partly). An `AbscoHdf` test with a NaN-padded Temperature grid (F0 step 9, or FT9 if cheap) closes #34 if it passes. Nine questions for the maintainer in the review | Maintainer (the questions); each step's session (the closing check) |
| ~~The bugs FT found (rows 40 to 124)~~; the bugs F0 found (125 to 218) | **Triaged 2026-12-10** (F0 step 9a, `bug_triage_2026-12.md`): each open row names its owner in the bug list's status column; the triage's accept and delete rows wait for the maintainer (handoff, queue item 2) |
| The other suspicions of the review's §5 (eager handlers are DR24's first step; the rest) | FB's cheap steps after FT8, each as a probe |
| The skeleton sample for the state mixin (DR25, Q36): framework's real virtual-base shape bound with nanobind, about a day; **since 2026-12-12 with a second form to try, geocal's 7.3 experiment** (the second base held as a member and forwarded; §13.11, FD0) | Before Phase FD (FD0); both forms (question 59, 2026-12-13) |
| ~~geocal's design groups (its `CODE_QUALITY_ANALYSIS_2.0.md` §10, groups 2 to 6) have no answer yet~~ **Answered 2026-12-11** (groups 2 to 6 there, 7 to 9 in its `code_quality_review_2026_12_07.md` §9); DR29 (b) (lower snake case keywords) and DR30 (python exception classes, `RuntimeError` subclasses) carried out in geocal (`c24ea7892`, `7d9139202`, 2026-12-12) | **Read at the sync of 2026-12-12 (§13.11)**; framework's side in F1 steps 3 and 6, F5 steps 1, 5a |
| geocal's review of its own plan (geocal `48ffc157f`, 2026-12-07): §10 of its `code_quality_followup_lessons_for_framework.md` **was read** by the sub-agents of rounds 5 and 6 for the rows DR29, DR30 and DR36 (progress log, 2026-12-07). The rules-library defects it lists (`None` inside a list argument, a member returned by value reaching Python as a view, a writable view from a `const vector<shared_ptr>&` getter, an unbound trampoline override name, an `int*`/`double*` output buffer bound directly, a Blitz member shared between copies) are not checked in framework's copy; **two are fixed in the rules library since 2026-12-12** (BA6, `None` in a list only for `.none()` arguments; BA8, a by-value array that shares its block is copied; skeleton `a65cc4a`, §13.11); the others not checked there | F5 step 0's rehearsal (its list, the tests stay); read at the sync of 2026-12-12 (§13.11) |
| **Done 2026-12-18 to 19** (all at the lock, the stale ones deleted): ~~`pixi-env-release`, `-asan`, `-coverage`, `-multiview` are still on the python 3.13 lock~~ The environments against their locks (checked 2026-12-12, package lists of each `pixi-env-*/pixi.lock` against `env/*/pixi.lock`): `debug`, `release`, `debug-asan`, `-minimums`, `-lua`, `-clang16` and `-oss` are at the lock; **`debug-coverage` and `debug-multiview` are not** (the RT package builds before 2026-12-09); the four measurement builds `release-{base,assert,hardened,hardrest}` (F0 step 4a) are stale too | coverage and multiview: brought to the lock (`make -C env update-env BUILD_TYPE=Debug VARIANT=...`) by F1's "Before starting" before their phase-end runs (handoff question 54); the four measurement builds: the maintainer (question 46: delete) |
| ~~F0's missing phase-end checks~~ **Done 2026-12-18 to 19** (progress log; coverage in `coverage_f0_end_2026-12-19.md`): clang (last at step 5), ASan (before bugs 189 (e), 215, 217 and 55's changes), and minimums, multiview, newest and coverage (not since before step 9, so no F0-end coverage baseline) | F1, "Before starting" (first item); heavy, so each when the machine is free (a geocal session is live, 2026-12-12) |
| F0 step 6's "count the coverage of the corpus by member type": no record of it (the `member/` archives cover the Blitz element types, ranks and storage orders, `optional`, strings and vectors, but nobody counted the serialized members by type) | F3, "Before starting" (where geocal found its gaps) |
| F0 step 6's XML copies of the configuration fixtures: 78 MB, outside the repository (`../framework-build/golden_fixture_xml_2026-12-09/`) | **Kept outside** (the maintainer, 2026-12-13, handoff question 44): the "before" side of the fixture regeneration before F1 step 2b (question 52); **deleted at the end of FD**, once that and FD's regeneration are recorded |
| `BUILD_THIRDPARTY_RT=no` (F0 step 2): back to the conda RT packages once they are rebuilt from `develop_2_0`; no step owns it | Maintainer (handoff question 45); proposed owner: F1 step 9 (CMake), with the supplement's package rebuild |
| The supplement's `build_conda*.txt` and `muses-env` are no longer framework's development path; the supplement still builds framework that way for MUSES (`BUILD_FRAMEWORK=yes`) | Nothing to do now; F0 step 2 says what changes there |
| **From F1, for the shared rules** (the skeleton takes them; F5 step 1 copies back): bugs 223 and 227, the `-Wshadow` line and the tidy change in `weak_ptr_serialize_support.cc`, the XML archive exception of Boost 1.93 in `serialize_function.cc`; from review pass 1, the archives' `std::locale::classic()` in `serialize_function.cc` (S12) and `RuntimeError` in `swig_pickle.i` (S27) | F5 step 0 (before the rules are copied from the skeleton); the maintainer pushes the skeleton |
| **From F1:** bug 225 (an array with an odd stride) | F5 step 5 (nanobind's array casters replace the rule) |
| **From F1:** bugs 229 (`InstrumentDoppler`'s Jacobian) and 235 (`RayleighGreekMoment`'s static) | FD4 |
| **From F1:** `UNUSED` in the docstrings of `check_all_baseline/swig_era/api_full.txt`; `pytest_wrap.sh` doesn't set `LUA_PATH` | F5 step 8 (the snapshot is replaced there); the first Python test that needs Lua |
| **From F1:** licences of LIDORT, 2stream and `l_rad` | **Settled 2026-12-27** (the maintainer): LIDORT and 2stream GPL 3, `l_rad` framework's (`thirdparty/README.md`) |
| **From F1:** "Porting refractor-muses" in `RELEASE_NOTES_2.0.md` is empty | The step that first breaks refractor-muses' code; at the latest F5's end (§9 has the list) |
| ~~**From FD:** an empty `ArrayAd()` has `number_variable() == 1` and isn't constant; make it 0 (ruled 2026-12-30)~~ | **Done 2026-12-31**, the last step of F3 (progress log) |
| **From FD:** `AerosolOptical.pf_mom`'s plain-array overload | F5 step 5a |
| **From FD:** test gaps: `PCARt` with a changed number of layers; nothing fails if the atmosphere isn't read at the start of a calculation; removing only the atmosphere from the state drops the ground's derivatives | FB's tests, or the first step that touches the code |
| **From FD:** the geometry type for the RT drivers (review pass 1's decision 7) and the b2 sign fix, for James McDuffie | Maintainer |
| A `jpl_master` push from the maintainer | Merged into `develop_2_0` as its own step when it comes (§1) |

**Reminders** (things to push or pull elsewhere, kept as geocal's §12 is; §13.7): **geocal's rules library
batch (its code quality follow-up step 2) is in the skeleton, committed and not pushed** (2026-12-12; first noted
here that day by another framework session, then synced, §13.11): `/data2/smythdata/cxx-python-skeleton` branch
`modernize`, `a65cc4a`, `d75aa3e`, `17ae028`. The maintainer pushes the skeleton before F5 step 0. **Where the
rules library lives (maintainer, 2026-12-12, question 58):** `cxx-python-rules` is meant to be the source and, in
the end, the authority; while the plans run this is inverted on purpose, and updates are made in the skeleton (and
the projects), closer to where they are used. Bringing everything back into `cxx-python-rules` and making it the
authority waits until after this plan (and geocal's); until then it stays as it is (no commit since 2026-11-05,
SWIG-era files only), and framework takes the rules from the skeleton. The skeleton's `cxx_python_rules` equals geocal-repo's file by file except `__init__.py`
(`diff -rq`, 2026-12-12), so F5 step 1 copies from the skeleton at `17ae028` or later; §13.11 lists what the copy
brings and what framework does with each. **Since then (2026-12-18, §13.12):** nine more skeleton commits to `65e5413`, the value types and geocal's
step 8 helpers among them (the rules library is the same in both trees again, its version still 2), so the
copy is from `a75abcb` or later; the skeleton's `modernize` is 69 commits ahead of its remote (the push before
F5 step 0, above). **Done by that batch, so struck:** ~~geocal's two fixes that framework
depends on are in geocal's tree only~~ (`FORCE_COPY` on constructors and `override_arg` are in the skeleton since
`a65cc4a`); ~~the skeleton is behind geocal for the serialization code~~ (`serialize_function.{h,cc}` are the same
in both, with the write directory and the XML end check). **Still for the skeleton (maintainer, 2026-12-07,
DR36):** `ArchivePath`, which is geocal's own class (`lib/GeoCalCore/Support/archive_path.h`), not in the rules
library: framework copies it from geocal for now; and the shared `cxx_shelve.py.sample`, which still has the
sqlite shelf and a `chdir`. ~~`rifle` branch commit
`83ff05fd` (the two `MAXBRDF_IDX` checks) to be pushed and pulled by James~~ done: it is in JPL's `master`
(PR #127, checked 2026-12-06). **The maintenance branch is `maintain_1.12`** (renamed 2026-12-06 from a
`maintain_1.28` that had arrived here by a push, probably from rifle, and fast-forwarded to JPL `master`'s
`a4d71eea`, PR #128, which holds every `master` change merged into `develop_2_0`); if rifle or JPL's GitHub
has a `maintain_1.28`, rename or delete it there too. The RT packages rebuilt
in the supplement once `thirdparty/` is settled (at a commit with `a4d71eea` or later: James's multi-view work of
2026-11-30 to 12-03 changed `thirdparty/vlidort-2.8` after his 2026-11-23 answer below), then `BUILD_THIRDPARTY_RT=no` in `env/Makefile` and the
`BUILD_*` flags out of the supplement's `build_conda*.txt` (F0 step 2). A rifle handoff names the branches rifle
must pull. **After the plan, when 2.0 is merged to `master`:** the old `rt_interface_generation` repository,
maintained until then, gets its last commit pointing to framework (§0, Q25; end of §5).

## 0. Decisions from the maintainer (2026-11-10, tenth round 2026-11-12)

| Topic | Decision |
|---|---|
| The skeleton's and geocal's decisions (§2) | Accepted for framework. Any of them can be revisited if framework needs it |
| Relation to the other two | **framework is a peer**, not controlled by the skeleton or geocal. Much of what is in the skeleton came from geocal's needs, and framework's needs count the same way. The skeleton is small, so prototype there where that answers a question cheaply; it is not a gate |
| Lua | **Keep it if the cost stays reasonable.** OCO, which framework was forked from, still uses Lua and the two may be connected again. It is a nice-to-have: if it becomes too expensive, let it go. Cost measured in §15 |
| Generated RT interface files (2026-11-19; supersedes "treat as source" of 2026-11-10) | **Generated, by a generator kept in this repository, with its output made small; the full field interface stays**, since what will be needed later is not known. All four: LIDORT, VLIDORT (with the common Spurr classes), 2stream and first order. The generator was in this repository until commit `ae76592f` (2026-01-27), which moved it to `../rt_interface_generation` (last commit 2023-02-09). Tried on 2026-11-10 and 2026-11-19: every script runs after small repairs and reproduces framework's files except for known hand edits (§6.6). **It comes in by a subtree merge into `script/rt_interface_generation/`**, so its history is kept, and **its parser is brought up to date** (`fparser.two` of the maintained `fparser`, not the old F2PY parser it was written for): the same rule as for the rest of this plan, pay the accumulated debt now. Alternatives weighed, and why no third-party tool does this, in `rt_interface_alternatives_2026-11-19.md` |
| Old instrument repositories | Need not build against `develop_2_0`. Breaking the API there is fine |
| `ABCMeta` on subclasses of C++ classes | Remove the `ABCMeta` use. No workaround in the bindings |
| refractor-muses | Out of scope, used only as a reference for how the API is used. Breaking it is acceptable; **every break and its fix is recorded in the release notes** (§9) |
| Maintenance branch | Yes: cheap, though less needed than geocal's (F0 step 1) |
| Backports to `maintain_1.12` (fourth round, 2026-11-10) | **Left open on purpose.** After FT and the F0 bug fixes, give the maintainer the list of bugs found; the backports are chosen then |
| Test goals (fourth round) | Start from geocal's targets. Judge how reasonable they are for framework once into FT, and propose changes with numbers |
| CI (fourth round) | **Out of scope.** JPL has a CI that works through refractor-build-supplement and will be used. During development the tests are run by hand. The `ci_local.sh` in this plan is only a script for that hand run; no workflow is added |
| Extra environments (fourth round) | Under `env/` in this repository, as geocal does |
| Development environment (2026-11-24) | **framework builds get their own environment, separate from `muses-env`**: `env/linux/pixi.toml` and its lock here, made by `env/Makefile` (geocal's pattern) into `../framework-build/pixi-env`, CMake build directories `../framework-build/build-<type>` installing into it. The RT packages come from the supplement's channel; nothing from the MUSES stack, so no conda `refractor-framework` package to fight `ninja install`. Tools are added there, not to the supplement's lock (supersedes FT0's and F0 step 2's "through the supplement's `make update-lock`"; §8). gcc 16 and Boost 1.92 as the supplement's `variants.yaml`; python 3.13 for now; **changed the same day, below: the default moves to the newest packages and a minimums environment is added**, as geocal has. conda-forge packages from the last week are left out (`exclude-newer`, conda-forge only) |
| A bug-finding phase (2026-11-24, Q26) | **Yes:** Phase FB (§5), modeled on geocal's Phase 10 and the skeleton's kit. Its cheap steps after FT and again after F5, by a session that didn't write the code, finding only; fix plans and backports after it |
| When work starts (2026-11-24, Q28) | **Wait.** The plan is being updated now; there is at least one more pass through geocal's notes before anything is started. **Superseded 2026-12-06:** the passes were made (§13.8, §13.9) and the maintainer said to start, using sub-agents (the cheaper model where it fits) and the separate review session for reviews of decisions |
| Hardening flags in release builds (2026-11-24, Q27) | **Measure, as geocal did** (its Phase 7a.4), before deciding: F0 step 4a. **Measured 2026-12-09:** `_GLIBCXX_ASSERTIONS` in every build (cost within the noise; option `REFRACTOR_GLIBCXX_ASSERTIONS`, on), not `-fhardened` (+0.7 to +1.6%), as geocal. Release gets `_FORTIFY_SOURCE=2` (conda's `CPPFLAGS` have it, CMake doesn't read them): **the maintainer 2026-12-13, F1 step 9**, not measured alone |
| Environments (2026-11-24, Q29) | **As geocal:** `env/linux` is the default on the newest packages the supplement's RT packages allow (python 3.14 if framework's dependencies have it), locked; **a minimums environment** (`env/minimums`: gcc 16, python 3.13, Boost 1.92, locked) built and tested by `check_all.sh` like the default; the canary `env/newest`, not locked. Supersedes "no separate minimums build" (§2, F0 step 2) |
| The full bug-finding phase (2026-12-02, Q30) | **Yes.** The cheap steps stay after FT and again after F5. After review pass 3, FB runs the steps that found most of geocal's bugs (conformance tests over every class, the two extra oracles, pattern sweeps, readers, references from outside), then a fix part, FB2, and a review of the fixes by a session that fixed nothing (§5, Phase FB; §13.8) |
| Backport default (2026-12-02, Q31) | **geocal's rule (its D13) for `maintain_1.12`:** fixes of crashes, errors and leaks go back by default; a fix that changes a result for valid input goes only when the maintainer names it. A backport batch is reviewed on the old branch (§1 rule 13) |
| `thirdparty/` and building without conda (fifth round, 2026-11-10) | **Leave `thirdparty/` in place.** A build outside conda is desirable but, like Lua, not maintained actively: keep the pieces so they can be brought up to date when needed. No testing of it; just check it isn't stale (F0) |
| Old build files (fifth round) | **Remove** `environment.yml`, `Dockerfile`, `configure.sh`, `python.sh`, `requirements.txt` and `conda_recipe/` |
| `claude_notes/*.html` | Generated by emacs for display. The `.md` is the authority; the `.html` may be out of date and is ignored by git and by agents (`AGENTS.md`, `.gitignore`) |
| VLIDORT packaging (sixth round, 2026-11-10) | VLIDORT was added recently and is still built from `thirdparty/`. **It should get a conda recipe and be treated like the other RT packages (LIDORT and the rest).** Not set up yet; to do (F0 step 2, §8). Package name **`vlidort`**, as `lidort`. The existing `muses-vlidort` is a separate package (a different VLIDORT version, used by refractor-muses through its CLI only): leave it alone and keep maintaining it, though it will probably go away. The package names are a little confusing; leave that for now |
| luabind recipe, `.travis.yml` (sixth round) | Move `conda_recipe/luabind` to the supplement; delete `.travis.yml` with the other old build files |
| Build without Boost.Serialization (seventh round, 2026-11-10) | **Dropped.** Delete the `FP_HAVE_BOOST_SERIALIZATION` guards |
| `mdspan` extent (seventh round) | **Tiers A, B and C** (§7): the Python boundary, the C and Fortran boundary, and the narrow data interfaces as planned work, not only when a file happens to be touched. Tier D (the numerical API) stays out |
| `namespace std` overloads in `auto_derivative.h` (seventh round) | **Document and leave.** The maintainer's understanding is that Blitz needs them there to find the functions |
| Formatting and lint rules (eighth round, 2026-11-10; for `.clang-tidy` superseded by the tenth-round row below) | **The same rules as the skeleton and geocal**: their `.clang-format` (the two copies differ only in comments) and the skeleton's `.clang-tidy` check set (geocal's is the same file with fewer checks switched on so far), not a framework variant. **Neither is applied to `thirdparty/`** |
| `.clang-tidy` settings (tenth round, 2026-11-12) | **Take geocal's settings where its reason holds here** (F1 step 5), in place of "the skeleton's check set unchanged" of the eighth round. The skeleton's P1 brings the skeleton's and geocal's files back together; `thirdparty/` stays excluded |
| Sanitizer and clang builds (tenth round) | **Run by hand** at the end of each phase and before a review pass, not in every `ci_local.sh` run (F0 step 5) |
| Progress log (tenth round) | **A separate file**, `claude_notes/modernization_progress_log.md`, from the first executed step (§1 rule 9). §14 here ("Changes to this plan") stays the log of changes to the plan |
| Sanitizer option before FT (eleventh round, 2026-11-12) | **Approved:** the `REFRACTOR_SANITIZERS` CMake option joins the pre-FT slice of F0 (FT0), so FT's tests can be run under the sanitizer build. Running that build stays a by-hand step |
| F4 and F5 (ninth round, 2026-11-10) | **In order, on `develop_2_0`, no side branch.** It is fine for things to be broken on the development branch for a while, as long as they get fixed |
| Python tests and install (seventh round) | Keep as they are: tests run against the installed package, no editable install |
| RT interface generator (seventh round; decided 2026-11-19) | Was left open for F1 (Q19). **Decided: keep and repair the generator** (row "Generated RT interface files" above); the work is spread over F1, F4, F5 and F6 (§6.6) |
| Threading (fourth round, revisited 2026-11-13) | **Deferred to future work.** Considered and possible (§5 F8, `threading_evaluation_2026-11-13.md`): the RT codes are not thread-safe as built, but can be with a build flag and a large stack per thread, and framework's C++ needs one copy of the RT and atmosphere per thread. Until it is decided to be worth it, put in support where it is cheap so it is in place, and don't work towards full thread safety |
| Versions and branch names (third round 2026-11-10, revised 2026-11-22) | **The current release is 1.12.0.** `master` (commit `efeeeff9`, 2026-11-21) made `REFRACTOR_MAJOR_VERSION` in `CMakeLists.txt` the one place the number is set, changed it from the old 8.0.0 to 1.12.0, and made both `setup.py` files read it; tags `v1.0.0` to `v1.12.0` now exist (`v1.12.0` on `4519caea`, the rest added on 2026-11-22). This supersedes the 2026-11-10 reading that CMake's 8.0.0 was the real number. The maintenance branch is **`maintain_1.12`**. The development branch is **`develop_2_0`** (it was `develop_2_0`, renamed to `develop_9_0` on 2026-11-10 and back on 2026-11-22; never pushed) and its version becomes **2.0.0**, tagged `v2.0.0` when released. The `setup.py` files are replaced by `pyproject.toml`, with the version still read from CMake. **Left alone on purpose:** the conda recipe's date version (`20260902` style) |
| macOS (third round) | **Best effort.** Wanted someday, not required, not regularly tested. Do what is cheap to keep it possible; it does not drive any decision (the gcc 16 floor and `std::mdspan` stand) |
| Compiler floor (second round, 2026-11-10) | **gcc 16.** No older-gcc build. `std::mdspan` and range formatting can be used |
| Lua scope (second round) | **Keep it compiling, nothing more.** The aim is only that the code could be picked up again one day. Not in the conda package, not reachable from Python, registrations may lag their classes, no updating beyond what compiling needs. A special environment for the compile check is fine |
| Archives (second round) | **Nothing has to stay loadable.** framework's archives are intermediate files; unlike geocal there is no saved corpus. Try not to change the format, but a change is allowed |
| Shape of the product (thirteenth round, 2026-11-16) | **A Python package with a C++ back end**, not a C++ library that also has bindings (geocal's shape). `pip install .` in an environment that has the compilers and libraries builds and installs everything, through `scikit-build-core` driving the existing CMake build; the library, the extension and the data live inside the package (§16). CMake stays the build system |
| C++ SDK (2026-11-16, place decided 2026-11-17) | **Kept, as an install component that is on by default**: headers, library and a working CMake package, with a consumer test (§16.3). **It lives inside the Python package** (`refractor/framework/{include,lib,lib/cmake/Refractor}`), as pyarrow and torch do, so there is one install layout; a downstream build finds it through a helper in the package and a `cmake.prefix` entry point. It is not a separate package or target, and it is left out of the wheel. There are no C++ users now; it is kept because it is cheap and may prove useful, for instance if Python stops being the favoured language |
| Where code goes (2026-11-16) | **C++ for performance where needed.** Physics in Python is fine and often ideal (refractor-muses has examples). No rule pushes new physics or numerics into C++. What is written only in Python is not available to a C++ user; that is accepted, and looked at if and when a C++ user exists |
| Self-contained wheel (2026-11-16, changed 2026-11-17) | **To be explored, and probably supported beside the pip and conda form for a while**, as a second target made from the same build (§16.1, §16.5). Late in the plan (F7): it is not needed before the plan is complete. Which form is kept in the end is decided after both exist. It stays inside JPL until the question of redistributing the GPL v3 RT codes is answered |
| C++ tests in the conda package build (2026-11-16) | **Kept**: the recipe goes on running the C++ unit tests when it builds the package (§8) |
| Installed data (2026-11-16) | **Run-time data stays in the package** (cross sections, reference atmosphere, the template: about 10 MB; the optical properties template goes with `write_optical_properties.py`, F1 step 2b), since it is small. **Test and example data (about 78 MB) is to be considered for removal from the install**, near the end of the plan (F8, §16.6). It is of the same kind as the ABSCO tables, only smaller |
| API and design in 2.0 (2026-12-07) | **"Going to 2.0, we can break the existing API and want to take full advantage of that."** So 2.0 is not only the 1.x API converted: the review of that day (`architecture_review_2026-12-07.md`) looked at the architecture, the interface classes, how geocal changed its API and how refractor-muses uses framework, and this plan carries its recommendations as Phase FD and the DR items. **The direction is decided; the items were not**: each of DR1 to DR37 was a proposal until the maintainer ruled on it at the FT2 sitting (Q34 to Q41). **All are ruled (2026-12-07):** the rows after `clone()` below state the rulings by group; each row's own ruling is the last column of the review's table and of the triage table. refractor-muses stays out of scope as work; each break still goes to §9 |
| `clone()` (2026-12-07; DR1, the first row ruled on) | **Removed in 2.0.** The maintainer: it came "from way back with the OCO-3 lua configuration files", is it needed any longer? It is not: its consumer was OCO's `RegisterOutput` classes (a copy frozen at the a priori state for the output file), which left framework in 2019; nothing calls it now but other `clone()` bodies and seven test files, and several of the copies are wrong (bug 21; the review's §3.2a). The component `clone()` virtuals go (40 pure declarations, 123 implementations, `StateMapping::clone` with them); **the value types' `clone()` (`SpectralDomain`, `SpectralRange`, `Spectrum`) stays**. A copy through serialization takes its place in the tests. **FT3 to FT7 write no test of `clone()`.** Carried out in F1 step 2b. Doing it earlier, as a step of its own, was offered and not asked for, so the plan's place stands |
| What 2.0 deletes (2026-12-07, the FT2 sitting; DR1, DR4 to DR8, DR10, triage B, C11, E) | Only code that has no user and no reason to stay: the component `clone()` family; `spectral_domain_type_preference` (with the empty-band unit fix), the `Dispersion` alias, both `high_res_extension` setters (after `IdentityIls` takes a units argument), `IlsImpBase::band_name`, `rt_driver_compare`/`_scenario`; `state_used()`, `reset_timer`; `fp_type_index.h`, `fstream_compress`, `closest_point.i`, the python 2 and Ruby leftovers; `executor/testing.py`, `plot.py`, `safe_matplotlib_import.py`, two `bin/` programs and the template only one uses; the five MUSES and GMAO files (and `omi/config` in refractor-muses with them); `RadiantDriver`, two PCA binning files never built, `first_order_debug.f90`, the `Perturbation` family, `HdfConstant` (a stub), the package's `test/test_support.py`, the dead `support/utils` scripts, `compare_hdf`, `timing_summary` and `h5diff_git_wrap` (replaced), `create_solar_tables.py` (replaced); `Observer<NamedSpectrum>` by reference (F5). The list with its conditions is F1 step 2b; `AtmosphereLegacy` goes at the end of Phase FD, not there |
| What 2.0 keeps that nothing uses today, and why (2026-12-07, the FT2 sitting; DR2 to DR9, triage A10, B1, B3, B6 to B9, C4, C5, D1, D2, D4, D6, E) | Each for a reason the maintainer gave. **The Connor solver**: the solver OCO used, kept for compatibility with OCO, maintained (to `Heritage`). **The whole solver framework** (the dead layers, `MaxLikelihood`, the test problems, `ConnorSolverMAP`, the logs): "we want the structure in place" for solvers to be explored later; **the GSL solvers** "were very useful for testing". **`AtmosphereStandard`'s `rh`**: some ABSCO tables depend on relative humidity; **`constant`**: to support other planets (a little Venus work was done for OCO). **The Stokes vector notification**: a "this is ready" notification of the four spectra `reflectance()` has just computed (DR9). **The `SampleGrid` to `Ils` to `Instrument` observer chain**: so a registered class can be told the instrument changed (DR24). **The C++ OSS classes**: "it could be useful" as a C++ forward model like the others, made testable against refractor-muses' `liboss` (triage D1). `Level1bCache` (a simple editable Level 1B for notebooks), `Level1bScaleRadiance`, `MerraAerosol` ("the key thing") and the four initial guess classes its interface is made of, `SolarAbsorptionGfitFile` (a solar table builder needs it), `ApplyInstrumentUnits` (a thermal-only run's radiance units), `FdForwardModel`, `LRadRtFixedStokesCoefficient`, the noise model classes (`SpectrallyResolvedNoise` brought into the build), `AbsorberAbsco`'s reporting methods, `pca_correction_plus.f90` (the reference for a test), `closest_point.h`, `ascii_table_file` (as test support), `generic_object_map` (the fixtures' format), the `float` unit types, `Level1bInfo` (to `Heritage`). **The executor, `configuration_interface.py`, `output/` and `run_rf_config.py`** (to `heritage`): the only thing in framework that drives a solver through a whole retrieval from Python, with one end-to-end test. **Every creator whose C++ class stays** (DR7: fixed if broken, tested). `extra_python_init.py`, opt-in, as the route by which a downstream package adds a C++ class (DR36) |
| The working rule from the sitting (2026-12-07) | **Kept means built, working and tested** (the maintainer's words during the sitting, of the solar tables program: "we would need it actually working and have a unit test that checks it keeps working"; applied to every kept item since). A kept class with no test gets one in FT (a file never built is brought into the build, a broken test repaired); a kept creator builds its object in a test. **Code kept for history or compatibility, which framework doesn't otherwise offer, goes to `Heritage` when the maintainer names it** (row below; F1 step 2c has the members), and is maintained there like the rest; kept code that nothing uses yet but that is part of what framework offers (`Level1bCache`, `Level1bScaleRadiance`, the C++ OSS classes, the noise model classes, `LRadRtFixedStokesCoefficient`, `FdForwardModel`, `ApplyInstrumentUnits`) stays in the active code; what is kept because active code or a fixture uses it stays where it is |
| Interfaces (2026-12-07, round 3; DR11 to DR20, Q38) | Narrowed where no user needs the width, by moving, not deleting, where a user exists: the Stokes functions move from `RadiativeTransfer` down to `RadiativeTransferFixedStokesCoefficient` (FD4), the Python-facing RT bases become one and `reflectance_ptr` goes at F5; the name `reflectance` stays, documented, its unit labels fixed (Q38, bug 27); `ForwardModel::setup_grid()` a deprecated no-op for one release; `pixel_grid()` the one name; `RtAtmosphere`'s `*_wrt_rt`, `*_wrt_state_vector` and `column_optical_depth` moved to `AtmosphereStandard`, timed; `OpticalProperties` one concrete class (the smaller version); `Absorber` two parts in FD, two at F5; one `AtmosphereStandard` constructor keeping `rh` and `constant`. DR12 is a bug fix (F0 step 9). DR19 and DR20 left. Phase FD has each step |
| State vector (2026-12-07, round 4; DR21 to DR25, Q36) | The smaller versions: `StateVector::attach(obs, start)` and `blocks()` computed from the observers, the `observer_claimed_size` setter deprecated one release, the attached-or-fixed check an opt-in diagnostic (DR21); `retrieval_size(n)`, `StateMappingAtIndexes` returning a copy, numpy arrays, the `from_x_subset` classmethods into framework (DR22); `SubStateVectorArray2` merged (DR23); one invalidation channel in three steps in a fixed order (DR24). **The state mixin stays unless a cheap sample in the skeleton shows it can't be bound acceptably** (DR25, Q36): FD0 only then |
| The Python surface (2026-12-07, round 5; DR10, DR26 to DR36, Q37, Q39, Q40) | **Trampolines** for every class a Python class subclasses today, every `ImpBase` (three new), the named extension points and the Stokes vector observer; 13 of today's 51 directors get none (DR10). **Keywords** on every bound function, in lower snake case for both libraries, `None` only where C++ accepts a null, one flag name per meaning across the RT classes, no options struct (DR29, DR32). Properties by a written rule, with a check on the dispatched `_v_` names (DR33). Real enums at F5 (DR28). Operators and the `ArrayAd` factory at F5, reverse division now (DR31). Exception subclasses jointly with geocal (DR30). Deep copies for the four spectral value types, `ArrayAd` shallow and documented (DR26). The namespace as geocal's `mkinit` setup, `__all__` in every module, nothing heavy at import (DR34). Stubs shipped (DR35). Shelves as geocal did them, eight points (DR36). F1 step 14, Phase FD, F5 steps 5a, 7 and 8 have each |
| James McDuffie's work (2026-12-07, round 6; DR37, Q41) | His RT work is merged into `develop_2_0`, so nothing waits for him and the design changes go on top of it. **DR37 left**: his multi-view work stays as it is, both sets of driver functions included; he is asked whether he wants one set. What to tell and ask him: `james_mcduffie_list_2026-12-07.md`, for the maintainer to send |
| Phase FD's place and its end (2026-12-07, Q35; the sitting's first round) | **Yes, as proposed.** The design changes are a phase of their own after review pass 1 and before F2, with the last backport batch before it, the fixtures regenerated as it goes, and a review of its changes at its end by a session that made none of them (§4, Phase FD). Which rows it carries out was ruled the same day, row by row (Q34; Phase FD has each) |
| Phase FR (2026-12-07, Q33) | **Confirmed for framework as written**, and **its readers also read how refractor-muses uses framework** (§3.3, from its source), looking for API that exists only because of SWIG |
| Return values in place of output arguments (2026-12-07, Q32) | **Scope (b):** every public function in the installed headers whose non-const arguments are results, not buffers; not only the dozen that SWIG bound with `OUTPUT`. Buffers being filled, in-place updates, caches and streams keep their arguments (F5 step 12) |
| The old `rt_interface_generation` repository (2026-12-07, Q25) | **Kept and maintained until all of the 2.0 changes are merged to `master`.** Then it gets a last commit pointing to framework. That last step is **outside this plan and follows it**; the reminder is at the end of §5 ("After the framework work") and in "Current state". The subtree merge of F1 step 2a copies the repository and does not retire it |
| A directory for code that is kept but not used: `Heritage` (2026-12-07, the sitting's second round) | **`lib/Heritage/` for C++ and `python/refractor/framework/heritage/` for Python**, and **the bound classes under `rf.heritage`** (`rf.heritage.ConnorSolver`) once nanobind binds them (F5 step 5a); Python code that belongs there uses the `heritage` namespace too. For code that nothing in framework's active code or refractor-muses uses and that is kept for a named reason, as the Connor solver is for compatibility with OCO, "similar to why we maintain the lua bindings". It is **maintained**: built, tested, formatted, linted and bound like the rest. **`lib/Lua` stays where it is** ("sort of a special case"). Proposed with it and not objected to: a `README` there with one line per item saying why it is kept; active code never includes a heritage header (a check in `check_all.sh`); the move is F1 step 2c. Members: the Connor chain, `Level1bInfo`, `MerraAerosol`, the initial guess classes with `L2FpConfiguration`, and in Python the executor with `output/` and `run_rf_config.py` and the old Connor solver's creator (F1 step 2c has the list). **Members decided later at the sitting:** `Level1bInfo` with `ExampleLevel1bInfo` (DR4); in Python the executor, `configuration_interface.py`, `output/` and `run_rf_config.py` (DR7). F1 step 2c has the list |
| Golden archives and RT dimensions (2026-12-19, handoff question 66) | **(a)**: in a build whose LIDORT or VLIDORT maxima aren't the CMake defaults (multiview, coverage) the golden entries whose archive holds a Fortran record image are skipped, with a message; a master's `load()` throws for an image of other maxima (bug 219, fixed the same day; the hand edit goes into the generator's template at F1 step 2a). No warning baseline for the coverage build (question 68) |
| Value types off `GenericObject` (2026-12-15) | **No framework type moves in 2.0.** geocal moves three (`Time`, `ImageCoordinate`, `FrameCoordinate`: its C7) and the rules library gets the support for it; framework's gain would be small (its `GenericObject` is one virtual destructor, about a pointer an object, not measured; the bulk data is in Blitz arrays) against a stand-in, golden files, a C++ break and a Lua check for each type. What framework does take at F5 is the rest of that support: the marks, the copy rule and the sweep script (`geocal_c7_value_types_read_2026-12-15.md`). **`ArrayAdWithUnit` at the Python boundary is not a value, as `ArrayAd`** (both `is_not_value_type`: its copy shares, `ArrayWithUnit`'s is deep and needs nothing), **and their arrays are read only from Python** (the maintainer's suggestion; the rules library's views are read only unless the getter returns a non-const reference, so `value` and `jacobian` are bound from the const getters). Left for F5: step 0 surveys the 26 functions that return an `ArrayAdWithUnit` by value for the ones that hand out a member or a cache, and then whether such a result is copied when its Blitz block is shared (as the rules library does for a bare array); step 5a (DR31) looks at the writes that don't go through numpy (`ArrayAd.__setitem__`, `ArrayAdWithUnit`'s `value` setter) |
| From the sync with geocal (2026-12-18; handoff questions 61 to 65, §13.12) | **`__repr__` at F5:** the whole print for the value types and small classes, the first line of the print for the rest, settled at F5 step 0's rehearsal. **Deprecated Python names: no general alias rule**; only framework's own warning class, an error in framework's own test run, for the deprecations that exist. **OSS: a `rf.have_oss` flag** (F5 step 5a); whether the OSS classes are always compiled and bound is decided at F5 step 0, with which build makes the API snapshot. **Installed headers get a `refractor/` prefix**: the package exports `include`, downstream writes `#include "refractor/x.h"` (F1 step 9a). **`lib/fmodel_create.py` is deleted** with F1 step 2b's items |
| Commits | For this plan's work: commit as the work goes, several commits per phase as needed, never push. **Stop at the end of each phase for review.** **The backports to `maintain_1.12` (T28) are committed on that branch too** (2026-12-19), never pushed. Everything else in the repository stays stage-only (`AGENTS.md`) |
| Phase FD accepted (2026-12-30) | With five rulings. **Solar and thermal emission together** in one RT: documented, not refused (bug 27, Q38). **Bugs 320 to 323 and 326** stay out of `maintain_1.12` (not checked whether it has them). **An empty `ArrayAd()`** counts as having 0 variables instead of 1: later, a step of its own (it changes archives; open table). **`AerosolOptical.pf_mom` with plain-array fractions** stays until F5. **The geometry type for the RT drivers and the VLIDORT b2 sign fix:** the maintainer raises both with James McDuffie |
| Reviews (2026-12-30) | **No review added:** passes 2 and 3, FB and FR cover the rest. Three lines instead: the long tests and the Lua build's tests at phase ends (§4), F2's hand-written replacements in review pass 2's reading |
| `Time.parse_time` (2026-12-30) | F2's parser refuses, with an error, what Boost's misread silently (time zone offsets, negative hours, hours, minutes and seconds out of range), month names and odd separators. The usual variants of the documented form stay (progress log). |
| Models for the reviews (2026-12-27) | **Fable** for the readers, the design reviewers and the reviewer of the tests in review passes 1, 2 and 3 and Phase FR; **Opus** for the verifiers; a cheaper model for reruns (§5, review pass 1) |

Phases here are named F-something so they can't be confused with the skeleton's S/R/F/T/E steps or geocal's
numbered phases. Where a step is the same as one of theirs, the step names it instead of repeating it.

---

## 1. Goals, limits, branches

**Goal.** Bring the framework to the state the skeleton reached: C++23, `std::shared_ptr`, Boost only where it
earns its place, nanobind in place of SWIG, `mdspan` at the boundaries where a buffer is passed, strict warnings,
clang-format and clang-tidy, a checked test suite, and environment and packaging files that are true. The
result is delivered as a pip-built Python package with a C++ back end and a C++ SDK inside it, and as a
self-contained wheel made from the same build (§0, §16).

**And, since 2026-12-07 (§0): use the one API break to leave the API better than 1.x had it.** The architecture
is sound and stays (the review's verdict). What changes is bounded by the review's table: code nobody uses is
deleted before it is converted; the few interfaces wider than any user are narrowed; protocols a caller has to
get right by hand (where an object sits in the state vector, a mapping that keeps state, two-phase
construction) are made explicit; and the value types and the Python surface are put right before their
behaviour becomes the 2.0 contract. Each item is decided by the maintainer, has its tests first, and is listed
in the release notes with what a caller changes. This is why the order matters: **decide before FT writes
tests for it, delete before F1 cleans it, change the C++ shape in Phase FD while the old bindings and every
Python test still work, and write each new binding once, for the final shape.** geocal did its largest API
change after its bindings and its bug hunt, and paid for both twice (§13.9, §13.10).

**Not goals** (decided for the skeleton and geocal, and they hold here with more force):

* Replacing Blitz as the numerical array type. `ArrayAd` and `AutoDerivative` are built on it (§7.5).
* Replacing Boost.Serialization or Boost.Test.
* Replacing GSL. This differs from geocal: GSL is the core of the solvers here (412 uses in 26 files).
* Moving off CMake.
* A hand rewrite. Changes are mechanical or tool-driven wherever possible. The design items of Phase FD are
  the exception and are hand work; they are limited to the rows of the review's table the maintainer has
  taken, and nothing is redesigned because it could be.
* New features. refractor-muses' wish list has several (vectorised `ArrayAd` arithmetic from Python, bad
  samples in `SpectralWindow`, a cost-function hook on `ForwardModel`); they are recorded in the review (§4,
  end) and are not part of 2.0 unless the maintainer adds them.

**Branches.**

* `develop_2_0` takes all of this work and may break the C++ and Python API.
* `master` keeps serving the MUSES stack. The supplement's conda recipe
  (`../refractor-build-supplement/muses-package/refractor-framework/recipe.yaml`) pins a framework commit, and
  `BUILD_FRAMEWORK=no` builds use that package, so nothing downstream sees `develop_2_0` until the recipe or
  `Makefile.local` points at it. A maintenance branch is cut from `master` in F0 step 1 (decided).
* **Changes on `master` while this work runs** (maintainer, 2026-12-06: more are coming, e.g. James's RT work).
  **The route** (maintainer, 2026-12-06): JPL can reach frenchpeas but not the other way round, so the
  maintainer pushes JPL's `master` to the local branch **`jpl_master`** (`git push <frenchpeas> master:jpl_master`,
  started at `a4d71eea`) and says when it has moved. The old local `master` (left from the repository's
  creation, behind `origin`) was deleted; `origin` is the public GitHub copy and is not the source of changes.
  JPL's `master` (`jpl_master` here) is merged into `develop_2_0` (not cherry-picked) whenever it moves, and `maintain_1.12` is
  fast-forwarded to the same `master` commit, so the maintenance branch never has a commit `master` lacks.
  The progress log records each merge (the `master` commit, conflicts and how they were resolved, the test
  counts after it). Merges get harder at the steps that touch every file: **take `master` immediately
  before** the deletions (F1 step 2b), clang-format (F1 step 4), the clang-tidy fixes (F1 step 5), Phase FD and
  each of its steps that touches the RT classes, the pointer conversion (F4) and the
  binding generation (F5 step 3), and after those steps merge `master` by re-running the step's script over
  the incoming change where one exists (the formatter, the pointer script), rather than resolving conflicts
  by hand. A merge that changes `thirdparty/` or the RT interfaces also reruns the numerical baseline (F0
  step 8) once it exists, and checks the generator reproduces the interfaces (§6.6). A merge of `master` is
  a step of its own: it is never mixed into a commit of plan work, and it doesn't start while a build or check
  is running. **A deletion or a design change here (F1 step 2b, Phase FD) is not mechanical, so a `master`
  change to a class that `develop_2_0` deleted or reshaped is merged by hand**, and can bring a deleted class
  back to life if nobody looks: after such a merge, list what `master` touched under `lib/` against the
  deletions and the FD rows done so far, and say in the log what was done with each. James McDuffie's RT
  work is the likely source (F0 step 2 has his plans; Q41).
* refractor-muses is the primary user. Testing against it is **out of scope for now**; its installed copy was read
  to answer usage questions (§3.3), and Phase FT turns that usage into tests inside framework (FT step 6).

**Rules that came out of the skeleton's iterations** (geocal plan §0.3). They apply to every phase here:

1. Converting code doesn't find its bugs. The old bugs travel with the conversion. Fix known ones first (F0 step 9).
2. One review is not enough. The skeleton's third pass still found two bugs that lose data. Review passes are
   phases of this plan (§5, "Review passes").
3. Bugs sit where tests run only the happy path. Each phase adds at least one failure-path test per feature it
   converts.
4. A check that has never failed may not be checking. When a check is added, break something on purpose once.
5. Copies drift. Files shared with the skeleton and geocal are exchanged by diffing file by file, in either
   direction, and samples are taken only from generated ones.
6. Baselines make steps checkable: test counts, coverage, warnings, lint findings, API snapshot, golden archives.
7. Plans need review too. Have this plan, and each phase's detailed plan, reviewed by a session that didn't write it.
8. A recorded bug needs an owner. geocal's Phase T handed its unfixed bugs to a later step whose table never
   listed them, and they were found still open two phases later (19 expected failures in the C++ tests, 23
   `xfail` lines in the Python tests). Every `xfail` or expected failure names the step that fixes it or the
   reason it stays (F0 step 9a).
9. The plan and the record are two files, from the first step that is carried out (geocal split them on
   2026-11-12, when its plan had passed 3,000 lines): this file keeps what each step is for, a one-line
   status and what is left; `claude_notes/modernization_progress_log.md` gets what was done, measured and
   found. A "Current state and open items" block at the top of this file says where things stand; FT0 creates
   both. **The log holds one bug list**, a table with a row per bug from the moment it is found: bug, the
   test that shows it, found in (step), status (open, fixed, accepted, code deleted), fix commit, backport
   (undecided, yes, no, not applicable). "The bug list" anywhere in this plan means that table. A fix updates
   its row in the same commit.
10. A lesson is written here, not only in a session's memory (geocal, maintainer, 2026-11-24). The sessions
   of the other projects read these files and can't see this project's Claude memory, and the same holds the
   other way. A maintainer's preference, a working practice, a tooling trap or a design finding goes into this
   plan (or `AGENTS.md`, if every session needs it) when it is learned. At each phase end, the plan review
   goes through the memory index for anything that is only there.
11. A tool upgrade is for its new findings (geocal, maintainer, 2026-10-25). When a newer ruff, mypy,
   clang-tidy or compiler reports more, the findings are fixed in the code; the old rule set isn't pinned.
   A rule is turned off only where the code is deliberately right, with a comment saying why, and an unsafe
   autofix is checked by hand (geocal: `%d` to `{:d}` raises on a float).
12. A test says where its expected value comes from, and fails without the code it tests (geocal's Phases 10
   and 11, §13.8). A helper that compares with a reference asserts; it doesn't print (geocal's printed 57 m
   and 276 m for weeks). An expected value copied from the code's own output is a change detector, and is
   marked as one. A stand-in for data or a library this machine lacks is written so it fails on the old code,
   and the check against the real thing stays on a list for the machine that has it. A fix's test is run once
   against the unfixed code: run, not judged by reading (geocal's lessons §10, 2026-12-12). A fix that adds a check is tested on valid input that lacks the optional parts.
13. Work that fixes bugs is reviewed by a session that fixed none of them, before it is called done, and so is
   a backport batch (§13.8: geocal's review of about 230 fixes found two regressions in the batch chosen as
   "changes no result").
14. A reviewer's claim is not a fact until it is checked (geocal's fresh review, §13.10: of ten findings its
   reviewers rated high, two stayed high; about thirty claims were wrong, four of them the key fact of a
   recommendation, one "the only caller is the test" that missed two callers). A review has a verifier pass
   by sessions that didn't write the reports: reproduce the crash or the number, repeat the grep, look on
   `maintain_1.12`, search this plan for an earlier decision. The verifier's word wins, and a short list of
   rejected claims is kept. The 2026-12-07 review had only the lead's checks (its §2 says which), so each
   step that acts on it starts by checking its own row.
15. A fix covers the siblings (geocal's commonest bug of all, §13.10: `close()` added to three of five
   overloads while the release note said all; an owner pointer fixed in one class and not the five that copied
   it). When fixing, grep for the other overloads, the classes that copied the pattern, the wrapper, and the
   deprecated twin, and write the test against each. This holds from the first fix (FT, F0 step 9), not only
   in FB2.
16. Decide the shape before converting it. Whether a class is deleted, and what an interface looks like, is
   decided before the phase that would test, clean, convert or bind it (§1, the goal). A design change
   found after its code has been bound is done twice.
17. Comments in library code give the reason, not a finding or step number (geocal ended with about 150
   finding tags and 230 references to its notes in code comments). The `Origin:` comment belongs in tests;
   the bug list and the log carry the numbers.

---

## 2. What is already decided elsewhere and carries over

From the skeleton's §13 and fix-plan decisions, and geocal's §10. Accepted for framework on 2026-11-10 as the
starting point; any of them can be reopened if framework's case differs (Lua already has been).

| Topic | Decision |
|---|---|
| Language | C++23. **Changed for framework (§0): gcc 16 is the minimum** (the skeleton and geocal use gcc 14), so `std::mdspan` and range formatting are allowed. The shared rules files stay written for gcc 14, since the other two use them |
| Minimums | gcc 16, python 3.13 (the nanobind rules need `Py_IsFinalizing`), Boost at whatever the supplement's lock has when F0 starts (1.92 today). **Changed 2026-11-24 (§0):** a locked minimums environment, `env/minimums` (gcc 16, python 3.13, Boost 1.92), beside the default on the newest packages, as geocal's `env/gcc14`; an unpinned newest-toolchain canary stays |
| Smart pointers | `std::shared_ptr`; no `boost::shared_ptr` support kept; the SWIG layer is not ported, so **the Python bindings are broken from the pointer conversion until nanobind lands** |
| Bindings | nanobind, hand-maintained after a one-time conversion from the `.i` files; Python API changes are accepted and recorded |
| `GenericObject`, `Printable`, virtual inheritance | Kept. `GenericObject : std::enable_shared_from_this<GenericObject>`; forked `shared_ptr` caster and type registry from the rules library |
| Observers | Ownership-agnostic `this_obj`, built with the aliasing constructor; copying deleted |
| Serialization | Boost.Serialization stays; macro layer keeps Boost's name out of class code; archives are trusted input |
| Arrays | Blitz stays; `mdspan` behind the rules' alias header at interfaces that pass a buffer, including column-major. **For framework the alias points at `std::mdspan`** (§7); the skeleton and geocal use the Kokkos snapshot |
| Tests | Boost.Test stays |
| Stack trace | `std::stacktrace`, Boost.Stacktrace fallback; the vendored `boost/backtrace` goes |
| Formatting and lint | clang-format with the shared `.clang-format`; the shared `.clang-tidy`, its checks taken one at a time; `thirdparty/` excluded from both (§0) |
| CI | None added (§0: JPL's CI through the supplement is used). `script/ci_local.sh` is a script for running the checks by hand. The skeleton's `script/ci_local.sh` exists now (2026-11-16, tried on frenchpeas only; `claude_notes/local_ci.md` there): copy it and replace its "Configuration" section at the top. Environments are `env/<name>/pixi.toml` with their own locks (the canary has none) |
| Names | `swig_rules/` → `cxx_python_rules/`, `refractor.framework_swig` → `refractor.framework_cxx._bindings`, `swig_shelve.py` → `cxx_shelve.py` |
| Sqlite shelve | Deprecated; only `.xml` and `.bin` going forward |
| Build | CMake stays for framework; the skeleton's `CMakeLists.txt` is the reference for the nanobind part. **Added for framework (§0, 2026-11-16):** pip drives CMake through `scikit-build-core`, and the install is a Python package (§16); the skeleton and geocal install a C++ library with bindings |
| Lua | **Changed for framework (§0):** kept compiling, in a special environment, and nothing more (§15). The earlier note in the skeleton's documents ("old, not needed") is superseded |

---

## 3. Facts that shape the plan

### 3.1 Size (from the evaluation)

656 hand-written C++ files (74.9k lines), 192 test files (635 cases, 208 suites), 302 `.i` files (18.7k lines),
about 42k lines of generated RT interface code, 7.9k lines of Python. 2,218 `boost::shared_ptr`, 12 `override`,
51 directors, 52 multi-base SWIG classes, 152 virtual-base declarations, 312 serialization export keys.

### 3.2 Things specific to framework

| Fact | Consequence |
|---|---|
| **480 of 481 sources pass a C++23 syntax check today** | The language switch is one early step (F0 step 3), not a phase |
| **30 C++ test files load their fixtures from binary archives** (`test/unit/data/in/configuration_fixture/*.bin.gz`, through `SerializedConfigurationFixture`), written in 2022 by Python scripts (`test/unit/serialization/*.py`) that use the SWIG bindings and the Python factory | These archives are already a golden corpus, and a constraint: while the bindings are broken they can't be regenerated, so no change in that window may alter an archive. They are binary, so they also tie the tests to one platform |
| The SWIG macro vocabulary is larger than the skeleton's: `%fp_shared_ptr` 570, `%base_import` 381, `%python_attribute_abstract` 88, `%python_export` 50, `%fp_director_serialization` 48, `%python_attribute_nonconst` 37, `%python_attribute_derived` 29, `%sub_state_virtual_func` 13, `%array_ad_template`, `%map_interpolate_template`, 7 local `%define`s, 28 `%pythoncode`, 22 `%extend`, 11 `%typemap` | `i_to_nanobind.py` knows some of these and not others, mis-converts some without a mark (`_derived`, `%rename`), and aborts on framework's files today (§11 P5; F5 step 2). It needs extending in the skeleton before it is run here |
| Directors that are template instances: six `Observer<...>` (two over `shared_ptr` and `vector<shared_ptr>` of `NamedSpectrum`), `SubStateVectorArray<InstrumentCorrection>`, `StateVectorObserver` | The skeleton's `observer_nb.h` function-template pattern covers `Observer<T>`; the other shapes need a sample there first (§11) |
| About 40 `%template` vector types, two of them vectors of vectors; `ArrayAd_double_N`, `ArrayWithUnit_*_N`, `ArrayAdWithUnit_double_N` class-template instances | `nb::bind_vector` and one binding function template per class template |
| Column-major arrays in the RT interfaces; `ArrayAd` holds a value array and a rank+1 Jacobian | The array caster and the serialization fix must handle Fortran order; `ArrayAd` is bound as a class, not converted to numpy |
| The Observer copy trial the skeleton ran against framework fails in `chapman_boa_rt.cc` (a `std::vector` of caches, and a `BOOST_FOREACH(auto i, cache)` that registers copies) and in the SWIG setters of the protected `cache` member of `PressureImpBase` and `TemperatureImpBase` | Known work for F0 step 9 |
| No Lua in the normal build. A probe build with Lua on (§15) compiles all but one of the 146 registering files | Lua is kept compiling: a compile check in its own environment (F0 step 2, §15.6) |
| CMake, with Fortran, vendored `thirdparty/`, ten `Find*.cmake` modules | The nanobind build uses `nanobind_add_module`; the rules library must build under CMake |
| The environment actually used has gcc 16.2, Boost 1.92, python 3.13, SWIG 4.5.1, CMake 4.4 | This is the floor (§0): gcc 16, and the lock's versions of the rest. No older environment is built |

### 3.3 How refractor-muses uses the framework

First read from the copy installed in `../muses-env` (`refractor/muses`, `muses_py_fm`, `omi`, `tropomi`,
`old_py_retrieve_wrapper`, `osr_ml`: 180 files, 77k lines). **Read again on 2026-12-07 from the source
repository** (`../refractor-muses`, branch `maap_work`, `7ea4414f`: 187 files, 79.1k lines under `python/`,
plus `tests/`; `design_review_2026_12/muses_usage.md` has file and line for everything below). Rows changed by
that reading say so; the rows after "Its own compiled code" are new. Counts are `grep` counts.

**In one sentence (2026-12-07):** refractor-muses uses framework as a kit of forward-model parts plus one
cost-function object, wired by hand; its live code uses no solver, error analysis, output class, strategy
executor, factory or config layer of framework's, no `Level1b`, `HdfFile` or aerosol.

| Use | Found | What it means for the plan |
|---|---|---|
| Entry point | `import refractor.framework as rf` in 80 files under `python/` (101 with `tests/`; 73 in the installed copy); 116 distinct `rf.` names (136 with the tests; 119 installed) | The `refractor.framework` package name must stay. The extension module's name can change behind it |
| Most used types | `DoubleWithUnit` 164, `Unit` 102, `SpectralDomain` 94, `StateMapping*` about 130, `Spectrum` 60, `Pressure` 47, `StateVector` 41, `SpectralRange` 39, `ArrayAd_double_1` 39, `ForwardModel` 37, `ArrayWithUnit` 37, `AutoDerivativeDouble` 23 | FT's Python tests start with these |
| **Python subclasses of C++ classes** | 34 direct subclassings under `python/` and 8 in `tests/`, over 19 C++ bases (69 class definitions counting those that derive through a muses base): `ObservationSvImpBase` 4, `ForwardModel` 4, `ObserverMaxAPosterioriSqrtConstraint` 4 (one nested in a function, which a `^class` grep misses), `RadiativeTransferImpBase` 2, `GenericStateImpBase` 2, `Altitude` 2, `AbsorberXSec` 2, `LinearInterpolateAutoDerivative` 2, and one each of `StateMapping`, `StandardForwardModel`, `StackedRadianceMixin`, `SpectrumSampling`, `SpectralWindow`, `RamanSiorisEffect`, `ObserverStateVector`, `ObserverPtrNamedSpectrum`, `NLLSMaxAPosteriori`, `Level1bSampleCoefficient` ("This code isn't currently used"), `CacheInvalidatedObserver`. (`MusesUipSimConfig`, listed here before, is a framework *Python* class, subclassed in `omi/config`.) | Directors are the main contract with downstream. Each of these bases needs a trampoline and a test with a Python subclass |
| **Which virtuals those subclasses implement** (2026-12-07) | `RadiativeTransferImpBase`: both subclasses implement `reflectance` and `clone`, raise `NotImplementedError` for `stokes` and `stokes_and_jacobian`, and define neither `number_stokes` nor `number_spectrometer`. `ForwardModel`: all four implement `num_channels`, `spectral_domain`, `radiance`; none defines `spectral_domain_type_preference`; `setup_grid` is `pass` or a forward. `AbsorberXSec`: one function overridden, a dummy cross-section table built to satisfy the base constructor. `NLLSMaxAPosteriori`, `StandardForwardModel`, `LinearInterpolateAutoDerivative`: no virtual overridden (inheritance used to add methods). `SpectralWindow`, `SpectrumSampling`, `GenericStateImpBase`, `StateMapping`, `Altitude`, `ObservationSvImpBase`: all implemented, they fit | The evidence for DR11, DR13, DR17. **Subclasses that leave a pure virtual undefined must stay constructible** under nanobind until the interface is narrowed (FT6) |
| **`metaclass=abc.ABCMeta` on a subclass of a C++ class** | `class MusesObservation(rf.ObservationSvImpBase, metaclass=abc.ABCMeta)` (`muses/muses_observation.py:141`) | **Fails under nanobind.** Tried today against the skeleton's build: `TypeError: metaclass conflict`. nanobind classes have the metaclass `nb_type`. Decided: remove `ABCMeta` downstream (§0, §6.7) |
| Python mixin next to a C++ base | `class OmiLevel1RadianceFile(rf.Level1bSampleCoefficient, OmiLevel1File)`; framework's own `output/*.py` does the same | Works under nanobind in either base order (tried today) |
| Virtual properties overridden in Python | `_v_num_channels` 12, and six other `_v_` names | The `_v_<name>` pattern must survive, as it does in the skeleton (`%python_attribute_with_set_virtual`); here it is also `%python_attribute_abstract` and `_derived` |
| Pickling and deep copies of objects that hold C++ objects | `pickle.dump([self, kwargs])` of a whole retrieval, `copy.deepcopy(self)` on a Python subclass of a C++ class, `__reduce__` / `__getstate__` on observation classes | Pickling a Python subclass that holds C++ objects is the case the skeleton's second review found broken (nested write loses `weak_ptr`s). F0 step 9 and FT cover it |
| `None` for a `shared_ptr` argument | `rf.SolarReferenceSpectrum(sol_rad, None)` (twice) | The `None` audit (F5 step 5) must allow it there; the C++ default is already a null pointer |
| Observers from Python | 26 `add_observer`-family calls, 35 `notify_update` mentions | `CXX_PYTHON_RULES_NB_OVERRIDE_REF` for the overrides (a plain override gets a copy of the Observable) |
| `isinstance` against C++ classes | 10, all `StateMapping*` | These are primary bases, so they keep working. `isinstance(x, SecondaryBase)` becomes `False` |
| Shelves | One `read_shelve` (in `omi/config`); one `rf.write_shelve("fm.xml", fm)` in a test (`tests/unit/tropomi_fm_object_creator_test.py:122`); no `.db` names; no `serialize_*` calls | The sqlite deprecation costs muses nothing |
| Lua, threads, `.this` | None | — |
| Its own compiled code against framework | None found: the only extension module under `refractor/` is framework's `_swig_wrap.so` | Cross-module binding (a second extension module using framework's types) is not needed: the older instrument repositories need not build against `develop_2_0` (§0) |
| **framework's Python layer** (2026-12-07) | Live code builds everything by calling the C++ constructors from its own typed `@cached_property` creators (`RefractorFmObjectCreator`, 1,329 lines, and the omi and tropomi subclasses). The factory, creator, config and executor layer is used only by `omi/config/` (13 files, 980 lines, excluded from its mypy, imported by nothing, two tests). Live uses of framework Python: `rf.director.OSSForwardModel` (tropomi, 2), `rf.cross_section_filenames`, `rf.cross_section_file_conversion_factors`, `rf.PythonFpLogger`, `rf.conversion`, the `rf.ArrayWithUnit(...)` factory | FT2's row A15 is wrong that downstream "is written against" the configuration layer. DR7, DR8; FT5's scope follows the sitting. **Ruled 2026-12-07:** the factory layer stays whole (a creator stays if its class stays); `omi/config` is removed from refractor-muses with framework's MUSES files (DR8, §9) |
| **Placing objects in the state vector** (2026-12-07) | It saves `fm_sv.observer_claimed_size`, sets it to the offset it wants, calls `add_observer`, and restores it (`muses/current_state.py:663-670`), from about 20 creator blocks (27 call sites of `add_fm_state_vector_if_needed`, and a second copy in `muses_py_fm/current_state_uip.py`); `fm_sv.update_state(fm_sv.state)` five times to "initialize jacobians"; `fm_sv.add_observer(atm)` by hand | DR21. The settable counter is part of the contract (FT6) and stays one release, deprecated, beside `attach(obs, start)` (FD1) |
| **Reaching round the API** (2026-12-07) | Three classmethods assigned onto `rf.StateMappingBasisMatrix` at import (`muses/retrieval_array.py:186,207,234`); a method assigned onto a forward model instance (`refractor_fm_object_creator.py:269`, for a duck-typed `notify_cost_function`); `mp.name == "linear"` to tell mappings apart; "rf.StateMapping only works with ArrayAd_double_1" eight times; the protected `apply_raman_effect` and `init(coeff, map)` called from Python; `rt.lidort.rt_driver.lidort_interface.lidort_modin.mbool().ts_do_*()` to set seven LIDORT flags; an extra `pointing_angle_surface=` keyword on its OSS `reflectance` | Bound classes need a writable class and an instance `__dict__` where muses relies on them (FT6, F5); DR22 brings the constructors into framework; the generated RT interface accessors are part of the contract (§6.6) |
| **Constructors** (2026-12-07) | No keyword in any `rf.` constructor call. `PCARt` 15 positional arguments, `LidortRt` 12 with six bare booleans, `LRadRt` 10, `RamanSiorisEffect` 9, `AtmosphereStandard` 8 (a `RelativeHumidity` built only to pass it) | Keyword names can be chosen freely in F5 (DR29, DR32): no call depends on one |
| **Copies and lifetime** (2026-12-07) | `copy.deepcopy` of Python subclasses of `ObservationSvImpBase`, `SpectralWindowRange` and `RadiativeTransferImpBase` and of whole handle sets; `add_observer_and_keep_reference` chosen on purpose for four observers that must survive a pickle; each sounding in its own `Process` "to avoid accumulation of memory from small memory leaks"; `PythonFpLogger` turned off after each target because of a segmentation fault at exit | FT3(e) and FT6 (deep copy of each); the two last are probes for FB |
| **Its own stubs for framework** (2026-12-07) | `stubs/refractor-framework-type-stubs`: 347 `.pyi`, 21,375 lines of `mypy stubgen` output importing `refractor.framework_swig.*`, three files fixed by hand | It must be deleted when framework ships stubs (a stub-only package is found first, PEP 561): §9, DR35 |
| **Enum constants** (2026-12-07) | `rf.Pressure.DECREASING_PRESSURE` and the like 23 times, `rf.AbscoAer.*` twice, `rf.PCABinning.UVVSWIR_V4`; compared as integers | Bound enums keep the values on the class and stay comparable with `int` (DR28) |

---

## 4. Phase overview

| Phase | What | Python bindings | API |
|---|---|---|---|
| **FT** | Test expansion: measure, then test what the later phases will change. **FT2 is also the design sitting** (the review's DR table, added 2026-12-07), so the tests are written for what stays | SWIG | unchanged |
| **F0** | Baseline and safety net: environment, C++23, tooling, golden archives, known bugs | SWIG | bug fixes only |
| **F1** | Cleanup: dead files **and the code FT2 decided to delete** out, warnings, clang-format, clang-tidy, `Exception`/`Printable`, serialization macros, CMake targets, packaging, the package namespace | SWIG | deletions, small |
| *Review 1* | Fresh review of `lib/` and the rules library, **with design reviewers and verifiers**, fix plan; it checks the rows FD is about to carry out | | |
| **FD** | **Design changes under the old bindings** (added 2026-12-07): interfaces narrowed, the state vector's layout and `StateMapping` made explicit, value-type semantics, enums and names; each row the maintainer took, with tests first, the Python tests and the fixture scripts still running | SWIG | **break** (C++ and Python, each listed) |
| **F2** | Boost → `std` where it isn't in the API | SWIG | unchanged |
| **F3** | Types that cross serialization and SWIG: `optional`, `array` | SWIG | small |
| **F4** | `std::shared_ptr` | **broken** | break |
| **F5** | nanobind, renames, SWIG removed; the binding-side API items (step 5a: keywords, enums, operators, the trampoline rule); then return values in place of output arguments (step 12) | nanobind | break |
| *Review 2* | Bindings, rules library, Python package, build | | |
| **F6** | `mdspan` at the C and Fortran boundaries and at narrow data interfaces | nanobind | additive |
| **F7** | Python package: typing, lint, stubs; the wheel target | nanobind | small |
| *Review 3* | Boundaries: I/O errors, environments, copies, imports | | |
| *FB* | Finding the remaining bugs: cheap steps after FT and again after F5 (decided 2026-11-24); the full steps after review pass 3, then a fix part (FB2) and a review of the fixes (decided 2026-12-02, Q30) | | |
| *FR* | Review of the finished work: the whole tree read from scratch by a session that wrote none of it, a decision per item, then the fixes (added 2026-12-06, §13.9) | nanobind | small |
| **F8** | Later and optional | | |
| **After** | Look at refractor-muses (end of §5) | | |

**Before FT, a slice of F0.** FT needs a few things this plan first put in F0, so they are done first (listed in
FT0): the environment additions, the VLIDORT fix (a new build directory can't be built without it), the
coverage option and the sanitizer option (§0, eleventh round). The rest of F0 follows FT.

FT comes first at the maintainer's request for geocal, and for the same reason here: during F4 and F5 the C++
tests are the only tests, and after F5 the Python tests are the only proof the bindings match the old ones.

**Where the design changes sit, and why (2026-12-07; §1 rule 16).** Three places, by what the change needs:

* **Decided at FT2, deleted in F1 step 2b:** code nobody uses. Decided before FT3 so no test is written for
  it; deleted before F1 so it is never formatted, linted or given `override`.
* **Phase FD, between review pass 1 and F2:** changes to the C++ shape of what stays. After FT (the tests
  exist), after F1 (`override` is on every override, so a changed virtual signature is a compile error in
  every implementer, and the tree is formatted), and **before F4**, for four reasons: the Python tests still
  run on every change; the fixture scripts can regenerate the `.bin.gz` archives when a class layout changes
  (they can't in the window, §10); the converter then reads `.i` files that already have the final shape,
  so each binding is written once; and F5's acceptance compares SWIG and nanobind results of the same API.
  The `.i` edits FD makes are thrown away in F5, and they are small (a deletion, or a signature).
* **F5 (step 5a) and F5 step 12:** what only the new bindings can express (keyword names, bound enums,
  operators, `None`, tuples and structs as results).

Backports get harder at FD (the code on `maintain_1.12` no longer looks the same): the last backport batch
goes before FD starts, not before F4 (F0 step 9a). `jpl_master` is taken immediately before FD and before
each FD step that touches the RT classes (§1, branches; Q41).

Order within the table follows the skeleton's working order (geocal plan §0.1): S0 → ST → S1 → S2 → S3 → S5
(samples) → S4 → S6 → S7. **F4 and F5 are rehearsed together on a throwaway branch before either is done for
real** (F5 step 0), so the broken window on `develop_2_0` is as short as it can be. The skeleton's window was one
day; with 302 `.i` files this one is the largest risk in the plan. **Decided (§0): F4 and F5 are done in
order on `develop_2_0`, no side branch.** The bindings being broken in between is acceptable on a development
branch, as long as F5 fixes them.

**How each phase runs** (as geocal §5; from F0 on, since `check_all.sh`, the API snapshot and the golden files
arrive in F0 steps 5 and 6, and FT has only the test counts, coverage and the sanitizer build): record a baseline before starting (test counts, coverage, warnings, lint
findings, API snapshot, golden comparison, and the timing and numerical baselines of F0 step 8) and add known bugs as strict `xfail` tests; write down the intended
behavior changes; at the end the API snapshot and golden comparison differ only by those, each recorded in
`RELEASE_NOTES_2.0.md`; `script/check_all.sh` over the configured builds; a phase doesn't lower C++ coverage.
**At the end of every phase, and whenever stored expected values are renewed, the long tests as well** (the maintainer, 2026-12-30):
`L2_FP_REALLY_LONG_CHECK=1` with the full ABSCO tables, about half an hour. Review pass 1 left two of their expected files out of date and
nothing said so until Phase FD's end. **And the Lua build's tests, not only its compiling, at the end of any phase that touches `lib/Lua`, a Lua
registration or a class Lua uses** (the same day): in Phase FD it compiled, but the shared configuration no longer worked.
Also at the end, by hand (§0, tenth round): the sanitizer build with all tests and the clang build. Where a
step below says "ASan clean" or "under AddressSanitizer", it means that phase-end run, plus a run whenever a
step touches pointer handling in the bindings.

**Added from geocal's Phases 2 to 5 (§13.5):**

* **The baseline is the whole of `check_all.sh`, not only the tests.** geocal had a check that was already
  failing when a phase started and saw it only at the end.
* **Each phase starts with a "Before starting" check of its own section against the tree**, by trying
  things: run the phase's script as a dry run, build what the phase says can be built, read the baseline.
  geocal's Phases 4, 5 and 6 had each been written from the skeleton, where the change was small, and each
  was rewritten after such a check (the pointer phase alone had seven wrong or missing statements about
  the build). The phases below from F2 on are in that state here: written before framework's own
  measurements.
* **Each phase ends with a review of this plan** as well as the stop for the maintainer: stale status
  removed, every leftover given an owner (§1 rule 8), and "what is next" read from the phase overview
  (§4), not from the last status line (geocal's plan once skipped its own review pass that way).
* **A step's checks include the configurations nobody builds.** Code behind an `#ifdef` or found only on
  another machine (here: OSS, Lua, the non-conda `thirdparty/` paths) is compiled at least once per phase
  that touches it, with a stand-in configuration header if need be; geocal found a bug that way.
* **No second machine** (maintainer, 2026-11-16). geocal needed one because some of its libraries (MSP,
  ISIS) are only on one machine; framework has no library like that, so one machine runs everything.
  geocal's lesson of 2026-12-17 (§13.12): eleven days of steps run on one machine left the other a list that
  grew faster than one session cleared it, with twelve items that had no session. The part that applies here:
  a step that couldn't run one of the configurations of the bullet above says in its record what is waiting.

---

## 5. The phases

### Phase FT: test expansion

The model is geocal's `test_expansion_plan.md`, complete on 2026-11-10. There it took coverage of the C++
library by the C++ tests from 57% to 88.9% (91.8% with the Python tests; the Python package from 59% to 86.5%),
fixed about 40 library bugs and left 81 more unfixed (its triage table of 2026-11-12; only about 40 of those
had an expected failure or `xfail`, the rest were crashes the tests avoid or notes only), and found whole test files
that had never run (an `#ifdef` on a macro whose header wasn't included). Its estimate was 16 to 26 working
sessions, split among subagents in worktrees. Nobody knows framework's numbers yet.

**From the 2026-12-02 sync (§13.8):** geocal's bug hunt found most of its wrong numbers in cases its expanded
tests didn't have: the second of anything, the last element, a start that isn't 0, the object after a setter
or a save and load. Tests that only counted (`len(tpcol) > 90`, `chisq < 2.5`) hid classes where every call
returned a failure flag in both the old and the new release. So in FT: a table-driven test takes its rows
from the second case as well as the first (Phase FB has a list to start from); a test of an algorithm
compares with a known answer, not a count; and §1 rule 12 applies from the first new test.

**From the 2026-12-06 sync (§13.9; geocal's `code_quality_followup_lessons_for_framework.md` §3 and §7):**

* **A new test goes beside its subject**, in `<class or module>_test.py` (Python) or the class's own
  `foo_test.cc`, never in a file named after the step or session that found it (`ft7_test.py`,
  `bug_hunt_p07_test.py`). It carries an `# Origin:` comment (or `// Origin:`) naming the plan step and the
  bug-list row. geocal ended with 36% of its Python test code in files named after sessions and spent a day
  moving it. When a test file is moved or merged, compare the sorted `pytest --collect-only -q` ids before
  and after (two functions with one name lose a test silently).
* **A test whose data is missing skips by name**, saying which file; it doesn't return early and pass
  (geocal's `mola_dem_file` passed doing nothing for years). **No `try { construct } catch(...)` as "data not
  installed"**: test for the data, then construct outside any `try` (that turned three of geocal's
  constructor bugs into skips). Both are things FT2 looks for in the existing tests.
* **Read each existing test once asking "what change to the code would make this fail?"** (a check on the
  wrong variable, a helper that prints): FT2's triage of the tests themselves, beside the coverage numbers.

**From the 2026-12-07 review (`architecture_review_2026-12-07.md`; geocal's lessons §8, §13.10).** These come
before FT3, because FT3 to FT7 write tests on top of them:

* **The comparison macro first (bug 15).** `BOOST_CHECK_MATRIX_CLOSE_TOL` (`lib/Support/unit_test_support.h`;
  942 uses with the `ARRAYAD` forms) is `max(abs(A - B)) < tol`, which passes on NaN, on two empty arrays and,
  without `BZ_DEBUG`, on mismatched shapes (`script/bug_hunt/matrix_close_probe.cc`). It becomes a function
  that fails unless the shapes are equal, the arrays are not empty, and every element is within the
  tolerance (`all(abs(A - B) < tol)` is false for a NaN, which `max` is not), and that prints the largest
  difference and where. A test that means two empty arrays says so with its own check. Then the whole suite
  in Debug and Release: **every site that newly fails is looked at** (a test that compared nothing, or a NaN
  in a result, which is a bug-list row). geocal found 5 such sites in 232, three of them Jacobian tests.
  **geocal has written the replacement** (seen 2026-12-07 in its working tree, not committed yet:
  `lib/GeoCalCore/Support/unit_test_support.h`, `UnitTestDetail::matrix_close`, which checks the shapes, an
  empty array, the first non-finite value in each array and then the tolerance, each with its own message,
  behind the same two macro names). Take that function once it is committed there, by diff, instead of
  writing a second one; the `ARRAYAD` forms here are framework's own and are put on top of it.
  Break the new function once on purpose with each of the three cases (§1 rule 4). The Python side: 133
  `pytest.approx` uses (strict about NaN and shape by default) and 10 `assert_allclose` (which broadcasts
  and treats two NaNs as equal): read those ten.
* **A test asserts something.** A small script, kept in `script/` and later in `check_all.sh`: a Python test
  function with no `assert`, `raises` or comparison helper, and a Boost case with no `BOOST_` check. A rough
  scan on 2026-12-07 found 13 of 84 Python test functions (helpers not followed). The rule for every new
  test: it asserts a value that would differ if the code were wrong (§1 rule 12). **Bug 35 has the three C++
  cases found so far** (`fp_logger_test.cc:8`, `absco_aer_test.cc:143` and `:161`): each gets a check or is
  deleted; the `serialization` cases of the three driver tests, flagged by the same scan, are looked at too
  (bug 14 was shown not to be one: `error_analysis/basic` runs 19 checks).
* **State one test leaves for the next.** ctest runs each C++ suite in its own process, but the cases of a
  suite share one, and the whole Python suite is one process. List what a test can leave behind (the `Logger`
  implementation, the static timers, `ConnorSolver::rcond`, `SpurrRt::serialize_full_state`, the
  `rayleigh_greek_moment` cache, the RT libraries' static work arrays (F8), environment variables, the current
  directory after a shelve read), give the tests that set one a fixture that restores it, and **run the
  Python suite once in random order** (`pytest-randomly`, added under the `AGENTS.md` rule for packages).
  "Passes alone, fails in the full run" is a finding with a bug-list row, never a flake: geocal lost a
  session to one (a test kernel set left loaded) and a wrong result of 120 m hid behind another.
* **`FORCE_COPY`** (FT3(g)): the constructors of `SpectralRange`, `SpectralDomain`, `ArrayWithUnit`,
  `AutoDerivative` and `ArrayAd` copy the numpy array they are given (`FORCE_COPY` in five `.i` files). A test
  per constructor changes the caller's array afterwards and checks the object didn't change. The converter
  drops `FORCE_COPY` on constructors (F5 step 0), so without this test the new bindings alias the caller's
  array and everything still passes.
* **FT2 is one sitting with two tables** (below), and the lists FT3 to FT7 work from are taken after it:
  FT3(a), (b), (d) leave out the classes to be deleted; FT3(e) writes director tests for the classes that
  keep a trampoline (DR10), the bases refractor-muses subclasses first; FT5 tests the part of the Python
  package that stays; FT6's names are the 116 that refractor-muses' source uses (136 with its tests), not the
  877 of the package. (The sitting was held on 2026-12-07; FT2 below says what it left.)
* **Tests are written so that FD changes them in one place.** FT3's table-driven tests reach a class through a
  small helper per interface, so when FD narrows an interface or renames a parameter the helper changes and
  the table doesn't.
* **No test of `clone()` (decided 2026-12-07, §0: it is removed in F1 step 2b).** FT3's property is "a copy
  through serialization equals the original", which is also the copy 2.0 keeps. No new test calls `clone()`
  to get its own object or a variant: it takes the configuration fixture's objects (read afresh for each
  test case) or a serialization copy made together with the state vector (a copy of an attached object
  alone can't be attached to a second state vector: `pstart` is serialized). FT3(e)'s Python subclasses
  neither define nor are asked for `clone`. The 47 existing calls in seven test files are left as they are
  until F1 step 2b rewrites them.
* **Wrappers are tested, not swept** (geocal's position since its fresh review, replacing FB item 8's sweep):
  FT3 gets a table of every class that holds an object of the interface it implements
  (`ForwardModelWithCloudHandling`, `GroundWithCloudHandling`, `PressureWithCloudHandling`,
  `AbsorberVmrScaled`, `Level1bScaleRadiance` and the others from FT2's inventory) and compares every virtual
  of the wrapper with the wrapped object, using a wrapped object whose answers differ from the base default.

**FT0. Fix what blocks measuring.**

**Revised 2026-12-06 from the "Before starting" review** (`ft_before_starting_review_2026-12-06.md`, by a
separate session; its items A1 to A10). The bullets below stay; this block changes their order and adds what the
review found. **Machine:** the baseline is frenchpeas' (12 cores: `CTEST_PARALLEL_LEVEL=12`, not 20).

*Order:*

1. **A "before" record on the untouched tree and the current environment**, Release and Debug, per test results
   (ctest `--output-junit`, pytest `--junitxml`), the installed library checked to be the one just built (A1).
2. **The small fixes**, in groups, each diffed against 1 at test-id level: `approx.py` first (still on pytest 8.1),
   then the pin dropped as a manifest change (`pixi list` before and after), then the environment recreated
   from the lock so bug 2's fix is proven in an environment without the PyPI packages. The disabled-test filter
   and the pass expression (below) show up as exactly the expected differences.
3. **`env/minimums`** copied from `env/linux` after 2's manifest edits (so both come from one manifest); its
   environment is also "the previous environment" of `env_update_third_party_checks.md`.
4. **The baseline records** (the rest of this list) on minimums; then `env/linux` to the newest packages
   (python 3.14, `exclude-newer` moved forward, `recreate-env`, not `update-env`, new build directories), the
   same runs, every difference explained. At FT0 only test results exist to compare between the two: the log
   says so.
5. **Take `master`** (§1) as its own step before the final baseline run, if `jpl_master` has moved (A8,
   settled 2026-12-06: the maintainer pushes JPL's `master` to `jpl_master` here).

*Added by the review:*

* **One environment prefix per build configuration** (A1). `test_all` has a DT_RPATH with the environment's
  `lib/` first, so it loads the *installed* `librefractor.so`, and so does the SWIG module; the RT libraries
  are installed into the prefix at build time. Debug, Release, sanitizer and coverage builds sharing one prefix
  test whichever was installed last (and an ASan library there breaks every other build's import). So each build
  directory gets its own environment (`make -C env configure BUILD_TYPE=... ENV_DIR=... BUILD_DIR=...`), and
  `ctest_wrap.sh` refuses to run when the installed `librefractor.so` differs from the build directory's (`cmp -s`).
  F1 step 9 takes the prefix out of `test_all`'s rpath so the build tree comes first. `AGENTS.md`: one environment
  prefix has one installed build.
* **ctest must not pass a test that didn't run** (A2): the disabled `solar_absorption_gfit_file/basic` runs and
  "passes" because the Fortran stops with status 0 on a wrong path (`.../test/unit/data//../input/...`), and any
  Fortran `STOP` passes the same way, dropping the rest of its suite. Every unit test gets a
  `PASS_REGULAR_EXPRESSION` on Boost's "No errors detected"; the per suite `SKIP_REGULAR_EXPRESSION "Test
  Skipped"` goes, replaced by geocal's `GEOCAL_SKIP_UNLESS` form ("SKIPPED: suite/case: reason" lines, counted by
  `script/test_suites.py`); the long, really long and timing tests (`is_*_test()`) skip by name the same way and
  are listed in the baseline; break one case on purpose to see each fail (§1 rule 4).
* **Bug 3** (A3): the python tests read `ABSCODIR`, the wrappers export `abscodir`, so two ABSCO tests have never
  run under `ninja python_test`.
* **Every `lib/**/*_test.cc` is in a `TEST_SOURCES` or on a named exception list** (A4): four files are in none
  (`ft0_test_inventory.md` §1); the `--list_content` check can't see them. Generating the ctest list from
  `test_all --list_content` after it links is the simpler form of the suite-list check.
* **Bug 2 is wider** (A5): both `pip install` calls; setuptools' `<src>/build/` is shared by every build directory
  and keeps deleted modules: build out of tree or delete it before install.
* **`FindVlidort`** (A6): the live hazard is a library from `thirdparty/` beside the conda package's old `.mod`
  files in the same prefix; check in all three Find modules, and recreate the environment before going back to
  `BUILD_THIRDPARTY_RT=no`. Fix the doubled `-DCMAKE_BUILD_TYPE` in `lidort.cmake` and `vlidort.cmake`.
* **Sanitizer and coverage options** (A7): `add_compile_options`/`add_link_options`, never `CMAKE_*_FLAGS` (those
  reach the RT libraries); `BZ_DEBUG` off under UBSan rewritten for framework's `CMAKE_CXX_FLAGS_DEBUG`; python
  under ASan with `LD_PRELOAD` and `detect_leaks=0` in `pytest_wrap.sh.in`; the SWIG module with ASan only; the
  sanitizer run once on the baseline; **the warning baseline** (9,082 lines on 2026-11-24, counted by file and
  flag) is FT0's.
* **Files tests write are listed by running each suite in an empty directory** (A9), not by grep.
* **pytest** (A10): cache out of the source tree (`-p no:cacheprovider`); per test results (`--junitxml`);
  `filterwarnings = ignore::DeprecationWarning` removed from `pytest.ini` before the python 3.14 move (§1 rule
  11); BLAS thread variables in `pytest_wrap.sh.in` too.
* `all_test`'s `full/regular/sample` is `echo; exit 0` and `L2_FP_BIN` is set nowhere: a test that can't fail,
  listed as such until F0 decides.

* **The pre-FT slice of F0**, done here because FT can't run without it:
  * ~~the environment additions of F0 step 2 (`gcovr`, `pytest-cov`, `clang-tools`)~~ **Done 2026-11-24** in
    framework's own environment, `env/linux` (§0; progress log), not in the supplement's lock;
  * the VLIDORT fix of F0 step 2: the `vlidort` package is in `env/linux` and found by `FindVlidort`
    (2026-11-24). Left: `FindVlidort` refusing a library without its `.mod` files. Without it only the first
    build directory made in an environment that builds VLIDORT from `thirdparty/` builds: on 2026-11-10 the
    Release directory failed this way after the Debug one had installed, and the coverage build is one more
    new directory. This matters again since 2026-11-23, while the RT libraries are built from `thirdparty/`
    (F0 step 2);
  * bug 1 (`distutils`, found while making the environment): `sysconfig` in `bindings/python/CMakeLists.txt`;
    then `setuptools` can leave `env/linux` unless `setup.py` still needs it (F1 step 12 replaces it);
  * the `REFRACTOR_COVERAGE` option of F0 step 4 (FT1), from the skeleton's CMake build: **its P4 is done**
    (2026-11-23: `SKELETON_SANITIZERS`, `SKELETON_COVERAGE` with a `coverage` target, `SKELETON_WERROR`, Debug
    `-DBZ_DEBUG`/`-Og`, `ci_local.sh` `cmake-asan`), so copy it (§13.6). Its other finding, conda-forge's
    `blitz.pc` putting `-DNDEBUG -O2` on every compile line, doesn't reach framework: `FindBlitz.cmake` uses
    `find_library`, not pkg-config, and the 2026-11-24 Debug `build.ninja` has no `-DNDEBUG`;
  * the `REFRACTOR_SANITIZERS` option of F0 step 4 (§0, eleventh round), with geocal's LeakSanitizer
    suppression for the leak Boost has when an archive fails to load (`script/lsan.supp` there). Check the
    flags are on the compile lines. The sanitizer build is run by hand: once on the baseline, and at FT8.
    Before the first run, make `fp_exception.h`'s `operator<<` a free function
    (`exception_operator_vptr_note.md`: with gcc's `-fsanitize=vptr`, long `e << ...` chains take hours to
    compile; geocal hit it 2026-11-13).

  Nothing else of F0 moves: the C++23 switch, the rules copy and the bug fixes stay after FT.
* ~~**Start the record** (§1 rule 9): create `claude_notes/modernization_progress_log.md` with the empty bug
  list table, and the "Current state and open items" block at the top of this file.~~ Done 2026-11-24.
* A clean build from `env/linux`'s committed lock (the supplement's until 2026-11-24), then run everything once and record it: `ninja test_all`,
  `ninja all_test` with the full ABSCO tables, and the long tests (`L2_FP_LONG_CHECK`). Record which tests fail or
  are skipped today, and why.
* Lua is not part of the test baseline (§0: compile only). If the Lua-enabled build links cheaply in F0, run
  its tests once and record the result as information; nothing depends on it.
* **Record the baseline in the Debug build as well as the Release one.** Debug has `-DBZ_DEBUG`; geocal's
  first build with Blitz's checks on aborted four suites (empty and uneven `Range`s that a release build
  accepts), two of them library bugs.
* List the tests that never run: tests behind `#ifdef`, tests skipped
  unconditionally (38 `skip` mentions in `python/test`, 12 of them `@skip` decorators; `ft0_test_inventory.md`), tests that need data nobody has.
* **Record the skips expected on each machine, with their reasons, and compare the count after every
  environment change**, not only the failures (geocal, §13.7): there, importing `cv2` put conda's lib directory
  first in `LD_LIBRARY_PATH`, every later `subprocess(..., shell=True)` failed, and 40 tests skipped themselves
  with nothing failing. The 2026-11-24 `env/linux` run had 17 python skips: that list is the start. A test
  that skips for a missing tool or data file says which one.
* **Disabled tests may be running** (geocal, 2026-11-10): naming a suite in `--run_test` also runs its test
  cases marked `disabled()`, and framework's ctest runs every suite that way (`test/CMakeLists.txt`,
  `--run_test=${suite}`). Three places use `boost::unit_test::disabled()`: the suites `oss_interface` and
  `oss_forward_model`, and one case in `solar_absorption_gfit_file_test.cc`. The two OSS suites are compiled
  only when OSS is found (`lib/Implementation/CMakeLists.txt`) and are not in the current build, so the live
  case today is `solar_absorption_gfit_file/basic`, whose comment says it is disabled because it crashes.
  Find out what it does under ctest, and make the ctest command exclude disabled cases or leave whole
  disabled suites out of the list. The filter is probably `--run_test=<suite>:!<suite>/<case>` (a
  `!<suite>/<case>` alone selects every other suite); not run, so try it on this case first.
* **The suite list can be out of date.** It is made when CMake configures, by grepping the test sources for
  `BOOST_FIXTURE_TEST_SUITE` (`test/unit/boost_suite_name.sh`), so a suite added to an existing file is not a
  ctest until CMake runs again, and FT adds many. Add a check that fails when `test_all --list_content` and
  the ctest list disagree (geocal's list fails the same way).
* **Where the C++ tests run and what they write.** ctest runs the suites in parallel
  (`CTEST_PARALLEL_LEVEL=20`), all in one directory. In geocal, giving each test case its own directory found
  four tests that read files another test had written. List the files framework's tests write to the current
  directory; if there are any, take geocal's `GlobalFixture` change (`test_runs/<suite>/<case>/`) directly
  from geocal.
* **BLAS threads.** Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` for the tests unless the caller set
  them: with parallel suites BLAS threads only oversubscribe the machine, and geocal's fitted values changed
  in the last bits with the thread count. `test/ctest_wrap.sh.in` wraps only the ctest call, so set them as
  the tests' `ENVIRONMENT` property in `test/CMakeLists.txt` as well, and say in `AGENTS.md` that a `test_all`
  or `ctest` run by hand needs them too.
* **`ci_local.sh` and other repositories' builds** (geocal, 2026-11-13 and 2026-11-16): run them from a clean
  environment (`env -i`), with an explicit channel path, and don't create several new pixi environments at
  once (the shared package cache races). A build of another repository started from a shell with this
  environment active picks up its flags.
* **Taken from the skeleton's `ci_local.sh`** (2026-11-16): (1) each configuration gets its own copy of the
  source (`git archive` of the ref or the staged tree), because an automake or CMake regeneration in one
  configuration rewrote generated files under another and broke a link; (2) environments are installed one at a
  time before any build starts, which also avoids the shared package cache race above; (3) `make_compile_commands.py`
  drops `-Werror`, which fixes the lint-from-a-`-Werror`-build problem (F1 step 5 note) in the script instead of
  by avoiding such builds; (4) the clang configuration writes the `blitz/llvm/bzconfig.h` forwarding header itself.
  These were tried only on frenchpeas; take them as a starting point and check against rifle.
* **`coverage.sh` from geocal at `ee8cc081` or later**: it deletes the objects and `.gcno` files of deleted
  sources (gcovr's merge fails on them), and its C++-only mode neither installs nor reads the binding
  objects, which F4 needs (F4 "Before starting").
* Time each suite once. In geocal half of the whole test time was one fixture allocating a 630 MB image for
  every test case; here 30 test files load a serialized configuration per test case.
* The supplement's recipe pins `pytest <8.2` because `python/test/test_support` uses a private pytest module. Fix
  the test support so a current pytest works.
* Check where pytest's temporary directory is (in geocal it was in the source tree and shared by all builds).

**FT1. Coverage tooling.** A `-DREFRACTOR_COVERAGE=ON` CMake option (`--coverage`, no optimization), `gcovr` and
`pytest-cov` in the environment, and `script/coverage.sh` adapted from geocal's (`script/coverage.sh`,
`coverage_summary.py`). Report per directory, C++ tests alone and with the Python tests, and exclude the generated
RT interface files as a separate line (42k lines would swamp the number). Also measure, as geocal did: how many of
the 312 serializable classes round-trip in a test; what fraction of wrapped methods the Python tests call; how
much of the `refractor.framework` Python package runs.

**FT2. Triage with the maintainer.** For each large untested area: test it, delete it, or accept it. Candidates
to delete are in Q5 (`atmosphere_legacy`, `old_constant.h`, unused solvers and test problems, `bin/` and
`support/utils` programs). The table is `ft2_triage_table_2026-12-06.md`.

**FT2 is also the design sitting (added 2026-12-07; §0, §1 rule 16).** In the same sitting the maintainer goes
through the review's table (`architecture_review_2026-12-07.md` §4, DR1 to DR37) and Q34 to Q41: for each row
*do*, *consider later* (with who finds out what), or *leave* (with the reason, so no later review proposes it
again). The rulings are recorded in §0 and in the table's last column, and they decide:

* what F1 step 2b deletes (the rows marked FT2: DR1 to DR8, as planned before the sitting; in the event DR2
  and DR3 delete nothing and parts of DR4 to DR7 are kept: F1 step 2b has the list), so FT3 to FT7 test none
  of it;
* the steps of Phase FD (the rows marked FD);
* the items of F5 step 5a (the rows marked F5);
* the lists FT3(e), FT5 and FT6 work from.

A row taken as *do* still starts with a check of its own facts when its step comes (§1 rule 14): the review's
table says which facts the lead checked and which are one reviewer's reading. Three corrections to the triage
table from the same review: row A15's reason ("the configuration layer downstream code is written against")
holds only for refractor-muses' unused `omi/config`; rows D6 and E have a recommendation now (delete: DR7); and
`ascii_table_file`, `fstream_compress`, `closest_point.h` and `fp_type_index.h` join the delete candidates
(DR6).

**Held 2026-12-07** (the FT2 sitting, seven rounds; "Current state" has the table by round). Every row of both
tables is ruled, in each table's last column; the triage table's section H holds the corrections found while
checking (several rows' evidence was wrong: B3, B7, B9, C11, D2, D7, D8 among them). Several rulings differ from
the recommendation (DR2, DR3, DR7's first half, DR9, DR10, DR19, B1, B3, B6, B9's first part): the last column
wins. What the sitting left for FT:

* **Tested** (each item placed in FT3 to FT7 below): every row of the triage table's section A, D5, B1, B3, the
  kept halves of B6 and B9, D4's classes, the Connor solver (A10, since D2 keeps it), and the tests the design
  rulings call for (DR4, DR7, DR9, DR24, DR26).
* **Not tested, because it is deleted** (F1 step 2b's list): the component `clone()`, and every other item
  there. A test of one of them is not written; an existing test of one goes with it in F1 step 2b.
* **What changes shape in Phase FD is tested as it is now**: FT's tests reach a class through a helper per
  interface ("From the 2026-12-07 review"), so FD changes the helper, not the tables. `AtmosphereLegacy` stays
  the oracle of four test files until FD's end (triage B5).

**Inventories for later phases (added 2026-12-06, §13.9)**, each a small script kept in `script/` so the count
can be repeated, its result recorded in the progress log:

* **Output arguments**: non-const reference and pointer parameters of public functions in the installed
  headers, buffers and streams told apart from results. Measured roughly on 2026-12-06: 29 SWIG `OUTPUT`
  typemap lines in 12 `.i` files, about a dozen bound functions (`CostFunction::cost_gradient`,
  `NLLSProblem` and `CostFuncDiff` pairs, `MaxAPosterioriSqrtConstraint::get_state` with seven,
  `Absco*::wn_extent`/`wn_index`, `L2FpConfiguration::output`, `IlsFunction::calc_function`), and more in
  C++ that SWIG never bound. Far fewer than geocal's 88; the inventory sizes F5 step 12.
  **A wider count on 2026-12-07** (a regular expression over the hand-written headers, so approximate;
  `design_review_2026_12/support_and_conventions.md`): 188 non-const reference parameters in 95
  declarations, 62 of them virtual, 19 in `lib/Interface`; in the `.i` files 33 parameters use `OUTPUT` and
  about 150 are exposed as they are (`ConvergenceCheck::convergence_check`'s three `bool&` and a `double&`
  can't be called from Python at all). In-place arguments that stay: `apply_effect(Spectrum&)`,
  `apply_correction(SpectralRange&)`, `copy_jacobians`, the ILS buffer. The inventory script is still to be
  written (the reviewer's was a scratch script).
* **Wrapper and decorator classes**: every class that holds an object of the interface it implements and
  forwards to it (caches, scaled or composite state mappings, `*WithCache`, `*Fixed*` wrappers), with the
  base's virtuals against the wrapper's overrides. geocal found a missing forward in nearly every wrapper it
  checked (FB item 8).
* **Base defaults that throw "not implemented"** where a pure virtual belongs, **result codes returned as
  `int`** and compared with bare integers in Python, and **code spaces shared by several enums** (FB item 8).
  Counted on 2026-12-07 (approximate): **four** throwing defaults in the whole library (`absco.h:174,176`,
  `optical_properties_lsi.cc:154`, `optical_properties_pca.cc:173`) and three dummy returns worth making pure
  (DR17), so geocal's problem is small here; 19 enums, none an `enum class`, 14 repeated in `.i` files, all
  plain `int` in Python, and `int surface_type` in 18 signatures beside `SpurrBrdfType` (DR28).
* **Added 2026-12-07, for the FT2 sitting and Phase FD:** per interface in `lib/Interface`, its virtuals with
  the number of implementers and of callers outside tests (the review's tables are the first version, by
  hand); every `clone()` and who calls it; every `Observable<T>` with the classes that observe it; every
  constructor with eight or more parameters.
* **SWIG-shaped API**: virtuals split in two for directors, `_v_name` properties (FT6 already lists the
  overridden ones), functions renamed or hidden only because SWIG couldn't bind them (F5 step 12).

**FT3. Generic, table-driven tests.** These give the most cover per line written and are aimed at exactly what
F3 to F5 change.

* (a) **One instance of every serializable class** in a table (geocal's `serialize_all_instances`): write, read
  back, compare, and print. The same table feeds the golden archives in F0 step 6. Entries can be built from the
  existing serialized configuration fixtures, which already hold a full object graph.
  `first_order_interface_serialization.cc` is never round-tripped today (triage A14): it is in the table.
* (b) **Printing every class**: `print_to_string` is non-empty and names the class. This test would have caught
  the four `print` overrides that don't override (evaluation §4.2), and it catches the `"blah"` bug with a
  one-character case.
* (c) **Derivatives against finite differences** for every class that returns an `ArrayAd` or `AutoDerivative`
  from a state-vector update: one helper (geocal's `derivative_test_support.h`), applied through the table.
* (d) **A Python smoke test for every wrapped class**: construct (from the table, through a serialized instance
  where the constructor is awkward), `str()`, pickle round trip, and every `%python_attribute` read once. Generated
  from the `.i` files, so the list can't go stale. Its recorded result is the F5 target. F5 deletes the `.i`
  files: before that (F5 step 10) the list is frozen as a committed file, and from then on it is checked against
  the module's contents (`test_every_class_registered`).
* (e) **Every director**: for each of the 51 director classes, a Python subclass that overrides each virtual, is
  called from C++, raises through C++, is pickled, and is kept alive by C++ after Python drops it. The 20 bases
  refractor-muses subclasses come first.
  **Narrowed by DR10 (2026-12-07; counted by an AST scan: 51 directors, 19 used by refractor-muses):** the
  classes are those that keep a trampoline (F5 step 5a has the rule and the lists), not the 13 that lose
  theirs (`Pressure`, `XSecTable`, `Ils`, `SampleGrid`, `Absorber`, `Instrument`, `Level1b`,
  `GenericObjectWithCloudHandling`, the three `Output*`, `DirectorExample`, `LuaCallback`) and not
  `Observer<NamedSpectrum>`, which is deleted. The 19 bases refractor-muses subclasses come first. The three
  new trampolines (`GroundImpBase`, `StokesCoefficientImpBase`, `RayleighImpBase`) have no SWIG director to
  test now; their tests come with them in F5.
* (f) **Observers**: registration in a constructor, in `load()`, from Python; notification; removal on
  destruction; the serialized observer lists. **Two observer chains kept on purpose at the sitting get a test
  each** (2026-12-07): the `NamedSpectrum` vector notification (DR9: an observer attached, a run, the four
  spectra it receives compared with `stokes()`), and the `SampleGrid` to `Ils` to `Instrument` chain (DR9,
  DR24: a dispersion coefficient changed through the state vector, an observer on the `Instrument` notified).
* (g) **Arrays across the boundary**: each element type and rank the `.i` files use, row-major, column-major,
  strided, read-only, wrong dtype, wrong rank; arrays returned by reference and by value; lifetime (the three
  cases in the skeleton's `numpy_sample_test.py`); `blitz::Array<AutoDerivative<double>, N>` both ways.
* (h) **The vector templates**: each `vector_*` type built from a list, indexed, mutated, passed and returned.

**FT4. Targeted C++ tests**, ordered by what later phases touch: `Exception` and `Printable`; `Observer` and
`StateVector`; serialization support (`weak_ptr`, Blitz arrays of every order, `boost::rational`, `optional`,
`boost::array`); `HdfFile` and the output classes; `fp_gsl_matrix` and the solver wrappers; the RT drivers'
argument passing; then the largest uncovered files from FT1.
**What the FT2 sitting added (2026-12-07; each a test beside its subject, with its `// Origin:` naming the
triage row or DR row):**

* *The triage table's section A* (as corrected in its section H): `MaxAPosterioriSqrtConstraint`,
  `ModelMeasureStandard`, `MaxAPosterioriStandard` first (A1: the one solver-side object refractor-muses uses;
  0% today); the scalar L_rad path `l_rad_second_ionly.F90`, one `nstokes == 1` case (A2); the L_rad Fortran
  gaps `geometry_pool`, `l_surface*`, `l_sscorr_pp` (A3); the PCA Fortran (A4) and **the PCA correction's
  Jacobians against `pca_correction_plus.f90`** (B3 with A4: test-only Fortran in `TEST_SOURCES`, the
  Jacobian partner of `pca_correction.f90`, the only independent reference for them); `EmpiricalOrthogonalFunction`
  (A5); `StandardForwardModel` (A6); `ForwardModelWithCloudHandling`, its sub state vector overrides (A7);
  `AbscoAer` (A8; refractor-muses constructs it); `GenericStateImpBase` and the three `*Direct` classes (A9);
  coverage inside the existing tests of A13's small state-vector classes; `FirstOrderRt` (A14); **the Connor
  solver** (A10: `connor_solver`, `connor_convergence`, `connor_cost_function.h`, kept by D2); `IlsFastApply`
  and `IlsTable` (D5).
* *The never-built test files* (triage F): **`state_vector_test.cc` and `nonuniform_lsi_rt_test.cc` added to
  `TEST_SOURCES`** (A12, A11; both dropped by accident in file moves, `833e695f` and `f7b91bba`; the second's two
  cases stay behind the really-long switch); `spectrally_resolved_noise_test.cc` repaired (below);
  `string_vector_to_char_test.cc` in the OSS variant (F0 step 2a).
* *Classes kept at the sitting with no test, or a broken one:* **`SolarAbsorptionGfitFile`** (B9; a strict `xfail` until F0 step 9 fixes them; with bugs 4
  and 24: the path and the Fortran `stop` fixed in F0 step 9, the expected values settled before any is
  regenerated); **`Level1bCache`** and **`Level1bScaleRadiance`** (D4); **`MerraAerosol` and the four initial
  guess classes** (D4: `InitialGuess`, `InitialGuessBuilder`, `CompositeInitialGuess`, `InitialGuessValue`);
  **`SpectrallyResolvedNoise`** (B1, DR4: into a `CMakeLists.txt` with a `.i`, its test repaired, which
  includes a `gosat_noise_model.h` that doesn't exist); **`FdForwardModel`** (B6: wrap a fixture forward
  model, compare its finite-difference Jacobian with the analytic one); **`ApplyInstrumentUnits`** (B9: units,
  values and Jacobian of a unitless spectrum scaled).
* *For the design rulings:* **the empty-band `SpectralDomain`** (DR4: for a band with no sample in the
  window, `ForwardModelSpectralGrid::low_resolution_grid` returns an empty domain in wavenumber whatever the
  instrument's unit; a strict `xfail` now, fixed with the deletion of `spectral_domain_type_preference` in
  F1 step 2b); **a test that changes one input and checks a value downstream** (DR24: none exists; bug 29's
  probe, the temperature changed alone and the Raman effect read, is one such case, and bug 30 another);
  **`ArrayAd`'s shallow copy documented by a test** (DR26: copy construction shares storage,
  assignment copies; three `apply_effect` bodies and the caches rely on it).

**FT5. Targeted Python tests**: the factory and creators (`factory/creator/*.py`, most of the package and what
refractor-muses builds on), the executor, `swig_shelve.py`, the output classes.
**Corrected 2026-12-07:** refractor-muses' live code builds on none of this (§3.3): only its unused
`omi/config` does. What needs the factory is framework itself, for the scripts that write the eight `.bin.gz`
fixtures (`process_config`, `executor/config.py`, the decorators, about 63 of the 139 creators). So FT5's
scope is set by the FT2 sitting (DR7, DR8): test the factory core and the creators the fixture scripts use,
the xml and binary shelve path, `generic_object_extend`, `input/paths.py` and the OSS director
(`rf.director.OSSForwardModel`, which tropomi does use); write no test for the executor, the output classes
or the unreferenced creators if they are to be deleted.
**Set by the sitting (2026-12-07):** nothing of this is deleted but the files of F1 step 2b, so FT5 tests:

* **the factory core and every creator** (A15, A16; DR7's rule: a creator stays if its C++ class stays, is
  fixed if broken, and gets **a test that it builds its object**). 145 creators, 82 used by framework's
  configurations and tests, 44 referenced by nothing, each of the 44 wrapping a kept class (the count is
  redone by a script in `script/` when the test is written). Six need a fix first (F0 step 9: bug 20's four,
  bug 26's `AtmosphereDictCreator`; bug 23's `LsiRt`/`LidortRt`); two set attributes C++ never sees (bug 28,
  fixed at F5); `OssForwardModel`'s creator is tested only in the OSS variant (F0 step 2a). The 9 MUSES and
  GMAO creators go with DR8 and get none. A test that builds each example configuration comes with bug 23's fix;
  `refractor_config`, `param`, `process_config`, `read_shelve` finished (A16);
* **the OSS director** (A17), the xml and binary shelve path, `generic_object_extend`, `input/paths.py`;
* **one end-to-end retrieval through the executor** (DR7: the executor, `configuration_interface.py`, `output/`
  and `run_rf_config.py` are kept in `heritage` for this; it is the only thing that drives a solver through a
  whole retrieval from Python, and a check on F4 and F5). It needs bug 23 fixed first;
* **not** the deleted files (`executor/testing.py`, `plot.py`, `safe_matplotlib_import.py`, the two `bin/`
  programs, the MUSES files, the package's `test/test_support.py`).

**FT6. A downstream contract suite**, `python/test/downstream_contract_test.py`: the patterns in §3.3, written
against framework alone. Each of the 119 names exists; each of the 20 subclassed bases with a subclass shaped
like the muses one (including a Python mixin as a second base; the `ABCMeta` case is recorded as passing under
SWIG and becomes an expected, documented failure in F5); `_v_` overrides; deep copy and pickle of a Python subclass holding C++
objects; `None` where muses passes it; keyword arguments if muses uses any (to be checked). This is how a break
for refractor-muses is seen without running refractor-muses.
**From the source reading of 2026-12-07 (§3.3):** the names are 116 (136 with its tests), and muses passes no
keyword to any `rf.` constructor. Contract tests to add, each recording what SWIG does today: a classmethod
assigned onto a bound class (`StateMappingBasisMatrix`) and a method assigned onto a bound instance (a
forward model); `StateVector.observer_claimed_size` written, an object attached, the value restored;
`sv.update_state(sv.state)` giving the attached objects their Jacobians; `copy.deepcopy` of a Python subclass
of `ObservationSvImpBase`, of `SpectralWindowRange` and of `RadiativeTransferImpBase`; a subclass of
`RadiativeTransferImpBase` and of `ForwardModel` that leaves pure virtuals undefined, constructed and used
through the functions it does define; `rf.ArrayWithUnit(...)` returning the per-rank class; a protected
member (`apply_raman_effect`) and `init(coeff, map)` called from a Python subclass; the LIDORT flag chain
`rt.lidort.rt_driver.lidort_interface.lidort_modin.mbool().ts_do_*()` read and written;
`rf.PythonFpLogger.turn_on_logger(...)` and the interpreter exiting cleanly with it on; a class-level enum
constant compared with an `int`. Where an FD row removes one of these on purpose (DR21 the counter, DR22 the
monkeypatch), the test becomes the test of its replacement and §9 gets the row.
**After the sitting (2026-12-07):** the counter's setter and `setup_grid()` stay one release, deprecated (DR21,
DR13), so their tests stay and gain a test of the new form beside them (`attach(obs, start)`; the grid built
in the constructor); the monkeypatched classmethods move into framework (DR22), so their test is of
framework's own; the `Ils` setter `high_res_extension` on an `IdentityIls`
(`tests/refwrapper_lite/simulation.py:396`) is recorded now and becomes the test of `IdentityIls`'s units
argument (DR4, F1 step 2b); `sub_state_identifier` defined under its plain name on a Python subclass keeps
working (DR33); the names refractor-muses reaches beyond the bound classes (DR34's list:
`cross_section_filenames`, `cross_section_file_conversion_factors`, `director`, `write_shelve`,
`read_shelve`, `load_config_module`, `find_config_function`, `process_config`, `refractor.framework.test`)
each exist. `creator`, `refractor_config`, `strategy_list` and `MusesUipSimConfig` are reached only by
`omi/config`, which is removed (DR8), so they are not contract names.

**FT7. Failure paths.** Bad arguments from Python (wrong type, `None`, wrong array rank), files that can't be
opened or written, truncated archives, out-of-range indices. Bugs found are recorded for F0 step 9, not fixed
silently, each with a row in the bug list when it is found (§1 rules 8 and 9):

* a wrong result or an exception gets a strict `xfail` test;
* **a crash can't be held by an `xfail`**: it gets a test that runs the case in a subprocess and expects the
  crash, or, where that isn't worth writing, a bug-list row marked "no test" with the command that shows it.
  Half of geocal's 81 unfixed bugs were of this kind and were nearly lost for it (11 Python segfaults,
  re-confirmed one process per case);
* a gap in the SWIG wrappers (a method not wrapped, a typemap that crashes) is recorded for F5, not fixed in
  SWIG code that F5 deletes (geocal's rule for its 15 such rows).

Known before FT7 starts (2026-12-07): **bug 33**, `None` for a pointer argument crashes the interpreter
(`rf.AbsorberVmrLevel(None, ...)` aborts, `rf.StateVector().add_observer(None)` is a segmentation fault): a
subprocess test per case, fixed by F5 step 5's `None` rule (DR32); its probes, written in a session's
scratchpad, belong in `script/bug_hunt/` (the bug list). Bugs 16, 17 and 19 (indexes and shapes from Python) are F0 step 9's.

Expect many: geocal's Phase T fixed about 40 and left 81. F0 step 9 is sized from the bug list, not from the
table of bugs known today, and for about twice the number of `xfail`s.

**FT8. Re-measure and record.** Exit criteria: geocal's, as the starting point (§0); FT1's numbers and the
experience of FT3 to FT5 decide whether each is reasonable here, and any change is proposed to the maintainer
with the numbers, not made silently. FT8 runs the whole suite once under the sanitizer build, and delivers the first complete version of **the bug
list**, from which the backports to
`maintain_1.12` are chosen (§0). The starting criteria: C++ tests alone ≥ 80% of
the hand-written library, every serializable class round-trips, every wrapped class constructed, printed and
pickled from Python, every director base exercised by a Python subclass, no unconditional skips, the Python
package ≥ 80%.

FT can stop at any checkpoint with the gain kept, and can be split by area across sessions as geocal did.

**FT9. Change-detection coverage** (added 2026-12-08 at the maintainer's request, after FT8 met its criteria: "I
am concerned about silent breakage as we modify code"). Goal: every line that stays in 2.0 and isn't an error
path is run by some test in the normal run, and a change to what it computes is noticed. The tests are "did
this change" tests: **the expected values are made from today's code**, assumed right, not checked against an
independent answer. Evaluation and numbers: `ft9_coverage_extension_2026-12-08.md`.

* **Excluded**: code F1 step 2b deletes, `AtmosphereLegacy` (end of FD), the component `clone()`; error paths
  that aren't run (the `throw`s and their messages) are checked by inspection instead (does the exception make
  sense), not tested.
* **Rules for a snapshot test**: values written by a helper to a committed data file and compared with a
  relative tolerance (builds differ in the last digits: Debug, Release, -O0, sanitizers, compilers), never
  exactly; made with the **reduced ABSCO tables** (FT8's lesson), so they pass on every machine; an update switch
  rewrites the files so an intended change is a reviewed git diff; a value that is wrong today because of a
  bug in the list names the bug beside it, so its fix is expected to change the value.
* Steps, cheapest first, each committed on its own:
  1. **The multiview build in the routine**: its environment on the current lock, built and tested (C++ and
     python), its expected skips checked; a script that runs Debug and multiview together; coverage of the two
     merged. Not the default: `VLIDORT_MAX_USER_VZANGLES`/`RELAZMS` size VLIDORT's arrays and must match the
     VLIDORT library framework links, and the conda `vlidort` package refractor-muses uses is built with 1.
  2. **The snapshot helper** (C++ and python) and its conventions.
  3. **Quick versions of the long tests**: the same setups on a few samples (on the reduced tables' A-band,
     13141 to 13148 cm⁻¹), a few state elements, a few pixels, seconds each, snapshot values; the long cases stay.
  4. **The functions no test calls** (481, about 2,100 lines): a call and a snapshot check added to the class's
     existing test, or through FT3's serialization table for the classes it builds; the `print`s never run;
     the `Heritage` classes; the untaken non-error branches (about 500 lines).
  5. **Python**: the package's kept code is at 84.9%; `output/` (through the end-to-end retrieval's output),
     `version_util.py` (a temporary git repository), `strategy_executor.py`; the OSS creator stays with F0 step
     2a.
  4e. **The error paths no test runs, read** (added 2026-12-08 at the maintainer's word): 345 `throw` and range-check
     sites (`ft9_error_paths_2026-12-08.md`), each checked for the condition (inverted, wrong bound, off by one),
     the message, the object's state after the throw, and siblings missing the check. Read, not tested; findings
     go to the bug list. Bug 118 was an inverted check of this kind.
  4f. **The bugs 4e found, fixed now** (the maintainer, 2026-12-08: "my 'by inspection' was too trusting"; about
     one real problem per twelve unreached sites): bugs 126 to 153 and bug 92's cause, brought forward from F0
     step 9. One commit per bug or small group, each with a test beside the class's existing tests that failed
     first (`CHECK_THROW_EXCEPTION` with the message; for a throw that left the object half-updated, a check
     that it's still consistent after). Bug 153 (`range_check` rejects `Val == Max`) first looks at its callers;
     bug 126 is in Fortran; bug 151 touches `Exception`. Backport column per row (most are small: yes).
  4g. **Triggering tests for the error checks with real logic** (sizes compared between arguments, cache keys,
     ranges from iterators): about 150 of the 4e sites, a line or two each in the class's existing test; the
     plain `range_check(i, 0, n)` sites are covered by one thorough test of `range_check`.
  6. Re-measure (coverage, the multiview build included).

### Phase F0: baseline and safety net

1. **Maintenance branch and housekeeping that waits for nothing.** **Done 2026-12-08** (progress log "F0 starts"):
   `REFRACTOR_MAJOR_VERSION` 2.0.0, the README says which branch serves what, `maintain_1.12` exists (cut 2026-11-22);
   the `.db` uses listed; the `DOWNSTREAM_PAT` rotation not needed (the maintainer, 2026-12-08: JPL's CI tokens expire).
   * Versions and branches (§0). Cut **`maintain_1.12`** from `master` at the `v1.12.0` tag; it keeps 1.12.0
     (bug fix releases 1.12.x). On **`develop_2_0`** set `REFRACTOR_MAJOR_VERSION` to `2.0.0` in
     `CMakeLists.txt`, already the single source of the version on `master` (both `setup.py` files read it; the
     `pyproject.toml` files of F1 step 12 keep that). The maintenance branch stays C++14 with the current
     dependencies and takes bug fixes only. Say in the README which branch serves what. Which of step 9's fixes
     are backported is decided per fix; a backport is a re-write in C++14, not a cherry-pick.
   * Rotate the `DOWNSTREAM_PAT` token (evaluation §4.1): it was printed, only lightly encoded, into the job logs
     of earlier runs. `master` (`a4ac9f88`, merged 2026-11-22) already removed the two lines that printed it and
     made the job run only on the JPL server.
   * Take the sqlite shelve `FutureWarning` from the skeleton's `cxx_shelve.py.sample` and list framework's `.db`
     uses (`python/test/swig_shelve_test.py` is the only one found so far). **Not needed any more (2026-12-07,
     DR36):** the sqlite shelf is dropped with no deprecation release, in F5 step 8; only the list of uses is
     made here.
2. **Environment.** **Done 2026-12-08** (progress log "F0 starts", step 2): the canary `env/newest`, the Lua check
   `VARIANT=lua` (`env/lua`), `thirdparty/README.md`, a clean build in an empty directory; both checks joined
   `ci_local.sh` in step 5. Left: `BUILD_THIRDPARTY_RT=no` once the RT packages are rebuilt from `develop_2_0`
   (with it the `BUILD_*` flags out of the supplement's `build_conda*.txt`): no step owns it yet ("Current state";
   handoff question 45). (The package additions and the VLIDORT fix are done before FT, see FT0.) framework's own
   environment, `env/linux` (§0, 2026-11-24), is where packages are added: `nanobind` in F5 (no `mdspan`
   package: `std::mdspan`, §7), `fparser` in F1, `scikit-build-core` in F5 step 6a. Keep SWIG and doxygen until
   F5. The supplement's `refractor-development-tools` recipe and lock change only where the conda
   `refractor-framework` package's own build needs it (§8).
   * **Three environments, as geocal** (§0, 2026-11-24; done in FT0's environment item): `env/linux`, the
     default, locked, on the newest packages the RT packages allow (python 3.14 if `netcdf4`, `h5py`,
     `statsmodels` and the rest have it; if one doesn't, record which and stay on 3.13 until it does);
     `env/minimums`, locked, today's `env/linux` (gcc 16, python 3.13, Boost 1.92), a configuration of
     `check_all.sh` like the default; and **a canary**, `env/newest` (no lock, so `env/Makefile` always solves
     it; reported but not blocking). The gcc floor stays 16 in all three.
   * **A Lua compile check** (§15.6): its own environment or build directory with Lua and luabind (the recipe in
     `conda_recipe/luabind` moves to the supplement (§0; it is an old-style `meta.yaml` with `build.sh`, the
     supplement's recipes are `recipe.yaml`, so it is converted on the way); or the vendored build repaired; or luabind built by hand as the probe
     did). It compiles the library with `HAVE_LUA`. Run by `ci_local.sh`, reported, not blocking.
     **The luabind package exists (checked 2026-11-22):** supplement commits `5fbdd42` and `255d336` added
     `muses-package/luabind/recipe.yaml` (already `recipe.yaml`; the Oberon00 tarball and patch from framework
     `0521a2dd`'s `thirdparty/luabind`, built `-O0` with `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`), and
     `luabind-0.92-h07d0ec3_0` is in `muses-conda-channel`. It is **not in the lock**, since it is not normally
     installed: install it from the channel into the Lua check's environment (or into `muses-env` when Lua work
     needs it). The recipe does not raise `LUABIND_MAX_ARITY`, so `vlidort_rt.cc`'s ten-parameter constructor
     still needs F1 step 1's fix (§15).
   * Check that the environment's Blitz defines `BZ_THREADSAFE` (it does: read 2026-11-12, `blitz.h` raises an
     error without `-pthread`).
   * **`thirdparty/` staleness check** (§0; once, no build): for each vendored piece, compare its version with
     what the conda environment actually provides (LIDORT 3.8, VLIDORT 2.8, 2stream and first order against the
     `muses-*` packages' sources; the Blitz tarball `7bcf9cf` against `libblitz` 1.0.2; Lua 5.2.2 and luabind
     `c0b9359`), and note which `Find*.cmake` fallbacks are known not to work (the luabind one fails under
     CMake 4, §15). Write the result in a short `thirdparty/README.md`: what each piece is, its version, whether
     it matches the conda build, what is known to be broken. Fix what is a one-line fix; record the rest.
   * A clean build in an empty directory. The Lua probe's build directory could not find `vlidort_pars_m.mod`.
     Explained on 2026-11-10: **VLIDORT has no conda package yet** (see the next item). The first framework
     build in an environment builds it from `thirdparty/vlidort-2.8` and puts `libvlidort.so` into the env's
     `lib/`, but not its `.mod` files into `include/`. Any later build directory finds that library with
     `find_package(Vlidort)`, skips the thirdparty build, and then has no `.mod` files. The library in the env
     belongs to no package (not in any `conda-meta` record), so nothing updates or removes it either.
   * **A VLIDORT conda package** (§0): a recipe in the supplement like `muses-package/lidort`, installing the
     library and the `.mod` files, listed in the framework recipe's requirements next to `lidort` and
     `lidort-twostream`, with `-DVLIDORT_DIR=$PREFIX` passed like `-DLIDORT_DIR`. The package is named **`vlidort`**, matching `lidort` (§0). The existing `muses-vlidort`
     package is separate and is left alone: it is a different VLIDORT version, used by refractor-muses only
     through its command-line program (`bin/vlidort_cli`), and it will probably go away eventually. The two
     names are confusing side by side; that is accepted for now. Check the two packages install no file in
     common. The layer and weighting-function limits (`VLIDORT_MAXLAYER` 70, `VLIDORT_MAXATMOSWFS` 7, set in
     `thirdparty/CMakeLists.txt`) are compiled into the library, so the recipe must fix them as the LIDORT
     recipe does. Until it exists, `FindVlidort` should not accept a library that comes without its modules.
   * **Rebuild the `lidort` and `vlidort` packages for the `rifle` fixes** (added 2026-11-20). The `rifle`
     branch, merged into `develop_2_0` at `d7ddc15c`, fixes thermal Jacobian and emissivity bugs in
     `thirdparty/lidort-3.8` (first order code included, it is part of `liblidort`) and
     `thirdparty/vlidort-2.8`, and raises VLIDORT's `MAX_SURFACEWFS` from 1 to 7. The normal build takes both
     libraries from the conda packages, which are built from a pinned framework commit that is older than
     the fixes: `muses-package/lidort/recipe.yaml` at `86cbfaac` (build 3), `muses-package/vlidort/recipe.yaml`
     at `0521a2dd` (build 0). So until the packages are rebuilt the installed libraries do not have the
     fixes, and the thermal tests that came with the merge (`python/test/thermal_rt_test.py`, the thermal
     cases in `lidort_driver_test.cc`, `vlidort_driver_test.cc` and `first_order_driver_test.cc`, and the
     `vlidort_interface_types` check of `MAX_SURFACEWFS`) are expected to fail against them. To do, in the
     supplement: set `rev` in both recipes to a commit that has the merge (the recipes clone
     `github.jpl.nasa.gov/refractor/framework.git`, so it has to be pushed there first), raise the build
     numbers, rebuild the packages into the channel, then `make update-lock` and `touch ../muses-env`.
     `lidort-twostream` does not need it: only `2stream.cmake` changed, which the recipe does not use.
     Because `MAX_SURFACEWFS` is in `vlidort_pars_m.mod`, framework's `vlidort_interface_*.F90` must be
     recompiled against the new package (a full rebuild of the build directories after the environment
     changes does that).
     **Packages done in the supplement (checked 2026-11-22).** Commits `cf4df6f` and `1fd1dff` of
     refractor-build-supplement set both recipes to `tag: v1.12.0` (which contains every `rifle` commit, and
     whose `thirdparty/` is the same as `develop_2_0`'s), raised the builds to `lidort-3.8-hd085216_4` and
     `vlidort-2.8.3-hd085216_1`, put both in `muses-conda-channel`, and updated `linux/pixi.lock` to them.
     The new `vlidort_pars_m.mod` has `MAX_SURFACEWFS` = 7. `muses-env` was brought up to the lock on
     2026-11-22 (checked 2026-11-24), and framework's own `env/linux` has the same builds (2026-11-24). **Left:**
     run the thermal tests above in `env/linux`'s build (FT0's baseline run).
   * **The packages are stale again: second `rifle` merge (2026-11-23).** `rifle` at `d6c5a4b7` (PRs #122
     to #126) was merged into `develop_2_0`. PR #122 (`df9c3adf`, Ross-thick / Li-sparse ground) changes the
     vendored Fortran of all three RT packages: new scaled RTLS kernels in `thirdparty/lidort-3.8/sup/brdf`
     and `thirdparty/vlidort-2.8/vsup/vbrdf`, new `ROSSTHICK_SCALED_IDX` = 20 and `LISPARSE_SCALED_IDX` = 21
     with `MAXBRDF_IDX` raised to 21 in both `*_pars.f90.in` (so in the `.mod` files, and framework's
     `*_interface_*.F90` must be recompiled), and the 2stream BRDF kernels and supplement. So this time
     **`lidort-twostream` needs a rebuild too**, besides `lidort` and `vlidort`, and v1.12.0 no longer has
     the current `thirdparty/`. The tests that came with it (`ross_li_driver_test.cc`,
     `ground_ross_li_test.cc`, `python/test/ground_ross_li_test.py`, the new cases in
     `twostream_driver_test.cc` and `vlidort_driver_test.cc`) are expected to fail against the packages.
     **While `rifle` keeps changing `thirdparty/`, don't rebuild the packages for each merge.** For
     development, the build directories build the three libraries from `thirdparty/` instead
     (`-DBUILD_LIDORT=ON -DBUILD_VLIDORT=ON -DBUILD_TWOSTREAM=ON`, which `thirdparty/CMakeLists.txt`
     already supports). Once the changes settle, set the recipes' `tag` to a framework release that has
     them, raise the build numbers (all three recipes; `lidort-twostream` is still at `rev: 86cbfaac`),
     rebuild into the channel, `make update-lock`, and drop the `BUILD_*` flags again.
     **Done 2026-11-23:** the flags are in the supplement's `support_files/build_conda*.txt`. To make this
     workable, `thirdparty/{lidort-3.8,vlidort-2.8,2stream}/*.cmake` now build in place from the source tree
     with `BUILD_ALWAYS` (not a copy made once at configure time, which missed later edits; the `GLOB`s
     have `CONFIGURE_DEPENDS`), and the three libraries are built optimized even in a Debug build, unless
     `-DTHIRDPARTY_DEBUG=ON` (`thirdparty/CMakeLists.txt`). They install over the conda packages' files
     in `$CONDA_PREFIX/lib` at build time, so a `pixi install` that reinstalls the packages undoes it.
     Also brought `thirdparty/blitz` into line with afids-conda-package's `libblitz` (build 1002): its
     `fix-gcc-warnings.patch`, `BZ_THREADSAFE` (with `-pthread`), no Boost.Serialization, the llvm
     `bzconfig.h`, and `CMAKE_POLICY_VERSION_MINIMUM=3.5` for CMake 4 (the blitz build failed without it).
     Blitz is still taken from conda-forge's `libblitz` in our builds (no `BUILD_BLITZ`).
     **Waiting on James McDuffie (messaged 2026-11-23):** told him the thirdparty libraries are still
     changing and asked him to say when that work is done; the supplement (package rebuilds, dropping the
     `BUILD_*` flags) is updated then, not before. Also told him about the two stale `MAXBRDF_IDX` checks
     from his last check-in, fixed on `rifle` as `83ff05fd` (to be pushed), and asked him to pull it.
     **His answer (2026-11-23):** he is pausing that work (and is on vacation this week), so go ahead. He
     was working towards using VLIDORT in the VIS/UV bands, and kept hitting small inconsistencies in
     framework and in the ABSCO tables, which look mostly solved. His next stage is changing the RT driver
     code, which can wait; that is framework C++ and should not need the packages rebuilt again, but check
     whether it touches `thirdparty/` when it comes. So `thirdparty/` is settled for now: the package
     rebuild above (all three recipes, at a framework commit with `83ff05fd`) can go ahead, and the
     `BUILD_*` flags can then come out of the supplement.
     **`env/` (noted at the merge of `rifle2`, 2026-11-24):** `env/linux` was made on `rifle` from a commit
     before this second merge, so it has the same stale packages, and `make -C env configure` points the
     build at them (`-DLIDORT_DIR` etc., no `BUILD_*` flags). Its test counts in "Current state" are from
     before the Ross-Li tests came in. So `env/Makefile` got `BUILD_THIRDPARTY_RT=yes` as its default the
     same day: `make configure` passes `-DBUILD_LIDORT=ON -DBUILD_VLIDORT=ON -DBUILD_TWOSTREAM=ON` (built
     and tested in `env/` on frenchpeas the same day, progress log; an existing build directory needs `make -C env configure` again). Set it
     back to `no` when the `BUILD_*` flags come out of the supplement.
2a. **The OSS build variant** (2026-12-07, the FT2 sitting; triage D1). **Done 2026-12-10** (progress log "F0 step
   2a, the OSS build variant"): `REFRACTOR_OSS`, `FindOSS.cmake` fixed, `env/oss` (`muses-oss` build 3, which has
   no python pin, and `netcdf-fortran` added; nothing changed), `VARIANT=oss` in `ci_local.sh`'s default set; new
   C++ and python tests against refractor-muses' `MusesOssHandle` output for the AIRS files
   (`script/make_oss_reference.py`); the three checks: bugs 204 (one initialization, MUSESCI-1240) and 205
   (`xk_em`/`xk_rf`) fixed, the gas name padding no bug; bugs 206 to 210 found and fixed, 211 open (the maintainer).
   Left: the progress log's questions 1 to 5. What the step asked: the C++ AER OSS classes
   (`oss_forward_model`, `oss_interface`, `oss_retrieval_flags`, `oss_configuration_fixture`,
   `string_vector_to_char`, their two disabled test suites, `FindOSS.cmake`; about 1,570 lines) are **kept and
   made testable** ("it could be useful": OSS is reached from Python in refractor-muses today, but may be wanted
   as a C++ forward model like the others). Looked at the same day (read-only; nothing compiled):
   refractor-muses' `liboss` (`muses-oss` 1.05) is what these classes wrap, and it exports the six entry points
   `oss_interface.h` declares with the same argument lists (read from `cppwrapper.mod`). In the way:
   `FindOSS.cmake` requires `libfoss` and `libcoss`, which don't exist, and has a missing `$` at line 38; the
   tests' TES files (`aura-tes-...-v1.0.train.{sel,lut}`, `tape5_nc4.nc`) are not on this machine
   (`refractor_test_data/OSP/OSS_FM` has other TES, CrIS and AIRS files); `muses-oss` is not in `env/` and is
   built for python 3.13. The step:
   * `FindOSS.cmake` with the two libraries optional and the `$` fixed;
   * a build variant `oss` (as the `multiview` one) whose environment has `muses-oss` (added under the
     `AGENTS.md` rule for packages, `pixi list` compared before and after; note its python 3.13 build, above),
     listed in `ci_local.sh` (step 5: every option has a configuration);
   * **new tests against the OSP files**, with refractor-muses' output for the same input as the reference
     (`muses_oss_handle.py`), in place of the two disabled suites' TES cases; `string_vector_to_char_test.cc`
     (triage F) and `OssForwardModel`'s creator (DR7) are built and tested in this variant;
   * **three things to check**, each a bug-list row if it is one: `xk_em`/`xk_rf` sized by `num_surf_points`
     while the Fortran writes by the surface grid's length (`oss_interface.cc:95,116-117`); one
     `cppinitwrapper` call where refractor-muses makes two (MUSESCI-1240); gas names padded differently.
   The OSS code is then compiled at least once per phase that touches it (§4, "the configurations nobody
   builds").
3. **C++23.** `CMAKE_CXX_STANDARD 23`, `CMAKE_CXX_EXTENSIONS OFF`. **Done 2026-12-09** (progress log "F0 starts", step 3):
   the numerical baseline bit-identical before and after, `output_hdf_iteration.cc` and `AutoDerivative`'s `operator>`
   fixed, the Lua build's `noexcept` helpers, `boost::regex` gone (five files, `serialize_function.cc` included),
   `IfstreamCs` with a line filter, the import-order test; ReleaseFast deleted.
   * **First, before the switch:** record step 8's numerical baseline (radiances and Jacobians of each
     configuration fixture) in the Release build, so there is a "before" to compare (**done 2026-12-09**; `ReleaseFast` was deleted the same day, the maintainer: "an unmaintained experiment", see the progress log).
   * Fix `output_hdf_iteration.cc:52` (the one file that fails). Then a full build including the SWIG
     wrappers, and all tests. Compare the numerical baseline after the switch; record the reason if the last
     digits move. (An earlier version of this step said ISO mode turns floating-point contraction off. That
     holds for C only: a probe on 2026-11-12 showed gcc 16.2 emitting fused multiply-adds under both
     `-std=gnu++14` and `-std=c++23`.)
   * SWIG parses header syntax, not the `-std` flag: until F5, keep out of SWIG-parsed headers what SWIG
     can't read (defaulted `operator<=>`, `requires` clauses, `consteval`, `using enum`; re-test with
     SWIG 4.5).
   * Replace the global `-Wno-deprecated-declarations` (there for luabind's `auto_ptr`) by treating luabind's
     headers as system headers, and see what Boost, HDF5 2.2 and the standard library then report.
   * **`boost::regex` → `std::regex`** (18 uses in 4 files; why it belongs with this step is in F2). Three
     files convert directly (`output_hdf.cc`, `log_timing.cc`; not `fstream_compress.cc`, which F1 step 2b deletes: DR6): their patterns use
     only `.*`, `\s`, `\d`, `$` and one capture group. **`ifstream_cs.cc` does not:** it hands the regex to
     `boost::iostreams::regex_filter`, which takes only Boost's type. Rewrite it by hand, as geocal did for
     the same class (the comment start becomes plain text, not a regular expression; or a small line
     filter), with a test first and a line in the release notes: this is an API change inside a step that
     otherwise only fixes bugs. Drop `regex` from the Boost components in `thirdparty/CMakeLists.txt` (it is
     header-only at Boost 1.92 and `librefractor.so` doesn't link it). Check afterwards that
     `nm -DC librefractor.so` shows no `boost::re_detail` symbol.
   * **An import-order test**, each case in its own process: for each of `numpy`, `scipy`, `h5py`, `netCDF4`,
     `onnxruntime` and `py_retrieve.pyoss` (the compiled modules found in `../muses-env` on 2026-11-12),
     import it before `refractor.framework` and after, then make one call into each. In this environment
     nothing else exports a `boost::` symbol, so the test is expected to pass before and after the regex
     change; it is there for the C++ standard switch as a whole.
   * The Lua compile check is C++23 too (luabind itself compiles as C++23 with gcc 16, §15).
4. **CMake baseline.** **Done 2026-12-09** (progress log): 3.27, no forced compiler IDs, `REFRACTOR_WERROR`, `-Wall -Wextra` on the library and `test_all` in every build type, `_GLIBCXX_ASSERTIONS` in Debug (no test aborts), `-Og` fallback, no `-DNDEBUG` in Debug (checked), the system Lua's headers kept out of builds without Lua. Raise `cmake_minimum_required` (the skeleton uses 3.27), export
   `compile_commands.json`, drop the forced compiler IDs, and add options: `REFRACTOR_SANITIZERS`
   and `REFRACTOR_COVERAGE` (both already added before FT, FT0; for the sanitizers, ASan and UBSan, with
   `-DBZ_DEBUG` dropped under UBSan as the skeleton does), `REFRACTOR_WERROR`, and `-D_GLIBCXX_ASSERTIONS` in Debug (in Release too if step 4a says so). Check what a
   Debug build really gets: in geocal, conda's activation left `-DNDEBUG` in `CPPFLAGS`. Here the flags come from
   `DEBUG_CXXFLAGS` and the build log shows `-DBZ_DEBUG`; confirm there is no `-DNDEBUG`. Deeper CMake cleanup
   is F1 step 9. **The skeleton's CMake reference build has these options now (its P4, 2026-11-23): copy
   them** (`SKELETON_SANITIZERS`, `SKELETON_COVERAGE`, `SKELETON_WERROR`, the Debug definitions, the test
   environments with the sanitizer options and the preload for the Python tests). What it found, to check
   here:
   * conda-forge's `blitz.pc` has `-DNDEBUG -D_FORTIFY_SOURCE=2 -O2` in its `Cflags`, and
     `pkg_check_modules(... IMPORTED_TARGET)` put them at the end of every compile line, so the skeleton's
     Debug build had `assert()` off and `-O2`. framework finds Blitz with `FindBlitz.cmake`, not pkg-config,
     so it shouldn't have this today; check the compile lines anyway, and filter the target's
     `INTERFACE_COMPILE_OPTIONS` as the skeleton does if F1 step 9 moves Blitz to pkg-config;
   * CMake's Debug adds only `-g` to conda's `CXXFLAGS`, which have `-O2`: the skeleton adds `-Og` in Debug
     when the flags carry an `-O`;
   * a sanitized shared library linked by CMake has `libasan.so` as `NEEDED` (libtool leaves it out), so a
     program linking it needs the sanitizer flags too: the SDK consumer test passes them through. The first sanitizer run (FT0) is expected to find things: geocal's found leaks, a signed overflow, and
   constructors that left image pixels uninitialized, which had put leftover memory into two golden archives.
4a. **Hardening flags, measured.** **Done 2026-12-09** (progress log): `_GLIBCXX_ASSERTIONS` in every build type, `-fhardened` not taken. (§0, 2026-11-24; geocal's Phase 7a.4, log 2026-11-20, and its §10 open item
   19 for the table). Decide from numbers, not from geocal's result.
   * *What is on already:* read the environment's release flags (geocal's had `-D_FORTIFY_SOURCE=2` and
     `-fstack-protector-strong`; conda's sysroot is glibc 2.28, so `_FORTIFY_SOURCE=3` and `-fhardened`'s
     fortify are level 2; check with `-dM`). The Fortran in this build (the interface `.F90` files, first order
     and anything else from `thirdparty/`) gets its own flags; the RT libraries from conda are not rebuilt.
   * *Four Release builds* (gcc 16, each installed into its own prefix, scripts kept with the log): `base`
     (the environment's flags), `assert` (`-D_GLIBCXX_ASSERTIONS`), `hardened` (`-fhardened`, the environment's
     `_FORTIFY_SOURCE` removed) and `hardrest` (`-ftrivial-auto-var-init=zero -fstack-clash-protection
     -fcf-protection=full`: `-fhardened`'s options the environment lacks, without the assertions). Each builds
     with no new warnings and passes the tests.
   * *Measured* round robin, 10 rounds, on an idle machine: `test_all` serial wall time; the timing tests
     (`L2_FP_TIMING_CHECK`); and one or two real workloads that spend their time in framework's C++ and the RT
     codes, e.g. a full forward model with Jacobians and one retrieval from `test/full/`, fixed inputs, checking
     the results are the same in every run. Medians and spread for each against `base`.
   * *Decide:* `_GLIBCXX_ASSERTIONS` in every build if its cost is within the noise (geocal: +0.3%, sd 0.8%);
     `-fhardened` only if its cost is acceptable (geocal: 1 to 1.5%, not taken). The decision goes into §0,
     the flag into `CMakeLists.txt` (a cache option so it can be turned off), a release note. An abort from an
     assertion in any test is a bug-list row. Run it after the C++23 switch (step 3), so the code measured is
     the code that ships.
5. **Checking tools**, adapted from the skeleton and geocal. **Done 2026-12-10** (progress log): `check_all.sh` with its baselines, `api_snapshot.py`, `run_clang_tidy.sh`, `ci_local.sh`, `compare_findings.py`, `compare_pytest.py`; the clang configuration (`env/clang16`, `VARIANT=clang16`, `ci_local.sh clang16` by hand; progress log "F0 step 5, the clang configuration": builds, all tests pass); lint stays on the gcc build's converted compile commands (`run_clang_tidy.sh`). The option table's questions are with the maintainer:
   * `script/check_all.sh`: build, warnings against a recorded baseline, tests, golden check, format check,
     lint; one summary. It starts from a baseline of warnings and lint findings and fails only on new ones;
     each flag and check leaves the baseline when F1 makes the code clean for it. Break a test on purpose
     once and see it fail.
   * `script/api_snapshot.py`: every Python class, signature, docstring, property.
   * `script/run_clang_tidy.sh`.
   * `script/ci_local.sh` with framework's configurations: default, canary, style, Lua compile.
     **Every CMake option gets a configuration someone runs, with warnings on** (geocal, 2026-12-05, §13.9):
     its no-VICAR build had never been compiled with warnings and had 119 behind it, and guards had been
     removed in the belief nothing built without the library. List the options (today `BUILD_PYTHON_BINDING`,
     `PIP_DEVELOP_MODE`, the `BUILD_LIDORT`/`BUILD_VLIDORT`/`BUILD_TWOSTREAM` pair of paths, `THIRDPARTY_DEBUG`,
     the VLIDORT and LIDORT dimension cache variables (`759ca0b2`), Lua, the
     coverage and sanitizer options, the minimums environment) and give each a configuration or a line saying
     why not. **A switch between third party libraries is not a dead guard**: a branch where another library
     plugs in keeps its `#if`, with a comment, and the "neither" branch is `#error` (one of geocal's silently
     fell back to the Unix clock).
   * **Guard tests list their exemptions one entry at a time**, each with its reason, and a second test fails
     when an entry goes stale (geocal's binding residue test exempted whole classes and hid 48 duplicated
     bindings). **The Python linter covers scripts without a `.py` suffix** (geocal's missed 46 programs).
   * **The warning comparison sees only the files compiled in that run**, so an incremental check after a
     separate build reports nothing: `--clean` at the end of every step that touches many files, and the full
     check at the end of every stage of a step, not only at the end of the step (geocal's first full check
     after an unchecked stage failed three ways).
   * **The sanitizer and clang builds are run by hand** (§0, tenth round), in their own build directories, at
     the end of each phase and before a review pass, not on every `ci_local.sh` run (geocal's sanitizer test
     run takes 24 minutes against 20 seconds). clang 22 needs `-Wno-c2y-extensions` for the Boost.Test files
     when it lints them (`run_clang_tidy.sh` passes it); framework's clang build (`-Wall -Wextra`, no `-pedantic`)
     gave none.
   * **Check clang first, on one file.** The skeleton and geocal run clang and clang-tidy against gcc 14's
     libstdc++; framework's floor is gcc 16, where nobody has tried a whole build (one data point,
     2026-11-12: clang++ 22.1.8 parsed `<mdspan>` from gcc 16.2's libstdc++ in C++23 mode). If the
     environment's clang can't parse libstdc++ 16, find the version that can before building the lint and
     clang configurations on it. **Answered by the skeleton's P0 (2026-11-23): clang 22.1.8 builds the whole
     skeleton against gcc 16.2's libstdc++ in C++23 mode, with `-Werror`, and clang-tidy runs on it; all
     tests pass.** Its locked environments `env/gcc16` and `env/clang16` and the `gcc16` and `clang16`
     configurations of its `ci_local.sh` are the ones to copy.
   * **Setting up the clang build against conda's libstdc++** (geocal, 2026-11-13): give clang its flags
     through a one-word wrapper script (conda's pkg-config wrapper runs `basename $CC`); that wrapper adds
     the system's `.pc` files when `CC` isn't a target triplet, which put the system HDF5 and glibc into
     geocal's link, and CMake's `pkg_check_modules` goes through the same wrapper, so **check which HDF5
     and GSL the clang configuration found** before trusting it. Blitz needs `blitz/llvm/bzconfig.h`: the
     afids `libblitz` build 1002 installs it; framework's environment has conda-forge's `libblitz`, so
     either a forwarding header in the clang build directory or the patched package in the supplement.
     Don't lint from a `-Werror` build: clang then turns gcc-only warning flags and Boost.Test's
     `__COUNTER__` into errors.
     **How framework did it (2026-12-10):** no wrapper script. conda-forge's `clang`/`clangxx` packages install
     drivers named for the target (`x86_64-conda-linux-gnu-clang++`) with a config file beside them (sysroot,
     `-isystem <env>/include`, `-L`/rpath of `<env>/lib`), and they find conda's gcc 16 beside them, so CMake is
     given those and nothing else. `CC`/`CXX` stay conda's gcc, because the pkg-config wrapper runs `$CC
     -print-sysroot` for a triplet name, which clang refuses. HDF5 (`hdf5-config.cmake`) and GSL came from the
     environment. `CMakeLists.txt` drops conda's gcc-only `-fvar-tracking-assignments` (a hard error in clang,
     which failed `FindThreads` inside HDF5's config) and writes the Blitz forwarding header in the build directory.
   * **Plan the full check's time from the start** (geocal, 2026-11-24, §13.7). By its Phase 8 geocal's full
     check (seven builds, install, the python tests) took about 2.5 hours, 105 minutes of it clean rebuilds,
     which only catch build-system staleness. So: list framework's builds and time each step of
     `check_all.sh` once; **one switch, `--clean`, for clean against incremental** (never edit the script to
     change this, and never while it runs: bash reads a script as it goes). Incremental after each commit
     group; `--clean` after a change to a `CMakeLists.txt`, a `.cmake` file, `env/` or the scripts, at the
     end of a phase step, and before a handoff to another machine. Nothing is dropped from the check, only
     the rebuilds. The targeted check run while working builds the `-Werror` configuration too (geocal's
     default build didn't warn, and the full check then failed twice on `-Wsign-conversion` and `-Wshadow`
     in new tests). UBSan goes in the ASan build; TSan, if ever used, is its own build (the compilers refuse
     ASan with TSan). `test_all` is not in `all` here, so the check builds it explicitly (geocal: a test
     program not relinked after a header change hung on the old layout). One build directory has one user
     at a time: two builds at once in geocal's raced on the dependency files and looked like a compile
     failure.
   * **`script/api_snapshot.py --names`** (geocal `b60e7df9`): a names-only snapshot, one line per class,
     member and function. The full snapshot (signatures and docstrings) can't be compared across the
     change of generator: in geocal every line of it changed. Both are written from F0 on.
   * **`script/compare_pytest.py`** (geocal's Phase 6 "Before starting"): compares two junit files test by
     test, with a file of expected differences. The F5 target is per test results, not counts.
6. **Golden archives, as a change detector.** **Done 2026-12-09** (progress log; open: the XML copies of the
   fixtures, below). **Binary, not XML** (the maintainer, 2026-12-09: "rework it as binary", for the size): the
   golden files are `.bin.gz` binary archives (18 MB for 206 files, in LFS), compared byte for byte on Linux
   x86_64; on a difference the test writes both as XML to `$TMPDIR/refractor_golden_archive/` and names the
   first differing line. Nothing has to stay loadable (§0), so this is not a compatibility
   gate. Its job is to make sure an archive never changes *unnoticed*: an unintended change in what is written
   is usually a bug (a member dropped, an order changed, a tracking change), and the round-trip tests alone
   don't see one that is symmetric. When the comparison differs, look at why; if the change is intended or
   harmless, regenerate the golden files in the same commit and say so in its message. `make golden-check`
   equivalent as a ctest: write every entry of the FT3(a) table as XML
   into a temporary directory and compare byte for byte with committed files; load each committed file and
   rewrite it, byte-identical (`golden_archive/rewrite_identical`). Include:
   * every Blitz element type, rank and storage order framework serializes, **column-major included**;
   * the existing `*.bin.gz` configuration fixtures, plus **XML copies of them written now**, while the SWIG
     bindings can still write them (binary archives can't be compared across platforms or inspected);
   * shelves holding Python subclass objects (director serialization), written with the SWIG bindings;
   * one `.json` shelf of a C++ object (the skeleton's decision 13 found framework's test of one).
   * **Run the fixture scripts now** (`test/unit/serialization/serialize_config_fixtures.py` and the two
     others; last changed in 2022 and 2023, and nothing runs them): regenerate the configuration fixtures
     with the SWIG build into a scratch directory and compare with the committed `.bin.gz` files (as XML,
     since binary can differ harmlessly). F5 step 9 uses the same regeneration as its end-to-end proof, which
     means nothing unless it reproduces the fixtures today. If it doesn't, find out why (script rot, a class
     that changed since) and either repair the scripts or commit fresh fixtures, so F5 has a true reference.

   * **Generate the golden files once under the sanitizer build too** and compare: an archive that differs
     there holds uninitialized memory (geocal found two). An entry whose values depend on the BLAS thread
     count (a fitted or solved result) is written with one thread, or skips the fresh-write comparison and
     keeps only the rewrite test.
   * **Machine-dependent entries get a mark from the start** (geocal's `fresh_write_machine_dependent`):
     anything that comes out of a fit or a solver differed between geocal's two machines, and on one
     machine at about 1e-9 after six days of environment updates, with the BLAS thread count fixed. For
     those the committed file is read and rewritten everywhere, and the fresh write is not compared.
     Framework has more such classes than geocal (solver states, RT results). Build the other entries
     from fixed numbers, not from a computation, so their bytes don't depend on the machine. A script
     like geocal's `golden_numeric_diff.py` says whether a difference is numerical noise or structure.
   * **Count the coverage of the corpus by member type**, not only by class: geocal had 158 entries for
     257 exported classes and still lacked an empty `optional<int>`, a set `optional<double>` and one
     array type until it looked (F3 "Before starting").

   No archives from MUSES runs: none need to be kept (§0).
6a. **The fixture check (bug 23; added 2026-12-07, the FT2 sitting). Brought forward: done right after bug 15,
   before FT3.** **Done 2026-12-07** (progress log "bug 15 and the fixture check"): the `LidortRt` creator fixed;
   seven of the eight configuration fixtures and `uv_atmosphere` regenerate and load; the eighth is bug 37.
   Since then the writer has drifted from the committed fixtures (handoff question 52, F1 "Before starting").
   It was brought forward since F1 step 2b, every Phase FD step that changes a serialized layout, FT5's end-to-end test and
   F5 step 9 all depend on regenerating the eight `.bin.gz` fixtures. Found at the sitting: the `LidortRt`
   creator can't build its object (`factory/creator/rt.py:161` passes `lidort_pars.maxmoments_input`, a method,
   where an integer is wanted), and `test/unit/config/example_base_config.py:375` uses `LsiRt`, whose creator
   builds the `LidortRt`, so every example configuration fails in `process_config` in the Debug environment
   (`bin/run_rf_config.py --simulation` on the lambertian example: run, fails there). **Not checked: whether
   `test/unit/serialization/serialize_config_fixtures.py` and the other generator scripts fail the same way.**
   The step: run each generator script into a scratch directory; if they fail, fix the creator (bug 23, with a
   test that builds each example configuration) and whatever else stops them, then compare with the committed
   fixtures as step 6 says (as XML). This is step 6's "Run the fixture scripts now", done first and on its own;
   nothing that regenerates a fixture starts before it passes. A failure that can't be repaired quickly goes to
   the maintainer before FT3, since it changes the order of F1 step 2b and Phase FD.
7. **No build without serialization** (§0). *Done 2026-12-10* (`script/remove_serialization_guards.py`). Delete framework's `FP_HAVE_BOOST_SERIALIZATION` guards (253
   lines in `lib/` name the macro) by script, keeping the guarded code; one commit, golden archives unchanged.
   The shared rules files keep their own guard, since the skeleton and geocal still support the build without
   serialization; framework always defines it.
8. **Record the SWIG-era Python results** (API snapshot, FT3(d) to (h), FT6): the F5 acceptance target. *Done 2026-12-10 but the tag and the kept build, which come before F4* (records in `script/check_all_baseline/swig_era/`, progress log). Two
   more baselines are recorded here, both compared at the end of every later phase:
   * **Timing.** The existing timing tests (`L2_FP_TIMING_CHECK`), plus one forward model with Jacobians from
     a serialized configuration fixture run from C++, the same from Python, and a loop of cheap Python calls
     (property reads, small array arguments) for the binding overhead. Release build, best of several runs.
     `std::shared_ptr`, stack traces in exceptions, the nanobind casters and the checked Fortran views can
     each move these; a slowdown is reported with its cause, not hidden in a phase's diff.
   * **Numbers.** Radiances and Jacobians of each configuration fixture written to a file and compared with
     a tight tolerance (and the reason recorded when the last digits move). The golden archives see what is
     serialized, not what is computed, and `test/full/` has one case (`sample`).
   **From geocal's Phase 6 "Before starting" (2026-11-16):** the record is **per test** (`pytest
   --junitxml` and `-rA`), plus the names-level API snapshot (step 5), taken **while a SWIG build is
   still installed**; geocal's second machine had only counts and nearly lost the chance (framework has
   one machine, §4). Keep the list of tests that test SWIG itself and won't carry over
   (its container library, proxy source, `__module__`, `.this`). Before F4: tag the last SWIG commit
   (`swig-final`, local) and keep a build of it in its own prefix, so the SWIG results can be made again
   after the environment has moved on.
8a. **The three long tests that fail the first time they run** (bugs 10 to 12; added 2026-12-07, triage D7): *Done 2026-12-10* (progress log: the causes found, the fixes go to step 9; bug 124's test needs a ruling).
   `lsi_rt` (`err_est` 2.4e-6 against 1e-7), `connor_cost_function` (about 1e-4 relative) and
   `standard_forward_model/radiance_and_jacobian` (jacobian 0.06 against 1e-5). **Ruled: find the cause before
   regenerating anything.** Build the commit that made each expected file (`54e64712` for bugs 11 and 12, the
   parent of `5cdbfb60` for bug 10), run the case there, and bisect forward (tags `v1.6.0`, `v1.7.0`,
   `v1.10.0`, `v1.11.0` exist; `muses-env`'s conda `refractor-framework` of 2026-09 is one comparator without a
   build). "Compare against 1.12" doesn't work: `maintain_1.12` is at `a4d71eea`, today's code (triage H, D7).
   What is known: bug 10's values are from 2017 (`1e2e4c83`), before the LSI rewrite onto `OpticalProperties`
   (2019-12), so stale values are likely; bugs 11 and 12's were regenerated 2022-01-25 and their tolerances
   loosened 2023-06-22 (`5c2b38ff`), so a code or environment change since is likelier. **No expected value is
   regenerated before its cause is known**; a code cause is a bug-list row fixed in step 9. Each build goes in
   its own build directory and environment (`AGENTS.md`: one heavy job at a time). Bug 24
   (`SolarAbsorptionGfitFile`'s expected values, 1e-3 against 1e-4) is settled the same way.
8b. **Probes of the suspected bugs** (added 2026-12-07; brought forward with step 6a, before FT3, since a
   confirmed one changes what FT tests on that code). **Done 2026-12-07** (progress log "the 'probe first' bugs"):
   all four confirmed (the cache is bug 39), each held by a strict `xfail` until its fix (39 and 31 fixed in step 9;
   27 FD4; 29 FD3). Each a small program in `script/bug_hunt/`, run once;
   a confirmed one gets a bug-list row (or its row is updated) and its fix the owner below:
   * **the stale optical-depth caches first** (the review's §5, confirmed by reading at the sitting's DR15
     check, not reproduced): `AtmosphereStandard::optical_depth_wrt_rt` returns a `total_od_cache` hit
     without `fill_cache`, the only place that notices a change of sensor, and `SpurrRt` asks for the optical
     depth first (`spurr_rt.cc:146,209`); `column_od_cache` has the same flaw and ignores `spec_index`. Two
     sensors with a grid point in common. A bug fix of its own, not part of DR15 (step 9);
   * **bug 27**: a thermal case run and the units of its result read through the forward model (and
     `ChapmanBoaRT`'s);
   * **bug 29**: the temperature changed alone, `RamanSiorisEffect`'s result read (with the pressure attached
     before the temperature, and with the pressure not attached);
   * **bug 31**: a spectrum effect with a state element (`RamanSiorisEffect`, `InstrumentDoppler`) applied to
     a spectrum without a Jacobian, the derivative looked for in the result.
9. **Fix the known bugs**, one commit each, each with a test that failed first. *Done 2026-12-10* (five batches, progress log; rows 4, 5 and 13 missed, in 9a's fix-now list). **Done after step 10**: several
   of the fixes arrive with the rules copy, and the rest are ported onto it. The table below is what was known
   before FT; the bugs FT finds (the bug list, each with its test where it has one) are fixed here too, so this step's
   size is known only after FT. geocal did every row of its table on 2026-11-10 (its log, Phase 0 step 9, has
   each fix as ported to SWIG-era code); read that entry before starting a row. **Every fix updates its row of the bug list (§1 rule 9) in the same commit:** that list is what the
   maintainer chooses the `maintain_1.12` backports from (§0), and geocal had to rebuild its list from
   `git log` afterwards.

   | Bug | Source of the fix | framework notes |
   |---|---|---|
   | Archive write errors lost; possible hang on `.gz` | Skeleton third fix plan T2 (`CheckedSink`, `close()` after the archive is destroyed), plus the write-side open check R3.3 | `/dev/full` confirmed here. Re-implement on framework's copy of `serialize_function.cc`; tests in subprocesses with a timeout |
   | Nested serialization loses `weak_ptr`s | Second fix plan F1.1 (`PtrSerializeScope`, per-thread stack of mark sets) | **Matters here**: framework serializes observer lists as `weak_ptr`s, and refractor-muses pickles Python subclasses holding C++ objects |
   | Observer registered in `load()` is added twice | Skeleton S5: `observer_serialize_support.h` splits `Observable::serialize` and merges | Five such `load()`s in framework. Archive format unchanged; prove with the golden files |
   | Copying an `Observer`, `CacheInvalidatedObserver` or `Observable` copies the self pointer or the list | R1.2: delete copying | Fix `chapman_boa_rt.cc` (`unique_ptr` elements, `auto&`) and make the `cache` members `%immutable` in the `.i` files; then repeat the trial build. Where a class really is copied (geocal's `Camera`, from Python and a test), geocal gave it a protected copy constructor that starts with no observers instead of breaking the API |
   | Blitz serialization: column-major, reversed, strided arrays; loading into a column-major target | R1.1 and R3.2: the rank-generic `blitz_array_serialize_support.{h,cc}.sample`; throw on a nonzero base | framework's copy has diverged (`to_c_order` on save). The skeleton's fix fits as it stands; what has to be added is two element types. Details below the table |
   | `print` overrides that don't override | — | `InstrumentDoppler`, `FluorescenceEffect`, `RamanSiorisEffect`, `Cloud3dEffect`: match the base signature. Look at the other `-Woverloaded-virtual` sites |
   | `"blah"` seed in `Printable` and `Exception`; `Exception` copy leaves the stream at position 0; `what()` can return null | ST.7 | `printable.h` (two places), `fp_exception.h`. F1 step 6 rewrites `Exception` anyway, but this is a bug now |
   | `serialize_shared_ptr.h` has no include guard | F1.2 | Same file |
   | `skip_weak_ptr_handling(true)` uses stale marks; array typemaps crash on bad input | ST.5, ST.3 | Come with the rules copy (step 10) |
   | `boost_rational_serialize_support.h`: the guard's `#define` names another macro | found by the C++23 check | One line |
   | jsonpickle: non-string dict keys don't round trip (geocal saw no `DeprecationWarning` with 4.1.1; the change is for the keys) | `keys=True` | `swig_shelve.py`; check old `.json` shelves still load |

   **The Blitz serialization row** (checked on 2026-11-12 by reading, by three reviewers; not run):
   * *What framework's code does.* `save` goes through `to_c_order`, so the archive is row-major. `load` does
     `A.resize(...)`, which keeps the target's storage order, and then reads the values straight into
     `A.data()`, so a target that is already column-major would be scrambled.
   * *Why that is latent.* The nine serialized classes with column-major members (two in
     `twostream_interface.h`, seven in `first_order_interface.h`) have empty default constructors, so Boost
     loads into an empty row-major array, and each class's `load` then converts
     (`x_.reference(to_fortran(x_))`, 304 lines, matching every member of rank 2 or more). The LIDORT and
     VLIDORT `*_masters` classes serialize through a Fortran file. The `_types` classes and the other
     `ColumnMajorArray` uses are not serialized.
   * *So:* the skeleton's fix (a loaded array is always a new row-major array) fits framework, and is safer
     than the current code. The archive format is the same (same shape names).
   * *What blocks taking the skeleton's file:* framework serializes `blitz::Array<char, N>` and
     `blitz::Array<AutoDerivative<double>, N>`, which the skeleton's type list rejects at compile time. Adding
     a type is one line there; the skeleton's P2 adds a project-owned list for it. A test pins that an
     archive written by today's code loads.
     **Done in the skeleton (P2, 2026-11-23):** `char` is in the shared list, and a project's own element
     types go in an optional `<prefix>_blitz_serialize_types.h` beside the shared file (found with
     `__has_include`; it declares the classes and names the header that defines them), so framework lists
     `AutoDerivative<double>` there and takes the shared file unchanged. A copy of framework's per-rank code
     wrote **byte for byte** the archive the skeleton's code writes (XML and binary, `char` and a class
     element, row- and column-major, ranks 1 and 2), and each loads the other's. `ColumnMajorSample` there is
     the sample of the "convert in `load`" convention, with a test of what a forgotten conversion looks like
     (right through `operator()`, wrong order for Fortran).
   * *While there:* the typedef `blitz_auto_derivative_array_5d` in framework's header is declared with the
     wrong rank; check it and fix or delete it. After taking the file, build once with clang: in geocal a
     qualified-name `save`/`load` that matched no declaration was caught by clang and not by gcc. Check for
     nonzero-base arrays before taking the throw.
   * *Not checked:* whether any code loads an archive into an already constructed column-major object.

   Not here: `None` for a `shared_ptr` argument (F5's audit; add C++ null checks sooner where a crash is
   reported), and the archive-load `chdir` (F5).

   **From the 2026-12-07 review** (bug list rows 16 to 19 and 22; DR27, DR12): the range check of `ArrayAd`'s
   element access goes into the C++ `read` and `write`, not into the `.i` file's Python, so the F5 binding
   has it; `ArrayAd`'s constructor checks its Jacobian's shape and `SpectralRange`'s its uncertainty's, each
   tested with the valid cases that have no Jacobian or no uncertainty (§1 rule 12); Python `copy()` of
   `SpectralRange` and `SpectralDomain` calls the C++ `clone()`; `ForwardModelSpectralGrid`'s five grid
   functions become virtual, tested with a Python subclass seen from a C++ caller. For each, look for the
   siblings first (§1 rule 15): `ArrayAdWithUnit`, `ArrayWithUnit` and the other ranks; the other value
   types' `copy()`; the other director classes whose `.i` file lists a function the header doesn't make
   virtual (a script: every function in a director's `.i` against `virtual` in its header).
   **Changed by the sitting (2026-12-07):** **the index check is in the binding, not in C++** (DR27, last
   column: `read`, `write` and `__getitem__` are `%extend` functions of `array_ad.i`, so the C++ hot path pays
   nothing; the sentence above and bug 16's status were wrong on where they are), so F5 step 5a writes it again
   in the nanobind binding; the constructor checks the Jacobian's shape and still allows an empty one;
   `SpectralRange` checks its uncertainty's size in the setter `data_ad` too. **DR12's test** checks the grid
   functions that call each other (`high_resolution_grid` calls `low_resolution_grid`, `interpolate_spectrum`
   calls `high_resolution_interpolated_grid`); bug 22 is latent, not live (no C++ code receives the Python grid
   today). The `copy()` fix covers the four spectral value types (bugs 18 and 32: `Spectrum` and
   `NamedSpectrum` lose the uncertainty too); their deep copy rule is FD7 (DR26).

   **Where each open bug of the list is fixed** (2026-12-07, after the sitting; the bug list's status column,
   and the tables' last columns where they rule it; §1 rule 8):

   | Bug | Owner |
   |---|---|
   | 4, 24 (`SolarAbsorptionGfitFile`: the path and the Fortran `stop`; its expected values) | This step, the class being kept (triage B9); the expected values settled as step 8a says before any is regenerated; the test in FT4 |
   | 5 (`fluorescence_effect/timing`), 7 (GSL minimizer leak), 8, 9, 13 (test bugs) | This step |
   | 10 to 12 (the long tests) | Step 8a finds the cause; a code cause is fixed here |
   | 15 (the comparison macro) | FT, before FT3 |
   | 16, 17, 19 (`ArrayAd`, `SpectralRange` shapes and indexes; DR27) | This step |
   | 18, 32 (`copy()` that loses data) | This step for the `copy()` of the four spectral types; `copy.copy` and `copy.deepcopy` of `AutoDerivativeDouble` with DR31's pickling at F5 step 5a |
   | 20 (four misspelt mapping creators), 26 (`AtmosphereDictCreator`'s call of `rf.array_ad.np_to_array_ad`) | This step: the creators are kept (DR7), so each is fixed with a test that it builds its object; bug 26's call moves to the `ArrayAd` factory at F5 (DR31) |
   | 21 (wrong `clone()` bodies) | Closes as "code deleted", F1 step 2b |
   | 22 (`ForwardModelSpectralGrid`; DR12) | This step |
   | 23 (the `LidortRt` creator; the fixtures) | Step 6a, before FT3 |
   | 25 (reverse division from Python) | **This step** (DR31's last column: "now"): `__rtruediv__` in the `.i` files that define `__rdiv__` (`unit.i`, `auto_derivative.i`, `double_with_unit.i`, `scalar_with_unit.i`); the Python 2 names `__div__` and `__rdiv__` go in F1 step 2b with the other Python 2 leftovers (DR6) |
   | 27 (unit labels of thermal and Chapman results) | Step 8b probes; then this step or FD4 with Q38's documentation of `reflectance` |
   | 28 (creators that set attributes C++ never sees: `creator/forward_model.py:500`, `creator/cloud.py:92`) | F5 step 5a (DR7) |
   | 29 (`RamanSiorisEffect` refreshes its layer temperatures only on a pressure notification), 30 (`TemperatureLevel`'s missing edge) | Step 8b probes 29; both fixed or looked at in FD3, DR24's second step |
   | 31 (a derivative dropped in two spectrum effects) | Step 8b probes; then this step |
   | 33 (`None` for a pointer crashes) | F5 step 5 (DR32) |
   | 34 (`spectrum_effect_none.py:17` defines `name()`) | This step (DR33): rename to `_v_name`, with a test |
   | 35 (cases that check nothing) | FT ("A test asserts something") |
   | The stale optical-depth caches (not a row yet) | Step 8b probes; a row and its fix here if confirmed |
9a. **Triage what is left** *Table done 2026-12-10* (`claude_notes/bug_triage_2026-12.md`). **The fix-now rows done
    2026-12-10, the maintainer's rulings carried out 2026-12-10 and 11** (progress log "F0 step 9a, the fix-now rows",
    "F0 ends, rulings 4 to 8", "rulings 1 and 7", "bugs 215, 189 (e) and 124"), **except bug 124's tolerance**
    (handoff question 47). The accept, delete and maintainer rows wait for the F0 review (T1 to T28). (added 2026-11-12 from geocal's "Before Phase 2" step). When step 9 ends, a table
    with one row per bug still recorded, and a proposed outcome for the maintainer: fix now; fix with the
    phase that rewrites that code (name it, and keep the `xfail` as the reminder); accept (document the limit
    in the class comment and turn the `xfail` into a test of the documented behavior); or delete the code.
    The rows are the bug list's open rows, including the ones with no test. A fix that changes stored or
    computed results is marked "behavior change" and goes in the release notes; a rough effort goes in each
    row. geocal's table (2026-11-12, `bug_triage_2026-11.md` there) is the model: of 81 rows, about 60 fix
    now, 15 with its nanobind phase (the SWIG wrapper gaps), 5 accept, 2 delete, 4 for the maintainer.
    At the end no strict `xfail` or expected failure is without a phase or a reason next to it. This is also
    when the maintainer is handed the bug list for the backports (§0; FT8 produces its first version). The
    offer is repeated after F1 and after each review pass's fix plan, since the warning flags, clang-tidy and
    the reviews will find more. If backports are wanted, the cheapest time
    is before F1 step 2b's deletions and Phase FD reshape the classes (2026-12-07; this said "before F2" and
    "before F4" when the plan had no design changes), and the last sensible time is before F4 changes every
    signature; each is a re-write in C++14 with its test.
    geocal's experience since (2026-11-13 to 15): its 81 rows were worked off in one day once each had an
    outcome; 105 fixes were backported by hand in a day, 10 and 3 more in two later batches. Each port was
    checked by running its new test against the unfixed installed library first (it must fail), and built
    with the old compiler as well, which found one more bug. The ports found two bugs in the old release
    nobody had reported. Functions added in a port are `static`, not in an anonymous namespace (the old
    doxygen settings put those into SWIG docstrings SWIG couldn't parse). A fix on `develop_2_0` gets its
    line in the bug list's backport column in the same commit.
10. **Copy the rules from the skeleton's last SWIG state** (commit `277b657`, as geocal's step 4a), *Done 2026-12-10* (progress log; bugs 179 to 181), after step 3
    (it needs C++20) and **before step 9**. framework's `swig_rules/` is older than geocal's. Diff file by file; framework-only content
    (the CMake files, `SWIG_TYPE_TABLE=refractor`, `fp_common.i`'s macros) must survive. Regenerating wrappers is
    automatic here (they aren't committed). Step 9 then ports by hand the later fixes that were made to files
    already converted to `std::shared_ptr` and nanobind.

### Phase F1: cleanup and hygiene

**From the 2026-11-24 sync:** the §13.6 rows marked F1 apply to this phase.

**Before starting** (§4; written at F0's phase-end plan review, 2026-12-12). In this order:

1. **The phase-end checks F0 left undone**, each on the tree after the last ruling, as F1's baseline (§4, "How
   each phase runs"): the clang build (`ci_local.sh clang16`; last at F0 step 5) and the ASan build (`ci_local.sh
   asan`, `-j 6`, about four hours; last before the changes of bugs 55, 189 (e), 215 and 217); `minimums`,
   `multiview`, `newest` and `coverage`, none run since before F0 step 9 (coverage and multiview first brought to
   the lock, handoff question 54), so **the F0-end coverage baseline** comes from this run. All are heavy: one at a
   time, when the machine is free (a geocal session was live on frenchpeas on 2026-12-12).
2. **The maintainer's rulings that block step 2b:**
   * ~~question 52~~ (**done 2026-12-18**: the writer leaves the empty effect channels null (bug 37), the eight
     fixtures are regenerated and rewrite byte for byte; progress log "2026-12-18: F1 before starting");
   * ~~T28, the backports to `maintain_1.12`~~ (**done 2026-12-25**, 119 rows, committed there and not pushed; progress
     log "2026-12-25: T28"; the rulings in `backport_t28_2026-12-19.md`);
   * **The review of `maintain_1.12`** (**done 2026-12-25**: `claude_notes/review_1.12_2026_12/`, the results in the
     progress log; the branch's head is `0c39f813`, not pushed) (the maintainer, 2026-12-25), before the branch is pushed or released: no other
     review here covers it. It doesn't block step 2b. (1) Three or four readers on Fable who wrote none of it, one
     area each, compare every 1.12 change since `87ebc1d9` with its 2.0 fix: pieces missed, conflicts resolved by
     hand, C++14 rewrites, results changed without a release note. They read only (no build), and report as review
     pass 1's readers do. (2) A checker, also a fresh session, reproduces each finding. (3) The runs T28 left out: a
     Release build, ASan, and refractor-muses' tests against the branch in an environment of its own (not
     `muses-env`). (4) The maintainer rules on the findings, and the chosen ones are fixed on `maintain_1.12` (and
     here, where 2.0 has them too).
   * ~~the triage's accept and delete rows closed~~ (**done 2026-12-18**, `bug_triage_2026-12.md`);
   * ~~question 39~~ (the TES expected files: **deleted**, the maintainer 2026-12-13; in git before `a2997ed5`) and ~~41~~ (**delete** `GlobalFixture::oss_run_dir()` and the
     test's `ossdir` variable at step 2b, keep CMake's `OSS_DIR` for `FindOSS.cmake`; the maintainer 2026-12-13).
   Already settled, nothing to ask: question 49 (`RadiantDriver`) by FT2's B2, deleted in step 2b; question 50's
   `HdfConstant` part by B9, deleted in step 2b (`AtmosphereLegacy` goes at the end of FD; `PCAEigenSolver` and the
   `Output` templates are still open).
3. ~~**Rulings that block later steps**~~ (all **answered 2026-12-13**, `f0_handoff_2026-12-10.md`, each with its
   ruling there): questions 31 (bug 203), 32 (bug 96's message) and 35 (the `Spurr_*_Base` destructors) for step
   2a's templates; 33, 34 and 36 for steps 3 and 5; 43 and 45 for step 9 (45's Gperftools part was step 2b's).
4. ~~**Tools F1 adds to `env/linux`**~~ (**done 2026-12-18**: in the lock, `pixi-env-debug` updated; the other
   builds' environments take it at their next `update-env`), under `AGENTS.md`'s rule for packages (`pixi list` before and after):
   `fparser` for step 2a (with `jinja2`, in the lock today only as another package's dependency: named in the
   manifest); `mkinit` and `ubelt` (`[pypi-dependencies]`) for step 14.
5. **`check_all.sh`'s format step is a placeholder** (`script/check_all.sh:274`, it fails once a `.clang-format`
   appears): step 4 makes it a real step (`format-check`) in the same commit that adds the file.

1. **Lua stays, compile only** (§0, §15.6). **`vlidort_rt.cc` already compiles with Lua on** (checked 2026-12-12:
   its registration uses a `vlidort_rt_create` function with the default `nstokes`, the maintainer's `d0224607` of
   2026-11-12; the Lua build of F0 step 2 compiled the whole library, progress log "F0 starts"), so what is left
   for F1 is: keep the `REGISTER_LUA` blocks through clang-format (check the
   macro blocks format sensibly, or fence them with `// clang-format off`). `LuaCallback`, `LuaState` and
   `LuabindObject` leave the Python bindings in F5. The vendored Lua and luabind tarballs are
   left in place (§0: `thirdparty/` stays).
2. **Delete dead files.** **Done 2026-12-25** (all of `conda_recipe/`, the instrument and tool recipes in it
   included, the maintainer the same day; the README named none of them). Decided (§0): `environment.yml`, `Dockerfile`, `configure.sh`, `python.sh`,
   `requirements.txt`, `.travis.yml`, `conda_recipe/` (its luabind recipe has moved to the supplement, done
   2026-11-22, F0 step 2; its `lidort`, `twostream` and `first_order` recipes are worth a look when writing the VLIDORT one), and
   the mentions of them in `AGENTS.md` and the README. `thirdparty/` stays whole. Still
   to decide (Q5): `atmosphere_legacy`, `old_constant.h` if unused (answered by FT2's table: it is used in
   29 files and stays, to be merged into one constants header). **Q5 answered 2026-12-07 (§12):**
   `atmosphere_legacy` goes at the end of Phase FD; `old_constant.h` stays (triage C1: accept).
2b. **DONE 2026-12-25** (progress log of that day), all but `create_solar_tables.py` (step 12b) and the HDF5 diff
   driver (step 12a). **Delete the code the FT2 sitting decided to delete** (added 2026-12-07; the triage table's B rows and
   the review's DR1 to DR8, as ruled). First in F1, so nothing deleted is formatted, linted, given
   `override` or converted. One commit per row, each with:
   * **its own check that nothing uses it**, made again on the day: `lib/`, `python/`, `test/`, `bin/`,
     the Lua files under `input/`, the CMake lists, the `.i` files, the refractor-muses *source*, and any
     other instrument repository on the machine. The review's "no caller" is a grep by a reviewer (§1 rule
     14); geocal's review had one "the only caller is the test" that missed two callers;
   * the tests that used it as an oracle given another one first (`atmosphere_legacy`, the reference in four
     comparison tests, is the case in point; it goes at the end of Phase FD, not here);
   * its `.i` file, its Lua registration (§15.6: registrations may simply go), its serialization export key,
     its line in `CMakeLists.txt`, its creator and its documentation;
   * the golden archives compared when a serialized member goes, and the fixtures regenerated with the
     fixture scripts, which is why this is done under SWIG; the fixtures once for the whole step (below), not per
     row (`rh` and `constant`, named here before, are kept: DR5);
   * a line in `RELEASE_NOTES_2.0.md` (what was removed and what to use instead) and, where refractor-muses
     is touched, a row in §9.

   **What was ruled deleted (2026-12-07, the FT2 sitting; each row's ruling is the last column of the
   review's table or the triage table).** Nothing else is deleted in this step; in particular not what was
   ruled kept, deferred or moved to `Heritage` (step 2c), and not `AtmosphereLegacy` (end of Phase FD).
   * *DR1:* the component `clone()` family, `StateMapping::clone` with it (below).
   * *DR4:* **`ForwardModel::spectral_domain_type_preference`, with the fix it needs**: for a band with no
     sample in the window `ForwardModelSpectralGrid::low_resolution_grid` returns an empty domain in the
     default unit (wavenumber) whatever the instrument's is; the empty domain gets the instrument's unit in the
     same commit, with FT4's test (a strict `xfail` until then). The native type is on every `SpectralDomain`
     (`type_preference()`). **The `Dispersion` alias and its files.** **Both `high_res_extension` setters,
     after `IdentityIls` is given a units argument** (it hard-codes 0 nm, which is why
     `tests/refwrapper_lite/simulation.py:396` in refractor-muses calls the `Ils` setter; that line becomes
     the constructor call, §9). **`IlsImpBase::band_name` and `hdf_band_name`** (no way to set them since
     `59b8de34`, 2018); their serialized members go, so `omi_underlying_forward_model.xml` is regenerated
     (2026-12-25: not needed, class version 1 reads the old layout).
     **`rt_driver_compare.{h,cc}` and `rt_driver_scenario.{h,cc}`** (never in the build, would not compile;
     James McDuffie is told; they stay on `maintain_1.12`).
   * *DR5:* **`state_used()`** on `AbsorberVmr` and the same-named functions of `GroundImpBase` and
     `ObservationSvImpBase`; **`reset_timer`** (`timer_info` stays).
   * *DR6:* **`fp_type_index.h`** (the identical copy in `swig_rules/lib/swig_type_mapper_base.h` is the one
     used); **`fstream_compress`** (serialization has its own copies in `swig_rules/lib/serialize_function.cc`);
     **`closest_point.i`** (it binds nothing; `closest_point.h` stays); **the python 2 and Ruby leftovers in
     the `.i` files**, and **all of Ruby** (the whole tree searched, `git grep -i ruby` outside `thirdparty/`):
     the two `#ifdef SWIGRUBY` blocks of `lib/Support/fp_time.i` (lines 12-46 and 217-231),
     `find_program(RUBY_BIN ruby)` in `test/CMakeLists.txt:11`, `export RUBY=@RUBY_BIN@` in
     `test/ctest_wrap.sh.in:6`, and the comments in `printable.h` (lines 14-16, 29, 36), `fp_exception.h:28`,
     `swig_rules/lib/printable.h.sample` and `swig_rules/include/swig_array_inc.i:5`; the two "double free when
     printing in Ruby" comments sit on a workaround in `Printable` and `Exception`, and step 6, which rewrites
     both, says whether the workaround still has a reason. **Moved, not deleted:** `ascii_table_file` out of
     the library into test support, without a `.i` (three xsec tests read their expected data with it).
   * *DR7:* **`executor/testing.py`, `plot.py`, `safe_matplotlib_import.py`, `bin/construct_config_diagram.py`**;
     **`bin/write_optical_properties.py` with `input/template/optical_properties_template.nc` and
     `REFRACTOR_TEMPLATE_PATH`, after a fresh search** that nothing else uses the template (§1 rule 14). The
     creator import that worked only through `configuration_interface.py` gets an explicit line (step 14).
   * *DR8:* **`muses_osp.py`, `config/muses_simulation.py`, `factory/creator/muses.py`,
     `factory/creator/gmao.py`, `input/gmao.py`** (about 1,400 lines, no user and no test here; F7's GMAO item
     is done here), with the 9 MUSES and GMAO creators. refractor-muses removes `omi/config` and its two tests
     with them (§9).
   * *Triage:* **`radiant_driver.{cc,h}` and `radiant2.8_direct.F90`** (B2: nothing constructs a
     `RadiantDriver`); **`pca_fortran/Thermal_Eofpc_CreateBin.f90` and `CrossOver_Eofpc_CreateBin.f90`** (B4:
     never compiled; they stay on `maintain_1.12` if thermal PCA is ever wanted); **`Perturbation`,
     `CompositePerturbation`, `PerturbationBuilder` and their test** (B6; `FdForwardModel` stays);
     **`hdf_constant`** (B9: a stub; the `Constant` interface stays); **`first_order_debug.f90`** (B10:
     unreachable since 2021); **`python/refractor/framework/test/test_support.py`** (C11: its one user was
     refractor-muses' test of `omi/config`); **`support/utils/l2_fp.py`, `l2_fp_fm_errors.py`,
     `offline_ils.py`, `compare_hdf`, `timing_summary`** (E); **`support/utils/h5diff_git_wrap`**, replaced by
     step 12a's driver; **`support/utils/create_solar_tables.py`**, replaced by step 12b's program (deleted
     when the replacement is in).
   * *Not here:* `Observer<NamedSpectrum>` and `Observable<NamedSpectrum>` (the form by reference) are deleted
     with the trampoline rule at F5 (DR10); `np_to_array_ad` is folded into the `ArrayAd` factory at F5
     (DR31); `AtmosphereLegacy` with its Lua registration and the `Aerosol::pf_mom` overload at the end of FD;
     `version_util.py` stays (it runs at configure time: triage D6).
   **The serialized fixtures are regenerated once for all the layout changes of this step** (`band_name`'s
   members, and any other the day's checks find; the `clone()` removal changes no archive *only because
   `StateMapping` and `GenericState`, whose one pure virtual it was, got a pure virtual destructor: Boost writes a
   pointer to an abstract class differently, and with them concrete no archive could be read*), with the fixture
   scripts that F0 step 6a proved, in one commit after the deletions, its message listing each layout change.
   `jpl_master` is taken before the step (§1).
   **The `clone()` family (DR1; decided 2026-12-07, §0) is the largest of these** (40 headers, about 60 `.cc`, 40 `.i`
   lines, 7 test files): add `deep_copy()` through serialization first, in the serialize support header and
   in Python (`copy.deepcopy` already does this), move the test fixtures onto it, and check with FT3's
   round-trip table that every class it is used on serializes completely; then delete the virtuals. Bug 21
   closes as "code deleted". A deletion that turns out to have a user is not forced through: the row goes
   back to the maintainer.
   **Looked at again on 2026-12-07 at the maintainer's question** (the review's §3.2a; counts by the lead):
   40 pure virtual declarations, 123 implementations (52 in `.cc` files, 71 inline), 106 lines in 101 `.i`
   files. Its consumer was OCO's `RegisterOutput` classes (a copy frozen at the a priori state for the output
   file), which left framework on 2019-05-20 (`31c2c55b`, `f0636cae`); Lua never called it and no
   registration exports it. Today: 44 calls in `lib/`, all inside other `clone()` bodies; 47 in seven C++
   test files; one in a Python test; none in refractor-muses, which writes nine `def clone` for the pure
   virtual's sake. **The trap in replacing it:** `SubStateVectorObserver` serializes `pstart`, and
   `notify_add` throws when it isn't -1, so a serialization copy of an attached object can't be attached to
   a second state vector the way the tests attach a clone today. The tests copy the object together with
   its state vector, or the helper releases the copy; and `AtmosphereFixture` needs no copy at all, since
   the configuration fixture reads its archive afresh for each test case. `StateMapping::clone` goes with
   the rest (only component clones call it); the value types' `clone()` stays. Nothing in F0 is needed for
   this and no archive changes, so it could also be done earlier as a step of its own; that was offered on
   2026-12-07 and not asked for, so it is done here. **In order:** (1) `jpl_master` taken; (2) the copy
   helper, with a test that a copy keeps one shared `Pressure` and that a copy made with its state vector
   follows the copied vector and not the original; (3) the seven test files and `AtmosphereFixture` moved
   off `clone()`, with the suite's results unchanged case by case (`compare_pytest.py`'s C++ twin, the
   per case junit); (4) the Python side (`ground_ross_li_test.py:63`, the three `def clone` in framework's
   Python); (5) the virtuals, their implementations and their `.i` lines deleted. The compiler doesn't help here:
   this step is before `override` is added (step 5), so a `clone()` left in a derived class still compiles
   as a function of its own; the check is that a search for `clone() const` in `lib/` finds only the three
   value types, and the same search is repeated after every later merge of `jpl_master`; (6) the comments that promise a "frozen" object (`pressure.h` and the
   others copied from it); (7) the release note and §9's row.
   **Also (the old JPL issues, ruled 2026-12-08):** delete `hdf_band_name` everywhere, not only `IlsImpBase`'s
   pair: `IlsFunction::hdf_band_name` (`ils_function.h:59`, its `.i`, Lua), and the copies in `IlsTable`,
   `IlsGaussian`, `IlsFastApply`, with the creators, `config_common.lua` and the test configurations that pass it
   (the fixtures are regenerated here anyway); search refractor-muses' source on the day. Closes JPL #11. Removing
   the `Dispersion` alias closes #10 (no rename of `dispersion()`).
   **Added 2026-12-18 (ruled, handoff question 65): `lib/fmodel_create.py`**, a script of 2020-07 (`0d29602b`)
   that builds a forward model by hand beside the Lua one, with `/home/smyth/Local/framework/` written in. Nothing
   names it and it isn't installed (checked 2026-12-18; again on the day). With it go its two lines of the ruff
   baseline and its name in §16.6's row for `l2_aerosol_combined.h5`.
2c. **DONE 2026-12-26** (progress log of that day). **The `Heritage` directories** (§0, 2026-12-07; after step 2b, before step 3 formats anything). `lib/Heritage/`
   with its `CMakeLists.txt` (sources and tests listed as in the other directories) and a `README` with one
   line per item: what it is, why it is kept. Python: `python/refractor/framework/heritage/`. **Before the
   move, size it**: five active headers include a Connor header today (`error_analysis.h`,
   `output_hdf_iteration.h`, `log_timing.h`, `l2_fp_configuration.h`, `configuration_fixture.h`), and the rule
   is that active code never includes a heritage header, so what serves only the Connor solver moves with
   it (`ErrorAnalysis`'s first constructor is the known case) and the rest is cut loose; the list goes to
   the maintainer if it is more than the Connor classes and their logs. Members decided at the FT2 sitting
   (the complete list, 2026-12-07):
   * C++: **the Connor chain** (DR3, triage D2: `ConnorSolver`, `ConnorSolverState`, `CostFunction`,
     `ConnorCostFunction`, `ConnorIterationLog`, with `ConnorConvergence` if nothing active uses it,
     `ErrorAnalysis`'s first constructor if it serves only the solver), maintained and tested (FT4: triage
     A10); its Python creator (`LegacyConnorSolver`, which the triage table's section H says cannot work)
     follows DR7's rule, fixed and tested, **and moves to the `heritage` subpackage with the classes**
     (maintainer, 2026-12-07); **`MerraAerosol` with its test** (D4: kept, "the key thing"; nothing but Lua
     builds one; moved here by the maintainer the same day); **the four initial guess classes (`InitialGuess`,
     `InitialGuessBuilder`, `CompositeInitialGuess`, `InitialGuessValue`) and `L2FpConfiguration`**, whose only
     implementation is the Lua one (maintainer, the same day: they move if nothing else uses them). What else
     used them was the test fixtures, so **the fixtures stop using them first**: the generator
     (`serialize_config_fixtures.py:93`) stores the initial guess, the a priori and the covariance as plain
     arrays, `ConfigurationFixture` and its relatives hold three arrays in place of an `InitialGuess`, the
     ten or so test files that read `config_initial_guess->initial_guess()` read the array, and the
     `.bin.gz` fixtures are regenerated with step 2b's (so tests of active classes don't depend on heritage
     code);
     **`Level1bInfo` with `ExampleLevel1bInfo` and their tests** (DR4: written 2019 by Sebastian Val, no second implementer;
     kept in case he returns to it).
   * Python (DR7): **`executor/strategy_executor.py`, `configuration_interface.py`, `output/` and the program
     `run_rf_config.py`** (an entry point, step 12c), with one end-to-end test that runs a retrieval on an
     example configuration (FT5; it needs bug 23 fixed first); nothing of it is imported at package import
     (step 14). `executor/config.py` is live (the fixture generators use it) and stays where it is.
   Not members: the GSL solvers and the solver framework (testing, and the structure for later solvers; DR2,
   DR19), `ConnorSolverMAP` and the rest of B7 and B8 unless they serve only the Connor chain (the sizing
   above), `Level1bCache`, `Level1bScaleRadiance`, the C++
   OSS classes (made testable, F0 step 2a), `LRadRtFixedStokesCoefficient`, the noise model classes, `lib/Lua`.
   The include check joins `check_all.sh` (F0 step 5). Under SWIG the Python names don't move
   (`rf.ConnorSolver`); `rf.heritage` comes with the nanobind bindings (F5 step 5a), listed in §6.9.
2a. **DONE 2026-12-26** (progress log of that day). **The RT interface generator comes into the repository** (§0, §6.6; before step 3, which is the first
   scripted change to its output). In this order, each its own commit:
   * **Subtree merge** of the generator into `script/rt_interface_generation/`, history kept (§0):
     `git subtree add --prefix=script/rt_interface_generation ../rt_interface_generation master`, without
     `--squash`. **The source is the clone on this machine** (maintainer, 2026-11-19): it was checked that
     day and is complete (not shallow, 48 commits back to the first import of 2018-02-21, `git fsck`
     clean, nothing uncommitted, `master` and `rifle` both at `5223b2d`), and `5223b2d` is what the trials
     of §6.6 used. The JPL GitHub repository is not needed, and holds nothing
     newer: the maintainer confirmed on 2026-11-19 that its head is the same commit
     (`5223b2debadc866496cb70e8f986f6a387e0454a`). Then drop the first order 1.4 script: framework
     uses the 1.5 sources. **The old repository is not retired by this** (maintainer, 2026-12-07, Q25): it
     is kept and maintained until the 2.0 changes are merged to `master`, since `master` has no generator
     of its own. So its head is compared with `5223b2d` at each merge of `jpl_master` that changes a
     generated interface file, and a commit made there since is brought in with `git subtree pull` on the
     same prefix (after the `fparser.two` port that is a merge by hand). Its last commit, pointing to
     framework, comes after this plan (end of §5).
   * **A baseline on the old parser's interface first.** The three repairs tried on 2026-11-19 (§6.6):
     imports from `fparser.one` and `fparser.common.base_classes` of the maintained `fparser`, and one call
     (`get_bit_size()` → `8 * get_byte_size()`); the masters templates from before the December 2022
     rename put back as `interface_masters_flat.{h,i}` for 2stream and first order; 2stream's two modules
     listed in framework's order. `fparser` and `jinja2` go into the environment (§8); `six` and
     `numpy.distutils` are not needed any more. This is a few lines and gives output to compare against.
   * **Then the port to `fparser.two`** (§6.6 says what the two parsers are and what was tried). The
     generator stops using the parser's objects directly. A new module, `fortran_model.py`, walks the
     `fparser.two` parse tree and builds the generator's own small model: modules, derived types with
     their components in declaration order, routines with their arguments, and per variable the name,
     type, kind, character length, dimensions, intent, initial value, and whether it is public or a
     parameter. The wrappers (`variable_wrappers.py`, `class_wrappers.py`, `spurr_ms_parse.py`) read
     that model. What the old parser's analysis did and the model must now do: look up a `type(X)` in the
     other parsed files, map kind names (`fpk`) to sizes, keep declaration order. The `@...@` placeholders
     of the two `*_pars.f90.in` files are filled before parsing (the new parser is strict and stops on
     them). **Acceptance: every output file byte for byte the same as the baseline of the bullet above.**
     Then the `fparser.one` imports are gone, and a test asserts nothing imports `fparser.one`.
   * The generator is Python in this repository from now on: it gets the `ruff` rules and type hints with
     the rest of the Python in F7, and its regular expressions are made raw strings now (Python 3.13 warns
     about invalid escape sequences in `variable_wrappers.py`).
   * **Carry the hand edits back** into templates or script options, file by file, until the output is
     identical to framework's files: the six LIDORT and Spurr files of §6.6's table, and the 2stream and
     first order differences listed there. Where a hand edit was right for one solver only by accident
     (VLIDORT's `.i` files did not get LIDORT's SWIG cleanups, §6.6), the template takes the cleanup and
     the regenerated VLIDORT files change: record it. **Also carried back (2026-12-19, bug 219):** the
     `check_fortran_record_image` call in each `load()` of `lidort_interface_masters_serialization.cc` and
     `vlidort_interface_masters_serialization.cc` (template `interface_masters_serialization.cc`), with its
     include; `fortran_record_image.h` and `vlidort_interface_masters_test.cc` are hand-written, not output.
   * The serialization and test files that are not generator output
     (`twostream_interface_serialization.cc`, `first_order_interface_serialization.cc`,
     `lidort_interface_masters_test.cc`, `twostream_interface_test.cc`) stay hand-written; the first order
     script stops writing its wrong serialization file.
   * `script/check_rt_interface.sh`: regenerate into a scratch directory and compare with the tree; added
     to `check_all.sh`. Break a template on purpose once to see it fail (§1 rule 4). A `rt_interface`
     build target writes into the source tree. **The generated files stay committed and the generator is
     not part of the normal build**, so a build needs neither `fparser` nor the generator.
   * The header of each generated file says which script and template wrote it, in place of "This file was
     auto-generated"; the `MANUAL CHANGE` marks go, since nothing is manual any more.

   **The rule from here on: a generated file is never edited, by hand or by a script alone.** A change is
   made in the templates and the files are regenerated. Where a tool rewrites files in bulk (clang-format
   in step 4, clang-tidy fixes in step 5, the pointer script in F4), it is run on the output to see what it
   wants, the templates are changed to write that, and `check_rt_interface.sh` shows the two agree.
3. **DONE 2026-12-26** (progress log of that day; `-Wconversion` adopted too, so nothing is left for the end of F2). **Warnings.** Project-owned flags on the library target, not conda's: first what the debug build has today
   (`-Wall -Wextra`), then the skeleton's set one flag at a time, each only once framework is clean for it:
   `-Wpedantic -Wshadow -Wold-style-cast -Wsuggest-override -Wnon-virtual-dtor -Wconversion -Wsign-conversion`,
   then `-Wduplicated-cond -Wduplicated-branches -Wlogical-op -Wcast-qual -Wformat=2 -Wdeprecated-copy-dtor`.
   Third-party headers as `SYSTEM`. `-Wold-style-cast` (305 sites) and `-Wconversion` will be the expensive
   ones. The generated RT interfaces: fix their 2,690 `-Wignored-qualifiers` in the templates (step 2a;
   `const int f()` → `int f()` is a change to a few accessor signatures in `variable_wrappers.py`).
   **What geocal found (2026-11-10 to 12; its log, Phase 1 item 3):**
   * It is clean with `-Werror` for every flag above except `-Wconversion`. `-Wold-style-cast` was
     done after all (716 sites: clang-tidy's `google-readability-casting` fixes for 580, a script for the
     ones inside `BOOST_CHECK` macros and uninstantiated templates). `-Wsign-conversion` was adopted on
     2026-11-12 (1,317 warnings, about 1,190 of them a container indexed with an `int` counter; no bugs
     found): gcc's SARIF output (`-fdiagnostics-format=sarif-stderr`) gives each warning's source range, 160
     loop counters became `std::size_t` and 744 ranges got a `static_cast`. Its log entry lists where the
     ranges were wrong (direct initializations, macro expansions, some binary expressions) and that the
     SARIF run drops errors, so a plain `-fsyntax-only` pass follows each round; clang-tidy's
     `bugprone-misplaced-widening-cast` then wanted `static_cast<std::size_t>(i) + 1` in place of
     `static_cast<std::size_t>(i + 1)` in 31 places. `-Wconversion` (about 180)
     was reviewed, its bugs fixed, and the benign rest deferred to its Phase 2. Left out with reasons:
     `-Wnull-dereference`, `-Wextra-semi`. **Here, a flag that is deferred gets an owner when it is
     deferred:** `-Wconversion` and `bugprone-narrowing-conversions` are decided at the end of F2, adopt or
     leave out with the reason written in the CMake file and `.clang-tidy`.
   * **The flags found real bugs**, so they are not only tidying: `-Wshadow` a wrong coordinate in an
     interpolation with derivatives, `-Wextra` a copy that left a base part default constructed,
     `-Wimplicit-fallthrough` a wrong branch, `-Wconversion` an offset passed as a coordinate. Give each a
     test and a line in the bug list.
   * Measure all flags at once first (`-fsyntax-only` over `compile_commands.json`) to order them, but only a
     real build proves a flag clean (`-Wnull-dereference` doesn't run under `-fsyntax-only`).
   * Unused parameters: geocal marked them `[[maybe_unused]]` (452, by script; SWIG 4.4 ignores the
     attribute and keeps the names). framework already has an `UNUSED()` macro (531 uses in 303 files) and
     the debug build's `-Wextra`. Keep the macro, or convert it to the attribute by script; if converting,
     check SWIG 4.5 parses it. The macro renames the parameter to `UNUSED_<name>` and 67 of its uses are in
     headers, so converting changes those parameter names (and, after F5, keyword names).
     **Checked 2026-12-12 (§13.11):** 561 uses in 321 files, 72 lines in 43 headers (`git grep`, the macro's own
     definition left out); SWIG 4.5.1 parses `[[maybe_unused]]` on a parameter and keeps its name as the
     keyword (a scratch interface, nothing of framework's built); and **the keyword names don't depend on it**:
     the converter strips `UNUSED(x)` to `x` (`i_to_nanobind.py:454-455`, `:1255`), so the keyword is `x`
     either way. A parameter literally named `UNUSED_x` would become `unused_x`. **Question 56 answered 2026-12-13: convert by
     script** (the macros deleted).
     **Keywords under the rule of 2026-12-12 (DR29 (b)):** they are derived from the C++ parameter names by
     the shared `keyword_names.py` (lower snake case; a Python keyword gets a trailing `_`; a table entry,
     `--keyword-table`, only for an exception), so a rename for `-Wshadow` is safe for case but not for words:
     the word chosen is the keyword. From F5 on `check_keyword_names.py --min-names` runs in `check_all.sh`.
   * Renaming a constructor parameter for `-Wshadow` is safe under SWIG (no keyword arguments) but becomes a
     Python keyword name under nanobind (§6.9): choose names meant to last.
   **From geocal since the sync (§13.5):** `-Wconversion` by script found one real bug in 149 warnings (a
   `double` cached in an `int`); warnings measured before a hand edit have stale columns, so measure again
   after any hand edit. What clang reported that gcc didn't: a defaulted or empty destructor on derived
   exception classes deprecates their implicit copy (`-Wdeprecated-copy-with-dtor`; step 6), locals
   shadowing a static member, sign conversions through `size_type`. gcc 16 gives a false `-Warray-bounds`
   through a temporary `shared_ptr` with a null deleter in `our_shared_ptr::reset`
   (`swig_rules/lib/serialize_shared_ptr.h`; geocal's fix `db5d12ff`, now in the skeleton as `cc41fb7`).
   geocal's `auto_derivative.h` redefined `BZ_HAVE_IEEE_MATH`; framework's doesn't (checked 2026-11-16).
4. **DONE 2026-12-26** (progress log). **clang-format**, as its own commits: the shared `.clang-format` copied from `../cxx-python-skeleton` with its options unchanged (§0), a `.clang-format-ignore` (`thirdparty/**`, `bindings/**`, `lib/Support/boost/**` until step 6 deletes it, upstream copies in the rules library), `format` and
   `format-check` targets that take their file list from `lib/`, `bindings/python/` hand-written sources and `test/` only, so `thirdparty/` is left out twice: by the list and by the ignore file. The generated RT interface files are formatted like the rest; the generator runs clang-format on what it writes as its last step, so regenerated files are already formatted (step 2a). Check with `git diff --stat -- thirdparty` that the format commit touches nothing there. 411 files have tabs today, so this touches nearly everything: do it when no other
   branch is open.
5. **Mechanical idiom fixes with clang-tidy**, one directory per commit, measured scope from the evaluation.
   *Done 2026-12-26* (progress log).

   **The file.** `.clang-tidy` starts from the skeleton's check list with geocal's settings where geocal's
   reason holds here (§0, tenth round). The skeleton's P1 has brought the two files together (2026-11-23):
   its `.clang-tidy` now has geocal's general settings, and its header says why each remaining difference
   is geocal's own (three `bugprone-*` checks and two options that name geocal's classes), so **start from
   the skeleton's file**. A check is switched on once the code is clean for it; no check is added that neither project
   has without asking. Only `HeaderFilterRegex` and `ExcludeHeaderFilterRegex` are framework's own (`lib/`
   in; `thirdparty/`, `bindings/` and `lib/Support/boost/` out), and `script/run_clang_tidy.sh` never passes
   a `thirdparty/` file.

   **geocal's differences from the skeleton** (from its work of 2026-11-11):
   * `cppcoreguidelines-prefer-member-initializer` off: its fixes moved assignments ahead of the constructor
     code they depend on and out of `#ifdef` blocks, with no compiler warning.
   * `performance-enum-size` off: a `uint8_t` enum prints as a character.
   * `cppcoreguidelines-special-member-functions` with `AllowSoleDefaultDtor` and
     `AllowMissingMoveFunctions` (the Blitz copy rule, next).
   * `bugprone-integer-division`, `bugprone-empty-catch` and `bugprone-throwing-static-initialization` off
     there because its findings were all intended. Judge them on framework's own findings: the last one led
     geocal to a real race (file-level `static boost::format` objects written by two threads; framework has
     no `boost::format`).

   **The Blitz copy rule.** A Blitz array shares its data when copy-constructed and copies elements when
   assigned. So a class with a Blitz member and memberwise copies, implicit or defaulted, with or without
   moves, has no copy semantics that `std::swap`, `std::sort` or a `vector`'s `erase` can rely on. Probes
   with gcc 16.2 on 2026-11-12: `std::swap` of two such structs leaves both with the same values, and
   sorting a vector of three gives three copies of one.
   * **`ArrayAd` behaves the same way** (its copy constructor is `val(V.val), jac(V.jac)`): swapping two
     `ArrayAd<double, 1>` fails the same way. Treat it as a Blitz member.
   * **`AutoDerivative` is the one class with a deep copy** (`grad(D.grad.copy())`) and swaps correctly. It
     never gets defaulted moves.
   * framework doesn't swap, sort or erase such values today (grep of the non-test code: the sorts are on
     `double`, `shared_ptr` vectors and one plain struct; the 55 `std::vector`s of array-holding values only
     grow; `ArrayAdCache`'s `std::map` is node-based).
   * The rule of zero in step 10 makes more classes of this kind. That is acceptable only while nothing
     reorders them by value, and nothing enforces that: add a test that pins the behavior for a struct, for
     `ArrayAd` and for `AutoDerivative`, and give Review 1 the item "grep for `sort`, `swap`, `erase`,
     `remove_if` on types that hold an array".

   **How geocal ran it.** clang-tidy over the whole compile database with `--export-fixes`, then
   `clang-apply-replacements` once (it merges the header fixes every translation unit reports), then format.
   Watch for: header fixes doubled when a header is reached under two path spellings (`x{} {}`); fixes that
   don't reach inside `BOOST_CHECK(...)` (a script working from the finding positions did those); every fix
   that touches a macro; a fix that turns a deliberate copy in a test into a reference. The checks found
   bugs too (a function hidden instead of overridden, destructors that could throw, 25 resource-owning
   classes with implicit copies, 289 members some constructor left uninitialized): each fix that changes
   behavior goes in the release notes and the bug list.

   **Order.**
   * First `modernize-use-override` (about 2,000 sites): it is what turns the `print` overrides that don't
     override (evaluation §4.2) into compile errors.
   * Then `use-equals-default` (243 empty destructors), `use-nullptr` (27), `use-using` (214),
     `use-noexcept`, `loop-convert` and a script for `BOOST_FOREACH` (104), `deprecated-headers`.
   * Then the skeleton's added checks one at a time:
     * `readability-container-contains`, `modernize-use-ranges`, `modernize-concat-nested-namespaces`,
       `modernize-use-designated-initializers` and the `readability-redundant-*` pair, which geocal did by
       clang-tidy's fixes;
     * `google-explicit-constructor`, keeping implicit (with a NOLINT) the conversions the math relies on,
       as geocal did: a value to `AutoDerivative` or `ArrayAd`, a `blitz::Array` to the GSL matrix and vector
       wrappers in `fp_gsl_matrix.h`;
     * `cppcoreguidelines-pro-type-member-init` (13 uninitialized members in the skeleton where a review saw
       4; 442 in geocal), `use-default-member-init`;
     * `bugprone-*`, starting with its small checks, the ones most likely to be bugs; `performance-*`;
     * `misc-use-anonymous-namespace`, then `EXTRACT_ANON_NSPACES = NO` in the doxygen configuration, or
       doxy2swig writes docstrings SWIG can't parse;
     * `special-member-functions`.
   * **Not in F1:** `modernize-make-shared` (336 `new` sites in the library). The check only sees
     `std::shared_ptr`, so it reports nothing while the code uses `boost::shared_ptr`; it moves to F4
     step 1a.
   * **Not yet:** the checks that change signatures SWIG sees (`modernize-pass-by-value`,
     `performance-unnecessary-value-param`, `modernize-avoid-c-arrays`) wait for F5. They also change what
     the Lua registrations name (`luabind::constructor<...>` lists the parameter types), which the Lua
     compile check then reports; a registration may be left behind with a note (§15.6).
   * **Never:** blanket `auto` on Blitz expressions (it holds an expression template that can dangle).
   * C++ inside `.i` files isn't seen by clang-tidy; check it by hand.
   **From geocal since the sync (§13.5):** apply all exported fixes in **one** `clang-apply-replacements`
   run, or export again after each check: applying one check at a time from one export garbled two files
   (the later offsets were for the file before the first fixes and the reformat). Leave
   `readability-make-member-function-const` off (it asks for `const` on a setter that changes state through
   a pointer member, and on a function that writes a file); take its right findings by hand.
   **`BOOST_FOREACH` → range-for** (111 uses in 34 files): the one case that changes behavior is a
   reference into a temporary in a chained call (`f().g()`); list the range expressions and look at them
   before converting. `performance-for-range-copy` and `-Wrange-loop-construct` then find loop variables
   that are copied (`chapman_boa_rt.cc`'s `BOOST_FOREACH(auto i, cache)` is one, §3.2).
6. *Done 2026-12-26* (progress log). **`Exception` and `Printable`**, copied from the skeleton's `skeleton_exception.{h,cc}` and `printable.h`:
   `std::stacktrace` with the Boost.Stacktrace fallback (a CMake check as in the skeleton's `CMakeLists.txt`,
   `-lstdc++exp` with `-Wl,--exclude-libs,libstdc++exp.a` on the library's own link line, since geocal and
   framework may share one Python); message, location and trace in shared copy-on-write data so copies can't
   throw; a format-string constructor with `std::source_location`; `operator<<` kept, and it keeps stream state
   between calls (framework uses `e << std::setprecision(8) << ...`), as a free function calling a member
   `append` (`exception_operator_vptr_note.md`); `range_check` and friends as function
   templates with a defaulted `std::source_location`; `gsl_check` likewise; a `TypeError` class; a generic
   `std::formatter` for `Printable`; `Printable<T>`'s constructor private with `T` a friend (catches a wrong CRTP
   argument, which geocal had). Delete `lib/Support/boost/backtrace.*`. Measure the memory cost of the first
   trace in a debug build once. geocal's port (2026-11-11, `geocal_exception.{h,cc}` and
   `config/m4/ac_geocal_stacktrace.m4`) is a second reference: it kept its derived exception classes, a
   non-`explicit` string constructor, and made `gsl_check` a function with a `source_location`. Keep the
   doxygen `\cond` around the template constructor or doxy2swig breaks the Python docstring. Check
   `nm -D --defined-only librefractor.so | grep -c __glibcxx_backtrace` is 0. The 192 `Exception e; e << ...; throw e;` sites are converted only when touched.
   **From geocal since the sync (§13.5):** `fp_exception.h` has `virtual ~Exception() throw() {}`; in the
   rewrite the derived exception classes get no destructor (clang's `-Wdeprecated-copy-with-dtor`). Tests
   compare an exception with itself, or `what()` without the trace: a test that compared two exceptions
   made on different lines failed only in the debug build, where the trace has line numbers.
   `std::stacktrace` cost geocal 59 MB and 200 ms for the first trace in a debug build (25 MB and 130 ms
   optimized), nothing after; expect more here, the library is larger. Nothing to change for it.
   **If Q40 is answered yes (DR30, 2026-12-07):** the rewrite adds the few derived classes here (a bad
   argument, an index out of range, an I/O failure), `what()` without the trace and the trace as its own
   accessor, so that throw sites touched later can say which they are; the mapping to Python's `ValueError`,
   `IndexError` and `OSError` is F5 step 5a. Today there is one type for 449 throw sites, and every Python
   message ends in frame addresses. **Q40 was answered yes, as a joint decision with geocal (2026-12-07):** the
   subclasses (index, value, file) are added here; throw sites are changed as they are touched, not in one sweep
   of the 463 `throw` statements (the sitting's count). **From the sync of 2026-12-12 (§13.11):** each
subclass gets a constructor from `std::string` (the rules library's default `Raise` throws `T(message)` only
when `T` has one), and the names follow geocal's (F5 step 5a). **Also here (DR6):** the "double free when printing in
   Ruby" workaround in `Printable` and `Exception`: the rewrite says whether it still has a reason.
7. *Done 2026-12-26* (progress log). **Configuration header.** `fp_config.h` and `refractor_config.h` become one small installed header with only
   project macros, carrying `CXX_PYTHON_RULES_NAMESPACE` (today `-DSWIG_MAPPER_NAMESPACE=FullPhysics` on two
   targets only, so an installed header used without it is wrong) and the serialization macro.
   **The rules library's nanobind header also needs `CXX_PYTHON_RULES_NB_PACKAGE`** (`#error` without it,
   `cxx_python_rules_nb.h:47-49`); geocal passes it as a compile flag of the extension module (`nanobind.am`), not
   in its config header: the same here (it names the Python package, so it belongs to the module, not to the
   installed C++ header). §13.11. Two things
   geocal met: `swig_rules/create_python_init.py` writes `#include "<module>_config.h"` into the generated
   `swig_wrap.cc` for its `HAVE_*` tests (framework's copy does the same, line 32), so when the `HAVE_*`
   macros move to a private build header that include must follow, or the conditional modules silently drop
   out of the Python package while the C++ tests still pass; and release builds define
   `BOOST_DISABLE_ASSERTS` empty on the command line.
8. *Done 2026-12-26* (progress log). **Serialization macro layer** (skeleton E2, E3; needs F0 step 6): `FP_SERIALIZABLE()`, `_SPLIT()`,
   `_WITH_SPLIT()`, `FP_BASE_OBJECT_NVP`, `FP_SPLIT_SAVE_LOAD`, applied to the whole tree with
   `script/serialize_macros.py --prefix FP` (the skeleton's estimate: about 640 lines in 260 files;
   `FP_OBSERVER_SERIALIZE` needs the same hand edit as the skeleton's observer macro). In geocal the script
   changed 292 files (442 places) and left a few shapes for hand edits. **Dry run over framework
   (2026-11-12, `--dry-run --prefix FP lib`, nothing written): 634 changes in 455 files.** It leaves 163
   lines in 14 files: 152 in the support files that may name Boost, 10 direct `void_cast_register` lines in
   7 files (the class templates: `array_ad.cc`, `array_ad_with_unit.cc`, `array_with_unit.cc`,
   `auto_derivative.cc`, `auto_derivative_with_unit.cc`, `linear_interpolate.cc`,
   `scattering_moment_interpolator.cc`) and one `friend` line (`state_mapping_basis_matrix.h:56`).
   framework's existing `FP_BASE`, `FP_GENERIC_BASE`, `FP_IMPLEMENT` and observer macros are the layer the
   skeleton already has, so they stay. **Decided in the skeleton (P3, its decision 24, 2026-11-23):** the 10
   lines become calls of a function template, `register_serialized_base<Derived, Base>()` in the serialize
   support header (a macro argument can't hold the comma of `ArrayAd<T, D>`), and the script converts them;
   no allow-list entries. The script now also handles the `friend` line anywhere next to the declarations
   and `base_object<X>(*this)`, and has 16 tests. Its dry run over `150ba1ab6`: **644 changes in 462
   files**; left are the 152 lines of the support files and one line for a person
   (`state_mapping_basis_matrix.h:56`, a constructor between the `friend` line and `serialize`). Golden archives byte for
   byte before and after (a macro rewrite should change nothing, so here a difference is a bug). Then `script/check_engine_names.py` with framework's allow-list.
9. *Done 2026-12-26* (progress log). **CMake to targets.** `target_include_directories`, `target_compile_definitions`, `target_link_libraries`
   with imported targets instead of directory-scope settings and `PARENT_SCOPE` lists; `FILE_SET HEADERS` for the
   install; drop `FindNumPy.cmake` and `FindEigen.cmake`; keep the installed CMake package for downstream but
   export real targets (`refractor::refractor`). ~~Put the nine NLLS test problems in the test target if nothing
   in Python needs them.~~ Not taken (2026-12-07, triage C4 with D2 and DR2): the test problems and
   `MaxLikelihood` stay in the library with the rest of the solver framework. This prepares F5, where `nanobind_add_module` wants a clean library target.
9a. *Done 2026-12-26* (progress log). **The C++ SDK as an install component** (§0, §16.3). The headers, the library's development files and
   the CMake package go in `COMPONENT sdk`, installed when `REFRACTOR_INSTALL_SDK` is on (the default; only
   the wheel target turns it off, §16.5). Repair the CMake package so it works without the
   recipe's `sed`: no absolute paths of the build machine, `find_dependency` for what the exported target
   names (HDF5, Boost, GSL), include directory and `cxx_std_23` on the target, the Python extension out of
   the export set, the variables-style `RefractorConfig.cmake.in` reduced to the targets. **The skeleton's
   CMake build already has this** (`FILE_SET HEADERS`, `skeleton::skeleton`, `skeletonConfig.cmake.in`,
   and `cmake/consumer_test` run by ctest): copy from there. Add
   **`test/sdk_consumer/`**: a small project that does `find_package(Refractor)` against the installed
   prefix, builds one program that uses a few classes and runs it; `ci_local.sh` runs it after install.
   The test is given the CMake package's directory (`Refractor_DIR`) from outside and assumes nothing
   else about where the SDK is: F5 step 6a moves the SDK into the Python package (§16.3), and the test
   must carry over unchanged.
   Break it once on purpose (§1 rule 4). Installed headers include no Python header (a check in the same
   test: the consumer is compiled without Python's include directory).
   The exported target must carry what a strict consumer needs: geocal's `.pc` file had no `-pthread`,
   and a downstream compile with strict `-std=c++23` stopped in Blitz's thread safety check. Compile the
   consumer with `CMAKE_CXX_EXTENSIONS OFF`, and once with clang.
   **Reserve `cxx_python_rules_version` in the CMake package** (and in a `.pc`, if one is kept), as geocal's
   `geocal.pc` has it (§13.11, geocal DP6): a downstream that binds framework's types builds with its own copy of
   the rules library at that version, and a mismatch is an `ImportError` at import. Filled from
   `CXX_PYTHON_RULES_VERSION` once F5 step 1 brings the header.
   **A `refractor/` prefix for the installed headers (ruled 2026-12-18, handoff question 64).** Today the headers
   are installed flat into `include/refractor` and that directory is exported, so downstream code includes them by
   bare name (`lib/CMakeLists.txt:18,28`, `CMakeLists.txt:404-406`). The repaired package's target exports
   `include`, and downstream writes `#include "refractor/x.h"`, as geocal's downstreams write `geocal/x.h` since
   its RV25; framework's own sources and headers keep the bare names (a quoted include is looked for beside the
   including file first). `test/sdk_consumer/` includes by the prefixed names and is compiled with nothing but
   what the package exports, so a bare include fails there. A row of the upgrade guide (§6.9); the instrument
   repositories' C++ changes its includes (not counted).
10. *Done 2026-12-26* (progress log). **Class design idioms** through step 5's checks: `explicit`, default member initializers, rule of zero,
    `#pragma once` (also stops guard clashes with geocal's headers of the same name: `printable.h`,
    `generic_object.h`, `observer.h`), `mutable` instead of `const_cast`, `GenericObject` copy protected,
    `[[nodiscard]]` on the `serialize_read*` family. geocal's numbers for scale (2026-11-12): 257 headers to
    `#pragma once`, 336 `~X() override = default;` lines removed, kept only in the classes that declare their
    own copy operations; of 180 `const_cast`s about 120 pass `char*` to C APIs and stay. The math overloads declared in `namespace std`
    (`auto_derivative.h`) **stay** (§0): add a comment there saying why (Blitz's math functors call
    `std::sqrt` and the rest by qualified name, so argument-dependent lookup can't find an overload in
    `FullPhysics`), that the standard does not allow it, and that it is deliberate; add the matching
    clang-tidy suppression (`bugprone-std-namespace-modification`; `cert-dcl58-cpp` is the same check) on
    those blocks only. geocal has the same overloads for its `AutoDerivative`, came to the same reason
    ("Blitz calls `std::sqrt` and the like qualified") and did the same, with one NOLINT block.
11. *Done 2026-12-26* (progress log). **"Thread safety:" lines** in class comments, only for the classes that hold statics
    (`AccumulatedTimer` users, `ConnorSolver::rcond`, `Logger`, `rayleigh_greek_moment`'s cache), and one
    statement in the README that framework is one retrieval per process because the RT codes as built, and
    framework's own caches, are not reentrant (F8). Threading is deferred (§0), so no sweep over every class.
12. *Done 2026-12-26* (progress log). **Packaging metadata.** (The build backend changes in F5 step 6, §16.4: here the file is metadata, written
    so that only `[build-system]` and `[tool.scikit-build]` change then.) One `pyproject.toml` per Python package with `[project]`, the real version (from
    CMake), `requires-python >= 3.13`, true dependencies (no `future`, `six`, `pytest`, `setuptools`); delete the
    `setup.py` files (decided, §0). CMake stays the one place the number is written: either `pyproject.toml` is
    configured from a `.in` file as `version.py` already is, or it declares `dynamic = ["version"]` and reads the
    generated `version.py`; pick whichever the supplement's recipe installs cleanly. A test asserts that
    `importlib.metadata.version("refractor-framework")` equals `refractor.framework.__version__`, so the two
    can't drift again. (`master` already reads the version from CMake in both `setup.py` files, `efeeeff9`;
    the top one parses `CMakeLists.txt` with a regex, the bindings one execs part of the generated `version.py`.
    Keep the single source, drop the parsing code.) Check the license text against `LICENSE.txt` (the skeleton and geocal both had a wrong one).
    Remove a stale `build/` directory before a normal install (pip reuses it and reinstalls deleted modules).
    The three `bin/*.py` scripts become `[project.scripts]` entry points (those that survive Q5). **Ruled
    2026-12-07:** of the three only `run_rf_config.py` survives (step 12c); with it the solar tables program
    (step 12b). `construct_config_diagram.py` and `write_optical_properties.py` are deleted in step 2b.
    **Licences installed** (geocal, 2026-12-05, §13.9: its `make install` and its wheel shipped none):
    `LICENSE.txt` and the licences of vendored code (`thirdparty/`, the rules library's upstream copies) go
    into the install (`share/licenses/refractor-framework/`) and the package's `.dist-info/licenses`
    (`license-files` in `pyproject.toml`); a test looks for them in the install tree. **Vendored copies are
    diffed against upstream** before they are kept (geocal's `docopt.py` was an unmodified old release):
    `lib/Support/boost` (step 6 deletes it), anything under `python/` or `script/` that came from elsewhere.
    **The library version**: `librefractor.so` gets a `SOVERSION` of 2 for 2.0 (it has none today: check
    with `readelf -d`), and after the first install with it, look for stale `librefractor.so*` in every
    prefix and for instructions naming the old file (geocal found its old soname still installed beside the
    new one).
12a. *Done 2026-12-26* (progress log). **An HDF5 diff driver for git in place of `h5diff_git_wrap`** (2026-12-07, triage E). The old wrapper is
    not connected (`.gitattributes` has `diff=lfs`, no driver is configured) and calls the Ruby `compare_hdf`
    for everything under `test/`; both are deleted (step 2b). The wish stands: `git diff` should show what
    changed in an HDF5 file. In its place: a summary script under `script/`, used as a `textconv` driver
    (`git config diff.lfs.textconv`, set by `env/Makefile`), writing one line per dataset with shape, type, min,
    max, mean and a checksum, and passing other LFS types through. Tried in a scratch repository at the sitting
    (git 2.56, git-lfs 3.7.1): git hands the driver the real file, not the LFS pointer, for `diff`, `show` and
    `log -p`. Not tried: an LFS object that has to be fetched; the `.nc` files.
12b. *Done 2026-12-26* (progress log). **A solar tables program in place of `support/utils/create_solar_tables.py`** (2026-12-07, triage E:
    "we probably need the functionality, but not necessarily that particular program"). Tried at the sitting
    on a scratch copy: the old script runs after five patches (6.8 s for three bands; absorption agrees with
    `l2_solar_model.h5`, continuum 1 to 3% lower), two of them not small (no configuration defines
    `config_def` any more; windows in sample index); bugs 23 and 24 were found on the way. **Replaced, not
    repaired:** a program in the package with a `main()` and a `[project.scripts]` entry that takes the band
    ranges, padding, spacing and continuum method directly, not a factory configuration; it keeps the physics
    (the grid, the line spectrum from `SolarAbsorptionGfitFile`, the SOLSPEC conversion and fit);
    `solar_merged.108` and the SOLSPEC file are installed (§16.6); **a test runs it on two short bands and reads
    the result with `SolarAbsorptionTable` and `SolarContinuumTable`**. The "planck" stub is dropped or written.
    The old script is deleted when this is in (step 2b's list).
12c. *Done 2026-12-26* (progress log). **`run_rf_config.py` as an entry point** (2026-12-07, triage E, DR7): kept, with the executor and
    `output/`, in the `heritage` subpackage (step 2c), as a `[project.scripts]` entry whose `main()` lives in
    the package; FT5's end-to-end test runs a retrieval through it on an example configuration.
12c. *Done 2026-12-26* (progress log). **Standard directory names** (added 2026-12-08, the maintainer: "at the end of the plan we should use the
    standard name"; while so much else changes). After step 2b's deletions, one commit:
    * **`python/test/` becomes `python/tests/`**, the common convention (pytest's and the packaging guides'
      layout) and geocal's name (`python/tests/`). Change `test/CMakeLists.txt` (the `python_pytest` test),
      `test/pytest_wrap.sh.in`, `pytest.ini`, `script/coverage.sh`, `AGENTS.md`, `env/README.md` and the notes
      that give run commands; the tests' relative paths (`../../test/unit/...`) keep their depth. The package's own
      `python/refractor/framework/test/` is deleted in step 2b, so nothing else is called `test` there.
    * **`support/` is deleted**: after step 2b removes every file of `support/utils/`, it holds only the symlink
      `support/refractor -> ../python/refractor`, which the top `CMakeLists.txt` uses to reach `version_util.py`
      (line 274; point it at `python/refractor/framework/version_util.py`), and an `install(DIRECTORY
      support/utils/ DESTINATION bin)` (line 311; removed).
    * Already decided elsewhere: `conda_recipe/` removed (§0, step 2b), `swig_rules/` becomes `cxx_python_rules/`
      (F5, geocal's name).
    * **Kept as they are**, each an accepted convention and geocal's too, so the two projects match: `script/`
      (developer tools) beside `bin/` (installed programs), `doc/`, `test/` for the C++ and full tests, and
      `lib/`'s CamelCase directories (`Interface`, `Implementation`, ...; renaming them would touch every include
      path and the generated RT interface for no gain).
13. *Done 2026-12-26* (progress log). **Data found from the package, not from the environment** (§16.2). `input/` is installed inside the
    Python package (`refractor/framework/data/`, 87 MB) instead of `<prefix>/etc/refractor`, and one function
    in `refractor.framework.input.paths` returns its directory: `REFRACTOR_INPUT_PATH` if set (kept as an
    override), otherwise the package's own directory through `importlib.resources`. The two Python users
    (`input/paths.py`, `factory/creator/absorber.py`) call it; `absorber.py`'s `"$ENV{REFRACTOR_INPUT_PATH}"`
    fallback string goes. The Lua `config/` files stay out of the package (Lua is compile-only, §0).
    All of `input/` moves here for now; taking the test and example part (78 of the 87 MB) out of the
    install is considered later (F8, §16.6), and this one function is what makes that a small change.
    `setup_fp_env.sh` then sets nothing the Python package needs; it is removed in F5 step 6 with the
    layout change, when `test/pytest_wrap.sh` stops sourcing it. A test runs a creator that needs
    `reference_atmosphere.h5` with `REFRACTOR_INPUT_PATH` unset.
14. *Done 2026-12-27* (progress log). **The package's namespace** (added 2026-12-07; DR34, DR36; **ruled the same day: "geocal's way with
    `mkinit`, and one addition"**). `refractor.framework`
    has 877 names today: 717 from the bindings, 50 defined in Python, and 110 leaks (`rf.np`, `rf.os`,
    `rf.plt`, `rf.netCDF4`, `rf.rf`, `rf.str`, submodules under bare names such as `rf.atmosphere` for
    `output.atmosphere`), no `__all__` and no `__version__`; importing it imports matplotlib, scipy and
    netCDF4 (about half of a 0.8 s warm import) and, with `DISPLAY` unset, sets the caller's matplotlib
    backend. (Measured again at the sitting on the Debug build: 887 names, 0.76 s and 1,318 modules at
    import; 58 `.py` files, 2 with `__all__`; nine `__init__.py`, three of them the same glob-and-`exec` loop:
    top level, `executor/`, `output/`.) The target, decided at FT2: the bound classes, the Python names users need (`read_shelve`,
    `write_shelve`, the `ArrayWithUnit` factory, `PythonFpLogger`, `conversion`, the cross-section helpers,
    `director`), `__version__`; the factory, config and executor subpackages imported by name
    (`from refractor.framework import factory`), not starred into the top level; no third-party module at
    package import. Done here, not in F7, because it is pure Python, because the names-level API snapshot
    then records the namespace 2.0 means to have, and because a later `mkinit` run that compared
    `dir(package)` before and after would faithfully keep the leaks. **The whole mechanism is this step**
    (2026-12-07; F7 only reruns it after the bindings change). The specification is DR34's last column:
    * **every module gets a plain `__all__ = [...]` at its end** (`[]` for a module that only extends bound
      classes, which then needs an explicit import in the tail);
    * **each `__init__.py` is three parts, as geocal's:** a hand-written head (`__private__`, `__ignore__`,
      then the bindings' star import first, so Python modules can replace C++ names), the block `mkinit`
      generates from the modules' `__all__` between `# <AUTOGEN_INIT>` and `# </AUTOGEN_INIT>`
      (`mkinit . --nomods --relative --noall -w`, then the formatter; `--noall` because the bindings' star
      import sits beside the block), and a hand-written tail for what `mkinit` can't see. **No package
      `__all__`**, as geocal. Each subpackage has its own generated `__init__`;
    * **`make update-init`** writes the block (run by hand, the generated file committed); **`init-check`**
      (`mkinit --dry | <formatter> - | diff`) is a step of `check_all.sh`; **geocal's six tests of
      `init_test.py` ported** (up to date, every module imported, every `__all__` name exported, a C++ function
      not hidden, no module or standard-library name in a star import); `mkinit` is a PyPI dependency in
      `env/` (`[pypi-dependencies]`, with `ubelt`, under the `AGENTS.md` rule for packages);
    * **the addition geocal doesn't have: nothing heavy is imported by the top-level package.** The
      `heritage` subpackage and whatever needs matplotlib, netCDF4 or scipy are in the top level's
      `__private__` and imported by name; **a test asserts that `import refractor.framework` leaves those three
      unloaded**. The creator import that worked only through `configuration_interface.py` gets an explicit
      line;
    * **the namespace compared before and after** (name, type, defining module) against the names
      refractor-muses reaches once `omi/config` and its two tests are gone (DR8): `cross_section_filenames`,
      `cross_section_file_conversion_factors` and `director` from its live code, `write_shelve` from a test;
      each with a test (FT6's contract names). `read_shelve`, `load_config_module`, `find_config_function`,
      `process_config`, `refractor_config`, `creator` and `strategy_list` were reached only from `omi/config`
      and its tests: they stay names of framework's own Python layer (the fixture generators use them),
      reached through their subpackages, and are not contract names. `__version__` added.
    Also here (DR36, its F1 part): **`extra_python_init.py` becomes opt-in** (off unless the caller asks,
    e.g. `read_shelve(f, run_init=True)`), written with geocal's open defect fixed (its `exec` inside a function
    uses the wrong namespace and runs on every read); the rest of DR36 is F5 step 8. **The shared
    `cxx_shelve.py.sample` already runs `extra_python_init.py` once per file and modification time, with its own
    globals** (geocal's PY23, `bd6c7c084`; skeleton `a65cc4a`): framework adds its opt-in flag on top (§13.11).
    **A run with no optional packages** (geocal's `script/no_optional_packages/sitecustomize.py`, run by its
    `check_all.sh`, with a pre-check that the blocking works so a run that blocked nothing can't pass): the same
    in `check_all.sh` here, blocking what the package must import without (matplotlib, netCDF4, scipy, which the
    import test above names, and the optional ones the tests skip on). refractor-muses: `from
    refractor.framework import creator` (five files of `omi/config`) needed the subpackage path, but
    `omi/config` is removed (DR8), so nothing in refractor-muses changes (§9).

### Review pass 1

After F1, before the API break, while fixes are cheap: a session that didn't do the work reads `lib/` and the
rules library, runs clang-tidy with a wide check set as a probe (report only), confirms each finding with a small
program, and writes a fix plan with intended behavior changes and decisions. The fix plan is itself reviewed.

**What found bugs in geocal's pass** (2026-11-14, `code_review_pass1_2026-11-14.md` there): the analyzer and
the wide clang-tidy run found none. Probes at the boundaries did, each run in its own process:

* **a non-C locale** (`de_DE`, built with `localedef` into a scratch directory and used through `LOCPATH`):
  numbers written and read through locale-dependent functions were silently wrong. Here the candidates
  are the 42 `boost::lexical_cast` uses (no `strtod`, `atof`, `sscanf` or `std::stod` in `lib/`, checked
  2026-11-16), the stream reads in `AsciiTableFile` (kept at FT2 as test support only, DR6)
  and the other text readers, and the Lua and Python configuration values;
* **negative and zero sizes** (a Blitz array with a negative extent is a segmentation fault; an empty one
  has a null data pointer and `resize` adds an offset to it, which UBSan reports);
* **copies of half-built objects** (null pointer members);
* **archive reads of missing and damaged files**; archive writes that leave a partial file (geocal now
  writes to a temporary file and renames; in the skeleton as `cc41fb7`);
* **file names with spaces.**

The header files get their own clang-tidy run (geocal's first run had skipped them).

**How a review pass is run (added 2026-12-07; §13.10, §1 rule 14). This holds for review passes 1, 2 and 3
and for Phase FR.** geocal's first review of its finished tree (seven readers, no verifier) found about 60
items; its second, three days later, found 188 more, and its lessons note says why:

* **Which model does what (the maintainer, 2026-12-27; review passes 1, 2 and 3 and Phase FR).** Fable for the bug
  readers, the design reviewers and the reviewer of the tests: a few per pass, one area each. Opus for the
  verifiers, so a different model judges the findings. A cheaper model for routine reruns.
* **Design reviewers beside the bug readers.** geocal's three (the core abstractions, the concrete families
  and layout, the Python API and its downstream use) found the themes that explained the bugs. The
  maintainer's instruction there: "bugs are fine, and should be noted, but should not be the only thing the
  review looks at".
* **A reviewer for the tests as tests** (which tests can't fail, compare nothing, assert the code's own
  output). No earlier geocal phase had one, and it found the comparison macro (bug 15 here).
* **Reviewers don't read `claude_notes/`**, so they are not anchored on what earlier passes saw. Each gets a
  written brief, one area, and a fixed report: what was read, skimmed and not opened; findings, each with how
  it was checked or marked "suspected"; themes; "not findings". Read-only, scratch programs outside the tree.
* **Then verifiers** (§1 rule 14), who do read the notes: reproduce each crash and wrong number, repeat each
  grep, look on `maintain_1.12` (old bug or regression), search this plan for a decision the recommendation
  contradicts (19 of geocal's did), and give their own severity. The verifier's word wins; rejected claims are
  listed.
* **The lead writes one analysis from the reports**, design first, the bugs tied to the themes, and the
  decisions needed as a numbered list with a default each. The reports are saved unedited beside it
  (`claude_notes/design_review_2026_12/` is the form).

**For Phase FD, review pass 1 is also the check of the rows about to be carried out.** Its design reviewers
start from the tree as F1 left it, not from the 2026-12-07 review; what they find is then set beside the DR
table. A row both found is confirmed, a row only the earlier review has is checked again before its step,
and a new finding goes to the maintainer as a new row.

### Phase FD: design changes under the old bindings

**Added 2026-12-07** (§0, §1 rule 16; `architecture_review_2026-12-07.md`). **The phase, its place and its
end are decided (2026-12-07, Q35, §0), and so are its steps: every row marked FD was ruled at the FT2 sitting
the same day (Q34), and each step below says what was ruled.** (The steps were written as proposals that
morning; where a ruling took a smaller version or a different form, the step now has the ruling, and a row
the maintainer left is struck here with the reason.) The steps are the review's rows marked FD, with the items
of DR5 deferred into FD5; DR12 and DR27 are F0 bug fixes (step 9), DR6's deferred items go to F5 (DR31), and
DR17's last two parts, DR11's base merge, DR22's Python side and DR28's binding are F5 step 5a. Each step still
starts by checking its row's facts on the day (step 1 below). §4 says why the phase sits here: the tests
exist, `override` is everywhere, and the old bindings, the Python tests and the fixture scripts still work.

**What it is not:** a redesign (the architecture stays, §1); the binding-side items (F5 step 5a); return
values in place of output arguments (F5 step 12, which needs tuples and structs in Python); a new feature.

**How each step runs:**

1. *Before starting* (§4): the row's facts checked again on the tree of the day (§1 rule 14); the
   implementers, callers, `.i` files, Lua registrations, creators and tests listed; the refractor-muses lines
   listed from its source; the change written down as old and new signatures, which becomes the release
   note. `jpl_master` taken first if the step touches the RT classes.
2. *Tests first.* FT's tests of the classes pass. The test of the new behaviour is written and, where the
   step fixes something (a stale cache, a silent constant), fails on the old code.
3. *The change*: C++, the `.i` file, framework's Python (creators, tests), the documentation. Lua
   registrations may lag with a dated note (§15.6); the Lua compile check says which.
4. *Archives.* When a serialized layout changes, the golden files and the eight `.bin.gz` fixtures are
   regenerated with the fixture scripts in the same commit, and the message says why (F0 step 6). The
   numerical baseline (F0 step 8) doesn't move except where the step says it will.
5. *The record*: a `RELEASE_NOTES_2.0.md` entry in the upgrade guide (what a caller changes), a row in §9
   where refractor-muses is touched, the FT6 contract test updated to the new contract, the names-level
   API snapshot differing only by what the step listed. Then `check_all.sh`.

**The steps**, leaves first (each names its rows; sizes are in the review's table):

* **FD0. The question of the state mixin (Q36, DR25): a sample in the skeleton first; the prototype only if
  that fails** (ruled 2026-12-07, round 4: "look, cheaply first"). The risk: the rules library says never to
  declare a virtual base as a nanobind base (`cxx_python_rules/nanobind/README.md:106-108`), and framework's
  state-holding classes are virtual at every level (`virtual public Base, virtual public
  SubStateVectorObserver`), so `PressureSigma` would get no Python base and `isinstance(PressureSigma(...),
  rf.Pressure)` would be false. The skeleton's existing sample doesn't show this: its `SubStateLike<Base> :
  public Base` is non-virtual (`sub_state_sample.h:66`).
  * **First, before Phase FD starts: a sample in the skeleton with framework's real shape** (a class template
    derived `virtual public Base, virtual public SubStateVectorObserver`, a concrete class under it, a Python
    subclass), bound with nanobind; about a day. If it binds and the loss of `isinstance` is acceptable or can
    be repaired, **the mixin stays and the prototype is not run**; the result is recorded here and in §6.3.
  * **Only if not:** the prototype at the start of Phase FD, on a throwaway branch (a slice of the F5
    rehearsal brought forward: the pointer script, the rules library, and `Pressure` with `PressureSigma`,
    `GenericState`, and one Python subclass, written and bound in both forms: the `SubStateVectorArray<Base>`
    mixin as today; a held parameter block), counted (lines per concrete class, the binding hand work, what the
    archives and refractor-muses' subclasses would need), and the maintainer decides then. It needs
    `std::shared_ptr` across `Pressure`'s closure and a nanobind target in framework, scaffolding F5 reuses. If
    the block is taken it becomes FD1 and the layout step is built on it.
  The counts to use (corrected at the sitting): **53 C++ classes** derive from the mixin (20 directly, 17
  instantiations), `init()` is in 33 files, **refractor-muses has 9 direct Python subclasses** (not 6) and
  about 16 indirect ones.
  **A second form to try, from geocal's 7.3 experiment (2026-12-12, §13.11; geocal `9105ff164`,
  `igc_nonvirtual_experiment_2026_12.md` and its review):** (a) the current shape; (b) **the diamond's second base
  held as a member and forwarded** (geocal: `IgcArray` and `IgcRollingShutter` derive non-virtually, hold a private
  `WithParameterNested`, forward the `parameter*` functions to it, and serialize it under the old base's NVP name;
  `base_object<B>(*this)` and a member of the same type under the same name write the same bytes, so every golden
  archive rewrote byte-identically and old archives load; `isinstance` became true). **Framework's caveat (read
  2026-12-12, not tried):** `StateVector` is an `Observable<StateVector>` (`state_vector.h:16-17`) whose observer
  lists are serialized (`observer.h:406-408`, written through `observer_serialize_support.h:64-67`), and it reaches
  each state-holding object through a `weak_ptr` to its `Observer<StateVector>` part. That part
  (`SubStateVectorObserver`: `sv_full`, `sv_sub`, `pstart`, `plen`, ...) is reached by pointer, so it can't become a
  member (an object serialized through a pointer and also as a member is Boost's `pointer_conflict`). **Only
  `SubStateVectorArray`'s own data can move** (`coeff`, `cov`, `mapping`; `sub_state_vector_array.h:166-177`,
  serialized at :355-361). Before trying (b) on framework's code: scan the committed archives for pointers whose
  static type is the moved part (geocal's `script/scan_wpn_archives.py`, `7fe5ebf97`), and write old-form golden
  archives first. **The skeleton sample tries (b) too** (the maintainer, 2026-12-13, question 59), limited to
  `SubStateVectorArray`'s data, recording for (a) and (b): binds, `isinstance` for the interface base, archives
  rewrite identically.
  **Result (2026-12-29), the sample in three forms** (`state_mixin_sample*`, branch `fd0_state_mixin` of the clone
  `framework-build/fd0_skeleton`; the skeleton itself isn't changed). C is a third form, found while writing the sample:
  no virtual inheritance above the interface, nothing else changed. `StateVectorObserver` stays a virtual base, since
  the interface and `SubStateVectorObserver` share it.

  | | A, as framework is | B, plain inheritance and the data in a member | C, plain inheritance only |
  |---|---|---|---|
  | binds | yes, each class without a base, binding every method itself | yes, each class on the one above | yes, the same |
  | `isinstance(p, Pressure)` | false; can't be repaired from Python (nanobind's metaclass is immutable) | true | true |
  | the interface passed by reference to a Python override | crashes (an address that isn't the object's) | works | works |
  | state vector updates, a Python subclass, `super()`, pickle | work | work | work |
  | archives (XML and binary) | | A's but for the class names | A's but for the class names; an archive of A loads as C |

  B's member gains nothing over C. **C on framework's own classes, tried in a scratch worktree:** 52 one-word edits in 47
  headers; of the 52 classes only `RadianceScalingSvFit` and `RadianceScalingSvMusesFit` conflict (`InstrumentCorrection`
  twice), which `SubStateVectorArray<RadianceScaling, InstrumentCorrection>` as their base should solve. Eight of the
  changed classes' files were compiled, not the whole library. In either form an argument that is a secondary base
  (`add_observer`'s) is bound as a `shared_ptr`. **Ruled: C (the maintainer, 2026-12-29)**, with a new
  base for the two radiance scaling classes, whose earlier archives are refused (class version 1). The prototype isn't run.
* **FD1. The state vector's layout (DR21, the smaller version), and `SubStateVectorArray2` folded into
  `SubStateVectorArray` (DR23).** Ruled 2026-12-07, round 4. **`StateVector::attach(obs, start)`** does what
  refractor-muses does by hand today (save the counter, write the start, attach, restore:
  `muses/current_state.py:664-670`, a second copy in `muses_py_fm/current_state_uip.py`, 27 call sites);
  **`blocks()`** reports name, start and length, **computed from the observers** (each has `pstart`, `plen`; no
  registry, no archive change), with a check for overlaps and gaps; **derivatives are seeded on attach** when
  the vector already holds a state that long. **The explicit total size stays** (refractor-muses' vector can
  hold elements no object consumes); **the `observer_claimed_size` setter stays one release, deprecated**;
  `add_observer` stays as the append form (framework's creators, the Lua configuration and its expected layout
  depend on attach order). **The "every holder is attached or fixed" check is an opt-in diagnostic, not
  enforced**: refractor-muses leaves holders unattached on purpose in every step, framework's creators leave
  excluded components unattached, and `subobject_list()` doesn't reach the ILS, the dispersion,
  refractor-muses' Python forward models or the observations. ~~Named blocks with release on remove; the setter
  gone; the check at the cost function~~: not taken (the proposal of that morning). DR23 is mechanical: 5
  files, not 2; the Python name and the archive key stay.
  **Also for FD1 (JPL #63, ruled 2026-12-08):** a test of a state vector that shrinks between retrieval steps:
  radiance and Jacobian with N elements, `update_state` with fewer, the column count and a finite difference
  checked, again with one holder left unattached or its state vector destroyed (bug 165). Closes #63 if it
  passes. `blocks()` partly answers #70.
* **FD2. `StateMapping` (DR22, the smaller version).** Ruled 2026-12-07, round 4. **`retrieval_size(n)`**,
  used by `MaxAPosterioriSqrtConstraint`'s constructor in place of `retrieval_state(zeros)`;
  **`StateMappingAtIndexes::mapped_state` returns a copy** (it is the one mapping of nine that keeps state
  between calls: a hazard, no live bug); **the three `from_x_subset` classmethods refractor-muses patches onto
  `StateMappingBasisMatrix`** (`muses/retrieval_array.py:186,207,234`) **move into framework**. Numpy arrays
  accepted from Python (the eight wrappings in refractor-muses' `retrieval_array.py` become unneeded) is the
  Python side, F5 step 5a. **The stateless signature `mapped_state(z, x0)` and a pure `retrieval_state(x0)`
  only if DR25 rewrites the mixin** (FD0): it puts an `x0` member into every state-holding class's archive,
  not one. `StateMapping::clone` goes with DR1 (F1 step 2b).
* **FD3. Observers (DR24 in three steps, in this order; DR9).** Ruled 2026-12-07, round 4. **The order is
  fixed, and the reason is a live dependency:** the atmosphere is attached before its children (in the
  fixtures and in Lua), so the eager handlers read a pressure not yet updated, and today the pressure's own
  notification repairs it afterwards, **and with `AbsorberXSec` only the duplicate cache edge does**; so the
  duplicates can't be dropped before the eager reads move.
  1. **The four eager reads move to first use**: `twostream_driver.cc:673`, `first_order_driver.cc:43`, the
     multi-scatter driver (`:99`), `pca_rt.cc:83` (they read `number_layer()` and
     `ground()->spurr_brdf_type()` inside the notification).
  2. **Bug 29 fixed** (`RamanSiorisEffect` refreshes its layer temperatures only on a pressure notification,
     `raman_sioris.cc:322-332`) and **bug 30 looked at** (`TemperatureLevel`'s cache depends on the pressure
     grid and is invalidated only by its own update).
  3. **The three duplicate registrations in `AtmosphereStandard` dropped** (absorber `.cc:239` and `:240`,
     aerosol `:255` and `:256`, pressure `:258` and `:243`; each change notifies the RT observers twice
     today). **Not before step 1.**
  With FT4's test that changes one input and checks a value downstream. **Left alone:** the hand-written stale
  flags (seven, not four; cosmetic), and folding the typed component observables into one channel (tied to
  DR25: the mixin calls `Observable<Base>`). **Kept, with FT3(f)'s tests:** the `SampleGrid` to `Ils` to
  `Instrument` chain (DR9 with DR24: it only forwards, has no hazard, and is the hook for a class that wants
  to know the instrument changed; deleting it would save a handful of template instances, not 18, since
  `Observable<SampleGrid>` and `Observable<InstrumentCorrection>` stay with the mixin) and the `NamedSpectrum`
  vector notification (DR9). ~~The plumbing that ends in no observer goes; the four `cache_stale` flags become
  `CalculationCache`~~: not taken (DR9: nothing of it is deleted; DR24: the flags left). FB item 8's forwarding
  base for the cloud-handling wrappers is still considered here (not a DR row).
* **FD4. Forward model, RT, instrument (DR11, Q38, DR13, DR14).** Ruled 2026-12-07, round 3. With James
  McDuffie's RT work merged, so it is reshaped on top of it (`jpl_master` taken first).
  * **DR11, the FD part:** `number_stokes`, `number_spectrometer`, `stokes`, `stokes_and_jacobian` move down
    from `RadiativeTransfer` to `RadiativeTransferFixedStokesCoefficient` (nothing calls them through the base;
    refractor-muses' two Python RTs raise in them); about 12 files and 5 `.i`. The merge of
    `RadiativeTransferRetrievable` and `RadiativeTransferImpBase` into one Python-facing base and the removal of
    `reflectance_ptr` are F5 step 5a, not here: SWIG can't return a `Spectrum` by value from a director.
  * **Q38:** the name `reflectance` stays; its documentation says what each kind of RT returns (a reflectance
    for the solar RTs, a radiance for thermal and OSS, a transmittance from `ChapmanBoaRT`); the unit labels
    are fixed (bug 27, if F0 step 9 hasn't).
  * **DR13, with a no-op kept one release:** the grid is built in the constructor (since `637b1cb8`, 2015, it
    is recomputed on every call, so the separate step has no reason left); the three pointer setters of
    `StandardForwardModel` rebuild it; **`ForwardModel::setup_grid()` stays as a non-pure function that does
    nothing, marked deprecated**, so refractor-muses' 8 calls and `config_common.lua:327` keep working, and goes
    in the release after; `OssForwardModel` keeps its own; the Python `OSSForwardModel` loads its training data
    in `__init__`. (~~`ForwardModel` loses `setup_grid()`~~: the proposal, not taken as such.)
  * **DR14, the name only:** `pixel_grid()` becomes the pure function the implementers override
    (`SampleGridSpectralDomain`, the Python `SpectralFitSampleGrid`), `sample_grid()` goes; no call site
    changes. `IlsFastApply` is **not** derived from `IlsImpBase` (four trivial members saved, and it would add
    the observer edge DR24 looks at, FD3).
  * Not here: DR12 (F0 step 9); `spectral_domain_type_preference` (F1 step 2b).
  **Also for FD4 (the old JPL issues, ruled 2026-12-08):** pass `Skip_jacobian` through to the spectrum effects
  and the instrument, so a call that asks for no Jacobian carries none past the RT (JPL #83, bug 166); rule this
  before bug 31 is fixed. Decide with bug 27 whether the mixed solar and thermal case is refused or documented;
  JPL #39 stays open as physics.
* **FD5. The atmosphere (DR15, DR16, DR17's FD part, DR18; DR20 left).** Ruled 2026-12-07, round 3. The timing
  baseline is compared here: the per wavenumber path is the hottest in the library. `jpl_master` taken first.
  * **DR15, moving, not deleting:** the interface keeps `number_layer`, `number_spectrometer`, `altitude`,
    `ground`, the two blackbody functions, `optical_properties`, `timer_info`; `spurr_rt.cc` and `l_rad_rt.cc`
    call `optical_properties()` (the ruling also names `radiant_driver.cc`, which F1 step 2b has deleted by
    then, triage B2). **The `*_wrt_rt`, `*_wrt_state_vector` functions and `column_optical_depth` become
    methods of `AtmosphereStandard`** (and stay `AtmosphereLegacy`'s own until it goes), so refractor-muses
    changes nothing (its one call, `old_py_retrieve_wrapper/muses_py_forward_model.py:1026`, is on an
    `AtmosphereStandard`) and the two long finite-difference tests deferred from DR5 (`ssa_jac`,
    `phase_function_moments_jac`) keep their subject. James McDuffie's multi-view bodies in `spurr_rt.cc`
    (`:394-398`, `:441-446`) are rewritten to `optical_properties()`. `FluorescenceEffect` takes
    `AtmosphereStandard`. **One LIDORT band and one retrieval are timed before and after** (by reading, the
    change removes three map lookups and a copy per wavenumber). The stale `total_od_cache` and
    `column_od_cache` are a bug fix of their own, not this step (F0 steps 8b and 9).
  * **DR16, the smaller version:** `OpticalPropertiesImpBase` and `OpticalPropertiesInitBase` become one
    concrete `OpticalProperties` class with a Jacobian-basis setting; `OpticalPropertiesWrtInput`, deferred
    from DR5, is the `Input` value of it and stays as the cross-check when `AtmosphereLegacy` goes; the LSI and
    PCA forms stay as thin subclasses; helpers for the chain rule, with a layout argument, since the copies
    index three ways (`spurr_rt.cc:302-306`, `l_rad_rt.cc:431-434`, `rt_atmosphere.cc:57-148`; the fourth,
    `radiant_driver.cc:218-224`, is deleted by then). No stored archive holds an `OpticalProperties`. Timed
    with DR15. The `total_*` accessors and `intermediate_jacobian` that `SpurrRt` uses stay.
  * **DR17, the FD part:** `number_species`, `number_broadener` and `Ground::spurr_brdf_type` pure;
    `AbsorberAbsco` takes `Absco`, not `GasAbsorption` (a new vector template and Lua registration). The two
    density functions off the interface and an `AbsorberImpBase` are F5 step 5a (refractor-muses overrides
    `total_air_number_density_layer` for the Raman effect and uses `gas_number_density_layer`). (~~`Absorber`
    without the density functions~~ here: moved to F5.)
  * **DR18:** one `AtmosphereStandard` constructor with optional aerosol, ground and surface temperature,
    **keeping `rh` and `constant`** (DR5) and the argument order (the ruling's default; changing the two calls to
    keywords with a line in §9 is the alternative it allows), so refractor-muses' two 8-positional calls and
    `python/test/thermal_rt_test.py` don't change; the six creator branches become one. The full constructor
    already accepts nulls. Not checked: whether luabind passes `nil` as a null pointer.
  * **DR20: left** (the function would remove only two of the four casts; the ratio is already available from
    the interface). The `pf_mom` overload goes with `AtmosphereLegacy` at FD's end.
* ~~**FD6. Problem and solver classes (DR19).** Derived quantities non-virtual, `IterativeSolverDer` folded
  in, one struct for `get_state`/`set_state`, `ModelMeasureStandard` dropping its cached point on an
  outside update of the state vector.~~ **Struck (2026-12-07): DR19 left, with DR2.** The maintainer: "we want
  the entire solver framework included, this is for future solvers we may want to explore. It isn't used now,
  but we want the structure in place." The solver classes stay as they are; FT tests them as they are (A1,
  A10). DR20, the other row left in this area, is under FD5.
* **FD7. Value types and enums (DR26 scoped, DR28 the smaller version).** Ruled 2026-12-07, round 5.
  * **DR26:** deep copies, for construction and assignment alike, for `SpectralDomain` (its `sindex_` too),
    `SpectralRange`, `Spectrum` and `NamedSpectrum`, with defaulted moves (4 `.i` files); their Python `copy()`
    was fixed in F0 step 9 (bugs 18 and 32). **`ArrayAd` and the Blitz arrays stay shallow**, documented, with
    FT4's test: three `apply_effect` bodies write into the spectrum through a by-value `ArrayAd` copy
    (`raman_sioris.cc:293`, `cloud_3d_effect.cc:41`, `instrument_doppler.cc:75`) and the caches return one per
    wavenumber (`atmosphere_standard.cc:436`). `ArrayAdWithUnit` only after a retrieval is timed. (~~One copy
    rule for every value type~~: not taken.)
  * **DR28:** in C++, `enum class` only for `SpurrBrdfType` and `log_level`, whose plain names collide, with
    `using enum` so the old spellings compile (`using enum` is on F0 step 3's list of what SWIG may not read:
    checked there with SWIG 4.5 before this step relies on it); `ParamIndex` and `number_base_unit` become
    constants. **Three of the "18 signatures" take LRad's own `BrdfType`** (COXMUNK is 2 there and 9 in
    `SpurrBrdfType`: `LRadDriver`'s constructor and `surface_type()`, `LRadRtBase::surface_type()`), so each
    signature gets its own type. The `.i` files keep the integer constants until F5 binds every enum as a real
    enum with the values also on the class (F5 step 5a).
  **Also for FD7: `LinearInterpolate`'s storage** (handoff question 70, the maintainer 2026-12-25: do). Each interval is a
  heap object behind a `shared_ptr` in a `std::map` today, and one configuration fixture takes about 575 MB in memory
  (5 MB gzipped), three quarters of it `LinearInterpolate`s. Sorted `x` and `y` arrays and a binary search instead; the
  public interface stays (36 files use the class). The archive format changes: the class version is raised, old
  archives still load, and the golden files and fixtures are regenerated with FD's others. Measured before and after:
  memory, construction time, a forward model's run time.
* **FD8. One name per thing (DR29 (a)).** Ruled 2026-12-07, round 5 (Q39). **`spec_index` to `sensor_index` by
  a script committed to the repository** (under `script/`), **run right after a merge of `jpl_master`**, as
  its own commit, last in the phase but for `AtmosphereLegacy`'s removal, so James McDuffie can run the same script on his branch before he merges.
  **The two serialized member names are pinned** (`empirical_orthogonal_function.cc:14`,
  `fluorescence_effect.cc:16`), so archives don't change. 217 declarations in 53 headers (107 `int spec_index`
  and 110 `int Spec_index`, 113 of them virtual); none in Lua, `thirdparty/` or the generated interface files.
  DR29 (b), lower snake case keyword names, is F5 step 5a; (c) `num_channels` and `number_spectrometer` both
  stay (refractor-muses has 12 `_v_num_channels` overrides, and an alias can't redirect a virtual call).

**FD's last step: `AtmosphereLegacy` goes** (maintainer, 2026-12-07; triage B5). It is kept through FD as the
independent oracle for FD5 (it is a full second implementation of the atmosphere, made in 2019 to check the
`OpticalProperties` rewrite). At the end: its values stored as expected data at several wavenumbers, the four
test files that compare against it (`atmosphere_standard_test.cc`, `optical_properties_test.cc`,
`optical_properties_lsi_test.cc`, `optical_properties_pca_test.cc`) pointed at the stored values, then the
class, its `.i`, its Lua registration and the `Aerosol::pf_mom` overload only it calls deleted. F1 step 2b
does not delete it.

**FD ends** with the names-level API snapshot and the release notes read against each other, the FT6 contract
suite on the new contract, §9 complete for what FD changed, the sanitizer build, and **a review of FD's
changes by a session that made none of them** (§1 rule 13: design changes are hand work, and a hand change
to an interface with twenty implementers stops one short as easily as a fix does). Then the stop for the
maintainer.

### Phase F2: Boost to `std`, not in the API

**DONE 2026-12-30** (progress log of that day). The text below is the plan as it was.

`BOOST_FOREACH` (done in F1 step 5), `lexical_cast` (43; `std::to_string`, `std::from_chars`, `std::format`),
`boost::bind`/`boost::function` (42; lambdas and `std::function`; the uses inside `lib/Lua` stay if luabind's
interface needs them), `filesystem` (22),
`posix_time`/`gregorian` (18, in `fp_time`; chrono calendar types), `timer`/`chrono` (14), `noncopyable` (11;
`= delete`), `any`/`variant` (9), and the single uses of `spirit`/`phoenix`/`fusion`, `lambda`, `geometry` and
`units` (rewrite each by hand), `M_PI` → `std::numbers::pi` (4), `starts_with`/`ends_with`
(`modernize-use-starts-ends-with`). Then remove the compiled Boost components the link line no longer needs (`date_time`, `filesystem`,
`system`, `timer`).

**From geocal's Phase 2 (2026-11-13; §13.5).** The same swaps were not all mechanical there:

* **One commit per library**, so a failure bisects to it.
* **`lexical_cast`** (42 uses here, not counting includes): string to number went to one function
  over `std::from_chars` that keeps `lexical_cast`'s rules (the whole string, a sign, `inf`/`nan`, throws),
  and one Python test matched Boost's message text. `from_chars` ignores the locale, which is what the
  review pass's locale probe wants.
* **`filesystem`** (27 uses in 6 files): `std::filesystem`'s `path::string()` returns a copy, so a getter
  returning `const std::string&` from it dangles (look at each `.string()`; the eight in
  `vlidort_interface_masters_serialization.cc` are arguments, which is fine); there is no `unique_path`
  (`mkstemp`).
* **`posix_time`/`gregorian`**: geocal's old time code went through `mktime`, so the local time zone took
  part in UTC arithmetic. `lib/` here has no `mktime`, `timegm` or `localtime` (checked 2026-11-16); run
  `fp_time`'s tests with `TZ` set to something far from UTC anyway.
* **`noncopyable` → `= delete` loses constructor docstrings**: doxygen lists the deleted copy constructor,
  `doxy2swig.py` writes an empty docstring for it, and SWIG keeps the last one for a name. geocal saw it
  only in the API snapshot diff at the end of the phase. Take geocal's `swig_rules/doxy2swig.py` change
  (it skips deleted functions) before converting, and diff the snapshot.
  `cppcoreguidelines-special-member-functions` then asks for a destructor on the classes the base had
  hidden.
* **`geometry`** (one use, `level_1b_info.cc`, a spherical distance): `blitz/tau.h` defines a function-like
  macro `CT` that breaks Boost.Geometry's headers when Blitz is included first. The plan rewrites this use
  by hand, which removes the problem; if it stays, keep Boost.Geometry in the `.cc` and include it first.
* **The compiled Boost libraries**: check with `readelf -d librefractor.so`, not the link line
  (`--as-needed` had already dropped some from `NEEDED` in geocal while they were still linked).
* Code that only compiles in a configuration nobody builds was compiled once with a stand-in
  configuration header, and had a bug ("How each phase runs").
* `-Wconversion` and `bugprone-narrowing-conversions` were adopted in geocal's Phase 2; here they are in
  F1 step 3.

**`boost::regex` is not here: it is done in F0 step 3**, with the C++23 switch (18 lines in 4 files by
`grep boost::regex`; the evaluation's 23 counted other spellings). geocal's crash after `import osgeo.gdal`
had a general cause (its `RELEASE_NOTES_2.0.md`): a function-local `static std::string` in a header is
initialized at load time in C++20 and later but at first use in C++17 and earlier, and the dynamic linker
merges the copies, so two libraries in one process that share a header-only Boost static and are built with
different standards can crash. `librefractor.so` exports that static today as a unique global symbol.
In `../muses-env` no other library exports any `boost::` symbol (checked 2026-11-12), so framework is not
exposed there; the conversion protects a process that also loads geocal or another Boost.Regex user built
with an older standard. `boost::rational` (37) and `boost::operators` stay.

### Phase F3: types that cross serialization and SWIG

**DONE 2026-12-31** (progress log of that day). The text below is the plan as it was.

`boost::optional` → `std::optional` (18 uses in 7 files), then `boost::array` → `std::array` (9 in 6), each
against the golden archives. Write golden archives with the `boost::` types before converting. The typemaps came
with F0 step 10; the Boost #319 workaround in `serialize_shared_ptr.h` is needed as soon as a `std::optional` is
serialized; always include `boost/serialization/array.hpp`. A returned `std::array` becomes a numpy array in
Python: record it.

**From geocal's Phase 4 (2026-11-15; §13.5), and measured here on 2026-11-16.** geocal's section had been
one paragraph taken from the skeleton and was rewritten into steps after measuring; do the same check here
before starting. Measured: `boost::optional` 20 uses in 10 files, `boost::array` 10 in 7, of two types:

* `boost::array<double, 7>` (`solar_distance_param()`, a pure virtual of `Constant`, returned by value): the
  skeleton's `double` typemaps exist for sizes 3, 12, 14 and 20 only, so size 7 is added.
* **`boost::array<boost::rational<int>, number_base_unit>`** (`Unit::base_unit_powers`, serialized, and a
  `%python_attribute`): the `std::array` typemaps go through numpy, which can't hold a
  `boost::rational`. This is the same shape as geocal's `array<AutoDerivative<double>, 3>`, which the
  skeleton never had. geocal's answer was SWIG's own `std_array.i` with a `%template`, which takes a list
  or tuple and returns a tuple. Decide the same way here and record what Python gets today (FT3(g)).

What geocal found doing it:

* Both serializers write the same layout (Boost 1.84 and 1.92): `optional.hpp` has one implementation and
  class version 1 for both `optional` types; `std::array` and `boost::array` both write `elems`. The golden
  archives read and rewrote byte for byte.
* **Before starting, golden entries for the cases the corpus lacks**, written with the `boost::` types:
  an empty and a set optional of each element type, each serialized array type.
* The C++ change was `sed` plus clang-format in both cases (no `.get()`, `boost::none`, `get_value_or`,
  `assign()` or `c_array()` in use there; check here). The array headers and `.i` files change in one
  commit, since they have to agree. `boost::array::size()` is static and `std::array`'s isn't, which
  uncovered one warning.
* **clang-tidy models the `std::` types and didn't model Boost's**, so the lint run after the change is a
  new check of old code: `bugprone-unchecked-optional-access` found a real bug (only the first of several
  optionals was checked before all were dereferenced). In tests, `*opt` and `opt.value()` are "unchecked"
  to it (it doesn't see `BOOST_REQUIRE` as a guard); use `opt.value_or(...)`.
* The array property setter: a wrong length is a `ValueError` and leaves the property as it was (it was a
  `RuntimeError`); the message names both sizes. This is in the shared rules now (geocal `21bb3ae3`).
* Members that were plain SWIG members holding an array became copies returned as numpy arrays; the API
  snapshot shows it, and it goes in the release notes.

### Phase F4: `std::shared_ptr`

Before starting: all tests pass under SWIG; F0 step 8's Python results are recorded; the golden shelves with
Python subclass objects exist; **the F5 rehearsal (F5 step 0) has shown the bindings can follow quickly**.

**Also before starting, from geocal's Phase 5 (2026-11-16; §13.5).** geocal checked every statement its plan
made about the build in the window and found seven wrong or missing. The same check here, by trying:

* **`BUILD_PYTHON_BINDING=OFF` really gives a working C++-only build**: configure a new build directory
  with it and run `ninja all`, `ninja test_all`, the `unit/` ctests, `check_all.sh` in its C++-only mode,
  the golden check, lint and coverage. geocal's C++-only coverage run still did an install, and its
  "no SWIG" configure option did not do what the plan said. framework's wrappers are generated, not
  committed, so geocal's worst case (the first build rewriting every committed wrapper) can't happen.
* **List what the C++-only build doesn't compile**: headers and sources that only the SWIG module compiles
  (`swig_rules/lib/python_lib_init.h`, the director headers, and C++ written inside `%{ %}` blocks of `.i`
  files, such as `PythonFpLogger` in `fp_logger.i`; `SWIG_EXTRA_SOURCE_FILES` are in `librefractor` and so
  are compiled). The script must still be pointed at them, and nothing checks them until F5. No C++ outside `lib/` and the tests
  was found on 2026-11-16 (no programs in `bin/`).
* **The environment keeps the last installed framework** (the conda `refractor-framework` package, or an
  earlier `ninja install`), so pytest and refractor-muses go on "working" against the old library. Don't
  read any pytest result in the window; `ninja python_test` and `ninja all_test` install first and are
  not run.
* **Coverage in the window is compared with a C++-only baseline** taken before step 1: geocal's total
  dropped by the header lines compiled only into the wrappers (89.0% became 90.4% with the same covered
  lines), so the number is not comparable with the full one.
* Tag the last SWIG commit `swig-final` and keep its build (F0 step 8). The last backport batch, if any,
  goes before step 1 (F0 step 9a; since 2026-12-07 its better place is before F1 step 2b and Phase FD
  reshape the classes, §4).
* **Phase FD is finished and reviewed** (added 2026-12-07): every design change that alters a C++ signature
  or a class layout is in before the pointer script runs, the fixtures and golden archives have been
  regenerated for the last time before the window, and the `.i` files are the API 2.0 means to have.
* The dry run of the script over `lib/`, `swig_rules/lib` and the tests, and the count of what it reports.
  geocal: 4,945 changes in 479 files, one line for a person, one missing include (`<vector>`, which a Boost
  header used to bring in), no build error afterwards. The script handles no `scoped_ptr`, `using boost::`
  or unqualified names: count those here first.

1. `../cxx-python-skeleton/script/boost_to_std_ptr.py --dry-run`, then for real: about 2,850 `shared_ptr`
   uses in the library and tests, `weak_ptr`, `make_shared`, `dynamic_pointer_cast`. Fix what it reports and the
   standard includes Boost's headers used to bring in.
1a. `modernize-make-shared` (moved here from F1 step 5): once the script has made the pointers `std::`,
   `script/run_clang_tidy.sh` should report the `shared_ptr<X> p(new X(...))` and `.reset(new X(...))` sites
   (336 in the library and about as many again in the tests; check that it does); apply its fixes in their own commit. It skips private constructors.
   geocal (2026-11-16): the check takes only the sites whose pointer type is `X` itself, 371 of about 850
   counted, so expect fewer than 336. It inserts `#include <memory>` with a stray blank line; remove those.
   Run the check alone, export per file, apply in one `clang-apply-replacements` run (headers are edited
   once). The full lint afterwards found one `readability-redundant-smartptr-get`.
1b. **The RT interface templates** (F1 step 2a's rule): `boost::shared_ptr` → `std::shared_ptr` in the
   templates and in `variable_wrappers.py`, regenerate, and `check_rt_interface.sh` agrees with what the
   script of step 1 made of the generated files.
2. **Apply the skeleton's S4 change (`760c38d`) to framework's copy; don't copy the skeleton's current
   files** (geocal, §13.5): framework's `swig_rules/lib` comes from `277b657` (F0 step 10), which is before
   S4, and the skeleton's current `serialize_shared_ptr.h` includes `director_hook.h`, the nanobind era
   hook. The change is: `serialize_shared_ptr.h` (same archive form: `px`, version 1, `track_never`;
   `BOOST_SP_NOEXCEPT` → `noexcept`, `<memory>`) and
   `null_deleter.h` (aliasing `to_ptr` and `const_pointer` from a `shared_ptr<void>`). Take the skeleton's
   test `observer/shared_from_this_owner` first and see it fail: before the change, `to_ptr` on an object
   no `shared_ptr` owns sets its `weak_this`. Then change `Observer::this_obj` and
   `CacheInvalidatedObserver::this_obj_` to match. `absco.cc` uses `to_ptr(const_cast<Absco&>(*this))` twice:
   check those against the new `to_ptr`.
3. `GenericObject : std::enable_shared_from_this<GenericObject>` (needed by F5; adding it here lets the C++
   tests prove `shared_from_this()` never returns a non-owning pointer).
4. **Lua**: the `REGISTER_LUA_*` macros name `boost::shared_ptr< X >` as luabind's holder type. Change them to
   `std::shared_ptr` and include `luabind/std_shared_ptr_converter.hpp` (the Oberon00 fork has it). The
   requirement is only that the Lua build compiles (§15.6); whether the converter behaves correctly at run time
   with `enable_shared_from_this` on a virtual base is not something this plan has to prove. If it can't be made
   to compile without changing luabind, stop and ask (§15.4).
5. Observer lists as `std::vector` (optional; Boost writes a `std::list` and a `std::vector` the same).
   geocal skipped it as tidiness only, but geocal doesn't serialize its observer lists; framework does, so
   if this is done the golden archives are the check.
6. Acceptance: the C++ tests (through `ninja test_all` and the `unit/` ctests only), the golden archives load
   and rewrite byte for byte (the skeleton kept the `px` form through this change, so a difference here is
   unexpected; examine it, though it is not forbidden), **the 30 test files that read the `.bin.gz` fixtures still pass unchanged**, ASan
   clean. The SWIG targets are off (`BUILD_PYTHON_BINDING=OFF`); `check_all.sh` runs in a C++-only mode.
   A golden update is not expected to be a no-op for the machine-dependent entries (F0 step 6): geocal's
   three fitted archives came out different, and the build from before the conversion wrote the same new
   bytes, so the cause was the environment. Check that way before blaming the conversion.

Nothing else lands on `develop_2_0` between F4 and F5. Both are done on `develop_2_0` itself (§0: no side
branch). Don't install an F4 build into an
environment whose SWIG module comes from another build: `_swig_wrap.so` then fails at import with an undefined
`FullPhysics::` symbol (`AGENTS.md`). Use a build directory with its own prefix, or remove `framework_swig/`
from the prefix first.

### Phase F5: nanobind

**From the 2026-11-24 sync:** the §13.6 rows marked F5 apply to this phase.

Details of the design are in §6. Steps:

0. **Rehearsal, before F4 starts.** On a throwaway branch that is never merged: run the pointer script (it is repeatable), copy the
   rules library, run the converter over all 302 `.i` files, and get as far as a module that imports and passes
   FT3(d). The purpose is to find what the converter can't do, size the hand work, and decide the order of the
   real run. Feed converter gaps back to the skeleton (§11). The rehearsal's hand-converted files are kept and
   reused.
   **State of the converter on 2026-11-16** (skeleton `11b4d01`, after the work done there for geocal;
   run into a scratch directory): it still doesn't get through framework's files. It stops reading
   `fp_logger.i` (a class defined inside a `%{ %}` block), and with that file left out it reads the
   other 301 and then stops while writing, after 34 modules (`ClassInfo` has no `nb_base` for some
   class). geocal's first run was in the same state: 5 of 227 files stopped it, and once it ran there
   were 604 `HAND CONVERT` marks in 214 files, most of them constructs it didn't know, not hand work.
   After two commits in the skeleton it was 77 marks in 34 files. So **the first step of the bindings
   work is in the skeleton, on the converter, and it can start now** (skeleton P5 step 1): a dry run
   takes seconds and needs nothing from FT or F0.
   **State on 2026-11-23 (skeleton P5 done, `150ba1ab6` here):** the converter runs over all 294 files (the
   302 less the eight generated RT interface files) in 28 s with no failure: **99 `HAND CONVERT` marks**
   (`%pythoncode` 41, `%extend` 33, a name bound twice 9, `%{ %}` code 4, `%typemap` 3, others 9) and
   **19 known problems it doesn't mark**, all the same one: `print(std::ostream&)` overridden in a director
   class (Python overrides `desc()` instead). One class had been lost without a mark before
   (`StateMappingAtIndexes`, after a `%feature("pythonprepend") ... %{ %}` with no `;`); the converter now
   checks that every class declared in a file was read. It has `--summary` and `--dry-run`, and 52 tests
   with frozen output. So the rehearsal starts from a converter that works, and its hand work is about a
   hundred places. Also measured there, for §6.8: 300 synthetic binding files in one module.
   **Two converter bugs geocal found after its conversion (2026-12-06, §13.10), both of which hit framework:**
   it drops `FORCE_COPY` on constructors (it turns it into `.copy()` for methods, but its constructor path
   only renames the parameter), so geocal's `AutoDerivativeDouble` and `ArrayAd` constructors had aliased
   the caller's numpy array since the first conversion; and it binds a constructor taking `T&` to a
   temporary. framework has five `.i` files with `FORCE_COPY` on constructors (`spectral_range.i`,
   `spectral_domain.i`, `array_with_unit.i`, `auto_derivative.i`, `array_ad.i`) and
   `AutoDerivativeRef(T& V, blitz::Array<T,1>& FORCE_COPY)` in `auto_derivative.i:16`. geocal fixed its own
   copy of the converter and did not push it: get the fix into the skeleton's `i_to_nanobind.py` (with a
   frozen-output test) before the rehearsal, and FT3(g)'s `FORCE_COPY` test is the check afterwards.
   **Done in the skeleton (`a65cc4a`, 2026-12-12, §13.11):** `FORCE_COPY` on constructors
   (`i_to_nanobind.py:2129-2135`, geocal NB3) and `override_arg` (`cxx_python_rules_nb.h:800`, NB2); the `T&`
   constructor part not found as a separate item there (not verified). Nobody
   had read the converter's source before geocal's fresh review: have a reader go through it once, for
   what else it drops without a mark.
   **A slice of the rehearsal is brought forward to Phase FD** (FD0, Q36): the state mixin against a held
   parameter block, on a throwaway branch, **only if the skeleton sample before FD shows the mixin can't be
   bound acceptably** (ruled 2026-12-07). And the rehearsal runs on the tree as FD left it, so the `.i`
   files it converts already have the final API.
   **Checked in the rehearsal, from the sitting (2026-12-07):** the defects geocal's §10
   (`code_quality_followup_lessons_for_framework.md`) lists in the shared rules library, none checked in
   framework's copy yet, each with a test in framework's bindings: `None` inside a list argument (it becomes
   a null pointer: bug 33's sibling in the shared caster), a member returned by value reaching Python as a
   view, a writable view from a `const vector<shared_ptr>&` getter, a trampoline override name Python can't
   define, an `int*`/`double*` output buffer bound directly, a Blitz member shared between copies, and a Python subclass
   that can't raise the library's own "expected failure" exception (C++ callers that catch the C++ class
   don't catch the Python stand-in; where a virtual can fail in an expected way the subclass writes the
   optional-returning form); and whether
   nanobind accepts a plain integer for an enum argument (DR28).
   **Added 2026-12-18 (rulings on handoff questions 61 and 63, §0):** (i) the repr of the classes that aren't
   value types or small is the first line of their print: the rehearsal looks at what those first lines say for
   the sample's classes and over `lib/` (a class whose first line is only a title may want its name instead),
   whether any `print` computes something expensive or can throw, and whether the helper is framework's own or an
   option asked of the rules library's `printable`; (ii) whether the OSS classes become always compiled and bound,
   throwing without the library (geocal's rule for optional libraries), decided together with which build makes
   the API snapshot that FR item 7 freezes: an OSS build has more names than a plain one.
1. **Copy** the skeleton's current `cxx_python_rules/` (diffed, not blind: geocal found the copy would have
   undone fixes made in its own copy of the rules, so fixes made here since F0 step 10 go into the
   skeleton first), its `cmake` pieces, and the Python
   support files; delete `swig_rules/include` and the SWIG helpers. Add `nanobind` to the
   supplement's environment and to the recipe. No `mdspan` package (§7); if the Kokkos one is ever needed, the
   skeleton pins the snapshot `0.6.1.dev20260223`, not `0.6.0`. Pin nanobind: the forked caster has a `static_assert` on its version.
   ~~**geocal's copy of the rules library is ahead of the skeleton's again (2026-12-07, §13.10)**~~ (its group 1
   fixes pass value classes to Python overrides by copy, `override_arg`, and give a band returned to Python a
   `keep_alive`). **Overtaken (2026-12-12, §13.11):** the skeleton has geocal's batch (`a65cc4a`, `d75aa3e`,
   `17ae028`) and its `cxx_python_rules` equals geocal's except `__init__.py`. **Copy from the skeleton at `17ae028`
   or later, after the maintainer's push,** by `diff -r` against geocal's too. What the copy brings and what
   framework does with each: the exception classes (step 5a); `keyword_names.py`, `check_keyword_names.py`,
   `rename_keywords.py` and the converter's `--keyword-table` (step 5a, DR29 (b)); `None` in a list only for
   `.none()` arguments (BA6, step 5); a by-value array that shares its block copied (BA8, `blitz_array.h`); copy by
   dynamic type for value hierarchies (`CXX_PYTHON_RULES_VALUE_HIERARCHY`, with `check_trampolines.py`, which
   wants a by-value class parameter `const`; step 4); the `_v_` hook (step 5a, DR33); the director archive form tag
   (W1, step 8); `extra_python_init.py` once with its own globals (PY23; F1 step 14 adds the opt-in); and **the
   rules library version** (`CXX_PYTHON_RULES_VERSION` 2, `nanobind/cxx_python_rules_version.h`), checked in every
   module at import from `init_statics()` (`type_registry.h:113-119`): with gcc a check in a function-local static's
   initializer runs once per process (the statics are `STB_GNU_UNIQUE`), so per-module work goes in
   `init_statics()`, and a second module without `init_module` calls it. The registry's key has the project's
   namespace, so the check is among one project's modules and those built downstream of it.
   **From the sync of 2026-12-18 (§13.12):** copy from the skeleton at `a75abcb` or later (geocal's and the
   skeleton's trees are the same, the rules version is still 2). Since `17ae028` the copy also brings: **the
   value type support** (`lib/value_type.h`, `nanobind/check_value_types.py`; step 0's survey gives the
   `is_not_value_type` list, starting with `ArrayAd` and `ArrayAdWithUnit`, §0 and
   `geocal_c7_value_types_read_2026-12-15.md`), with its rule that in a hierarchy of value classes all have a copy
   rule or none (the sweep fails otherwise; give it every module at once, since it finds `_cxx_bases` names only
   in the modules it is given), and **no help from the converter** (`i_to_nanobind.py` writes no
   `register_value_type` or `register_not_value_type`; a to-do in geocal); `GenericObjectMap` version 1 in the
   sample (framework keeps its own map: nothing to do while no type moves); **`finish_module(m, leak_warnings)`,
   called last in the module**: it sets the module's `__all__` at run time (mypy doesn't follow `__all__ +=
   module.__all__` in an `__init__.py`, which F1 step 14's explicit import block already avoids) and nanobind's
   leak report, which is one switch for the whole process (`CXX_PYTHON_RULES_LEAK_WARNINGS=1` turns it on);
   `printable`'s `__repr__`, `value_equality` and `unpackable` (step 5a); a read error that says an archive was
   written by a newer library. **And a `rules-sync` step in `check_all.sh` from this step on**, as geocal's
   (`diff -r -x __pycache__ -x .ruff_cache -x .mypy_cache` of its `cxx_python_rules` against the skeleton's,
   skipped when the skeleton isn't on the machine), so the copies can't drift between syncs.
2. **Extend the converter** (in the skeleton, with samples and tests there) for framework's vocabulary:
   `%fp_shared_ptr`, `%base_import`, `%fp_director_serialization`, the `_abstract`, `_derived`, `_nonconst` and
   `_derived_nonconst` attribute macros (all are `_v_<name>` virtuals plus a property),
   `%python_export`, a rule for `%sub_state_virtual_func(T)` (below), class-scope enums
   (`Pressure::TypePreference`; 14 enums in 13 files, used from Python as class constants), `%rename`,
   `%nodefaultctor` (55), `%feature("notabstract")` (about 33), `%pythoncode %{ ... %}` blocks. Whatever it can't convert it must mark
   `HAND CONVERT` and count. **State on 2026-11-12 (skeleton P5):** the converter aborts on framework's
   files; it turns `%python_attribute_derived` into a plain property whose `_v_<name>` a Python subclass can
   no longer override, and drops `%rename` (five real uses) with no mark, so silent drops are counted as
   well as `HAND CONVERT`. No general `%define` expander. `%array_ad_template` and
   `%map_interpolate_template` are used only in the files that define them, which are hand conversions.
   **`%sub_state_virtual_func` is different:** it is defined in `sub_state_vector_array.i` and used in 13
   other files, the `*ImpBase` director bases among them, so the converter gets a specific rule for it (each
   use becomes a call to the binding function template of skeleton P6, plus the trampoline piece). `template<>`
   specializations and `%set_output` occur only in files that are hand-converted anyway. A pure virtual
   taking a reference, and a non-const reference to an unbound type in a director virtual, are converted
   wrongly or not at all today. Overrides with several arguments where Python
   changes one in place (`apply_effect(Spectrum&, ...)`, `state_vector_name(..., blitz::Array<std::string, 1>&)`)
   need a form of the override macro the rules don't have yet (skeleton P6).
   **Since then (skeleton `70d612f`, `11b4d01`, for geocal):** the converter knows enums (`nb::enum_`,
   values also class attributes), `%rename` in all four forms, `%define` expansion, `#if`/`#ifdef` as
   SWIG decides them, `%pythoncode %{ %}`, `%feature("notabstract")`, operators, public data members,
   templates with several and non-type parameters, `.none()` for a null pointer default, import cycles;
   and the rules have `CXX_PYTHON_RULES_NB_OVERRIDE_REFS` and `_PURE_REFS` for an override that takes a
   reference to a bound class among other arguments. **Since 2026-11-23 (skeleton P5 steps 3 and 4, P6):**
   the `_derived` attributes are converted as `_v_<name>` with a property and a trampoline override that is
   pure only where the nearest declaration is `_abstract`; a non-const reference to an unbound type in a
   director virtual gets the new `CXX_PYTHON_RULES_NB_OVERRIDE_INOUT`; `%sub_state_virtual_func` needs no
   rule of its own (the `%define` expansion puts its virtual functions into each `*ImpBase` class, which is
   the shape of the skeleton's `sub_state_sample_nb.cc` written out per class); any `*shared_ptr` macro
   and `%nodefaultctor` are handled (`%python_export` isn't in the skeleton's list: check it in the
   rehearsal). `%pythoncode` stays `HAND CONVERT` on purpose (§6.4).
   So this step is done except for what the rehearsal finds. Check each item of the list above against that
   before working on it; framework's own macros (`%fp_shared_ptr`, `%fp_director_serialization`, the
   attribute family, `%sub_state_virtual_func`) were still to do on 2026-11-16 and are done now (above). geocal's exception classes came out as
   classes with `Exception` as a nanobind base (exceptions are registered, not bound): look for the same.
2a. **The RT interface bindings come from the generator, not from the converter** (§6.6). The eight
   generated `.i` files (6.1k of the 18.7k lines of `.i`) are left out of the converter's run. Their
   `.i` templates are replaced by nanobind templates in the table form: one line per field, expanded by a
   C++ template or macro kept beside the rules library, in place of one hand-shaped block per field. The
   rehearsal (step 0) writes that form for one type (`Lidort_Modified_Boolean`) and one master
   (`Lidort_Lps_Masters`) first, to settle its shape and to check the array caster on a column-major view.
   The Python names don't change. The FT test that reads every attribute once (FT3) is the check that no
   field was lost.
3. **Generate**, keep the pristine output in one commit, then hand-fix: 22 `%extend`, 28 `%pythoncode`, 11
   `%typemap`. The skeleton's hand changes were 92 of 2,327 lines; expect a larger share here.
4. **Trampolines** for the classes DR10's rule names (step 5a; ruled 2026-12-07), not for every one of the 51
   SWIG directors (`LuaCallback` is not bound at all, §0), with `CXX_PYTHON_RULES_NB_OVERRIDE_REF`
   for overrides that take a reference to a bound class (the observer callbacks whose `T` is a class; for the two
   whose `T` is a `shared_ptr` or a vector of them the macro as written is wrong for the `shared_ptr`: the skeleton's `observer_nb.h` now passes it with `NB_OVERRIDE_NAME`, and an opaque vector by reference, P6 item 1, §6.4), the non-virtual dispatch
   lambda for each bound virtual, no `nb::new_` for director classes, and
   `CXX_PYTHON_RULES_NB_DIRECTOR_SERIALIZATION` for the 48 that had `%fp_director_serialization`.
   **From the sync of 2026-12-12 (§13.11):** a guard that every trampoline overrides every virtual of its class
   and bases, or lists it with a reason, failing on a stale entry and on a parse that finds too few (geocal's
   `script/check_trampoline_overrides.py`, `92d0364b3`, in its `check_all.sh`); and **one conformance suite per
   `ImpBase` family** (geocal's `with_parameter_conformance_test.{cc,py}`: a Python subclass of each trampoline
   class overriding only the `_v_` hook, seen from C++). geocal's DC5 is the case it caught: a subclass that
   overrode only `_v_parameter` gave C++ an empty `parameter_with_derivative` (fixed in `c059233a3`). framework has no
   such pair by name (no `*_with_derivative` virtual in `lib/Interface`, grep 2026-12-12); a virtual whose base
   implementation calls another virtual that Python may override alone gets the same contract test (FT6 now where
   the SWIG director allows it, otherwise here; listed when the suites are written). Until F5, bug 107's scan (SWIG-era virtuals not declared to
   SWIG) could be a committed script in `check_all.sh` instead of a one-off: question 57 (with handoff question 30).
   **From the sync of 2026-12-18 (§13.12):** geocal's guard tells overloads apart by their parameter types (by
   count it had merged two overloads of one name), puts the arguments into template bases (`Printable<T>`), and
   its accepted list is strict (an entry the trampoline overrides fails); the header parse is its
   `script/cxx_virtuals.py`. The conformance suites have a registry rule (a class whose table instance has
   nothing to probe gets a hand-made instance, or a reason) and a strict expected-failure list. For a batch that
   changes a class family's interface, geocal's `script/dump_python_interface.py` (every
   public and `_v_` name of a class family with its signature lines, no doc text) is diffed by hand before and
   after: it shows a lost method or an overload hidden by another. No check runs it there.
5. **The `None` audit.** The converter adds no `.none()`. Add it by hand where C++ accepts null: the
   `shared_ptr` parameters that default to `NULL` or an empty pointer in the headers (`absorber_vmr_level.h`,
   `solar_reference_spectrum.h`, `hres_wrapper.h`, `l_rad_rt.h`, and more to be listed), and where framework's
   Python or refractor-muses passes `None`. Everywhere else `None` becomes a `TypeError`, and the C++ function
   checks its pointer and throws. **This is bug 33's fix** (DR32, ruled 2026-12-07: SWIG accepts `None` for any
   pointer and C++ aborts or crashes; the `TypeError` names the argument), with FT7's subprocess tests turned
   into ordinary ones.
5a. **The binding-side API items** (added 2026-12-07; the review's rows marked F5, **all ruled at the FT2
   sitting the same day**, round 5 for most; the review's table, last column, has each). These are decided
   before step 3 generates, because several are converter rules, and they are what makes the Python API of
   2.0 better than a transcription of the SWIG one:
   * **The `rf.heritage` submodule (decided 2026-12-07, §0).** The classes of `lib/Heritage` are bound into
     `refractor.framework.heritage`, not the top namespace, and Python code of that kind lives in the
     `heritage` subpackage; each moved name is a line in §6.9. nanobind makes a submodule with
     `def_submodule`; the stubs and DR34's namespace list follow.
   * **Which classes get a trampoline (DR10, Q37; ruled 2026-12-07, not as proposed that morning).** Counted
     at the sitting by an AST scan of every Python subclass, chains followed: 51 directors today, 19 used by
     refractor-muses, 4 only by framework's Python, 5 only by framework's tests or examples, 23 by nobody.
     **The rule: a trampoline for**
     1. every class a Python class subclasses today (the rule's exceptions are in the "no trampoline" list
        below: `DirectorExample` and `LuaCallback` are subclassed by framework's tests only);
     2. **every `ImpBase`**, the base most objects were meant to use: the directors of today
        (`AbsorberVmrImpBase`, `AerosolExtinctionImpBase`, `AerosolPropertyImpBase`, `PressureImpBase`,
        `TemperatureImpBase`, `XSecTableImpBase`, `IlsImpBase`, `SampleGridImpBase`, `SpectrumEffectImpBase`,
        `ObservationSvImpBase`, `GenericStateImpBase`, the merged RT base below) with
        `SubStateVectorArray<InstrumentCorrection>`, **and three new ones: `GroundImpBase`,
        `StokesCoefficientImpBase`, `RayleighImpBase`** (the last is called per wavenumber, so a Python one is
        slow: its documentation says so); not `OpticalPropertiesImpBase`, which becomes the concrete class of
        DR16 (FD5). For `Temperature`, `AerosolExtinction` and `AerosolProperty` the `ImpBase` is the only
        director there is, so the usage rule alone would have made them impossible from Python;
     3. the named extension points `StateVectorObserver` (the one base that lets an observer name its state
        elements), `InstrumentCorrection`, `IlsFunction`, `GasAbsorption` with `Absco`;
     4. the Stokes vector observer (DR9).
     **No trampoline (13):** `Pressure`, `XSecTable`, `Ils`, `SampleGrid` (their
     `ImpBase` is the extension point; a stateless Python class uses it with an empty coefficient array),
     `Absorber`, `Instrument`, `Level1b` (covered by `Level1bSampleCoefficient`),
     `GenericObjectWithCloudHandling`, `OutputDouble`, `OutputBlitz1d`, `OutputBlitz2d`, `DirectorExample` (the
     rules library's sample in its place), `LuaCallback` (not bound at all, §0). **Deleted:**
     `Observer<NamedSpectrum>` and `Observable<NamedSpectrum>` (the form by reference: no class notifies
     through it; the pointer form and the vector form are the live ones). One trampoline is about 4 lines per
     virtual plus a test: a minimal Python subclass of each, printed and pickled (geocal's §10). The list
     decides step 4's size and FT3(e)'s; `StokesCoefficientImpBase` is not a SWIG director today and `Absco`
     is subclassed (refractor-muses' test support), corrections to the review's text.
   * **A Python class implements only what its interface needs** after FD4 and FD5: the trampoline of the
     Python-subclassable RT base has `reflectance` (and nothing about Stokes vectors or the state vector),
     `ForwardModel`'s has `num_channels`, `spectral_domain` and `radiance` (`setup_grid()` is a deprecated
     non-pure no-op for one release, DR13). A pure virtual left undefined
     raises an error naming the class and the function when it is called, not at construction, since
     refractor-muses constructs such classes today (§3.3); a test pins the message.
   * **One Python-facing RT base (DR11, its F5 part):** `RadiativeTransferRetrievable` and
     `RadiativeTransferImpBase` become one base a Python class can derive from without state plumbing, and
     `reflectance_ptr` goes (it exists because SWIG can't return a `Spectrum` by value from a director, which is
     why this is here and not in FD4). refractor-muses' two Python RTs rename their base and delete four stub
     methods (§9).
   * **`Absorber`, the two parts left from DR17:** the two density functions (`total_air_number_density_layer`,
     `gas_number_density_layer`) off the interface, with an explicit provider for `RamanSiorisEffect` and the
     output, and an `AbsorberImpBase` for what `AbsorberAbsco` and `AbsorberXSec` duplicate. At this step and
     not before, since refractor-muses overrides the first for the Raman effect and uses the second
     (`muses_optical_depth.py:78,98,135`).
   * **`StateMapping` from Python (DR22, its Python side):** the mappings accept numpy arrays (the eight
     wrappings in refractor-muses' `retrieval_array.py` become unneeded).
   * **Keyword names and `None` (DR29 (b), DR32, Q39; ruled 2026-12-07).** Every bound function **and
     constructor** takes keyword arguments; positional calls are unchanged. Today an overloaded constructor
     takes none (`rf.DoubleWithUnit(V=1.0, U="m")` is a `TypeError`), and SWIG already exposes keyword names for
     functions that aren't overloaded, but no caller in framework or refractor-muses uses one, so the names are
     free to change. **The names are lower snake case by a converter rule** (`Spec_index` in C++ is
     `sensor_index` in Python after FD8; `Value_units` is `value_units`; about 44% of C++ parameter names are
     capitalized), C++ parameter case left alone. **One decision for both libraries** (geocal's review of
     2026-12-07 recommends the same): the rule is in the shared rules library's README and converter, so it is
     not a framework-only option of the converter, as this said before the sitting. **`None` only where C++
     accepts a null** (step 5, bug 33), so `super().__init__(coeff)` against `super().__init__(coeff, in_map)`
     needs no branch downstream; a `TypeError` naming the argument elsewhere. **No options struct for the RT
     source flags** (it would change six constructors and break 3 refractor-muses call sites:
     `refractor_fm_object_creator.py:939-940, 990-992`, `tests/refwrapper_lite/simulation.py:344-345`);
     instead **each flag has one name across the six RT classes in the bindings** (`do_solar_sources` and
     `do_solar` are one meaning), which changes no C++.
   * **Enums (DR28, the binding part).** Every enum bound as a real enum (`nb::enum_` with arithmetic
     comparison), the values also attributes of the class (`rf.Pressure.DECREASING_PRESSURE` keeps working and
     still equals its `int`; refractor-muses' uses, 28 lines in 13 files, unchanged); no enum constant at the package's top level.
     Whether nanobind accepts a plain integer for an enum argument is checked in the rehearsal (step 0); what
     it does then is the behaviour (the proposal "rejects a bare out-of-range integer" waits on that check).
   * **Value types (DR31; ruled 2026-12-07: at this step, with one fix now).** The scalar and unary operators
     and the comparisons that fail today (run at the sitting: `Unit / 2.0`, `2.0 / Unit`, `Unit ** 0.5`,
     `DoubleWithUnit * 2`, `-d`, `abs`, `<`, `float`), on `DoubleWithUnit`, `Unit`, `ArrayWithUnit` and
     `AutoDerivativeDouble`, `__repr__`, pickling for `AutoDerivative` (with `copy.copy` and `copy.deepcopy`
     of `AutoDerivativeDouble`, bug 32's part that F0 step 9 doesn't take), and **a written rule for `==` and
     hashing** (`DoubleWithUnit` is mutable, so a value `__eq__` removes its hash; `AutoDerivativeDouble ==`
     compares the value only today; `DoubleWithUnit ==` is identity though C++ has `operator==`).
     **Reverse division was fixed in F0 step 9** (bug 25); the Python 2 names `__div__` and `__rdiv__` went in F1 step 2b (DR6).
     **`np_to_array_ad` is folded into the new `rf.ArrayAd(value, jacobian)` factory**, beside
     `rf.ArrayWithUnit(...)`; the factory also accepts a sequence of `AutoDerivative` (refractor-muses' 37 calls
     are the value-and-Jacobian form), and the separate name goes; bug 26's caller moves to it. `__len__` and
     negative indexes on `ArrayAd`, with **the index check written again in the binding** (DR27: it was in the
     `%extend` functions of `array_ad.i`, F0 step 9). The per-rank class names stay (§6.5). `==` changing from
     identity to value is the one behaviour change: listed in §6.9.
   * **Properties (DR33; ruled 2026-12-07, both parts).** (1) A written rule in `AGENTS.md` (a zero-argument
     const accessor that is cheap and can't fail is a property; anything that computes, can throw, or takes an
     optional argument is a method), applied as each binding is written; **an existing name is converted only
     where refractor-muses doesn't use it**, each changed name in §6.9 (1,364 `%python_attribute*` uses in 178
     `.i` files). (2) **The check, in the shared rules library, at class definition:** a Python subclass that
     defines `name` where the base dispatches `_v_name` to Python raises, saying to define `_v_name` (today
     such an override is silently never called; bug 34, fixed in F0 step 9, was the live case). **Only for
     names a trampoline dispatches** (`director/oss_forward_model.py:50` defines a non-virtual property
     `spectral_grid` under the plain name, rightly, and tropomi uses that class). **`sub_state_identifier`
     stays undispatched**, as under SWIG, so refractor-muses' two classes that define it under the plain name
     need no change. `_v_<name>` stays as the override hook (21 overrides downstream). geocal's review takes the
     same check.
   * **From the sync of 2026-12-18 (§13.12), for this step.**
     **`__repr__`:** the rules library's `printable` now gives every printable class `<Name: text>`, `text` being
     the whole of what `str()` gives. Under SWIG the classes have Python's default repr; many framework prints
     are long and nested (53 files in `lib/` use `OstreamPad`), and a repr is taken unasked (a debugger, pytest's
     failure report). **Ruled 2026-12-18 (handoff question 61): the whole print for the value types and small
     classes, the first line of the print for the rest**, the line between them settled at step 0's rehearsal. A later `def` of `__repr__`
     doesn't replace it (nanobind chains a second definition behind the first): assign the attribute, after
     `printable`. A repr shows everything `==` compares (geocal's planet types printed alike while unequal).
     **DR31's rule for `==` and hashing has its helpers:** `value_equality` (`__eq__` and `__ne__` from the C++
     operator, `__hash__ = None`) and `unpackable` (`__len__`, `__iter__` and a one-line repr, deliberately no
     `__getitem__`: numpy would take a list of such objects for a sequence of sequences). A type that becomes
     unpackable lets old code run wrongly instead of failing (geocal: `ic, ok = f(...)` then unpacked the
     coordinate): where a return changes shape (step 12), the upgrade guide's checklist greps for the old form.
     **The class creation hook** (DR33's check), and any deprecation warning from Python, warns through
     `warnings.warn(..., skip_file_prefixes=(<package dir>,))` (Python 3.12; the floor here is 3.13), not a fixed
     `stacklevel`, which pointed into geocal's own file once two hooks were chained; the test asserts the
     warning's file name. A hook that has to tell a bound class from a Python one can't go by `__module__`
     (geocal's does, and takes a class bound by another nanobind module for a Python one); the rules library
     sets no marker on every bound class (`_cxx_generic_object` only on `GenericObject` classes), so ask for
     one in `register_type` if a framework hook needs the test.
     **Enums (DR28), what `enum class` broke in geocal** (41 enums, its step 10c; the compiler found every
     place): a value kept in an `int` array or field, a Blitz index, `os << value` (exception messages,
     `BOOST_CHECK_EQUAL`: a template `operator<<` for scoped enums in the test support header), an
     `nb::overload_cast` on a function that gained an overload, and `using enum` not allowed for a member enum of
     a class template (`static constexpr` copies instead). `nb::enum_` with `nb::is_arithmetic()` keeps `==`
     against integers. **A test that counts** (`len(names) == 14`) passes when a class is added: compare with
     the names parsed from the binding files. **Deprecated Python names (ruled 2026-12-18, handoff question 62): no
     general rule of keeping an old name for a release** (the names that go are rows of the upgrade guide, as
     before); framework gets its own warning class, a `DeprecationWarning` subclass that framework's own test
     run turns into an error (`pytest.ini`), for the deprecations that exist: DR13's `setup_grid()` and DR21's
     setter where they reach Python, and the two in the creators today (`factory/creator/value.py:18`,
     `instrument.py:80`), which can take it as soon as F1 step 14. **`rf.have_oss` (ruled 2026-12-18, handoff
     question 63):** a flag that says whether this build has OSS, used by the test markers in place of
     `hasattr(rf, "OssMasters")`, so a class missing for another reason fails instead of skipping. Lua gets no
     flag: it isn't bound (§0).
   * **Exceptions (DR30, Q40; ruled 2026-12-07, as a joint decision with geocal).** The subclasses F1 step 6
     adds (index, value, file) each derive from `RuntimeError` and from the matching Python class (`IndexError`,
     `ValueError`, `OSError`), registered with the rules library's **`exception_class<T>(m, "Name", doc, {bases...},
     Raise)`** (skeleton `a65cc4a`, geocal `7d9139202`; replaces `register_exceptions`, §13.11): the base with
     `{PyExc_RuntimeError}`, each subclass with `{base, PyExc_IndexError}` and the like; the list is kept in the
     project registry capsule the modules share, and **from the rules library's first push a change to the types
     in that shared list is a rules version bump** (its `nanobind/README.md`). Names as geocal's (its Q1, the
     maintainer, 2026-12-12): **the Python base takes the user-facing name** (geocal: `GeoCalException`, a
     `RuntimeError` subclass) and **the bound C++ class is `CppException`**. A Python subclass of a registered
     class reaches a C++ caller as its registered base. The default `Raise` throws `T(message)` when `T` has a
     constructor from `std::string`; without one the Python exception passes through unchanged, so F1 step 6
     gives each subclass that constructor. The
     backtrace an attribute, not part of the message. refractor-muses catches no framework exception, so
     nothing breaks. geocal's review recommends reopening its "`RuntimeError` as before" before either library
     freezes its API: that is with the maintainer for geocal.
   * **Creators that set attributes C++ never sees** (bug 28, DR7): `creator/forward_model.py:500`
     (`spectral_grid` on an `OssForwardModel`) and `creator/cloud.py:92`, fixed against the new bindings.
   * ~~**Constructors with long runs of flags (DR32),** if the options struct is taken: bound as a small
     class with keyword-only fields.~~ Not taken (2026-12-07): one flag name per meaning instead (above).
   * **Indexing follows Python** (the maintainer, 2026-12-13, triage T23, bug 16): `ArrayAd` (and through it
     `ArrayAdWithUnit`) counts a negative index from the end, as numpy and `ArrayWithUnit` do; an index outside
     -n to n-1, or the wrong number of indexes, raises `IndexError`. Tests for every rank, both ends, read and
     write. Until this step the SWIG `read`/`write` refuse a negative index (safe, `51cb6e7a`).
6. **Module and names.** One extension module, `refractor.framework_cxx._bindings`, built with
   `nanobind_add_module`; the binding files compiled **without** `-fvisibility=hidden` (director serialization
   needs it; nanobind's own source keeps it); one `init_<name>` per header, called base classes first, declared
   in one header. `refractor.framework` still re-exports everything, and `from refractor.framework import *`
   is tested (2026-12-07: everything but the `rf.heritage` classes, step 5a, through the head of the
   `__init__.py` F1 step 14 laid out; `make update-init` is rerun and its six tests pass). Rename `swig_shelve.py` → `cxx_shelve.py` and the macros (`SWIG_MAPPER_NAMESPACE` →
   `CXX_PYTHON_RULES_NAMESPACE`, and so on). Remove the old `framework_swig/` directory from the prefix before
   installing; the supplement's install target and the conda recipe both need that. Note `site-packages/refractor/`
   in the current environment already holds stale files (`framework/absco_aer.py` and others, `frameworkstubsoutofway/`).
6a. **The package layout and the pip build** (§0, §16.4), written with the new binding CMake, not after it:
   `[build-system]` becomes `scikit-build-core`, with the version read from CMake. **One layout for
   every form** (decided 2026-11-17, §16.1): everything is installed under the package directory
   `refractor/framework/`: the extension, `lib/librefractor.so`, the data, and the SDK
   (`include/refractor/`, `lib/cmake/Refractor/`). The extension's RPATH is `$ORIGIN/lib` plus the
   environment's `lib`. One CMake variable holds the package directory relative to the install root:
   `refractor/framework` under pip (`SKBUILD` defined, the root is site-packages), the environment's
   site-packages path under a plain CMake install. The install has two components, `python` (all that
   runs) and `sdk` (headers and the CMake package, on by default); scikit-build-core's
   `install.components` setting is what leaves the SDK out of the wheel (§16.5). Under pip `test_all`,
   the docs and the Lua check are not built. **SDK discovery** (§16.3): `get_cmake_dir()`,
   `get_include()` and `get_library_dir()` in `refractor.framework`, the first also as
   `python -m refractor.framework --cmakedir`, each with a clear error when the SDK is not installed;
   and a `cmake.prefix` entry point in `pyproject.toml` naming the package, so a consumer built with
   scikit-build-core needs no hint. The consumer test of F1 step 9a gets `Refractor_DIR` from the
   helper, and a second, small consumer is built through scikit-build-core to prove the entry point.
   **The skeleton's P10 has done all of this (2026-11-23)**, and checked the three mechanisms written
   here from memory against scikit-build-core 1.1.2's source: they hold (its decision 25). Copy from its
   `CMakeLists.txt` "Install", top `pyproject.toml`, `python/skeleton/sdk.py` and `__main__.py`,
   `cmake/consumer_test`, `cmake/consumer_skbuild`, `cmake/write_dist_info.cmake.in` and the `pip`
   configuration of `ci_local.sh`. What it found that this step didn't have:
   * the `cmake.prefix` entry point's value is a *module*, which scikit-build-core imports (so the
     extension is loaded during a consumer's build), and it only helps consumers built by
     scikit-build-core. scikit-build-core also puts site-packages on the prefix path, and CMake's
     `<prefix>/<name>*/lib/cmake/<name>/` search then finds a package directly under site-packages with no
     entry point; `refractor/framework/` is one directory too deep for that, so **framework needs the
     entry point**;
   * `pip install --prefix` without `--ignore-installed` uninstalls the environment's own copy of the
     package;
   * a downstream extension module with no RPATH of its own to the package's `lib/` loads only after
     `import refractor.framework` (the library is in memory by then); alone it found a stale library in the
     environment's `lib/`, or none. Downstream modules import framework first, or set `INSTALL_RPATH`.
     The consumer module's RPATH also began with an empty entry (the current directory), from CMake's
     empty install RPATH plus conda's flag: look at this in the recipe;
   * a plain `cmake --install --prefix $CONDA_PREFIX` puts the same files in site-packages as pip does,
     and writes a `dist-info`, so `pip show` and `pip uninstall` work on it. `pip install -C
     build-dir=<the tested build>` reconfigured that directory (`Release`, `SKBUILD`) and rebuilt
     everything, so **the recipe installs with `cmake --install` from the build that ran the tests** (its
     decision 26; §8);
   * `install.strip` is on by default: a debug pip install needs `-C install.strip=false`;
   * the package directory variable is computed at each configure, not cached, so a reused build
     directory can't keep the other layout;
   * Python files copied into the build tree with `file(COPY)` are copied at configure time only; an
     edited file stayed stale and a fork-pool test hung. Use `configure_file(... COPYONLY)`;
   * timing on the small tree: a second `pip install` with a fixed `build-dir` takes 6.5 s with nothing
     changed (the configure check and the wheel), against 34 s for the first. `ninja install` keeps
   working for daily use (a full pip build from a fresh directory is the ten-minute build). Remove
   `setup_fp_env.sh`, the recipe's activate scripts and their use in `test/pytest_wrap.sh` and
   `test/ctest_wrap.sh` (`abscodir`, `srcdir` stay as test settings). Acceptance: in a copy of the
   environment without framework, `pip install --no-deps --no-build-isolation .` then the Python suite
   passes with no environment variable set except the ABSCO directory; `pip uninstall` leaves nothing
   behind; the SDK consumer test (F1 step 9a) passes against the pip install and against the
   `ninja install`; a pip build with only the `python` component installs no header and no CMake file,
   and the Python suite passes on it.
7. **Docstrings and stubs.** (geocal, §13.5: under nanobind the docstrings need doxygen at build time, and
   a build without it gets an empty table without an error. The pip build and the recipe must have
   doxygen, and the docstring test must fail, not pass, on an empty table.) `doxy2nanobind.py` (the constant-data table, replaced only when its contents
   change), `.pyi` stubs from `nanobind.stubgen`, a test that every `doc("...")` name exists, and
   `test_every_class_registered`.
   **Stubs as a product (added 2026-12-07; DR35).** The package ships `py.typed` and the stubs. They list
   the C++ bases nanobind doesn't bind (`cxx_bases`, §13.6), so a function annotated with an interface
   accepts every concrete class: a mypy test passes each concrete class of five interfaces where the
   interface is expected. The `_v_<name>` override hooks and the keyword names are in them. refractor-muses
   keeps its own stub package for framework today (`stubs/refractor-framework-type-stubs`, `mypy stubgen`
   output of the SWIG modules); a stub-only package is found before a package's own stubs (PEP 561), so
   it has to be deleted when it moves to 2.0 (§9).
   **Ruled 2026-12-07 (DR35, do):** framework **generates its stubs at build time as geocal does**
   (`nanobind.stubgen` and the rules library's `stub_postprocess.py`), with the C++ bases named, and ships
   `py.typed`; refractor-muses deletes `stubs/refractor-framework-type-stubs` and its path dependency (§9).
   That package (347 files, made by `stubgen` and fixed by hand on 2026-10-01) is already stale: 14 modules
   missing, 2 that no longer exist, 3,652 `Incomplete`, no `_v_` methods. refractor-muses' mypy run then checks
   against true signatures and may report mismatches the old stubs hid (a line in the upgrade guide). Not
   tested: which a type checker prefers when both are installed.
   **From the sync of 2026-12-18 (§13.12):** an `nb::sig` belongs to one property definition, so a property
   bound again in a subclass loses the base's `| None` and mypy stops finding the callers (geocal's two most
   used raster classes): after a getter gains `| None`, grep every `def_prop_*` of that name and read the
   generated stub of the subclasses. mypy doesn't read the body of a function without annotations: after a
   getter gains `| None` or a method becomes a property (DR33), run `mypy --check-untyped-defs` over the Python
   programs and `bin/` (geocal: five calls of a method turned property were a `TypeError` only at run time).
8. **Serialization on the Python side**: `__reduce__` with the Boost binary blob (kept as `bytes`), the renamed
   in-memory functions (`serialize_write_binary_string`, `serialize_read_binary_generic_string`), the per-thread
   archive base directory instead of `chdir`, with a temporary `DirChange` in the read functions until every
   class that opens a file named in an archive uses `resolve_archive_path` (list them first: ABSCO and HDF
   readers that reopen files in `load()`).
   **The shelves, ruled 2026-12-07 as geocal did them, item by item (DR36; "framework should do pretty much
   what it found out"):**
   1. **`extra_python_init.py`: kept, opt-in** (off unless the caller asks, `read_shelve(f, run_init=True)`):
      an extension route, not used today but wanted for the day a downstream package such as refractor-muses
      adds a C++ class of its own; written with geocal's open defect fixed (the `exec` inside a function uses
      the wrong namespace and runs on every read). Made opt-in already in F1 step 14; carried into
      `cxx_shelve.py` here.
   2. **json shelves: dropped**; a `.json` name raises a `ValueError` naming `.xml` and `.bin` (F0 step 6's
      `.json` golden entry goes with it).
   3. **sqlite: dropped now**, no deprecation release; a `file:key` name raises (`swig_shelve_test.py`, its one
      user, changes with it).
   4. **The serialization code comes from geocal's copy**, which is ahead of the skeleton's (the write
      directory, the truncated-XML check, a padding fix; the skeleton was last synced 2026-11-21 and is brought
      up to geocal later, "Current state", reminders). With it: **the per-thread archive base directory in
      place of `os.chdir` and the C++ `DirChange`** (`swig_rules/lib/serialize_function.cc:150-175,374,395`),
      writes through a temporary file and a rename, one message for a missing or damaged file, strict
      extensions (`.xml`, `.bin`, `.gz` of each).
   5. **A framework copy of geocal's path class, `ArchivePath`**, for the classes that reopen a file on load
      (`HdfFile`, `AbscoHdf`, `AbscoAer`, `SolarAbsorptionTable`; the list checked by running the tests with the
      `chdir` gone); it should go into the skeleton. (The fixtures store names with `${abscodir}` and
      `${abs_top_srcdir}`, not names relative to the archive.)
   6. **`shelve_time_after`: dropped.**
   7. **Archives are trusted input**, as ruled for geocal: no checks in `load`, only cheap fixes.
   8. **Old pickles that name `refractor.framework_swig` fail**, with a line in the upgrade guide; no shim.
   **From the sync of 2026-12-12 (§13.11):** item 4's "ahead of the skeleton's" no longer holds (the two copies of
   `serialize_function` are the same since the skeleton's `a65cc4a`); only `ArchivePath` comes from geocal. **Director
   archives record their form** (geocal's W1: a tag in `copyreg._reconstructor`'s third argument; `__setstate__` is
   called only for a `__getstate__` form, a `__dict__` form updates `__dict__`). geocal wrote golden director
   archives of both forms with the old code first (`65d890819`), and they caught 8 failures of a merge without the
   tag. framework's golden director shelf (`golden_archive/python/director_example_user.bin.gz`) has the `__dict__`
   form only: **before F5 step 1's copy, add a `__getstate__`/`__setstate__` form** of a Python subclass fixture,
   written with the SWIG bindings (§9).
   refractor-muses uses `read_shelve` once (in `omi/config`, which goes) and `write_shelve` once (a test, an
   `.xml` name): nothing changes for it.
8a. **Release notes for refractor-muses** (§9): every break seen in the FT6 contract suite and in §6.9, each
   with the change that fixes it, starting with `ABCMeta`.
   **The upgrade guide is kept apart from the record, from the first entry** (2026-12-07; geocal's own
   review calls its 3,600 lines of release notes, user changes mixed with phase and finding numbers, hard
   for an upgrader). `RELEASE_NOTES_2.0.md` has three parts: "Upgrading from 1.12" (one entry per break:
   what fails, old and new, the fix; a table for the renamed and removed names; a grep checklist), "New and
   changed behaviour", and "Bugs fixed" (with the backport column). Step and finding numbers stay in the
   progress log. F1 step 2b and Phase FD write the first part as they go.
9. **Regenerate the configuration fixtures** with the Python scripts in `test/unit/serialization/` and compare
   them with the committed ones. This is the first end-to-end proof that the Python factory, the bindings and
   serialization agree with the SWIG build.
10. **Remove SWIG**: the `.i` files, `bindings/python`'s SWIG rules, `fp_common.i`, `doxy2swig.py`,
    `create_python_init.py`, `swig_wrap.tmpl`, the `share/refractor/swig` install, SWIG and its pin from the
    supplement. Then take the signature-changing clang-tidy checks deferred in F1. Before the `.i` files go,
    freeze the FT3(d) class list they generate (FT3(d)).
10a. **Documentation.** `AGENTS.md` (the SWIG sections: "Working with SWIG Bindings", the `.i` step of "Adding
    a New Implementation", the build notes that name SWIG, the directory list), the README, and `doc/` (the
    doxygen configuration for the Python API, `doxygen_python.h`) describe the SWIG build. Rewrite them for
    the nanobind one in this phase, and run `graphify update .` (its output is local: `graphify-out/` is untracked
    and ignored since `a5a7f49d`).
11. **Acceptance.** (The nanobind column of the FT6 contract suite: the skeleton's
   `python/tests/unit/python_contracts_test.py`, P8, 2026-11-23, has the four tests to copy, and fixed one
   thing they found, §9.) The per test comparison with the SWIG results (`compare_pytest.py` and its file of
    expected differences, F0 step 5) and the names-level API snapshot differ only by listed changes. In
    geocal 1,534 of the 2,165 tests to match were the ones its test expansion wrote, so FT's Python tests
    are most of this target: write them to carry over, and mark the ones that test SWIG itself.
    FT3(d) to (h) and FT6 match the recorded SWIG results except for the listed API changes; the
    golden archives and shelves load, Python subclass objects included; the whole Python suite under
    AddressSanitizer (a wrong pointer adjustment can return the right answer by luck); the canary
    passes; `RELEASE_NOTES_2.0.md` has the Python API changes (§6.9).
   **For FR: after SWIG is gone, look again at what the SWIG-era plan left out "because SWIG sees it"** (geocal's lessons
   §10, §13.11): file names as `std::filesystem::path`, more `enum class` (with `using enum` in the class), `[[nodiscard]]`
   on returned results, defaulted `==`. A list for FR, item by item to the maintainer.
12. **Return values in place of output arguments** (added 2026-12-06, §13.9; geocal's
    `return_value_api_plan.md` is the design, `code_quality_followup_lessons_for_framework.md` §2 the
    traps). After acceptance, so the per test comparison with SWIG is made first: in steps 3 and 4 a
    function with SWIG `OUTPUT` arguments gets a binding lambda that returns the tuple SWIG returned, so
    Python sees no change in F5; this step then changes the C++ to return the values and the lambdas go,
    with Python still unchanged (or changed only as listed in §6.9). It comes before review pass 2 and well
    before FB's full steps, as geocal's lesson asks (geocal did it after its bug phase and redid tests).
    **Scope (decided 2026-12-07, Q32, §0): every public function in the installed headers whose non-const
    arguments are results, not buffers**, not only the functions SWIG bound with `OUTPUT`; the list is FT2's
    inventory, counted again after F1 step 2b's deletions (`CostFunction::cost_gradient`, named here as code
    the sitting might delete, is kept: the Connor chain goes to `Heritage`, which is maintained like the rest). geocal's conventions: two or more plain values are a `std::tuple` or
    `std::pair`; values that belong together are a named struct that still unpacks like the old tuple in
    Python (the rules library's `tuple_struct`); "may fail, no reason" is `std::optional`; a failure with a
    reason stays a struct with `success` and `diagnostic`, not `std::expected`. **Buffers being filled,
    in-place updates, caches and streams keep their arguments**: framework's RT drivers and
    `IlsFunction::calc_function`'s `ArrayAd&` are likely in that group, so the inventory says which is
    which. Order: leaf functions, then interfaces, the most overridden virtuals last, each stage with the
    full check. Traps: never `std::tie` into Blitz arrays (assignment to an empty array copies nothing and
    says nothing; use structured bindings); two overloads that differ only in their output types need a new
    name for one; a Python override that still returns the old shape fails with a `TypeError` naming the
    override (one helper in the trampoline); `bugprone-unchecked-optional-access` doesn't know
    `BOOST_REQUIRE`. **In the same step, the rest of the SWIG-shaped API** from FT2's inventory: virtuals
    split for directors (with a re-entry guard between them), functions renamed or hidden only for SWIG,
    result codes as `int` (bind the enum beside the class, and a `static_assert` where several enums share
    one code space), and a base default that throws "not implemented" made pure virtual where at most one or
    two library classes would need a stub (geocal: the binding then calls through the vtable, and the
    trampoline uses the pure override macro). **`_v_name` dispatch**: a binding that dispatches to a Python
    override calls the C++ base explicitly for a Python subclass, or `super()._v_name()` recurses (geocal's
    B6); FT6's `_v_` tests get a `super()` case.
    **Scope after the 2026-12-07 review:** this step is what is left of the API work once Phase FD and step
    5a are done, namely the changes that need a tuple or a struct in Python. The first count is in FT2's
    inventory (188 reference parameters in 95 declarations, 62 virtual; about 150 exposed to SWIG as they
    are); pure outputs become results (`CostFunction::cost_gradient`, `ConvergenceCheck::convergence_check`,
    `Absco*::wn_extent`, `svd`, `rf_gauleg`, `model_jacobian`, the `build_*` family), in-place arguments stay
    (`apply_effect`, `apply_correction`, `copy_jacobians`, the ILS buffer), and each is classified in the
    inventory before step 3, so a function that will change is bound with the lambda and one that won't is
    bound plainly. The other parts of the "SWIG-shaped API" have moved earlier: the interface narrowing to FD4
    (`reflectance_ptr` to step 5a, ruled 2026-12-07: it can't go while SWIG binds the class), the throwing defaults (four in all) and the dummy returns to FD5, the enums
    to FD7 and step 5a. geocal's cost for doing this change last was 88 lambdas and the split-virtual
    trampolines written and deleted, its downstream C++ ported twice, and its bug hunt's tests edited.

### Review pass 2

The binding files, the rules library, the Python package and the build, as the skeleton's second review. **And F2's hand-written
replacements of Boost code** (the maintainer, 2026-12-30): time and dates, number parsing, file names, the spherical distance; F2 lists them in its record.
Run as review pass 1 says ("How a review pass is run": the models named there, design reviewers, here for the Python API as a user
meets it; a reviewer for the tests as tests; verifiers). Two things geocal's bindings reviewer found by
reading that no sweep had: a reference to a non-copyable class returned with the default policy (an abort),
and a trampoline that looks up a name Python can't define; and the reviewer had read 45 of 227 binding
files, so say in the brief which files are read whole.

### Phase F6: `mdspan` at the boundaries

See §7 for the design. Decided (§0): Tier B (the C and Fortran boundary) first, then Tier C (the narrow data
interfaces of §7.4, each one a planned step with its tests). Tier A comes with F5. Not the numerical API.

**Tier C's list is read again after the FT2 sitting (2026-12-07).** Of the interfaces §7.4 names,
`AsciiTableFile` has no user outside tests (DR6; ruled 2026-12-07: it leaves the library as test support,
F1 step 2b), the `Output*` classes are used only by `OutputHdfIteration`
and the Lua configuration, and `HdfFile` has no user in refractor-muses (framework's own ABSCO, aerosol
property and meteorology readers use it). An interface that is deleted, or kept only so Lua compiles, gets no
`mdspan` overload; what is left is proposed to the maintainer as the list.

**Last step of Tier B: the RT interface headers and Fortran go to the table form** (§6.6), with the `mdspan`
views of §7.3 written in the same template change. The C++ headers become a field table per type and one
shared template that expands it (accessors, `print`, the size check); the Fortran keeps its statement per
field but written once per field, not once per use. The abstract Spurr base is derived from the two field
tables (what LIDORT and VLIDORT have in common) and no longer listed separately. The class names and
accessors don't change, so the drivers and the bindings are untouched. Checks: the numerical baseline of
F0 step 8, the generated `*_interface_types_test.cc`, the Python attribute test, compile time and library
size before and after. If the table form turns out harder to read or debug than what it replaces, stop
after the bindings (F5 step 2a) and keep the plain headers: they are generated either way.

### Phase F7: Python package

**From the 2026-11-24 sync:** the §13.6 rows marked F7 apply to this phase.

Type hints and `mypy` against the generated stubs, `ruff check` and `ruff format`, explicit imports in place of
the `exec("from .%s import *")` loop in `__init__.py` (done in F1 step 14 since 2026-12-07), the sqlite shelve
removed once nothing uses it (done in F5 step 8 since 2026-12-07, DR36). How the
Python tests run stays as it is (§0): against the installed package, no editable install.

**The `__init__.py` change, as geocal made it (2026-12-05, §13.9):** the block `mkinit` writes (as in
cxx-python-skeleton), not a hand-kept `__all__`. geocal's `exec` loop imported the package a second time,
leaked `np` and standard library names into the star import, and needed a hand-kept `.pyi`. Details that cost
it time: `mkinit` is on PyPI only (a `[pypi-dependencies]` entry in `env/*/pixi.toml`); with the compiled
module's star import beside the block use `--noall`; `mkinit` reads only a module's last plain
`__all__ = [...]`; a module with an empty `__all__` (one that only adds methods to bound classes) needs an
explicit import; a module named like a function it exports hides the function. Compare `dir(package)` (name,
type, `__module__`) before and after. refractor-muses uses `rf.` names that come through the star import
today: the 119 names FT6 checks are the test that none is lost.
**Changed 2026-12-07:** the namespace itself is decided at FT2 and made in F1 step 14 (877 names today, 110
of them leaks). What is left for this phase is the mechanism (`mkinit` writing the block for the names F1
step 14 chose), and the comparison of `dir(package)` is then against that list, not against the SWIG-era
namespace. The names FT6 checks are 116 (§3.3).
**Changed again the same day, after the sitting (DR34 ruled: geocal's way with `mkinit`):** the mechanism
too is F1 step 14 (the `__all__` in every module, the head, generated block and tail, `make update-init`,
`init-check`, the six tests, the test that nothing heavy is imported), since the ruling's specification is
`mkinit` and it is pure Python. This phase keeps: `make update-init` rerun after F5 changed the bindings' star
import (`refractor.framework_cxx._bindings`) and added `rf.heritage`, the six tests and the import test passing
on the nanobind build, and the `dir(package)` comparison against F1 step 14's list.

**Remove framework's GMAO reader** (added 2026-11-23, asked by James McDuffie: fold it into refractor-muses's
one?). **Moved to F1 step 2b (2026-12-07, DR8):** the two GMAO files go there with the other MUSES files, and
`omi/config`, the one user, is removed from refractor-muses, so its OMI creators are not rewritten on
`GmaoReader` (§9); the `QV` slice note below is stale (`gmao_reader.py:87`, the sitting's round 6 check). The
paragraph is kept as the record. Framework has `input/gmao.py` (`GMAOFinder`, `GMAOReader`, `GMAOSupplier`, 235 lines, from 2021,
no tests) and `factory/creator/gmao.py` (`PressureGMAO`, `TemperatureProfileGMAO`). Nothing in framework
uses them. Their one user is refractor-muses's own OMI configuration (`refractor/omi/config/retrieval_base_config.py:141`,
taken only when `GMAO_PATH` is set; `refractor.omi` ships in the `refractor_muses` package).
refractor-muses has its own `refractor/muses/gmao_reader.py` (`GmaoReader`, "does the same thing as
`mpy.gmao_read`"), used by `state_element_gmao.py`, and that is the maintained one. Framework's has bugs
that show it is not used: `GMAOReader.h2o` reads `"T"`, not `"QV"`; the hour is rounded to 24 with no
roll-over to the next day; the nearest point ignores longitude wrap-around; only the GEOS FP-IT file names,
not GEOS-IT. Plan: **delete both framework files** (with a `RELEASE_NOTES_2.0.md` entry, §9), and in
refractor-muses replace the two OMI creators by ones built on `GmaoReader` (their work, recorded in §9).
Not the other way round: `GmaoReader` takes refractor-muses's `SoundingMetadata` and `InputFileHelper`,
and has to stay matched to py-retrieve's `gmao_read`, so it belongs there. Bring back a generic reader in
framework only if a second instrument needs one. Before deleting, check the refractor-muses source
repository and any other instrument repositories for other imports (only the installed packages were
searched). For James, noticed while reading: `GmaoReader.__init__` sets
`self.qv = gmao_d["QV"][:, :lat_ind, :lon_ind]`, a slice where `[:, lat_ind, lon_ind]` looks meant.

**The wheel target** (§0, §16.5; decided 2026-11-17). Last in this phase, since it needs the package layout
of F5 step 6a and gains from nanobind's stable ABI (one wheel for every Python version) and from the smaller
bindings. If the test and example data is to leave the install (F8, §16.6), do that first: it takes 78 MB
out of the wheel.
**From the sync of 2026-12-18 (§13.12):** a stable ABI build that no regular check compiles is broken by the
first change that can break it (geocal: one call outside the limited API in a binding header, and six checked
batches went by). From F5 step 6a a `check_all.sh` step compiles a few binding files with
`-DPy_LIMITED_API=0x030d0000 -fsyntax-only` (geocal's `script/check_limited_api.py`, from
`compile_commands.json`, 17 s for three files), and the bindings have one code path for both builds (no `#ifdef
Py_LIMITED_API`), so the regular tests run what the wheel runs. And what the wheel may link is checked by the
wheel target, not stated in a sentence: geocal's would have bundled a newly optional library without a sound.

1. `script/build_wheel.sh`, run in the pixi environment: `pip wheel --no-deps --no-build-isolation` with
   only the `python` install component (no SDK), then the repair: the closure of `librefractor.so` copied
   into `refractor_framework.libs/`, RPATHs set to `$ORIGIN`, the copied `libstdc++` renamed, `libcblas`
   added for GSL (assessment §8.1 has what the hand-made bundle needed). Try `auditwheel repair` for the
   copying and keep our own step only for what it does not do. Result: one
   `manylinux_2_28_x86_64` wheel in `dist/`. Its metadata declares the Python dependencies that
   `import refractor.framework` needs.
2. A test in a bare container (`python:3.13-slim`, no conda, no compiler): install the wheel and pip's
   numpy, h5py and netCDF4, then run the Python suite with the ABSCO directory mounted, a LIDORT and a
   VLIDORT call included, once with numpy and h5py imported before framework and once after. An optional
   stage of `ci_local.sh`, since it needs docker. Break it once on purpose (§1 rule 4), for instance by
   leaving out the `libstdc++` rename.
3. The same wheel installed into a copy of the MUSES pixi environment in place of the conda package (its
   private libraries then sit beside conda's): the Python suite, and the refractor-muses tests if that
   environment has them.
4. The supplement gets a Makefile target for each form, and the repair tools in the environment (§8).
5. Record sizes, build time and what the repair step had to special-case, and bring the choice to the
   maintainer: keep both forms, or one (§12).

**From geocal's Phase 9 (2026-11-27, §13.8): renaming the copied `libstdc++` is not enough.** `libstdc++` and
C++ code mark template statics (`std::num_put<char>::id`, Boost.Serialization's singletons) `STB_GNU_UNIQUE`,
which the dynamic linker merges by name over the whole process whatever the library is called. With
matplotlib or scipy imported first (their C++ extensions load the system's older `libstdc++`), geocal's
wheel used the system's locale facet ids and crashed writing an archive. Its `script/repair_wheel.py` turns
every `STB_GNU_UNIQUE` in the bundled files into `STB_GLOBAL` (one byte per `.dynsym` entry); take that file
(one script is to serve both projects). `auditwheel repair` refuses a gcc 16 build for every manylinux tag,
so step 1's "try `auditwheel`" will end with our own script. Step 2's container test imports a C++
extension package (matplotlib or scipy) before framework, not only numpy and h5py, which are C: the test of
2026-11-17 here couldn't see this. pip makes a wheel's script executable only from a full `st_mode` and a
`#!python` first line.

**Licences in the wheel, from the first wheel (geocal, 2026-12-06, §13.9).** A self-contained wheel
redistributes every library it bundles (geocal: 91). The repair script maps each bundled file (the real file,
not its symlink) to its conda package through `conda-meta/*.json`, copies that package's
`info/licenses` from the package cache into the wheel with a `THIRD_PARTY_LICENSES.txt` summary, and **fails on
an unlisted GPL library** (letting "GPL WITH exception", LGPL and "GPL OR other" pass, and checking only bundled
files, since headers are shared between packages). Five of geocal's packages ship no licence files (the gcc
runtime: `libgcc`, `libstdcxx`, `libgomp`, `libgfortran5`; and `libsqlite`): their texts are kept in the
repository, copied from files on the machine, never written from memory. framework adds `libgfortran` and the
LIDORT and VLIDORT packages, whose redistribution is JPL's question already (F8). Take geocal's
`repair_wheel.py` with its licence part. **Header-only libraries too** (geocal `63c6fd29e`, 2026-12-11; §13.11):
compiled into the module but bundling no file, so the bundled-file mapping misses them; `repair_wheel.py`'s
`HEADER_ONLY` list adds their licences (geocal: Eigen, Blitz++, the Boost headers, nanobind with its
`tsl::robin_map`). framework's list: Blitz++, Boost, Eigen, nanobind and robin_map (Eigen, MPL 2.0: `NLLSSolverLM` includes
`<Eigen/Dense>` in its public header `nlls_solver_lm.h` and its static helpers take `Eigen::VectorXd`; corrected
2026-12-13, the 2026-12-12 grep had missed it). Run the wheel's container test after every phase that adds tests,
not only when the wheel changes: geocal's found eleven tests that needed an optional module and didn't skip.

### Review pass 3

The boundaries: I/O errors, the environments actually built (the lock, the canary, the Lua compile check), copied files against their
sources, star imports, the conda package built by the supplement's recipe and tested in a fresh environment,
the pip install in a fresh environment, the SDK consumer test and the wheel in a bare container (§16).
Run as review pass 1 says, with the models named there. Added 2026-12-07 from geocal's build reviewer (§13.10): each guard script
(`check_binding_names.py`, the sweeps, the engine-name check) is run once on an empty tree and must fail
there, not report "0 findings" (three of geocal's passed); the Python suite is run once in an environment
without the optional packages (twelve of geocal's tests needed one and didn't skip); the prefix is searched
for files of the 1.x install (geocal: 244 `.i` files left behind).

### Phase FB: finding the remaining bugs

**Decided 2026-11-24 (§0, Q26).** From geocal's §11.1 (2026-11-19), where the maintainer called bug finding one of the most valuable
parts of geocal's modernization. geocal's reviews each found bugs the one before had missed, and most were found
by probes, not by reading or by clang-tidy (its wide clang-tidy and analyzer runs found nothing in either pass).
Its Phase 10 (`../geocal-repo/claude_notes/bug_finding_plan.md`, findings in `bug_hunt_findings.md`) found 30
findings in its cheap steps, 2 of them regressions.

* **The kit:** the skeleton's `script/bug_hunt/` (P11, 2026-11-21), geocal's probes made project independent,
  each tool tested on a planted bug. Copy it, change `env.sh` and `factory_table.py`, and run the planted bugs
  first. Its factory prints the classes it has no object for: geocal's first probe run reported "clean" with
  real objects for only 174 of 356 classes. framework's serialized configuration fixtures are the obvious
  source of objects.
  **The kit is temporary** (geocal, 2026-12-05): at the end geocal removed `script/bug_hunt/` and the data only
  it used from the tree, with a tag on the last commit that had it (`bug-hunt-final`) and a pointer in the
  notes, after moving every probe that still guards something into a test beside its subject (§1 rule 12,
  FT's `# Origin:` comment). Plan the same end here (Phase FR), and write probes from the start so the useful
  ones are easy to turn into tests.
* **When:** its cheap steps (geocal's F0 to F2, F6, F10: the kit, the existing tests under the sanitizer build,
  valgrind and a decimal-comma locale, the static tools not yet run, the API compared by script, a check that
  the expected values have recorded reasons) once after FT8, before F0 step 9 sizes the fixes, so old bugs are
  told apart from regressions; then again after F5, when the bindings are new.
* **How:** finding only; a fix plan after it (geocal's `bug_hunt_fix_plan_1.md`) with the findings first as
  strict `xfail` tests, and backports chosen from it. Run by a session that didn't write the code. Each finding
  gets a row in the bug list.
* **Known bugs handed to FB** (rows in the bug list, each ruled for FB): **bug 124** (the maintainer,
  2026-12-13, handoff question 47): `nonuniform_lsi_rt/stokes_and_jacobian`'s Jacobian on OCO's nonuniform grid
  differs from the uniform one 8 to 35 times more than grid noise (the control: the uniform grid against every
  second point of it) while the value doesn't. Find and fix the underlying problem, time-boxed at about a day
  (`script/bug_hunt/nonuniform_lsi_rt_jacobian_grid_probe.patch` and `.log` are the start); if it can't be fixed,
  record it: the nonuniform grid is OCO-specific, made from OCO's code. No tolerance is picked to cover it.
* **Probes already waiting (2026-12-07):** the review's "seen, not confirmed" list
  (`architecture_review_2026-12-07.md` §5) goes into the cheap steps after FT8, each as a small program
  (**after the sitting, the first and third moved to F0 step 8b, before FT3, and the second is DR24's first
  step, FD3**):
  a stale optical depth when two sensors share a grid point (`AtmosphereStandard::optical_depth_wrt_rt`
  reads a cache keyed on the wavenumber before the code that clears it on a sensor change), handlers that
  read the atmosphere in the middle of a notification, the `sr^-1` label on a thermal result, a BRDF type
  that changes under a driver when the cloud flag flips, `Time::time_pgs`'s constant offset, an exception
  through GSL's C frames, `PythonFpLogger` at interpreter exit, and the leak refractor-muses avoids by
  running each sounding in its own process.
* **What geocal's probes found that framework is likely to have too:** an object holding a C++ reference to
  another after python drops the owner (fix: hold `owner = x.weak_from_this().lock()`, not `nb::keep_alive`;
  **corrected 2026-12-07 from geocal's group 1 fixes:** both are needed, since an aliasing `shared_ptr`
  returned to Python is ignored for a class with `enable_shared_from_this`, and there `keep_alive` is the fix);
  a numpy view of memory Blitz doesn't own (`neverDeleteData`) outliving the object (framework passes Fortran
  buffers); numbers written or read in the stream's locale; unchecked sizes and indexes read from files; a
  load that throws leaking the half-made object (Boost's; accepted in `lsan.supp`).
* **refractor-muses** gets the same treatment as its own piece of work outside this plan (geocal §11.1): python
  only, so the typed-argument and old-against-new probes, mypy over its scripts, generated input.

**Added 2026-12-02: what geocal's whole Phase 10 and its fix phase (Phase 11) showed (§13.8).** The text above
was written when geocal had run only the cheap steps. It has since run the whole phase (2026-11-19 to
2026-11-29), fixed the findings (fix plan 2, steps P0 to P18, 2026-11-29 to 2026-12-02) and had the fixes
reviewed by a session that took no part. Its records: `bug_finding_plan.md` (§4 the steps, §8 the changes made
half way), `bug_hunt_findings.md` and `bug_hunt_findings_rifle.md`, `bug_hunt_final_review.md`,
`bug_hunt_fix_plan_2.md` (§3 yield per step, §9 which tools to keep, §18 each fix step),
`bug_hunt_p16_decisions.md`, `bug_hunt_fix2_review.md`.

*The numbers.* 202 numbered findings (30 from the cheap steps), 65 more "seen, not fixed" items collected at
the end, and 38 findings in the review of the fixes.

* **The modernization didn't break numbers.** About 11,000 results compared between 1.28 and 2.0: no
  difference. Every wrong number found was old. About 15 findings were new in 2.0, all in the binding layer
  and the build, and all of kinds a script over the bindings can close (below).
  **No longer the whole picture (2026-12-07, §13.10):** geocal's fresh review found 16 things new in 2.0,
  ten of them in code, and three of those in the library, not the bindings: two made by fix steps (a
  `close()` added to three of five overloads; a fix that moved a flush ahead of the call that range-checked)
  and one by the threading phase. Old-against-new comparisons only see valid input, and each fix had been
  tested on the one case its finding named. So "did we break it" also needs the verifier's question for
  every finding: is it on `maintain_1.12` too?
* **So the cheap steps answer "did we break it", and the rest answers "what was already wrong".** The cheap
  steps found 30. The other 170 came from the steps the 2026-11-24 decision here leaves out.
* **Yield per session hour** (its fix plan 2 §3): reading aimed by pattern, with a small program per
  suspicion, about 16; items noted earlier by a reader and then run, 8; pattern sweeps (every grep hit read)
  3.8; conformance tests (one set of properties per interface, run over every concrete class) 2.4; programs
  and python 1.7; damaged input and fuzzing 1.3 (mostly crashes on invalid input); system errors and
  `--without` builds 1.3; oracles with no expected value (old against new, an object against its serialized
  copy) 1.0; algorithms against made truth 0.25; mutation testing 0.2 (but its 25 surviving changes aimed the
  readers at five findings); static tools 1 finding in all; the audit of changed expected values none.
* **The rate didn't fall.** The last step (the readers) had the highest yield, also in files the machine
  methods had covered. The list is a sample, not a census, and geocal's estimate of what is left has no upper
  bound (its final review, (d)).
* **Where the bugs were:** the second case. The second band, a start that isn't 0, a rotated map, the other
  hemisphere, the last cell, a setter after construction, a default meant for another class, another planet,
  a wrapper that didn't follow a change of the object it wraps, an array in Fortran order. The tests and the
  factories all used the first case. For framework that means, as a guess to check in FT2: the second
  spectral window and the second sensor, a spectral grid in the other unit or the other direction, a sub
  state vector that doesn't start at index 0, the top and bottom level, one layer, no aerosol, a state
  mapping other than the linear one, the jacobian column of the last state element, an object after a
  `notify_update` from something it observes, a configuration after serialization.

*What changes in the method here.*

1. **Reading is a step, not a last resort.** Readers who didn't write the code, one area each (8,000 to
   15,000 lines), given the patterns that paid and told to confirm each suspicion with a program. Two readers
   per area, independent, so the overlap measures what is left (geocal planned this and used one). Sub-agents
   on the stronger model for the reading and the judging, the cheaper one for reruns (geocal's maintainer,
   2026-11-29).
2. **Truth from outside.** Every check geocal wrote that "knew the answer" made its own truth (round trips,
   finite differences, a simulated scene, an object against its copy), so a convention wrong the same way
   forward and back passes. Its two largest geometry errors (57 m and 276 m) were found only against
   another program (ISIS), on reading numbers a test had printed and not checked. For framework, name the outside
   references before the phase starts: LIDORT against 2stream plus first order and against VLIDORT in scalar
   mode, published radiative transfer benchmark tables, expected values in the existing tests that came
   from another code (FT2 lists which did), an analytic case (a Lambertian surface with no atmosphere, a single Rayleigh layer), and jacobians
   against finite differences taken through the whole forward model, not class by class.
3. **Conformance tests over every concrete class, with generated input and the second cases above**
   (`hypothesis` was approved in geocal and then not used: use it). The interfaces here would be the ones
   with many implementations (the `SubStateVectorArray` classes, `StateMapping`,
   `Pressure`, `Temperature`, `Absorber`, `Aerosol`, `GroundPiecewise` and the other grounds, `SpectrumEffect`,
   `InstrumentCorrection`, `Ils`, `RadiativeTransfer`, `SolarModel`): ~~clone equals the original~~
   (`clone()` is removed, §0, 2026-12-07; the property below covers the copy that is left); the
   serialized copy equals the original after any sequence of setters (finds stale caches and members that
   aren't saved); a value's jacobian against a finite difference; `state_vector_name` has as many entries as
   coefficients; saving changes nothing. Written as pytest or Boost tests from the start, with a file of
   accepted lines, not as scripts to be turned into tests later (geocal's are still scripts, its fix plan 2
   §9.1).
4. **Two oracles geocal found it lacked** (final review (a)4): keep every value a getter returns, change the
   object, compare the kept value (after F5 a `const&` getter of a bound value class is a view into the C++
   object; geocal had 28, fixed in the rules library with `copy_const_ref_v`); and pass every array argument
   also as `a.T` and `np.asfortranarray(a)` (a blitz array made from one keeps C storage order whatever the
   strides, so `data()` is in the wrong order: geocal finding 115). framework hands `data()` to Fortran in
   many places, so the second one goes into FT6's contract suite under SWIG too.
5. **Measure each method's miss rate** on bugs already fixed, by undoing the fix in a scratch worktree
   (geocal's rule 5). geocal never did it, so none of its methods has one; its first probe had reported
   "clean" with no object for 110 classes.
6. **Wire each tool when it is written**: into `check_all.sh`, the test suite, or a named milestone. geocal
   decided at the end, and most of the tools it meant to keep are still run by hand.
7. **Sweeps over the bindings, as checks from F5 on:** `check_binding_names.py` and
   `check_binding_sweeps.py` (`const&` getters of value classes, non-const reference arguments, serialized
   classes with no pickle), an API comparison with a file of accepted lines, a docstring for every bound
   method (a fixed docstring bug came back unnoticed), each `--without` build and a build from the source
   package. **Added 2026-12-07 (§13.10):** a reference to a non-copyable class returned with the default
   policy (an abort in geocal); a trampoline whose override name Python can't define; every virtual of a
   director's header against its trampoline (a virtual the trampoline lacks is silently not overridable, as
   bug 22 was under SWIG); a constructor that keeps the array it was given (the `FORCE_COPY` test of FT3(g),
   run for every bound constructor that takes an array). And each sweep fails on an empty tree and prints
   how many files it scanned.
   **Added 2026-12-18 (§13.12): the zero-argument sweep** (geocal's `binding_smoke_test.py`,
   `test_zero_arg_methods`): on a fresh object of every class of the instance table, every method that takes no
   argument is called; an exception fails the test unless a table lists it for that method with its type (keyed
   `Class.method`, so a new `TypeError` elsewhere fails), and what changes things outside the object (`close`,
   `flush`) is skipped with a reason. Its first run in geocal found two bugs (a return type that wasn't bound,
   a NaN cast to an integer). From F5 on, and in the OSS variant too, which binds more classes.
8. **Wrappers that don't forward everything, and codes that collide** (geocal's review of its finished work,
   2026-12-06, §13.9; found after its bug phase, by a sweep the phase didn't have). `ImageGroundConnectionCopy`
   forwarded most virtuals and silently used the base default for two, so a copy gave different answers from
   the object it copied (a 1.x bug); the sweep of geocal's other wrappers then found the same kind of gap in
   most of them. The method: from FT2's wrapper inventory, list the base's virtuals (with those of its own
   bases) and each wrapper's overrides (header, `.cc`, intermediate bases); for each missing one ask whether
   the default is built from functions the wrapper does forward (same result), whether the wrapper is meant
   to differ, or whether some concrete class overrides it with something better that the wrapper hides (a
   bug). **The test uses a wrapped class whose override really differs from the default**: geocal's first
   test wrapped a class whose two functions agreed, and passed for the wrong reason. The same item: result
   codes from several enums counted in one array (geocal's "ray intersection failed" had shared its value
   with another matcher's "too many iterations" for eleven years; binding the enums showed it). framework's
   candidates: the solvers' and the RT drivers' status codes, `StateMappingComposite` and the other
   composites, the cached and scaled wrappers.
   **Superseded in part, 2026-12-07:** geocal's fresh review found more unforwarded virtuals in wrappers the
   sweep had already covered, and its position now is "one forwarding base and one test that compares every
   virtual of a wrapper with the wrapped object is the cure, not a sweep per release". So here the test is
   written in FT3 (the wrapper table, "From the 2026-12-07 review"), a forwarding base is considered for the
   cloud-handling wrappers in FD3, and this item is the check that the table lists every wrapper.

*The fixing is a phase too (call it FB2).* geocal's form, which worked:

* Finding ends before fixing starts, so the fixes are ordered from the whole list. First the findings as
  strict `xfail` tests, the regressions, then wrong results on valid input, crashes, errors, invalid input.
* **A list of decisions for the maintainer before any fix** (geocal had 14, and 13 more for the items seen
  and not fixed): where a finding is a contract nobody had written down, the maintainer rules before the
  `xfail` test fixes the answer. And **a list of intended number changes** (geocal about 60), which is what
  goes to refractor-muses and the release notes.
* One sub-agent per step, each step checked by the plan's session. Each fix's test is run against the old
  code first and must fail there. After each fix, a search for its siblings.
* **End checks**: the finders' programs and the sweeps again. They found seven things, two of them
  regressions of the batch's own fixes. Then every item the fixers saw and didn't fix gets a row and a decision (65 rows).
* **Then a review of the fixes by a session that fixed nothing** (geocal: ten readers, one per area, a common
  brief, each reading the code as it now is with its callers, and running programs). It found 38 things in
  about 230 fixes, three of them serious. What it found is what a fix phase gets wrong:
  * **A check added by a fix refused valid input** (both serious regressions): a new consistency check read
    two labels a valid file needn't have, and a new argument was infinite for a sphere. Each fix had a test,
    on the one kind of input its finding named. A fix that adds a check is tested on valid input without the
    optional parts.
  * **The fix stopped one case short** (most of the medium ones): the sibling class, the multi band form, the
    deprecated function that duplicates the fixed one, the wrapper, the object after a save and load.
  * **Tests that don't test.** Six comparison tests still only printed, after that lesson had been written
    down; one new test passed on the old code; several asserted the code's own output. The reviewer's
    question for each new test: where does the expected value come from, and does the test fail without the
    fix.
  * **Twelve release note lines that didn't match the code** (a wrong name, a fix claimed for a function that
    didn't get it, a behaviour claimed that a wrapper doesn't expose). Check the notes against the code at
    the end, line by line.
  * **Old pickles and shelves** of a class whose saved members changed no longer loaded. Not a concern here
    (no archive has to stay loadable, §0), but a class version that changes still gets a test of the old
    version, or a line saying it is dropped.
  * The reproducers were in a scratch directory under `/tmp`: write them into the repository
    (`script/bug_hunt/`) from the start.
* **Backports** (F0 step 9a's offer; the rule is taken here, §0, Q31): geocal's rule (its D13) is that only fixes that change no result for
  valid input go to the maintenance branch; a fix that changes numbers goes only when the maintainer names
  it. Even so, the two serious regressions were in its "changes no result" batch, and six fixes there turned
  a value into an error in a corner. The backport batch gets the same outside review, on the old branch.

*Not taken from geocal:* the image, map and planet patterns themselves; fuzzing of archives (trusted input
there, and here); the thread sanitizer runs (F8).

**Decided 2026-12-02 (§0, Q30):** the 2026-11-24 decision was the cheap steps after FT and again after F5.
On geocal's numbers that finds about one bug in seven. So the cheap steps stay where they are, and after
review pass 3 come the steps that found the rest (the conformance tests, the two oracles, the
pattern sweeps, the readers, the outside references), then FB2 and its review. geocal's finding took ten calendar days
and its fixing four, most of it sub-agents and machine time.

### Phase FR: review of the finished work

**Added 2026-12-06 (§13.9)** from geocal's `code_quality_followup_lessons_for_framework.md`, where the
maintainer counts geocal's review of its finished modernization as part of the plan: "finding what we missed is
part of the work, so framework's plan should have this step from the start". geocal's plan was called done after
its fix phase; the review then found about 60 items its phases had missed, one of them a five stage API change
(output arguments, here moved earlier to F5 step 12). **Confirmed by the maintainer for framework on
2026-12-07 (Q33, §0), with one addition: the readers also read how refractor-muses uses framework.**

1. **The review.** After FB2 and its review, a session that wrote none of the code reads the whole tree from
   scratch (not a diff, not a phase's own review) against plain questions: what would a new maintainer trip
   over; what exists only because of SWIG, Lua's old needs or the old build; what the notes, `AGENTS.md`,
   `CLAUDE.md` and `RELEASE_NOTES_2.0.md` state that is no longer true. **The readers of the bindings and of
   the interface classes also read refractor-muses from its source repository** (as the 2026-12-07 review
   did, §3.3): what it stubs, wraps, patches or works around says which API exists only because of SWIG. Readers on Fable (models: "How a review pass is run", review pass 1), one area
   each, findings in groups (bugs, C++, bindings, Python, build, docs, tests) with file and line. geocal's
   groups and decision table (`archive/CODE_QUALITY_ANALYSIS_2.0_2026-12-03.md` §12) are the form.
   **Changed 2026-12-07 (§13.10):** that form is the review of 2026-12-03, which had seven readers and no
   verifier and of which geocal wrote "everything else rests on one reader". Three days later a second
   review found 188 more findings and 36 design recommendations. FR takes the second form: "How a review
   pass is run" under review pass 1 (reviewers who don't read the notes; design reviewers; a reviewer for
   the tests as tests; verifiers who check each finding against `maintain_1.12` and against the recorded
   decisions; one analysis, design first, with numbered decisions and a default each). geocal's briefs
   (`fresh_review_2026_12/BRIEF.md`, `DESIGN_BRIEF.md`, `VERIFY_BRIEF.md`) and its
   `CODE_QUALITY_ANALYSIS_2.0.md` §9 and §10 are the form. **FR is the last design review, not the first**:
   the design questions were asked on 2026-12-07 and again at review pass 1, so what FR finds should be what
   those missed, and a design finding at FR that needs an API change after the bindings are written is a
   2.1 item unless the maintainer says otherwise.
   **The OSS reference against refractor-muses' current source** (the maintainer, 2026-12-13, F0 handoff question
   42): rerun `script/make_oss_reference.py` in a `muses-env` with refractor-muses' source first on the path and
   compare with the committed `oss_airs_reference.h5`; a difference means the two OSS wrappers drifted apart.
2. **A decision per item with the maintainer, in one sitting**: fix now, before release, lower priority, or
   leave and say why. The decisions, not the findings, are what later sessions need.
3. **The fixes**, one sub-agent per group with a written brief (what to read, the scope, what not to touch,
   the exact final check and its expected counts, "report what you could not compile here"), each ending with
   `check_all.sh --clean`, whose summary the lead reads before the next starts.
4. **What geocal's review found that framework should look for** (the note's §2 to §6; FT2, F0 step 5, F1
   step 12, F5 step 12, F7 and FB item 8 already carry most of it, so FR checks they were done): SWIG-shaped
   API left over; wrappers that don't forward; tests that can't fail; gaps in the checks (options no build
   runs, exemptions too wide, unlinted scripts); licences missing from the install or the wheel; vendored
   copies never diffed; minimum dependency versions whose fallback branches can go (search for the version
   macros of HDF5, Boost and GSL); one-time scripts and data nobody uses, found by grepping the build files,
   CI, other scripts and the notes that are instructions, removed with a tag on the last commit that has them
   (`script/bug_hunt/` among them, FB); a general tool a plan still names (`compare_pytest.py`) stays.
5. **The documents last**: `RELEASE_NOTES_2.0.md` line by line against the code (geocal's fix review found
   twelve lines that didn't match), `AGENTS.md` and `CLAUDE.md` likewise (geocal's had gone stale within
   weeks), and docstrings compared with their bases' (wrong function, wrong unit).
6. **A handoff note whenever work stops** (geocal's `code_quality_followup_handoff.md`): where things stand,
   the queue in order, open questions for the maintainer numbered until answered, the standing rules. The
   session after the pause resumed from it alone. (This applies to every phase; FR is where geocal learned it.)
7. **The API freeze: a release candidate tag** (the maintainer, 2026-12-13, F0 handoff question 60; geocal's 9.1,
   answered there 2026-12-11). When FR's fixes are in, before the refractor-muses port starts: tag `v2.0.0-rc1`
   (locally; the maintainer pushes it), commit the output of `script/api_snapshot.py --names` and the stubs as the
   contract, and have `check_all.sh` compare against them from then on. After the tag an API change needs the
   maintainer's ruling, a line in `RELEASE_NOTES_2.0.md`'s porting section, and the next `-rcN`; tags are never
   moved. The reason (geocal's ECOSTRESS bindings, ported once and then three more times): a downstream port
   made before the API stops moving is made again.
8. **An omission audit before the tag** (added 2026-12-18, §13.12; geocal's `handoff_audit_2026_12_18.md`). A
   session that looks for what was dropped, not for stale text: each "to do", "to run", "for the maintainer"
   and "left for step N" in the reviews and notes, checked against the documents that carry work forward (the
   handoff, this plan's open table, the progress log). geocal's readers went through 51 notes and found 14
   missed items and 16 stale places, among them a standing rule that had lapsed unnoticed (no sanitizer or
   clang build since 2026-12-01) and work "left for step N" that step N's brief never named. So **the tag's
   criteria name the standing runs** with their dates at the tagged commit: `check_all.sh --clean`, and the
   sanitizer and clang configurations of §4's phase-end rule.
9. **The snapshot and the upgrade guide are checked by tool** (added 2026-12-18, §13.12). Before its output
   becomes the contract, `api_snapshot.py`'s classifier is tried on known cases under nanobind: a static method
   is a plain `nb_func` in the class dictionary, so the `isinstance(obj, staticmethod)` test
   (`script/api_snapshot.py:79`) will list it as a method, as geocal's did. And a script compares the SWIG-era
   names (`script/check_all_baseline/swig_era/`) with the 2.0 names and marks each name gone, or changed in
   kind (a method become a property), that the upgrade guide doesn't mention (geocal's
   `script/api_compare_1x.py`; the comparison found the `std::vector` methods of every vector class and a
   removed class in neither document). The guide's rows describe what 1.12 accepted (geocal's had rows on
   keywords its 1.x never took), and what it states about 1.12 is run on the `swig-final` build.

### Phase F8: later and optional

* C++ threading: **considered, deferred to future work** (§0). Evaluated on 2026-11-13 in
  `threading_evaluation_2026-11-13.md`, which replaces the check of 2026-11-10 recorded here before:
  * LIDORT, VLIDORT and 2stream are not thread-safe **as built**. The build turns OpenMP off for Fortran on
    purpose (`-fno-openmp`, top `CMakeLists.txt`), because `-fopenmp` implies `-frecursive`, which puts the
    large local arrays on the stack and overflows it. Without it gfortran gives them static storage (255 MB in
    the installed LIDORT, 615 MB in VLIDORT, 20 MB in 2stream), shared between calls.
  * The codes themselves are written to be thread-safe (LIDORT since 3.7; VLIDORT calls an `_OMP` setup
    routine). Built with `-frecursive`, what stays static is read-only, except: 15 `SAVE` arrays in
    `VLIDORT_PIMATRIX_SETUP_OMP` that depend on the geometry (wrong answers only if two geometries run at
    once), VLIDORT's own `DLAMCH`, and a load-once fluorescence table in the surface-leaving supplements,
    which the RT drivers don't call. No `COMMON` blocks, no OpenMP directives; the fixed Fortran unit numbers
    are in the debug write and input-file routines, not on the calculation path.
  * The cost is stack: a linearized call needs about 100 MB (LIDORT) or 200 MB or more (VLIDORT), so the RT
    would have to run on threads made with a large stack, the serial case included.
  * Framework's own C++ can't share anything on the forward model path between threads (one RT driver per
    `SpurrRt`, one-entry caches in `AtmosphereStandard`, scratch arrays in the ABSCO classes, about 120
    `mutable` members, the static timers). Threads would need one copy of the RT and atmosphere each, made by
    serialization, in the loop over spectral points of `RadiativeTransferSingleWn`.
  * Whether it pays was not measured. It would shorten a single retrieval; many retrievals already run as
    separate processes.

  So parallelism stays at the process level for now. **Cheap support goes in as we pass**, so it is in place
  if this is taken up:
  * no new non-const statics, and no new shared scratch state where a local costs the same;
  * the "Thread safety:" comments of F1 step 11;
  * serialization kept complete for the RT and atmosphere classes (it is what a per-thread copy would use);
  * the sanitizer option (FT0) accepts `thread` as well as address and undefined, if that is one more value;
  * a note in the supplement's `lidort`, `vlidort` and `lidort-twostream` recipes and in `thirdparty/` that
    `-frecursive` is the switch, and what it needs.

  **Not done until it is decided to be worth it:** changing the Fortran flags, a thread pool, the VLIDORT
  `SAVE` fix, making the `mutable` caches or the statics safe, marking classes, any ThreadSanitizer run.
  **If it is taken up, geocal's Phase 8 is the method** (§13.7; its `phase8_threading_plan.md` and log,
  2026-11-22 to 24): each fix is proved by a test that reports the race under TSan on the old code and is
  clean on the new; answers are compared bit for bit with a serial run, since TSan can't see into libraries
  not built for it (here the Fortran RT codes, HDF5, GSL); lazy caches in `const` functions were its main
  source of races, and **a `const` function that constructs an observer changes the observed object**
  (`add_observer` is an unlocked `push_back`), which a lock in the caller can't cover. framework's
  `Observable` is the same code, and its `mutable` caches and `const` clone functions are where to look.
  Eager filling in place of a lazy cache moves errors to construction and to archive load: decide then
  what a load does with a bad entry.
* ~~Deducing `this` for `Printable<T>`, after the skeleton does it.~~ **Not doing** (the skeleton and geocal,
  2026-11-30, skeleton `a5458dd`; seen here at the 2026-12-07 sync): deducing `this` deduces the static
  type, so `print` stays virtual and nothing is gained. If a non-template `Printable` is ever wanted, the
  answer there is to fold printing into `GenericObject`, and only together with another edit of the whole
  hierarchy. Phase FD's parameter block (DR25), if it is taken, would be such an edit: ask then, not
  otherwise.
* Reflection-generated `serialize()` bodies (C++26, gcc 16 minimum).
* RAII wrappers for the GSL handles (34 `malloc`/`free` sites).
* HDF5 through HighFive, or at least a pass over the HDF5 2.x deprecations.
* A LIDORT, VLIDORT, 2stream or first order upgrade: with the generator in the repository (§6.6) it is a
  rerun and a review of the difference, plus the check of `copy_from_sup` that its comment asks for.
* `std::submdspan` when the language level moves to C++26 (libstdc++ 16 has it only there).
* Free-threaded Python.
* **Test and example data out of the installed package** (§0; §16.6 has the file list and who uses what).
  To consider, not decided. About 78 of the 87 MB of `input/` has no user outside framework's own tests and
  example configurations. Before doing it, repeat the search of §16.6 on the source repositories of
  refractor-muses and the instrument packages (it was made on the installed packages only).
* **The wheel outside JPL, and on macOS.** The wheel itself is F7 (§16.5). A public wheel waits for JPL's
  answer on redistributing LIDORT and VLIDORT; a macOS wheel is the same work again with `delocate`, best
  effort (§0).
* **A stub `RefractorConfig.cmake` in `<env>/lib/cmake/Refractor`** that redirects to the one inside the
  package, so plain CMake finds the SDK in a conda environment with no hint (§16.3). Only if a downstream
  C++ project asks for it.

### After the framework work: look at refractor-muses

Added 2026-11-23 at the maintainer's request. When the phases above are done, turn to refractor-muses,
from its source repository rather than the copy installed in `muses-env` that this plan read:

* Port it to framework 2.0 using §9 and the "Porting refractor-muses" section of `RELEASE_NOTES_2.0.md`,
  with the FT6 contract suite as the check.
* ~~GMAO (F7): its OMI configuration's creators onto its own `GmaoReader`, and whether
  `self.qv = gmao_d["QV"][:, :lat_ind, :lon_ind]` in `gmao_reader.py` is the slice it looks like (ask James
  McDuffie if not fixed by then).~~ Not needed (2026-12-07): `omi/config`, which held those creators, is
  removed (next item), and the `QV` note is stale (`gmao_reader.py:87`).
* **What the FT2 sitting put here (2026-12-07):** **remove `omi/config`** (13 files nothing imports, with its
  two tests `tests/unit/config_test.py` and `tests/unit/raman_effect_test.py`; DR8, the maintainer's
  ruling); **rewrite the Raman check** of `raman_effect_test.py` (a real check of `RamanSiorisEffect` against
  MUSES Ring output) on refractor-muses' own object creator, or the check is lost (James McDuffie is asked;
  the default is yes); **delete the stub package** `stubs/refractor-framework-type-stubs` and its path
  dependency once framework ships stubs (DR35); **move off the deprecated `setup_grid()` calls and the
  `observer_claimed_size` setter** before the release after 2.0 removes them (DR13, DR21: `attach(obs,
  start)` in place of the counter dance, the five `update_state(state)` lines gone).
* **`ParamError`'s base in refractor-muses' stub** (2026-12-13, handoff question 55): the hand-maintained
  `stubs/refractor-framework-type-stubs/refractor-stubs/framework/factory/param.pyi` says
  `ParamError(BaseException)`; framework's is `Exception` since bug 202 (`74aa1a13`). Change the line when
  refractor-muses moves to a framework with the fix (2.0, or a 1.12.x if the T28 batch takes bug 202), unless
  the stub package is deleted for framework's own stubs by then (DR35, above).
* **OSS TROPOMI skips the spectrum effects** (2026-12-13, triage T25): with `use_oss=True`,
  `rf.director.OSSForwardModel.radiance` doesn't call `apply_spectrum_corrections` (commented out, with a TODO),
  so Raman (on by default) and any other spectrum effect is not applied. Unfinished work of Sebastian Val's, not a
  framework fix; tell whoever runs OSS TROPOMI. If the call is restored, bug 22's fix (the grid functions
  virtual, `f9cb835c`) starts to matter there: compare a `use_oss=True` run
  (`tropomi_fm_object_creator_test.py::test_fm_run`) before and after.
* **Update the Se TODO in `cost_function.py`** (the maintainer, 2026-12-10; bug 113): the docstring TODO of
  `get_state`/`set_state` (`python/refractor/muses/cost_function.py:161-170` on 2026-12-10) says Se is left
  empty after `set_state`. Framework fixed that in `dc132dbf` (`measurement_eval` fills Se from the
  observations' uncertainties), on `develop_2_0` only. Once refractor-muses runs on a framework with the fix
  (2.0, or a 1.12.x if bug 113 is backported), remove the TODO, or reword it if part of it still applies. A
  minor item, but a comment that describes a gap that no longer exists misleads the next reader.
* Repeat the searches that were made on installed packages only (GMAO imports, F7; the `input/` data,
  §16.6) on its source, if they were not repeated earlier.
* Then decide what of this plan's approach (tests first, lint, typing) is worth carrying over to it: a plan
  of its own, not part of this one.

### After the framework work: retire the old generator repository

**A reminder, not a step of this plan** (maintainer, 2026-12-07, Q25): it follows the plan. The separate
`rt_interface_generation` repository (the clone at `../rt_interface_generation` and the one on JPL's GitHub)
is kept and maintained while `master` is still 1.x. **Once all of the 2.0 changes are merged to `master`:**

* check that framework's copy (`script/rt_interface_generation/`, F1 step 2a) has everything the old
  repository has (its head against the last commit brought in);
* make one last commit there that says the generator now lives in refractor-framework and where, and push it
  to JPL's GitHub (the maintainer's push);
* remind the maintainer of this when the 2.0 merge to `master` is being prepared: the last phase's handoff
  note names it.

### When a fix reaches `master`: JPL issues to close

**A reminder, not a step of this plan** (maintainer, 2026-12-13, triage T17). A JPL GitHub issue whose fix is on
`develop_2_0` is closed only once the fix is on `master` (by the 2.0 merge, or earlier if James McDuffie fixes it
there), by the maintainer. Check each against `master` when the 2.0 merge to `master` is being prepared, and
whenever a `jpl_master` merge brings in RT changes; the last phase's handoff note names this list.

| JPL issue | Bug list row | Fixed on `develop_2_0` | Note |
|---|---|---|---|
| #130 (`VlidortRt`'s aerosol Jacobian, b1 sign) | 86 | `6cae650c` (F0 step 9) | James McDuffie's list item 7 asks whether he fixes it on `master` |

### When conda-forge's `libblitz` has the clang header

**A reminder** (maintainer, 2026-12-13, handoff question 37): delete the forwarding header `CMakeLists.txt` writes
for `blitz/llvm/bzconfig.h` (and `run_clang_tidy.sh`'s note on it) once conda-forge's `libblitz` installs the
header (geocal's change, if sent upstream). If threading is taken up first, its patched Blitz brings the header
(`env/README.md`, "Blitz: conda-forge's package, on purpose").

### After the framework work: the rules library back into `cxx-python-rules`

**A reminder, not a step of this plan** (maintainer, 2026-12-12, question 58). `cxx-python-rules` is meant to be
the source of the rules library and, in the end, its authority. During the plans this is inverted on purpose:
changes are made in the skeleton (and in framework and geocal), closer to where they are used, and framework
takes the rules from the skeleton (F5 step 1). After this plan (and geocal's): bring the skeleton's rules, and
any framework or geocal changes not yet in the skeleton, into `cxx-python-rules`, check the three copies agree,
and from then on make changes there first. The last phase's handoff note names it.

---

## 6. SWIG to nanobind: the design for framework

Everything here is the skeleton's design (its plan §2.1 and §10, `cxx_python_rules/nanobind/README.md`,
`DirectorNotes.md`) applied to framework, with the places framework differs.

### 6.1 What replaces what

| SWIG today | nanobind |
|---|---|
| `foo.i` copying the class declaration | `foo_nb.cc` with `void init_foo(nb::module_&)`, ordinary nanobind code, checked by the compiler against the header |
| `%fp_shared_ptr(T)` and RTTI downcast (`swig_type_mapper`) | `register_type<T>()`; the type registry and the forked caster (`gc_shared_ptr.h`) return the most derived Python type and accept a derived object for a secondary or virtual base |
| `my_shared_ptr.i`, `PythonRefPtrCleanup` | The caster: a `shared_ptr` made from a Python object holds a Python reference |
| `%python_attribute` (1,184) | `.def_prop_ro` / `.def_prop_rw` with member pointers |
| `%python_attribute_abstract`, `_derived`, `_with_set_virtual` | `_v_<name>` methods (trampoline-overridable) plus a property that calls them |
| `%feature("director")` | A trampoline class per director base |
| `%pickle_serialization` (257) | `cxx_python_rules_nb::pickle_serialization(c)` (`__reduce__`) |
| `%fp_director_serialization` | `CXX_PYTHON_RULES_NB_DIRECTOR_SERIALIZATION` |
| `%template(vector_x)` | `nb::bind_vector` (reference semantics kept), opaque declarations in one header every binding file includes |
| `swig_array.i` typemaps | `blitz_array.h`: numpy ↔ `mdspan` ↔ `blitz::Array`, zero copy for the right dtype |
| `swig_exception.i` | `exception_class<T>(m, "Name", doc, {bases...}, Raise)` per class (skeleton `a65cc4a`; replaces `register_exceptions`, §13.11): the base a `RuntimeError` subclass under the user-facing name, the subclasses with a second Python base (`{base, PyExc_IndexError}`); a Python exception raised in an override that isn't one of these comes back unchanged |
| `swig_iostream.i` | `iostream.h` (`py_ostream`, `py_istream`); flush after the C++ call |
| doxygen → `doxy2swig.py` | doxygen XML → `doxy2nanobind.py` |
| 298 generated wrapper files compiled at build time | About 300 hand-maintained binding files; no generator in the build (the RT interface bindings are generator output, but committed, §6.6) |

### 6.2 Rules that are easy to get wrong

1. Never declare a virtual base as a nanobind base. Bind the first non-virtual base; bind the other bases'
   methods on the class. framework has 152 virtual-base declarations; the converter reads the C++ header to tell.
2. `nb::new_` + `std::make_shared` for plain classes, `nb::init` and a trampoline for director classes.
3. A director's bound virtual calls the C++ implementation non-virtually when the object is a Python subclass,
   or `super().f()` runs the override twice.
4. `.none()` only where C++ accepts null.
5. An override taking a reference to a bound class uses `CXX_PYTHON_RULES_NB_OVERRIDE_REF`.
6. Binding files without `-fvisibility=hidden`.
7. No null docstrings (nanobind crashes).
8. Module statics set at import; no function-local `static T* m = new ...` in binding code (a gcc guard-variable
   problem across extension modules).
9. Arguments from Python are untrusted: Blitz `A(i, j)` checks bounds only with `BZ_DEBUG`.
10. Run binding tests under AddressSanitizer.

### 6.3 Multiple inheritance (52 classes)

One bound base per class. `isinstance(obj, SecondaryBase)` is `False` afterwards, and
`isinstance(obj, GenericObject)` too. The object can still be passed where the secondary base is expected (the
registry converts). The common shape here is `X : public SomeImpBase, public Observer<Y>` or
`virtual public StateVectorObserver`. For each of the 52, decide which base is the bound one: the one Python code
tests with `isinstance` or subclasses. refractor-muses' ten `isinstance` checks are all on `StateMapping*`,
which are primary. A table of the 52 with the chosen base is the first product of the rehearsal.
(Counted again at the sitting, 2026-12-07: 53 classes with more than one base in the `.i` files.) **The state
mixin is the hard case of rule 1** (§6.2): its classes are virtual at every level, so a concrete class such as
`PressureSigma` may have no bindable base and `isinstance(..., rf.Pressure)` would be false. The skeleton sample
before Phase FD answers it (FD0, DR25). **Answered and solved (2026-12-29):** the state-holding classes derive from
their interfaces without `virtual` since FD0 (form C, `1fdcfdc9`), so each is bound on the class above it and
`isinstance` is true; only `StateVectorObserver` is still a virtual base.

### 6.4 Directors (50)

**Which classes get a trampoline is ruled (2026-12-07, DR10, Q37; F5 step 5a has the lists):** every class a
Python class subclasses today, every `ImpBase` (three of them new: `GroundImpBase`, `StokesCoefficientImpBase`,
`RayleighImpBase`), the named extension points (`StateVectorObserver`, `InstrumentCorrection`, `IlsFunction`,
`GasAbsorption` with `Absco`) and the Stokes vector observer; 13 of today's 51 SWIG directors get none, and
`Observer<NamedSpectrum>` (the form by reference) is deleted. The count in this heading (50) is from before the
sitting; the shapes below are still the ones to cover.

Mechanical, but framework has four shapes the skeleton's samples may not cover (check, and add samples there
first):

* **Template instances as directors**: `Observer<StateVector>`, `Observer<IterativeSolver>`,
  `Observer<MaxAPosterioriSqrtConstraint>`, ~~`Observer<NamedSpectrum>`~~ (deleted, DR10),
  `Observer<shared_ptr<NamedSpectrum>>`, `Observer<vector<shared_ptr<NamedSpectrum>>>`. The skeleton's
  `observer_nb.h` binds any `Observer<T>` / `Observable<T>` from one function template. The last two have a
  `shared_ptr` or a vector as `T`, so `notify_update(const T&)` passes a `const shared_ptr<...>&`. Read on
  2026-11-12, not built: the override macro takes the argument's address with a reference policy, which is
  wrong for a `shared_ptr`; a plain override is the likely answer there (skeleton P6 item 1).
  **Confirmed and done there (2026-11-23).** Also found: the skeleton's `Observable<T>` had a private
  constructor with `friend T` (only `T` derives from it), so an `Observable<shared_ptr<X>>` couldn't be a
  base at all. Its `observer.h` now allows any class to derive when `T` is a `shared_ptr` or a `vector`
  (`observable_value_type`), and `SKELETON_EXPORT_OBSERVER_KEY2` gives the export keys for a `T` that isn't
  a name. Check framework's own `observer.h` against it when the rules are copied. A Python override gets
  the very objects C++ holds.
* **A class template with virtuals** as a director: `SubStateVectorArray<InstrumentCorrection>`, and the
  `ImpBase` classes built on `SubStateVectorArray<T>` (`PressureImpBase`, `TemperatureImpBase`,
  `AbsorberVmrImpBase`, ...). The `.i` files handle these with `%sub_state_virtual_func(TYPE)`; in nanobind it is
  one function template that binds the `SubStateVectorArray<T>` part of any class.
  **Sample (2026-11-23): `sub_state_sample_nb.cc`.** The template's overrides are a trampoline class
  template on the bound class; a derived director's trampoline derives from it and adds its own. The bound
  methods decide whether to call the C++ implementation (a Python override calling `super()`) by
  `dynamic_cast` to `cxx_python_rules_nb::trampoline_tag`, which every such trampoline has: a check for
  one trampoline type recurses for a Python subclass of a derived class. The template's constructors must
  be public (a trampoline inherits them with their access). `SKELETON_SERIALIZE_INSTANTIATE(...)` (the
  `FP_` form here) instantiates a class template's `serialize`.
* **Directors deep in a virtual-inheritance diamond**: `ObservationSvImpBase`, `GenericStateImpBase`,
  `StackedRadianceMixin`. Sample: `DiamondDirector` in `virtual_diamond_example_nb.cc`. The director
  rebinds the virtual functions of its bases with the `trampoline_tag` dispatch, or `super()` recurses.
* **Directors with abstract virtual properties** (`%python_attribute_abstract`, 88 uses): the trampoline
  overrides `_v_<name>`. Sample: `virtual_property_sample_nb.cc`, for `_abstract`, `_derived` below an
  abstract one, and `_derived` alone: the property calls `self._v_<name>()`, and each class that implements
  it binds `_v_<name>` with the `trampoline_tag` dispatch, so a subclass of an implementing class that
  doesn't override gets the C++ function, not a pure-virtual error.
* **Overrides that change an argument in place** (added 2026-11-23, sample `in_place_sample_nb.cc`): a
  reference to a bound class goes by reference (`_REFS`, `_PURE_REFS`); a non-const reference to an unbound
  type (`blitz::Array<double, 1>&`, `std::vector<std::string>&`, `blitz::Array<std::string, 1>&` as in
  `state_vector_name`) uses `CXX_PYTHON_RULES_NB_OVERRIDE_INOUT` or `_PURE_INOUT`: converted to Python, and
  converted back after the override. A string array goes to the override as nested lists, which it can
  change in place.
* **Python methods on a bound class** (`%pythoncode` inside a class, 41 marks): written in Python in a
  module of the package and attached after import (the skeleton's `spectrum_extension.py`, geocal's
  `*_extension.py`); C++ only for code that needs C++. The stub shows them.

Python-side facts to keep: a Python subclass object stays alive while C++ holds it; a `weak_ptr` to an object
owned only by Python expires at once (framework's only plain `weak_ptr` members outside the observer lists are in
its copy of `DirectorExample`); observer lists are unaffected because they use `this_obj`.

### 6.5 `ArrayAd`, `AutoDerivative`, units

`ArrayAd<double, N>` (N = 1..4), `ArrayWithUnit`, `ArrayAdWithUnit`, `AutoDerivative<double>`,
`AutoDerivativeWithUnit` stay bound classes with the names Python already uses (`ArrayAd_double_1`,
`AutoDerivativeDouble`, ...): one binding function template per class template, instantiated per rank.
`blitz::Array<AutoDerivative<double>, N>` arguments (the `vector_auto_derivative` use in muses is the related
vector type) need a decision: convert from a numpy object array as SWIG does today, or require an `ArrayAd`.
Record the SWIG behavior in FT3(g) and match it. The arithmetic operators on `AutoDerivative` are in `%extend`
or `%pythoncode` blocks today and are hand conversions.

**From the skeleton's P7 (2026-11-23):** the rules' caster already takes a `blitz::Array` of anything numpy
can't hold: a nested tuple out; a list, a tuple or a numpy object array in. So matching SWIG costs nothing
to write. What it costs to run, in a debug build: about 7 us per element to Python and 2.5 us from Python
(70 ms and 25 ms for 10,000 elements), against 1.5 ms for an `ArrayAd` of the same size with its two arrays
as numpy views. So the object array is fine for small arrays and arguments, and anything the size of a
spectrum passes an `ArrayAd`. `blitz::Array<std::string, N>` works the same way (a list of anything else is
a `TypeError`). Samples: `array_ad_sample_nb.cc` (the family over the rank from one function template, with
framework's Python names, pickled; the value and gradient type with its operators), with the export keys by
alias, since a macro argument can't hold the comma.

### 6.6 The generated RT interface files

`lidort_interface_*`, `vlidort_interface_*`, `spurr_interface_*`, `twostream_interface.*` and
`first_order_interface.*`: about 80k lines of C++, Fortran and `.i` (6.1k lines of `.i`), almost all plain
accessors on structs with column-major arrays. What the code does and what else could do it is in
`rt_interface_alternatives_2026-11-19.md`.

**Decided 2026-11-19 (§0): they are generated, the generator lives in this repository, its output is made
small, and the full field interface is kept.** This replaces "they are source now" (2026-11-10) and closes
Q19. No third-party tool does the job: Shroud and SWIG-Fortran wrap C++ for Fortran, f90wrap and gfort2py
stop at Python, FortWrap wraps procedures and not type components.

**Where the work is:**

| Phase | Step | What |
|---|---|---|
| F1 | 2a | Generator into the repository, repaired, hand edits carried back, output identical to the tree; `check_rt_interface.sh` in `check_all.sh`; from then on no generated file is edited directly |
| F1 | 3, 4, 5 | Warnings, clang-format and clang-tidy fixes through the templates |
| F4 | 1b | `std::shared_ptr` in the templates |
| F5 | 0, 2a | nanobind templates in the table form replace the `.i` templates; these files leave the converter's load |
| F6 | last of Tier B | Headers and Fortran in the table form, `mdspan` views, the Spurr base derived from the two field tables |

**The generator** (`../rt_interface_generation`, 48 commits, the last on 2023-02-09, `5223b2d`): 3.3k lines of
Python and 18 Jinja2 templates (1.2k lines); 36 files, 174 KB, a 272 KB `.git`. The clone on this machine has
no remote configured, which is one more reason to bring it in (F1 step 2a). LIDORT and VLIDORT are one generator (`spurr_ms_parse.py`,
`spurr_ms_output.py`, one set of templates); their two configuration files differ in paths and module names,
and VLIDORT adds a table renaming nine fields to their LIDORT names. So every change is made once for both.
2stream and first order share the parser, the variable wrappers and the Fortran masters template, and have
their own, simpler, C++ masters template (their classes own their arrays and pass them as flat arguments).
Its Fortran inputs are in this repository (`thirdparty/lidort-3.8`, `thirdparty/vlidort-2.8`,
`thirdparty/2stream`, and `thirdparty/lidort-3.8/lidort_focode` for first order).

**Runs of 2026-11-10 and 2026-11-19.** Nothing in that repository or in framework was changed; output went to
scratch directories.

* **The parser.** The generator was written for the F2PY G3 `fparser` (`github.com/pearu/f2py`, Pearu
  Peterson), which can't be pip-installed any more. That project was taken over as `fparser` by STFC
  (`github.com/stfc/fparser`; 0.2.5 on PyPI, releases through 2026). The one package holds two parsers:

  | | `fparser.one` | `fparser.two` |
  |---|---|---|
  | What it is | The original parser, as the generator uses it | A rewrite: one class per rule of the Fortran 2003 standard, with Fortran 2008 additions |
  | Size | 5.3k lines | 18k lines |
  | How it reads | Statement by statement with regular expressions; tolerant | By the grammar; strict, stops on anything not standard |
  | What it gives | A statement tree plus an analysis (`.a.module`, `.a.variable_names`, `Variable` objects with type, dimension, intent), which is what the generator is written against | A parse tree only, with helpers to walk it (`walk`, `get_child`) and a basic symbol table |
  | Status upstream | Kept, "available but not supported" | The supported one, and where the releases' changes go |

  There is no third one: `fparser.two` in the newest release is the current form.

  *Tried with `fparser.one`:* with the imports changed to it and one call replaced (`get_bit_size()`, which
  it lacks), all five scripts run on Python 3.13 with only `fparser` and `jinja2` installed, and write byte
  for byte what the old parser wrote.

  *Tried with `fparser.two`* (reading only, no port): it parses 83 of the 85 files the five scripts read
  (the definitions, masters, supplements, 2stream, first order), in 66 seconds. The two it stops on are
  `lidort_pars.f90.in` and `vlidort_pars.f90.in`, at the CMake placeholders (`@LIDORT_MAXLAYER@`); with the
  placeholders filled they parse (113 and 132 declarations). From the trees, the derived types with each
  component's type, kind, dimensions and name, a master's argument list with types and intents, and its
  `use` statements all come out directly. What does not come for free is the analysis: the generator
  reaches into `fparser.one` objects on 86 lines, 62 of them in `variable_wrappers.py`.

  **Decided (§0): port to `fparser.two`**, through a model of the generator's own (F1 step 2a), so the
  parser is touched in one file. The size of that file is an estimate (a few hundred lines). The port is
  checkable exactly, since the output must not change by a byte.
* **LIDORT, VLIDORT and Spurr: the scripts run unchanged and write 24 files. 18 are identical to
  framework's** (all eight Fortran files, both `_serialization.cc`, both `_types_test.cc`, all VLIDORT
  masters and `.i` files, three of the four Spurr files). The six that differ, differ only by hand edits
  made in framework and not carried back:

  | File | Lines differing | Cause |
  |---|---|---|
  | `lidort_interface_types.h`, `vlidort_interface_types.h` | 25 each (the same edit) | `21454b28` (2026-09-22): the bool-array setters sized from the wrong array |
  | `spurr_interface_masters.h` | 16 | `21454b28`: `public virtual Printable<...>` → `public Printable<...>` on eight classes |
  | `lidort_interface_masters.h` | 58 | Eight `print_to_string()` methods removed by hand (and a final newline) |
  | `lidort_interface_masters.i` | 25 | `be8a954d` (`print_parent` added), `c3952edf` (`%fp_shared_ptr` → `%shared_ptr`) |
  | `lidort_interface_types.i` | 4 | `c3952edf` |
  | `lidort_interface_masters.h`, `vlidort_interface_masters.h` | 3 places each (added 2026-12-10, after the count above; makes VLIDORT masters differ too) | F0 step 9a, bug 96: the three `run()` of each put `*_out().status()` into the exception's message and no longer print it to stderr; carried into `templates/lidort_masters.h` and `templates/vlidort_masters.h` at F1 step 2a |

  Two things this shows about framework's files: the LIDORT `.i` files got SWIG cleanups that the matching
  VLIDORT `.i` files did not (VLIDORT still has `%fp_shared_ptr` and no `print_parent`), and
  `lidort_interface_types.i:13` reads `/%shared_ptr(FullPhysics::Lidort_Pars);` with a stray `/` (from
  `c3952edf`). Both go on the FT list to check from Python, and both are settled by F1 step 2a.
* **2stream and first order: broken by one thing, repaired in a scratch copy.** The scripts (last touched in
  2018 and 2021) ask for templates `interface_masters.h` and `.i`, which were renamed
  `interface_masters_concrete.*` in December 2022 and then given abstract-base accessors that only the
  LIDORT and VLIDORT wrappers support. With the templates from before the rename
  (`d41daa8^:templates/interface_masters.{h,i}`) put back under a new name and made the default for these
  two scripts, and 2stream's two modules listed in framework's order, both run:

  | Output | Against framework's file |
  |---|---|
  | `twostream_interface.F90`, `first_order_interface.F90` | identical |
  | `twostream_interface.h` | 113 lines: the blocks marked `MANUAL CHANGE` and `MANUAL EDIT` (non-virtual `Printable`, `print_to_string` removed, seven non-const BRDF accessors, setters for `nlayers` and `ntotal`, serialization declarations) |
  | `twostream_interface.i` | 44 lines: marked manual changes (`GenericObject` base, `print_parent`, pickle, three attribute spellings) |
  | `first_order_interface.h` | 65 lines: non-virtual `Printable` and `print_to_string` removed on seven classes, the same edits as LIDORT's |
  | `first_order_interface.i` | 24 lines: `%shared_ptr` and `print_parent` |

  `twostream_interface_serialization.cc`, `first_order_interface_serialization.cc`,
  `lidort_interface_masters_test.cc` and `twostream_interface_test.cc` are not generator output. The first
  order script writes a serialization file in LIDORT's temporary-file form, which is wrong for those
  classes; framework's is hand-written and stays.
* It writes what the modernization removes: `boost::shared_ptr`, SWIG `.i` files, Boost.Test cases in the old
  style. Each is a template change in the phase that removes it.

**The table form.** Today each field costs about thirty generated lines of C++ (accessors, print, size check,
array link) and about five of `.i`, and LIDORT and VLIDORT repeat 364 accessors that are the same in name, type and
rank (of 488 and 519), a third time in the abstract Spurr base. In the table form the generator writes one
line per field (type, rank, name) and one shared template expands it; the base is the part of the two tables
that agrees. The size afterwards is an estimate (a few thousand lines in all), to be measured in the F5
rehearsal. What must not change: class and accessor names, the Python names, zero-copy views on the Fortran
memory, and the logical-to-`bool` conversion.

**Things the generator keeps as they are, to look at when their phase comes:** serialization of the LIDORT
state through a temporary file (`TemporaryFile` in `*_interface_masters_serialization.cc`; F2 replaces
`boost::filesystem::unique_path`, §5 F2), and `copy_from_sup`, which copies a BRDF supplement type into a
LIDORT type of the same layout and must be rechecked at every LIDORT upgrade.

### 6.7 Metaclasses

`class MusesObservation(rf.ObservationSvImpBase, metaclass=abc.ABCMeta)` raises `metaclass conflict` with
nanobind (tried against the skeleton's build on 2026-11-10; with SWIG the C++ class's metaclass is `type`, so it
works today). **Decided (§0): remove the `ABCMeta` use; the bindings do nothing special.** The fix downstream is
to drop `metaclass=abc.ABCMeta` from the class statement; `@abc.abstractmethod` decorators can stay as
documentation but no longer stop instantiation, so a method that must be overridden should raise
`NotImplementedError` in the base. framework's own Python has no such class. This goes at the top of the release
notes, since refractor-muses meets it at import.

### 6.8 CMake

`find_package(nanobind CONFIG)` through `python -m nanobind --cmake_dir`; `nanobind_add_module` for the
extension; `Development.Module` only (no `libpython` link; conda's python 3.15 has none); the binding sources
with default visibility; the docstring table and stub rules from the skeleton's `CMakeLists.txt`; the rules
library's `lib/*.cc` compiled into `librefractor`, which stays free of Python. About 300 binding translation
units replace 298 SWIG ones, and they are much smaller: measure the build time before and after.
**Measured in the skeleton (2026-11-23; rifle, 40 cores, gcc 15.3, `-O2`):** 300 synthetic binding files
(a director, two constructors, two properties, seven methods each) in one module build in 70 s at `-j30`,
2016 s serially (6.7 s per file); the module is 7.1 MB, imports in 0.14 s, and `nanobind.stubgen` takes
0.3 s. `NB_STATIC` and `NB_SHARED` are the same. A lower bound per file (framework's classes are bigger),
but nothing argues for more than one module, against 78 MB for `_swig_wrap.so` (§11).
Also from there: a test that every name given to `doc()` exists in doxygen's output
(`nanobind_test.py::test_docstring_names`; it fails for a module built without doxygen, as step 7 wants),
which needs the project's namespace given to doxygen (`NB_NAMESPACE`; `PREDEFINED` in
`doxygen_nanobind.cfg`) and the rules library's headers in doxygen's input; and a `stubs` target. No downstream
C++ extension module has to be supported (§0), so the `share/refractor/swig` install goes with nothing replacing
it; the type registry stays shareable only because the rules library is shared with geocal. The install has
one layout, everything inside the Python package, the SDK included (§16.1, F5 step 6a).

### 6.9 Python API changes to record (starting list)

One extension module, per-file modules gone (`refractor.framework_swig.<file>`); no `.this`; the same C++
object returned twice is the same Python object; `isinstance` with a secondary base or `GenericObject` is
`False`; `ABCMeta` conflict (§6.7); `None` rejected with `TypeError` unless the C++ accepts null; keyword names
are the C++ parameter names (**changed 2026-12-07, DR29 (b): lower snake case**, below); `TypeError` for wrong-type errors and new `cpp_exception` / `cpp_source`
attributes; `Array_*` classes from `boost::array` gone (numpy arrays instead); a non-const `blitz::Array&`
argument rejects read-only and converted arrays; SWIG-era pickles can't be loaded (`.xml` and `.bin` shelves
are expected to still load, with no promise; `.json` shelves get no shim); `weak_ptr` to a Python-only director object expires at once;
`swig_shelve` → `cxx_shelve`; `LuaCallback`, `LuaState` and `LuabindObject` are no longer in the Python module.

**From the design items (2026-12-07; each only if its row is taken, and each then a row of the upgrade
guide):** classes and functions removed (F1 step 2b: `clone()` on components with `deep_copy` or
`copy.deepcopy` in its place, **which is decided** (§0); the rest of DR1 to DR8 as ruled on 2026-12-07, F1 step 2b's list: the dead solver
layers and the executor and output modules, named here that morning, were kept); the package namespace (F1 step 14: no `rf.np` and the like, the factory under its subpackage name);
`StateVector.attach` and no settable `observer_claimed_size`, derivatives present after attach (FD1);
`StateMapping.mapped_state` taking the full values (FD2); `RadiativeTransfer` subclasses implementing
`reflectance` only, `ForwardModel` without `setup_grid` and `spectral_domain_type_preference` (FD4);
`RtAtmosphere` without the `*_wrt_rt` functions, one `AtmosphereStandard` constructor (FD5); value copies
that are deep and complete (FD7); `sensor_index` everywhere (FD8); keyword arguments in lower snake case,
enums as enums, `==` by value on the unit types, new operators, properties by a written rule (F5 step 5a);
results returned as tuples or structs (F5 step 12).

**As ruled at the FT2 sitting (2026-12-07; replaces the paragraph above, kept as the record: the dead solver
layers and the executor are kept, the counter's setter and `setup_grid()` stay one release, `mapped_state`
keeps its signature, the `*_wrt_rt` functions move rather than go).** Each a row of the upgrade guide:

* **Removed names** (F1 step 2b): `clone()` on components (`copy.deepcopy` in its place; the value types'
  `clone()` and `copy()` stay); `spectral_domain_type_preference`; the `Dispersion` alias; the
  `high_res_extension` setters of `Ils` (pass the units to `IdentityIls`'s constructor); `band_name` of
  `IlsImpBase`; `state_used()`; `reset_timer`; `HdfConstant`; the `Perturbation` classes; `rf.plot`,
  `safe_matplotlib_import`, `executor.testing`; the MUSES modules (`muses_osp`, `config.muses_simulation`,
  `factory.creator.muses`, `factory.creator.gmao`, `input.gmao`); `rf.np_to_array_ad` (F5: use
  `rf.ArrayAd(...)`); `Observer<NamedSpectrum>` by reference (F5); `sample_grid()` (FD4: `pixel_grid()`);
  `reflectance_ptr` (F5); the Stokes functions on the `RadiativeTransfer` base (FD4: on
  `RadiativeTransferFixedStokesCoefficient`); the Python 2 operator names `__div__`, `__rdiv__` (F1 step 2b); `.json` and
  sqlite shelves, `shelve_time_after` (F5 step 8).
* **Names moved to `rf.heritage`** (F5 step 5a): the Connor chain (`rf.heritage.ConnorSolver` and the rest of
  F1 step 2c's list), `Level1bInfo`, `ExampleLevel1bInfo`; the Python executor, `configuration_interface`,
  `output` under `refractor.framework.heritage`, imported by name, not at package import.
* **Deprecated for one release, still working in 2.0:** `ForwardModel.setup_grid()` (a no-op; the grid is
  built in the constructor, FD4); the `StateVector.observer_claimed_size` setter (FD1: `attach(obs, start)`).
* **Changed behaviour:** `copy()` of `SpectralRange`, `SpectralDomain`, `Spectrum` and `NamedSpectrum` keeps
  the uncertainty and `sample_index` (F0 step 9), and copies are deep (FD7); `ArrayAd` indexes and shapes are
  checked (F0 step 9); derivatives seeded on attach (FD1); `StateMappingAtIndexes.mapped_state` returns a copy
  (FD2); unit labels of thermal and Chapman results (FD4, bug 27); `==` by value on the unit types, with the
  written hashing rule (F5); `extra_python_init.py` runs only when asked (F1 step 14).
* **Keywords and `None`** (F5 step 5a, step 5): every function and constructor takes keywords, in lower snake
  case (`sensor_index`, `value_units`); one flag name per meaning across the RT classes; `None` only where C++
  accepts a null, else a `TypeError` naming the argument.
* **Enums** (F5 step 5a): real enums, the values also on the class and still equal to their `int`.
* **Exceptions** (F1 step 6, F5 step 5a): subclasses that are also `ValueError`, `IndexError` or `OSError`,
  each still a `RuntimeError`; the backtrace an attribute, not in the message.
* **Properties** (F5 step 5a): a written rule, each changed name listed; defining `name` where the base
  dispatches `_v_name` raises at class definition.
* **Unchanged on purpose:** `sub_state_identifier` (undispatched); calls of the `AtmosphereStandard`
  constructor (one constructor with optional aerosol, ground and surface temperature, `rh`, `constant` and the
  argument order kept, FD5); `num_channels` and `number_spectrometer` (DR29 (c)); `reflectance`'s name
  (Q38); the per-rank class names (§6.5); results as tuples or structs only in F5 step 12.

---

## 7. `mdspan` and the Blitz interface

### 7.1 What `mdspan` is for here

The decided rule is "Blitz inside, `mdspan` at interfaces that pass a buffer", for new and changed signatures.
It does not make Blitz disappear from framework's API: `blitz::Array` and `ArrayAd` are the vocabulary of the
physics interfaces (3,441 and 844 uses), with value semantics, slicing and expression templates that `mdspan`
doesn't have. What `mdspan` does is stop Blitz from being *required* at the edges, where the other side isn't
Blitz: numpy, Fortran, C libraries, files.

Mechanics, all from the rules library: `cxx_python_rules_mdspan.h` aliases an `mdspan` implementation into the
project namespace as `md`. In the skeleton and geocal that is the Kokkos reference implementation (conda-forge
`mdspan`, pinned snapshot; `namespace md = Kokkos;`), because gcc 14 has no `<mdspan>`. **framework's floor is
gcc 16, so here `md` is `std`** and no `mdspan` package is needed (checked 2026-11-10 with the env's gcc 16.2:
`std::mdspan` with `layout_left` and `m[i, j]` compiles and runs as C++23). The header needs a switch for this
(for example on `__cpp_lib_mdspan`), to be added in the skeleton so the three copies stay the same file.
**Added there (P0, 2026-11-23):** the switch is a macro, `CXX_PYTHON_RULES_STD_MDSPAN`, decided at configure
time by a compile test and written into the installed configuration header, so a program built against the
installed library with other flags gets the library's `md` (and an `#error` if its compiler lacks it). Copy
the CMake test (`SKELETON_STD_MDSPAN`) and put the define in framework's installed configuration header; the
installed CMake package then doesn't look for the Kokkos headers. In gcc 16.2 `__cpp_lib_mdspan` is `202207L`
in C++23, and `__cpp_lib_submdspan` exists only in C++26. The skeleton's one `submdspan` use became a Blitz
slice, so the rule is settled: no `md::submdspan` and no `md::dims`. One
difference to watch: `std::submdspan` is C++26 and libstdc++ 16 provides it only with `-std=c++26`, while the
Kokkos snapshot has it in C++23. If `blitz_mdspan.h` or the Tier B code needs sub-views before the move to
C++26, build them through Blitz (slice the `blitz::Array`, then take the view) or keep Kokkos for that one use.
Also `blitz_mdspan.h` gives a view of a `blitz::Array` (always a `layout_stride` view today; corrected
2026-11-12) and builds a `blitz::Array` over an `mdspan`'s memory. In C++23 mode index with
`m[i, j]`; inside a Boost.Test macro write `(m[i, j])`.

### 7.2 Tier A: the Python boundary (required, part of F5)

numpy ↔ `mdspan` ↔ `blitz::Array`, in `blitz_array.h`. framework-specific requirements:

* **Column-major**: a Fortran-ordered numpy array maps to a `layout_left` view and a `ColumnMajorArray` without a
  copy; a C-ordered one passed where the C++ needs Fortran order is either copied or rejected, per parameter
  (const reference: copy; non-const reference: reject). FT3(g) records what SWIG does.
* **Element types**: `double`, `float`, `int`, `bool`, `std::complex<double>` if any `.i` uses it, and
  `std::string` arrays (`blitz::Array<std::string, N>` appears in the state-vector name functions; that one is a
  list conversion, not a buffer). List the types from the `.i` files and set
  `CXX_PYTHON_RULES_BLITZ_OWNER_TYPES` to match.
* **Read-only**: a `const blitz::Array&` return is a read-only numpy view that keeps the C++ owner alive.

### 7.3 Tier B: the C and Fortran boundary (F6, first)

Today the code passes arrays to Fortran and C as raw pointers taken from Blitz: `dataFirst()` 138 times in 14
files, raw `double*`/`int*` in `l_rad_driver.cc` (37), `radiant_driver.cc` (23; deleted in F1 step 2b, triage B2), the three `absco_*.cc` (which
`const_cast` into Blitz storage), `pca_eigensolver.cc`, `rayleigh_young.cc`, `ground_brdf.cc`, and the GSL
wrappers in `fp_gsl_matrix.cc`. Nothing checks that the array is contiguous, in the order the callee expects, or
of the size the callee assumes; a slice or a row-major array passed by mistake gives wrong numbers, not an error.

Proposal: two small helpers, new code next to `blitz_mdspan.h` (which only makes `layout_stride` views today);
whether they live in framework or in the shared rules library is decided in the skeleton's P9:

* `fortran_view(A)` returns a `layout_left` `mdspan` over a Blitz array and throws if the array isn't contiguous
  and column-major; `fortran_copy(A)` makes a column-major temporary when a copy is acceptable.
* the `extern "C"` wrappers take `mdspan`s (extents visible in the signature) and pass `data_handle()` on.

The hand-written drivers (`l_rad_driver`, `radiant_driver` until F1 step 2b deletes it, `first_order_driver`, `twostream_driver`,
`pca_eigensolver`) are converted one at a time, each against its existing regression test. The generated
RT interface files are converted last and through their templates (§6.6, F6). The skeleton's `lib/raster_sample.{h,cc}` is the worked
example for "raw pointer plus sizes → `mdspan`", including the contiguity check and the temporary.

### 7.4 Tier C: narrow data interfaces (F6, planned)

Interfaces that only move a block of numbers and gain from accepting any storage: `HdfFile` read and write (the
1,030-line header is templated on Blitz rank and type), the `Output*` classes, `AsciiTableFile`, the ABSCO table
readers, `linear_algebra.h` wrappers over GSL. For these, add an `mdspan` overload and make the Blitz one a thin
wrapper, as geocal plans for `RasterImage::read_ptr`. No caller has to change. **Decided (§0): this is planned work in F6**, one interface
at a time in the order listed, each with a test that passes non-Blitz storage (a `std::vector`, a numpy buffer
through the binding) and a test that the Blitz overload still gives the same result. The list is the scope;
additions are proposed, not slipped in. `HdfFile` is the largest and goes first only if FT has given it enough
tests; otherwise start with `AsciiTableFile` (since the sitting it is test support, out of the library: DR6). **2026-12-07:** the list is read again after the FT2 sitting
(Phase F6 says why: `AsciiTableFile` has no user outside tests and the `Output*` classes only Lua-era ones).

### 7.5 Tier D: the numerical API (not planned)

`Pressure::pressure_grid()`, `ForwardModel::radiance()`, `StateVector::state()` and the rest keep returning Blitz
arrays and `ArrayAd`. Replacing them would touch every class and every downstream caller for no gain in
correctness, and `ArrayAd` (value plus a rank+1 Jacobian with shared storage and `.reference()` rebinding, 304
uses) has no `mdspan` equivalent. What would reopen this is written in the skeleton's
`cxx_python_rules/README.md` ("Why Boost.Serialization and Blitz"): Blitz failing to build on a compiler we need,
with no patch that leaves its API alone.

### 7.6 Blitz itself

Use the conda `libblitz` (the supplement already does). `thirdparty/blitz/blitz-7bcf9cf.tar.gz` and
`FindBlitz.cmake`'s fallback build stay (§0); check whether commit
`7bcf9cf` differs from 1.0.2 in anything framework uses. Code must build against conda-forge's unpatched 1.0.2.

---

## 8. Changes in `refractor-build-supplement`

| When | Change |
|---|---|
| Before FT (FT0) | ~~`linux/pixi.toml` and lock: `clang-tools`, `gcovr`, `pytest-cov`~~ Not needed: they are in framework's own `env/linux` (2026-11-24, §0). The rows below that add a development tool to the supplement's `linux/pixi.toml` (`fparser`, `scikit-build-core`, `auditwheel`) now mean `env/linux` here; the recipe rows stand |
| F0 | `support_files/build_conda*.txt`: `-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`; new files for the sanitizer and coverage builds if they are driven from the supplement |
| F0 | The recipe: drop the `pytest <8.2` pin once FT0 fixes the test support |
| Before FT (FT0), at least the `FindVlidort` check | **A `vlidort` package** (not `muses-vlidort`, which stays as it is), built like `muses-package/lidort` (library and `.mod` files), added to the framework recipe's host and run requirements and to `linux/pixi.toml`; `-DVLIDORT_DIR=$PREFIX` in the recipe and in `support_files/build_conda*.txt`. Today VLIDORT is built from framework's `thirdparty/` |
| Before FT (FT0), so the baseline is measured with the fixes | **Rebuild `lidort` and `vlidort`** for the `rifle` thermal fixes (F0 step 2). **Done 2026-11-22** (supplement `cf4df6f`, `1fd1dff`): both recipes at `tag: v1.12.0`, `lidort` build 4 and `vlidort` build 1 in the channel and the lock. `muses-env` is at the lock (checked 2026-11-24: `lidort` build 4, `vlidort` build 1, installed 2026-11-22), and `env/linux` has the same builds |
| F1 | `linux/pixi.toml` and lock, and the `refractor-development-tools` recipe: `fparser` (0.2.5 or later; from conda-forge if it is there, else PyPI) and `jinja2` (already in the environment), for the RT interface generator (F1 step 2a). Needed to regenerate and to run `check_all.sh`, not to build |
| F0 | A `luabind` recipe, moved from framework's `conda_recipe/luabind` and converted to `recipe.yaml`; used only by the Lua compile-check environment. **Done** (supplement `5fbdd42`, `255d336`; `luabind-0.92-h07d0ec3_0` in the channel, deliberately not in the lock) |
| F0 | Lua: nothing in the released package (§0). Remove `-DLUABIND_ROOT_DIR=$PREFIX` from the recipe, which names a luabind the package never had. The Lua compile check's environment is separate (a `luabind` package in the channel is one way to make it, not required) |
| F4 | A `BUILD_PYTHON_BINDING=OFF` configuration for the broken window, and no `develop_2_0` builds in the docker CI until F5 |
| F5 | `nanobind` added (no `mdspan` package, §7); `swig` removed (`doxygen` stays: the docstrings are generated from it at build time); the install target removes `refractor/framework_swig` and the stale files under `site-packages/refractor/`; the recipe's `RefractorTargets.cmake` `sed` checked against the new exported targets |
| F1 | The recipe and `build_conda*.txt`: `-DREFRACTOR_INSTALL_SDK=ON` if the default is ever not enough; the `sed` on `$PREFIX/cmake/RefractorTargets.cmake` **has to go**: the file is in `lib/cmake/Refractor` since F1 step 9a (2026-12-26) and has no absolute path, so the `sed` would stop the recipe on a missing file (check by building the package and running `test/sdk_consumer/run.sh` against it) |
| F1 | The recipe's `scripts/activate.sh` and `deactivate.sh`: `REFRACTOR_INPUT_PATH` and `REFRACTOR_TEMPLATE_PATH` **have to go**. The data is in the package since F1 step 13 (2026-12-26) and the variable overrides that, so the old setting would name a directory that isn't there. The supplement's `Makefile` line 1708 (`set_env_vars.py`) sets `REFRACTOR_INPUT_PATH` too and changes with them (found 2026-12-28) |
| F5 | `scikit-build-core` added to `linux/pixi.toml` and the recipe's host requirements. The recipe keeps a CMake build directory, because it runs the C++ unit tests (§0); the Python package is then installed from that directory by `cmake --install` (decided from the skeleton's P10, 2026-11-23: `pip install` reusing the directory reconfigures and rebuilds it; F5 step 6a), which writes the `dist-info` itself. The conda package contains the SDK either way, inside the Python package (§16.3), so the recipe has no `include/`, `cmake/` or `lib/librefractor.so` to list. `setup_fp_env.sh`, `extra_for_setup` and the activate and deactivate scripts are deleted |
| F7 | The wheel target (§16.5): `auditwheel` and `patchelf` added to `linux/pixi.toml`; a Makefile target that runs framework's `script/build_wheel.sh` and one that runs the bare-container test, beside `install-refractor-framework`. While both forms exist the conda `refractor-muses` package goes on depending on the conda `refractor-framework` package |
| After F5 | The recipe's pinned commit moves to a `develop_2_0` commit only together with a refractor-muses that has been ported (out of scope here) |

The supplement's docker CI builds framework from source (`BUILD_FRAMEWORK=yes`); it follows `master` until then.

---

## 9. What refractor-muses will have to change

Out of scope as work; in scope as a record (§0). `RELEASE_NOTES_2.0.md` gets a section "Porting refractor-muses"
with one entry per break: what fails, where it was seen (file and line in the muses copy read), and the fix.
Known so far, from §3.3 and §6.9:

| Break | Where in refractor-muses | Fix |
|---|---|---|
| `metaclass conflict` at import | `muses/muses_observation.py:141` (source of 2026-12-07; 135 in the installed copy), `class MusesObservation(rf.ObservationSvImpBase, metaclass=abc.ABCMeta)` | Drop the metaclass (§6.7) |
| Pickles written by the SWIG build don't load | `refractor_retrieve_class.py` (`pickle.dump([self, kwargs])`), observation caches in `muses_reflectance_observation.py` | Rewrite the pickles with the new build; `.xml`/`.bin` archives are unaffected |
| `None` for a `shared_ptr` argument is a `TypeError` unless C++ accepts null | `rf.SolarReferenceSpectrum(sol_rad, None)` (two places) is allowed; others to be found by the contract suite | Pass a real object, or framework adds `.none()` where null is meaningful |
| `isinstance(x, SecondaryBase)` is `False` | None found (the ten checks are on `StateMapping*`, primary bases) | Test against the primary base or use `hasattr` |
| Keyword arguments use the C++ parameter names (**changed 2026-12-07, DR29 (b), DR32: lower snake case**, every function and constructor) | None: no `rf.` call passes a keyword (checked 2026-12-07) | — |
| `refractor.framework_swig` and its per-file modules are gone | None found (all imports are `refractor.framework`) | Import from `refractor.framework` |
| `swig_shelve` module renamed `cxx_shelve` | `read_shelve` is imported from `refractor.framework` (one place), which keeps working | — |
| `setup_fp_env.sh` and the conda activate script are gone; data is found from the package (§16.2) | Whatever sources `setup_fp_env.sh` or reads `REFRACTOR_INPUT_PATH`, `REFRACTOR_TEMPLATE_PATH`, `REFRACTOR_INSTALL_PATH` (none found in the installed refractor-muses packages, grep of 2026-11-16; its run scripts not checked) | Drop the sourcing; ask `refractor.framework` for the data directory. `REFRACTOR_INPUT_PATH` still works as an override |
| `refractor.framework`'s GMAO reader and its creators (`PressureGMAO`, `TemperatureProfileGMAO`) are gone (F7; **since 2026-12-07 F1 step 2b, DR8**) | `omi/config/retrieval_base_config.py:141-149`, when `GMAO_PATH` is set | ~~Creators built on refractor-muses's `GmaoReader`~~ None: `omi/config` is removed (DR8 row below) |
| A Python subclass's own `__getstate__`/`__setstate__` are used when it is inside a C++ archive (the SWIG build wrote and restored `__dict__` and ignored them; fixed in the rules library from the skeleton's P8, 2026-11-23). Outside an archive nothing changes | The observation classes that define `__getstate__` (to be listed by the contract suite) | Normally none: the state written is now the one the class chose. A `weak_ptr` held in a Python subclass's `__dict__` to an object of the outer archive still comes back null (pinned by a strict `xfail` in the skeleton) |
| Overrides of observer callbacks now get the real object, not a copy | 35 `notify_update` mentions | Normally none; code that relied on a private copy must copy explicitly |
| Not a framework change, but arrives with the same environments: **python 3.14 starts `multiprocessing` with `forkserver`, not `fork`** (framework's default environment moved to 3.14 on 2026-12-06), so a `Process` argument must pickle | `muses/refractor_retrieve.py:234` (213 in the installed copy) passes `args` and the whole `RefractorRetrieve` object to a `Process` (one per sounding, "to avoid accumulation of memory from small memory leaks"); framework's own python uses no `multiprocessing` (checked 2026-12-06) | `multiprocessing.get_context("fork").Process` where it relies on fork, or make the arguments picklable; geocal hit the same (its §11.1) |
| refractor-muses' own stub package for framework is found before the stubs framework ships (PEP 561) | `stubs/refractor-framework-type-stubs` (347 `.pyi`, `mypy stubgen` output importing `refractor.framework_swig.*`) | Delete it and its path dependency, and type-check against framework's stubs (F5 step 7; DR35, ruled 2026-12-07). Its mypy run may then report mismatches the old stubs hid |
| A classmethod assigned onto a bound class, and a method onto a bound instance, must still be possible | `muses/retrieval_array.py:186,207,234` (`rf.StateMappingBasisMatrix.make_maps`, `from_x_subset`, `from_x_subset_exclude_gap`); `muses/refractor_fm_object_creator.py:269` (`fm.notify_cost_function = types.MethodType(...)`) | The method on an instance: to be seen in FT6 under nanobind. **The three classmethods move into framework** (DR22, ruled 2026-12-07; FD2), so the patch goes |
| Python subclasses that leave pure virtuals undefined | The two `RadiativeTransferImpBase` subclasses (no `number_stokes`, `number_spectrometer`); the `ForwardModel` subclasses (no `spectral_domain_type_preference`) | **None** (2026-12-07): the Stokes functions leave the `RadiativeTransfer` base (DR11, FD4) and `spectral_domain_type_preference` is deleted (DR4, F1 step 2b) |
| **The rows below are the design items (2026-12-07), ruled at the FT2 sitting the same day** (each row's ruling: the review's table, last column) | | |
| DR1 (**decided 2026-12-07**, §0): `clone()` is no longer a virtual of the component interfaces | Nine `def clone` (eight under `python/`, one in `tests/`; none is called from Python) | Delete them (harmless if left); `copy.deepcopy` as today |
| `hdf_band_name` is gone, with the constructor argument (JPL #11, F1 step 2b, 2026-12-25; the maintainer the same day: everywhere, the argument included) | `muses/refractor_fm_object_creator.py:420` (`IlsFastApply`) and `:481` (`IlsTableLinear`), each passing the band name twice; `omi/config/base_config.py:97,195` (goes with `omi/config`, DR8) | Remove the second band name in the two calls; until then they raise a `TypeError`. Its saved archives still read |
| DR4: the `Ils` setter `high_res_extension` is gone; `IdentityIls` takes the extension's units in its constructor | `tests/refwrapper_lite/simulation.py:396` (calls the setter on an `IdentityIls` to give the extension its units) | The constructor call with the units argument |
| ~~DR5, DR18: `AtmosphereStandard` has one constructor, without `RelativeHumidity` and `Constant`~~ **Not a break (2026-12-07):** one constructor with optional aerosol, ground and surface temperature, **keeping `rh`, `constant` and the argument order** (DR5, DR18) | `muses/refractor_fm_object_creator.py:808-810, 851` (the 8-positional form) | None |
| DR7, DR8, F1 step 14: the factory only under `refractor.framework.factory`; executor and output modules ~~gone~~ in `refractor.framework.heritage` (DR7, ruled); the MUSES creators, `muses_osp.py`, `config/muses_simulation.py` and the GMAO files out of framework (DR8) | `omi/config/` (13 files, imported by nothing, excluded from mypy), `tests/unit/config_test.py`, `tests/unit/raman_effect_test.py` | **Ruled 2026-12-07 (DR8): `omi/config` is removed with its two tests.** `raman_effect_test.py` is a real check of `RamanSiorisEffect` against MUSES Ring output: rewritten on refractor-muses' own object creator, or the check is lost ("After the framework work") |
| DR10: classes without a trampoline can't be subclassed from Python (`Pressure`, `XSecTable`, `Ils`, `SampleGrid`, `Absorber`, `Instrument`, `Level1b`, and the rest of F5 step 5a's list) | None: no Python class subclasses any of them (the sitting's AST scan) | — |
| DR11: the Python-subclassable RT base has `reflectance` only (the Stokes functions move down in FD4; **the base merge and `reflectance_ptr` at F5**) | `muses/muses_radiative_transfer_vlidort.py:246-260`, `muses_radiative_transfer_oss.py:233-245` | Rename the base class, delete four stub methods (at F5) |
| DR13: `ForwardModel.setup_grid()` ~~is gone~~ **stays one release as a deprecated no-op** (ruled 2026-12-07) | Eight creator call sites; `muses_py_fm/muses_forward_model.py:167` (`pass`) | **Nothing breaks in 2.0.** Delete the calls and the stubs before the release after |
| DR17: `Absorber` without the density functions; an `AbsorberImpBase` (**at F5**, ruled 2026-12-07; the FD part only makes three functions pure and `AbsorberAbsco` take `Absco`) | `muses/muses_optical_depth.py:22-53` (a dummy `XSecTableSimple` to satisfy `AbsorberXSec`), `old_py_retrieve_wrapper/muses_optical_depth_file.py`; `gas_number_density_layer` used at `muses_optical_depth.py:78,98,135` | Derive from the new base, drop the dummy table; pass its dry-air density to the Raman effect through the explicit provider |
| `RtAtmosphere` has only what an RT needs (DR15, FD5); `column_optical_depth`, the `*_wrt_rt` and `*_wrt_state_vector` functions and `intermediate_jacobian` are functions of `AtmosphereStandard`; `FluorescenceEffect` takes an `AtmosphereStandard` | None: the one call (`old_py_retrieve_wrapper/muses_py_forward_model.py:1026`) is on an `AtmosphereStandard` | — |
| One `OpticalProperties` class (DR16, FD5): `OpticalPropertiesWrtRt`, `WrtInput`, `ImpBase` and `InitBase` are gone | None: no mention in its Python (searched 2026-12-29) | — |
| `AtmosphereStandard`'s constructor (DR18, FD5): the full form with ten arguments, and in Python also the one with eight (no aerosol, no surface temperature) | None: its two calls (`muses/refractor_fm_object_creator.py:850`, `tests/refwrapper_lite/simulation.py:169`) are the form with eight | — |
| `Instrument.apply_instrument_model` has a last argument `skip_jacobian`, by default false (bug 166, FD4); `apply_effect` of a spectrum effect is unchanged | Python overrides of `apply_effect` (`muses/muses_raman.py:63`) | — |
| Python subclasses of `SampleGrid` define `_v_pixel_grid`; `sample_grid` is gone (DR14, FD4) | None (searched 2026-12-29) | — |
| `rf.vector_gas_absorption` for `AbsorberAbsco` is `rf.vector_absco`, or a list (DR17, FD5) | None: `muses/refractor_fm_object_creator.py:771` is given a list | — |
| DR21: `attach(obj, start)`; derivatives seeded on attach; ~~`StateVector.observer_claimed_size` can't be set~~ **the setter stays one release, deprecated** (ruled 2026-12-07) | `muses/current_state.py:663-670` (and `muses_py_fm/current_state_uip.py:561,610-616`); five `fm_sv.update_state(fm_sv.state)` lines (`cost_function_creator.py:156`, `refractor_fm_object_creator.py:1064`, `muses_oss_fm_object_creator.py:482,650,743`) | **Nothing breaks in 2.0.** `fm_sv.attach(obj, start=pstart)`; the five lines can go; the explicit total size stays |
| DR22: ~~`StateMapping.mapped_state` is given the full values~~ (only if DR25 rewrites the mixin); mappings accept numpy arrays (F5); the `from_x_subset` classmethods in framework (FD2) | `muses/state_mapping_update_array.py` (keeps state between two calls, as framework's did); `muses/retrieval_array.py` (wraps and unwraps `ArrayAd` eight times; `mp.name == "linear"`) | The subclass keeps its signature; the wrapping and the monkeypatch can go |
| DR26, bug 32: `NamedSpectrum.copy()` (and `Spectrum`, `SpectralRange`, `SpectralDomain`) keeps the uncertainty and `sample_index`; copies are deep | None found that relies on the lossy copy | — |
| DR28: enums are real enums, the values also on the class and equal to their `int` | 28 lines in 13 files (`rf.Pressure.DECREASING_PRESSURE` and the like) | None |
| DR29: the parameter `spec_index` is `sensor_index`; keyword names are lower snake case | None: no `rf.` call passes a keyword | — |
| DR30: exceptions are subclasses that are also `ValueError`, `IndexError` or `OSError`, still `RuntimeError` | None: refractor-muses catches no framework exception | — |
| DR31: `==` on `DoubleWithUnit` and `Unit` compares values, not identity | To be searched when the step comes | Normally none |
| DR32: `None` only where C++ accepts a null; one flag name per meaning across the RT classes; no options struct | The RT constructors are called positionally (`refractor_fm_object_creator.py:939-940, 990-992`, `tests/refwrapper_lite/simulation.py:344-345`) | None |
| DR33: defining `name` where the base dispatches `_v_name` raises at class definition; `sub_state_identifier` **unchanged** (undispatched, as under SWIG) | Two classes and a test define `sub_state_identifier` under the plain name | None |
| DR34: the namespace as F1 step 14 makes it | The names it reaches (`cross_section_filenames`, `cross_section_file_conversion_factors`, `director`, `write_shelve`, `read_shelve`, `load_config_module`, `find_config_function`, `process_config`, `refractor.framework.test`) are each kept and tested | None |
| DR36: shelves are `.xml` and `.bin` only; **old pickles that name `refractor.framework_swig` fail** (no shim) | `rf.write_shelve("fm.xml", fm)` in one test, one `read_shelve` in `omi/config` (removed) | Rewrite such pickles with the new build |

The FT6 contract suite is the early warning: each entry above is a test there, marked with the expected result
under SWIG and under nanobind.

## 10. Risks

| Risk | Handling |
|---|---|
| The broken-bindings window is long (302 `.i` files) | The rehearsal (F5 step 0); nothing else lands in the window; `master` serves downstream throughout |
| The converter doesn't cover framework's macros | Extend it before F4, found by the rehearsal; in the skeleton where a small sample settles it, here otherwise (§11) |
| An archive changes without anyone noticing | Golden files compared byte for byte, the rewrite test, XML copies of the binary fixtures, all in place before F1 step 8. A change is allowed (§0) but must be seen, understood and recorded |
| The binary fixtures can't be regenerated while the bindings are broken | No change to serialized class layouts in F4 and F5; regenerate and compare as F5 step 9 |
| **The binary fixtures can't be regenerated today** (added 2026-12-07: bug 23, the `LidortRt` creator fails, so every example configuration fails in `process_config`; whether the fixture scripts fail too is not known) | F0 step 6a, right after bug 15 and before FT3: the scripts run, repaired if they fail, and compared with the committed fixtures, before F1 step 2b, Phase FD or FT5 relies on them; a failure that can't be repaired quickly goes to the maintainer, since it changes their order |
| ~~The skeleton is behind geocal for the serialization code (added 2026-12-07)~~ **No longer (2026-12-12, §13.11):** the skeleton's `a65cc4a` brought geocal's rules library batch; `serialize_function.{h,cc}` and `cxx_shelve.py.sample` are the same in both. `ArchivePath` is geocal's own class, not in the rules library | Framework copies the rules library from the skeleton (F5 step 1) and `ArchivePath` from geocal (F5 step 8); a framework change to a shared file goes to the skeleton with its test |
| The state mixin can't be bound as framework has it (added 2026-12-07): its classes are virtual at every level, and the rules library says never to declare a virtual base as a nanobind base, so `PressureSigma` may get no Python base and `isinstance(..., rf.Pressure)` be false; 53 C++ classes and 9 refractor-muses subclasses depend on the shape | Looked at cheaply first (DR25, Q36): a skeleton sample with framework's real shape before Phase FD, about a day; the mixin stays if it binds and the loss is acceptable or repairable; only otherwise FD0's prototype of both forms, and the maintainer decides then**Since 2026-12-12 (§13.11):** a second form to try, geocal's 7.3 experiment (the second base held as a member); for framework only `SubStateVectorArray`'s data can move, not the observer part that `StateVector` reaches by pointer |
| A binding returns the right answer through a wrong pointer | The sanitizer build on the Python suite, by hand: at the end of F5, and during F5 whenever a step changes the casters, trampolines or pointer handling |
| Old bugs carried through | F0 step 9 first; three review passes |
| Tests don't cover what is converted | Phase FT, with coverage measured rather than guessed |
| The auto-derivative core breaks subtly (`namespace std` overloads, `auto` on expressions) | The `namespace std` overloads are left as they are (§0); FT3(c) finite-difference checks over every class |
| Fortran interop changes numbers | Tier B one driver at a time against regression data and F0 step 8's numerical baseline; the generated interfaces last, through their templates (§7.3) |
| The RT interface generator stops working again (it did between 2023 and 2026) | It is in the repository and `check_all.sh` runs it (F1 step 2a), so a break is seen when it happens. Its parser is `fparser.two`, the supported one, behind one module of the generator's own (F1 step 2a). Since the generated files are committed, a parser problem stops regeneration, not the build |
| The port to `fparser.two` costs more than estimated | The `fparser.one` baseline of F1 step 2a works and is what the port is compared with, so the plan is not held up: the rest of step 2a and steps 3 to 5 can go on from the baseline while the port is finished |
| The table form of the RT interfaces is harder to read and debug than the plain accessors | Tried on one type in the F5 rehearsal before it is adopted; the headers go last (F6) and can stay plain |
| The code gets slower and nobody sees it | F0 step 8's timing baseline, compared at the end of each phase |
| Numbers change without a serialized object changing | F0 step 8's numerical baseline, recorded before the C++23 switch (F0 step 3) and compared at the end of each phase |
| refractor-muses breaks | Accepted (§0). FT6 contract suite finds the breaks; §9 and the release notes record each with its fix; the recipe's pin moves only with a ported muses |
| Lua's cost grows (luabind is unmaintained; a third description of every class stays) | Scope cut to compile-only, registrations may lag (§15.6); the stop conditions in §15.4 |
| The three copies of the shared rules diverge | Exchange by diff, in either direction; a framework change to a shared file is offered back to the skeleton and geocal with its test |
| The pip build slows daily work (a fresh-directory build is ten minutes) | `ninja install` from the build directory stays the daily path; pip is for the recipe and for users (§16.4) |
| The SDK rots because nothing uses it | The consumer test (F1 step 9a), run by `ci_local.sh` |
| The wheel's repair step rots, or breaks when conda-forge changes a library (a new dependency of HDF5, a new `libstdc++`) | The bare-container test (F7), run whenever the lock changes and before a release; the repair fails, not warns, on a library it does not know |
| Two delivery forms double the release work | Both come from one build and one layout; the wheel adds the repair script and one test. The choice to drop one is brought to the maintainer when both exist (F7 step 5) |
| macOS rots unseen (no regular build) | Best effort only (§0): don't add Linux-only constructs where a portable one costs the same (no GNU-only flags without a compiler check, `std::stacktrace` and `<mdspan>` behind the feature-test macros the rules already use, keep the `osx/` pixi files and `Manifest_osx.yml` in the supplement rather than deleting them). No macOS build is run by this plan; what a first macOS build would need is listed in the release notes as it is noticed |
| The design changes grow into a rewrite (added 2026-12-07) | Bounded by the review's table and one ruling per row (§0, §1). Nothing is added during Phase FD except as a new row brought to the maintainer; a row ruled "leave" is recorded with its reason so later reviews don't raise it again; the state mixin (DR25), the one change that touches every state-holding class, is decided on a prototype (FD0), not on paper. **After the sitting (2026-12-07):** every row is ruled, several as smaller versions (DR16, DR21, DR22, DR28), two left (DR19, DR20), and the mixin is looked at through a skeleton sample first, FD0 only if that fails |
| A design change breaks behaviour no test covers | FT's tests exist before FD; each FD step writes its test first; the numerical and timing baselines of F0 step 8 are compared at each step; FD ends with a review by a session that made none of the changes |
| A reviewer's "no caller" was wrong, and a deletion breaks OCO or another instrument repository (none is on this machine) | Each deletion repeats the search on the day (F1 step 2b); the maintainer rules on each row knowing what OCO uses; the old repositories need not build against 2.0 (§0), and deleted code stays on `maintain_1.12` |
| `master` keeps changing classes that `develop_2_0` has deleted or reshaped (James McDuffie's RT driver and multi-view work) | `jpl_master` taken immediately before F1 step 2b, before FD and before each FD step on the RT classes; a list after each merge of what `master` touched against what was deleted or reshaped (§1); tell James the direction first (Q41); the multi-view row (DR37) waits for his work. **After the sitting (2026-12-07):** his RT work is merged, so nothing waits for it; DR37 is left (his multi-view work stays as it is), so it is no longer a risk; FD8's rename is a committed script he can run on his branch; what to tell him is `james_mcduffie_list_2026-12-07.md` |
| A class layout changed by FD leaves the `.bin.gz` fixtures unreadable | FD is before F4, while the fixture scripts run; F0 step 6 proves they reproduce today's fixtures first; each FD step regenerates in the same commit |
| The port of refractor-muses grows with every design item | §9 has one row per item with the fix, and most are deletions downstream (stub methods, a counter hack, a monkeypatch, wrapping code); the port is after the plan and the FT6 contract suite shows each break when it is made |
| A shared rules file picks up something only gcc 16 has, and breaks the skeleton or geocal (gcc 14) | Keep gcc-16-only features out of `cxx_python_rules/`; framework's own code may use them. The other two's minimums builds catch a slip when the file is offered back |

---

## 11. What is worth prototyping in the skeleton

framework is a peer of the skeleton and geocal (§0), so none of this is a gate. The skeleton is small and has
every build flavor and check already, which makes it the cheap place to settle a question about the shared rules
library before doing it 300 times here. Anything that is only framework's concern is done here instead.

**Reviewed 2026-11-12** against the skeleton's tree and geocal's Phase 0 and 1 results. The plan for the work is
in the skeleton: `../cxx-python-skeleton/claude_notes/framework_prototype_plan.md` (steps P0 to P10; its §3 says
what the skeleton has today for each item below). Summary:

| Skeleton step | What it settles | Needed before | Was (first pass) |
|---|---|---|---|
| **P0** | The shared rules with gcc 16: `md` as `std::mdspan` behind `__cpp_lib_mdspan` (no `submdspan` in C++23), clang 22 and clang-tidy against libstdc++ 16 | F0 step 5 | new (§7.1) |
| **P1** | geocal's Phase 1 findings carried back: one `.clang-tidy` again, the two serialization macros geocal added, a test that pins the Blitz copy rule (only a deep copy is safe) | F1 step 5 | new |
| **P2** | Blitz serialization: a sample of framework's convention for column-major members (load row-major, the class converts), and the two element types framework serializes that the skeleton's type list rejects (`char`, a class type) | F0 step 9 | item 8 |
| **P3** | `serialize_macros.py`: tests for the script and one decision (a base macro for template bases). **The dry run over framework is done** (the reviewer, 2026-11-12): 634 changes in 455 files, 11 lines left for hand work | F1 step 8 | new |
| **P4** | The CMake reference build's options: coverage first, then sanitizers, `-Werror`, debug flags under conda, stubs | FT1 (coverage), F0 step 4 | item 9 |
| **P5** | The converter. **It aborts on framework's files today** (10 of 302 raise, then an unknown base class stops the rest) and silently mis-converts `_derived` attributes and `%rename`. First make it survive and report per file, then tests (against its own frozen output), then framework's macros, with a specific rule for `%sub_state_virtual_func` (used in 13 files beyond its own); ~~the RT interface `.i` files must convert with no hand work~~ (overtaken by the decision of 2026-11-19: they are generated and leave the converter's load at F5 steps 0 and 2a, §6.6; geocal's plan §12 had this row on its list, fixed 2026-12-18) | F5 step 0 (step 1 as early as possible) | item 1 |
| **P6** | Director shapes: `Observer<shared_ptr<T>>` and `Observer<vector<shared_ptr<T>>>`, a class template with virtuals, a director deep in a virtual diamond, a pure virtual property, a pure or several-argument virtual whose override changes an argument in place, a class-scope enum, Python methods added to a bound class | F5 step 0 | items 2, 3, new |
| **P7** | A class-template family over rank bound from one function template; a minimal auto-derivative type and the decision on `blitz::Array<AutoDerivative<double>, N>`; `blitz::Array<std::string, N>` | F5 step 0 | items 4, 5 |
| **P8** | Python-side contracts under nanobind: the `ABCMeta` conflict pinned, a Python mixin as a second base with pickle and deep copy, `None` where C++ accepts null, `isinstance` | F5 step 11 (FT6 is written against SWIG and doesn't wait) | items 6, 7 |
| **P9** | `fortran_view` and `fortran_copy`: checked `layout_left` views (new construction: `blitz_mdspan.h` only makes `layout_stride` views today), and whether they are shared | F6 | item 10 |
| **P10** | A pip-built package with the C++ SDK inside it: the one layout, the SDK as a component that can be left out, discovery by a helper and a `cmake.prefix` entry point, a downstream library's link, the recipe's install form (added 2026-11-16, revised 2026-11-17; §16.4). Not the wheel | F5 step 6a | (not in the list; §16) |
| (measurement) | About 300 synthetic binding files: build time, module size, import and stub time. The SWIG figures to compare with (Release, 2026-11-16): `_swig_wrap.so` 78 MB on disk, 68 MB loaded (34 MB of code), against 36 MB loaded for `librefractor.so`; 498 MB in the Debug build; 300 generated `.py` files, 4.7 MB | F5 step 0 | new (§6.8) |

Nothing in the skeleton is needed by FT0 (its coverage and sanitizer options are taken from P4 only if they exist by then). Each step there says what framework does if it isn't done in time.

**Done 2026-11-23, all but P9** (which waits for F6): the skeleton's `modernize` branch, `88e8789` to
`736b472` and the fixes staged after them; all 16 configurations of its `ci_local.sh` pass. Each step's
"Done" paragraph in its plan has the detail, and its `implementation_plan.md` §0 has a row per step in
"Notes for geocal (and framework)". The results, and where they went in this plan:

| Step | Result | Applied in |
|---|---|---|
| P0 | `md` is `std::mdspan` with gcc 16, decided at configure time and recorded in the installed configuration header; no `submdspan`; clang 22 builds and lints against libstdc++ 16 | F0 step 5, §7.1 |
| P1 | One `.clang-tidy` with the reasons for geocal's differences; `*_BASE_OBJECT` and `*_EXPORT_IMPLEMENT` macros; the Blitz copy rule tested: an `ArrayAd`-like class ends with duplicated values after `std::swap` or a sort | F1 step 5 |
| P2 | A project-owned element type list; `char` shared; framework's per-rank archives are byte for byte the same | F0 step 9 |
| P3 | `register_serialized_base<D, B>()` for class templates; dry run 644 changes in 462 files, one line by hand | F1 step 8 |
| P4 | CMake sanitizer, coverage, `-Werror` and Debug options; stubs; the docstring-name test; found `blitz.pc`'s `-DNDEBUG -O2` on every compile line | FT0, F0 step 4, §6.8 |
| P5 | The converter runs over all 294 files: 99 `HAND CONVERT`, 19 unmarked (`print(std::ostream&)` in directors) | F5 steps 0 and 2 |
| P6 | A sample, binding and tests for each director shape, under ASan; found that `Observable<shared_ptr<X>>` couldn't be derived from; new `trampoline_tag` and `_OVERRIDE_INOUT` | F5 step 4, §6.4 |
| P7 | The class-template family; object arrays cost 7 and 2.5 us per element; string arrays | §6.5 |
| P8 | The four contract tests; found that a Python subclass's `__getstate__`/`__setstate__` were ignored in archives (fixed) | F5 step 11, §9 |
| P10 | The pip build with the SDK in the package, both consumers, the `dist-info` of a plain install; the three mechanisms hold; the recipe installs with `cmake --install` | F5 step 6a, §8, §16.4 |
| (measurement) | 300 binding files: 70 s at `-j30`, 7 MB, import 0.14 s | §6.8 |

Not done there, so still framework's: pickling a *Python* observer subclass (no sample observer has director
serialization; framework's observers are C++); a compile check of the converter's frozen output; the
`<env>/lib/cmake/Refractor` stub for plain CMake consumers (F8).

**Moved out of the skeleton:** the luabind probe (first-pass item 11: `std::shared_ptr` holders with
`enable_shared_from_this` on a virtual base). It needs Lua and luabind, which the skeleton doesn't have and
shouldn't gain. It is a twenty-line standalone program built in the Lua compile-check environment (F0 step 2),
and it still decides F4 step 4.

**The dry runs (P3, P5) read framework's tree and change nothing in it.** They are the cheapest early
measurement in this plan. P3's is done and sizes F1 step 8 (small). P5's can't be made until the converter
survives framework's files, which is why its first step is wanted early.

**Also out of the skeleton** (review of 2026-11-12): one ctest per suite and the per test case directories.
framework already has the first, and takes the second from geocal directly (FT0).

---

## 12. Questions

**Answered 2026-11-10** (recorded in §0): the carried-over decisions hold (was Q1); a maintenance branch is
wanted (Q2, first half); Lua is kept while affordable (Q5, first part); the instrument repositories need not
build (Q11); `ABCMeta` is removed (Q10); the RT interface files are source (Q12); commits are allowed for this
plan's work, with a stop at each phase end.

**Answered 2026-11-10, seventh round** (recorded in §0): no build without serialization, guards deleted (Q6);
`mdspan` Tiers A to C (Q15); the `namespace std` overloads are documented and left (Q14); Python tests and
install stay as they are; the generator choice waits for F1 (Q19; since answered, below).

**Answered 2026-11-19** (recorded in §0, §6.6): the RT interface files are generated, the generator comes
into this repository and its output is made small, the full field interface is kept, and 2stream and first
order are included (Q19, which this closes; it supersedes Q12's "source"). The generator comes in by a
subtree merge into `script/rt_interface_generation/`, from the clone on this machine, with its history (was
Q25); and its parser moves to `fparser.two`.

**Answered 2026-11-10, eighth round** (recorded in §0): the skeleton's and geocal's `.clang-format` and
`.clang-tidy` rules, `thirdparty/` excluded (the `.clang-tidy` part refined in the tenth round).

**Answered 2026-11-10, sixth round** (recorded in §0): a `vlidort` conda package; the luabind recipe moves to
the supplement; `.travis.yml` is deleted (the rest of Q7).

**Answered 2026-11-10, fifth round** (recorded in §0): `thirdparty/` stays, untested but not stale; the old
build files are removed (Q7, all but `.travis.yml`, which the sixth round settled).

**Answered 2026-11-10, fourth round** (recorded in §0): backports wait for the bug list after FT and F0 (Q2,
rest); geocal's test goals are the start, to be judged in FT (Q4); no CI is added (Q1a); extra environments
live in `env/` (Q13); threading is not a goal (revisited 2026-11-13: deferred to future work, §0).

**Answered 2026-11-10, third round** (recorded in §0): versions and branch names (Q2, first half; revised
2026-11-22 when `master` set the release to 1.12.0: the new one is 2.0.0); the recipe's version stays as it is; macOS is best effort (Q3, second half).

**Answered 2026-11-10, second round** (recorded in §0): gcc 16 is the floor (Q3, first half); no archives need
to stay loadable, so no corpus from MUSES runs and no shim for old shelves (Q8, Q9); Lua is not in the conda
package (Q16), not in the Python bindings (Q17), and may lag, compile-only (Q18).

**Answered 2026-11-12, eleventh round** (recorded in §0): the sanitizer option joins the pre-FT slice.

**Answered 2026-11-12, tenth round** (recorded in §0): geocal's `.clang-tidy` settings where its reason holds;
sanitizer and clang builds by hand at phase ends; a separate progress log.

**Answered 2026-11-10, ninth round** (recorded in §0): F4 and F5 in order on `develop_2_0`, no side branch
(Q20).

**Answered 2026-11-16** (recorded in §0, design in §16): framework is delivered as a pip-built Python package;
the C++ SDK is kept as an optional component. Second answers the same day: no self-contained wheel for now
(was Q21); the conda recipe keeps running the C++ unit tests (was Q22). Third answer: no rule that physics
goes in C++; the rule is "C++ for performance where needed" (was Q23).

**Answered 2026-11-17** (recorded in §0, design in §16): the self-contained wheel is to be explored and
probably supported beside the pip and conda form, as a second target, late in the plan (F7); the SDK is
inside the Python package, on by default, found by downstream CMake through the package.

**Answered 2026-11-24** (recorded in §0): a bug-finding phase, FB (Q26); wait, with at least one more pass
through geocal's notes before anything starts (Q28); the hardening flags measured here as geocal did, F0 step
4a (Q27); the environments as geocal's, a default on the newest packages and a locked minimums environment
(Q29).

**Answered 2026-12-02** (recorded in §0): Phase FB gets the full steps after review pass 3, a fix part (FB2)
and a review of the fixes, with the readers' areas chosen from FT2's coverage and risk numbers (Q30); geocal's
backport default for `maintain_1.12` (Q31).

**Answered 2026-12-07** (recorded in §0): the component `clone()` is removed, the value types' stays (DR1,
the first of Q34's rows; asked by the maintainer after reading the review, answered on the evidence of its
§3.2a). When it is done was offered both ways and not chosen, so it stays in F1 step 2b.

**Answered 2026-12-07, the FT2 sitting's first round** (recorded in §0): Phase FD sits after review pass 1 and
before F2 and ends with a review of its changes (Q35); Phase FR is confirmed as written, and its readers also
read refractor-muses' usage of framework (Q33); return values replace output arguments in every public
function of the installed headers whose non-const arguments are results, not buffers (Q32, scope (b)); the
old `rt_interface_generation` repository is kept and maintained until the 2.0 changes are merged to `master`,
and then gets a last commit pointing to framework, which is outside this plan and follows it (Q25, the second
half).

**Answered 2026-12-07, the sitting's third round** (the review's table has each row): the name `reflectance`
stays for what an RT returns, with its documentation saying what each kind of RT returns and the unit labels
fixed (Q38; bug 27). Of Q34's rows: DR11 to DR18 as ruled there, DR19 and DR20 left.

**Answered 2026-12-07, the sitting's fourth round:** the state mixin is looked at, cheaply first: a sample in
the skeleton with framework's real virtual-base shape, and the prototype FD0 only if that sample fails or
loses too much (Q36; DR25). Of Q34's rows: DR21 to DR24 as ruled in the review's table.

**Answered 2026-12-07, the sitting's fifth round, first half** (the review's table has each row): `spec_index`
becomes `sensor_index` by a committed script run after a merge of `jpl_master`; Python keyword names are lower
snake case, decided for both libraries; `num_channels` and `number_spectrometer` both stay (Q39). Exception
subclasses that are also `ValueError`, `IndexError` or `OSError` and still `RuntimeError`, jointly with geocal
(Q40). Of Q34's rows: DR26 to DR31 as ruled there.

**Answered 2026-12-07, the sitting's fifth round, second half, so far:** which classes get a trampoline (Q37;
DR10 in the review's table): every class Python subclasses today, every `ImpBase` (three of them new:
`GroundImpBase`, `StokesCoefficientImpBase`, `RayleighImpBase`), four named extension points and the Stokes
vector observer; 13 of today's 51 directors get none, and `Observer<NamedSpectrum>` is deleted. **The rest of
the fifth round, the same day:** DR32 to DR36 as ruled in the review's table (keywords and the `None` rule, no
options struct; the property rule and the check on dispatched names; geocal's `mkinit` setup with nothing
heavy at import; stubs shipped; shelves as geocal did them, eight points).

**Answered 2026-12-07, the sitting's sixth and seventh rounds, and so the end of the sitting** (each row's
ruling is the last column of the review's table or the triage table; the steps carry them):

* **Q34 (the rows DR2 to DR37): all ruled.** The review had recommended "do" for 28 and "consider" for nine;
  several rulings differ from the recommendation, and the last column wins: DR2, DR3 and DR19 left (the whole
  solver framework kept, the Connor solver for OCO); DR7's first half kept the executor in `heritage`, its
  second half kept every creator whose class stays; DR9 deleted nothing; DR10 a trampoline for every `ImpBase`;
  DR16, DR21, DR22 and DR28 the smaller versions; DR20 and DR37 left. §0's rows of 2026-12-07 state them by
  group.
* **Q41 (James McDuffie's RT work):** his work of 2026-11-30 to 12-03 (multi-view, thermal) is merged into
  `develop_2_0`, so **nothing waits for him** and the design changes go on top of it; DR37 is left (his
  multi-view work stays as it is, both sets of driver functions included); `omi/config` is **not** wanted: it
  is removed from refractor-muses with framework's MUSES files (DR8, the maintainer's ruling); his two
  unfinished driver files are deleted. What to tell him (twelve items) and ask him (six, each with the default
  taken if he has no view) is `james_mcduffie_list_2026-12-07.md`, for the maintainer to send.
* **Q5 (what can be deleted):** answered by the two tables. `atmosphere_legacy` goes at the end of Phase FD,
  after its values are stored as expected data (B5); `old_constant.h` stays (C1, used in 29 files);
  the NLLS test problems stay in the library with the solver framework (C4, D2); `lib/Example` stays (C2);
  of `bin/` and `support/utils` only `run_rf_config.py` stays (as a `heritage` entry point), two programs are
  replaced (the HDF5 diff driver, the solar tables program) and the rest are deleted (triage E); the *Python*
  OSS director stays (A17) and the C++ AER OSS classes are kept and made testable (D1). F1 step 2b has the
  full list of what is deleted.
* **The cost of `AutoDerivative<T>`'s virtual base through `Printable`** (an unnumbered design question):
  not measured in this plan; a performance question of its own. (Each element is 72 bytes: 8 the vtable
  pointer, 8 the value, 56 the Blitz gradient; no baseline says what share of a run is `AutoDerivative`
  arithmetic.)

**Still open.** Each needs an answer from the maintainer, or a measurement the plan names. None blocks FT.

* **Q24 (for the end of F7).** With both forms built and tested: keep the conda package and the wheel, or
  one of them? If the wheel alone, refractor-muses' conda package can no longer depend on framework (a conda
  package cannot depend on a wheel), and the SDK exists only in a source build.

*Bindings (each answered by a measurement the plan names)*

* How should `blitz::Array<AutoDerivative<double>, N>` and `blitz::Array<std::string, N>` cross into Python
  (§6.5)? To be answered by recording today's behavior in FT3(g). (Found at the sitting: neither has a SWIG
  typemap today; `blitz::Array<std::string, N>` appears in 11 bound declarations, ten of them the output
  argument of `state_vector_name_sub`, and Python gets an opaque object; `Array<AutoDerivative<double>, N>`
  is a proxy class at rank 1 and appears at ranks 1 to 4 only as arguments of four `ArrayAd` constructors.)
* Which of the 52 multi-base classes need a different bound base than the first non-virtual one (§6.3)? The
  rehearsal's table brings the proposal. (53 counted at the sitting.)

---

## 13. Updating this plan from geocal

geocal runs the same phases first. Re-read before each framework phase:

| Before | Read in geocal | Looking for |
|---|---|---|
| FT | `test_expansion_plan.md` §5–§8, §10; `test_expansion_notes.md` | How the table-driven tests were built; what the subagent split looked like; kinds of bugs found |
| F0 | `modernization_progress_log.md`, Phase 0, steps 4a, 7 and 9 especially | Each bug fix as actually ported to SWIG-era code; the golden corpus layout; `check_all.sh` baseline mechanics; the per test case directories |
| F0 step 9a | Its "Before Phase 2" step and `bug_triage_2026-11.md` (the table exists since 2026-11-12) | How the fixes and the backport batches worked out |
| F1 | `modernization_progress_log.md`, Phase 1 items 3, 5, 6, 8, 11 | Which warning flags and clang-tidy checks were worth it and which were dropped; the `Exception` port; `serialize_macros.py` leftovers |
| F4 | Phase 5 | What `boost_to_std_ptr.py` missed at scale; how long the window was |
| F5 | Phase 6, and its review pass | Converter fixes, the hand-conversion share at 230 files, the `None` audit method, compile times, the shim for old shelves |
| F6 | Phase 7 `read_ptr` | The `mdspan` overload pattern in real code |
| FT2's design sitting, review pass 1, FD | `CODE_QUALITY_ANALYSIS_2.0.md` §8 to §10 and `fresh_review_2026_12/design_*.md`; `return_value_api_plan.md`; `RELEASE_NOTES_2.0.md`, "API breaking changes" | Which of its 36 design recommendations got an answer (on 2026-12-07 only the bug group had), what it decided against and why, so the same question isn't asked twice with different answers where the code is shared (keyword names, exception classes, the observer names); the form of its porting table |
| Every review pass, FR | `fresh_review_2026_12/BRIEF.md`, `DESIGN_BRIEF.md`, `VERIFY_BRIEF.md`; lessons §8 | The briefs and the report format; what the verifiers overturned |
| FB, FB2 | `bug_finding_plan.md` §4 and §8, `bug_hunt_final_review.md`, `bug_hunt_fix_plan_2.md` §3, §9, §14 and §18, `bug_hunt_p16_decisions.md`, `bug_hunt_fix2_review.md` | Which steps found what and at what cost; what no step looked at; the decisions asked of the maintainer; what the review of the fixes found |
| Every environment update | `third_party_testing_plan.md` §4 and §7 (here: `env_update_third_party_checks.md`) | The procedure: old environment kept, release notes read, both compared |
| Always | The skeleton's "Notes for geocal (and framework)" table | New rows |
| Always | geocal's plan §11.1 ("What geocal learned, for framework"), which geocal keeps current for this purpose (its standing rule of 2026-11-24) | New and extended rows; they include lessons that were only in its sessions' memory |
| Always | geocal's `code_quality_followup_lessons_for_framework.md`, a section per step of its code quality follow-up (§1 to §11 read at §13.11, §12 to §23 at §13.12); its standing rule lapsed once, after its step 10d2, and its handoff audit caught it | New sections; each claim checked in the trees before it is used here |

Each sync ends with a dated note here saying what changed in this plan.

### 13.1 Sync of 2026-11-12

geocal on that day: Phase T complete (2026-11-10), Phase 0 done, Phase 1 done (`-Wsign-conversion` was adopted
later the same day, §13.2), a
new "Before Phase 2" step (bug triage, manual sanitizer and clang builds, the first backports), and its record
split into `modernization_progress_log.md`. Phases 2 to 8 not started, so nothing new yet for F2 to F7. Read:
that log in full, the plan's "Current state and open items", Phase 0, Phase 1 and "Before Phase 2", and the
diff of the rest against 2026-11-10.

**Changed in this plan** (each marked with the date or "geocal" where it stands):

| Where | Change |
|---|---|
| §1 | Rule 8 (a recorded bug needs an owner) and rule 9 (plan and progress log are two files) |
| FT | geocal's final numbers (88.9%, about 40 bugs fixed and about 40 recorded, not "about 100"). FT0: baseline in Debug too; `disabled()` tests run under ctest's `--run_test=<suite>` (three places here); where tests run and what they write; BLAS threads; time each suite |
| F0 step 4, 5, 6 | Options copied from the skeleton's CMake build; what the first sanitizer run found in geocal; golden files generated once under the sanitizer build, BLAS-dependent entries |
| F0 step 9 | The Blitz serialization row (**its first version here was wrong and is corrected, §13.2**); a protected copy constructor that starts unregistered as the alternative to deleting a copy that is used; fixes recorded in the bug list from the first one, for the backport choice |
| F0 step 9a | New: triage of the bugs still recorded when step 9 ends, and when backports are cheapest |
| F1 step 3 | "geocal skipped the cast rewrite" was wrong by now: it did `-Wold-style-cast`. What each flag found; `[[maybe_unused]]` against framework's `UNUSED()` macro; parameter names become keywords in F5 |
| F1 step 5 | geocal's `.clang-tidy` deviations and its way of running the fixes; `prefer-member-initializer` dropped from the list; the Blitz copy rule (`AllowMissingMoveFunctions`); `make-shared` moved to F4 step 1a (the check doesn't see `boost::shared_ptr`); `avoid-c-arrays` waits for F5; `EXTRACT_ANON_NSPACES` |
| F1 steps 6, 7, 8, 10 | geocal's `Exception` port as a second reference; `create_python_init.py` and the private build header; the macro script's leftovers and the dry run; scale numbers; the clang-tidy name for the `namespace std` suppression |
| F2, F4 | `M_PI`, `starts_with`; the `boost::regex` crash geocal met; step 1a |
| §11 | Rewritten: the skeleton now has a plan for this work (P0 to P9); the luabind probe moved to framework |

**Proposed, and accepted by the maintainer on 2026-11-12** (§0, tenth round; items 2 and 3 follow decisions
geocal's maintainer made the same day, item 1 follows what geocal's work found on 2026-11-11):

1. **`.clang-tidy`:** §0 (eighth round) says the skeleton's check set unchanged. geocal's file now departs
   from it with reasons (F1 step 5). Proposal: framework takes geocal's settings where the reason holds, and
   the skeleton's P1 brings the two files back together.
2. **Sanitizer and clang builds by hand** at the end of each phase and before a review pass, instead of in
   every `ci_local.sh` run (F0 step 5).
3. **The record in a separate progress log** from the first executed step (§1 rule 9). §14 stays as the log
   of changes to the plan itself.

Not taken from geocal, on purpose: "all bug fixes are backported" (framework's backports are chosen from the
bug list, §0); the build without Boost.Serialization (dropped here, §0); ~~the minimums build (gcc 16 is the
floor)~~ taken after all on 2026-11-24 (§0: `env/minimums`, gcc 16 with python 3.13); writing the F0 fixes in the maintenance branch's language level (a backport here is a C++14 re-write
either way, and only if chosen).

### 13.2 Review of the sync (2026-11-12)

A fresh session reviewed this plan after §13.1, and another reviewed the skeleton's prototype plan; both
read-only. Applied:

| Finding | Change |
|---|---|
| **The Blitz serialization conclusion was wrong** (both reviewers). framework's nine classes with column-major members load into an empty row-major array and convert in their own `load`, so the skeleton's fix fits as it stands | F0 step 9 row rewritten; the blocker is two element types, not storage order; §11 P2 |
| The `boost::regex` note left out the cause: C++17-and-earlier and C++20-and-later code in one process disagree on when a header's function-local static is initialized | The conversion moves to F0 step 3, with an import test (F2, F0 step 3) |
| "Copy-only" does not protect a class with a Blitz member: a probe showed `std::swap` broken with or without moves; only a deep copy is safe | F1 step 5 reworded |
| The manual sanitizer and clang builds were contradicted in three places | F0 step 5, §4 "How each phase runs", §10 |
| geocal finished `-Wsign-conversion` after the sync; deferred flags had no owner here | F1 step 3 |
| No backport offer after 9a; the bug list named three ways; no step created the "Current state" block | §1 rule 9 (one bug list, its columns; FT0 creates both), F0 step 9a |
| Only one `disabled()` case is live today; the ctest suite list is made at configure time; `ctest_wrap.sh.in` | FT0 |
| geocal findings not picked up: implicit constructors the math relies on, the LeakSanitizer suppression for a failed archive load, `-Wno-c2y-extensions`, jsonpickle's real reason, clang catching an unmatched qualified `save`/`load` | F1 step 5, FT7, F0 steps 5 and 9 |
| The converter aborts on framework's files and mis-converts silently; the macro script's dry run is done; P4 isn't needed by FT0; `blitz_mdspan.h` has no `layout_left` view | §11, F1 step 8, F5 step 2, §7.1, FT0, F0 step 4 |
| Small: the tenth round missing from §12; §14's title; side-branch wording in F5 step 0; the `make lint` name and the test-file count in F4 step 1a; `UNUSED()` renames parameters | Those places |

**Checked and confirmed by the reviewers** (no longer "from memory"): `modernize-make-shared` reports nothing
for `boost::shared_ptr`, even with `MakeSmartPtrFunction` (clang-tidy 22.1.8 probe); libstdc++ 16.2 defines
`__cpp_lib_submdspan` only above C++23; `bugprone-std-namespace-modification` and `cert-dcl58-cpp` give the
same diagnostic (which is the alias was not determined; the name used here works). clang++ 22.1.8 parsed
`<mdspan>` from gcc 16.2's libstdc++ in C++23 mode (one header, not the F0 step 5 check). The environment's
Blitz is built thread safe (answers F0 step 2's `BZ_THREADSAFE` item).

**Not changed, noted:** F0's steps are numbered 9, 9a, 10 but run 10, 9, 9a; FT8 lists a subset of geocal's
exit criteria (C++ and Python together ≥ 85%, no large file below 50%, half the wrapped methods called, and
the runtime budgets are not listed): decide in FT2 whether those are wanted. Not checked by anyone: what
`solar_absorption_gfit_file/basic` does under ctest today; whether any code loads an archive into an already
constructed column-major object; whether another extension in the MUSES stack shares Boost.Regex (answered
in §13.3: none in `../muses-env`).

### 13.3 Second review (2026-11-12)

Two more fresh sessions re-reviewed this plan and the skeleton's prototype plan after §13.2's corrections,
read-only, with probes. The §13.2 corrections held (the Blitz serialization facts, the macro script's dry
run and the converter's failures were all reproduced). New findings, applied:

| Finding | Change |
|---|---|
| **`ArrayAd` is not safe to swap**: its copy shares data like a Blitz array (probe). Only `AutoDerivative` deep-copies | F1 step 5, the Blitz copy rule |
| **The regex move was not executable**: `ifstream_cs.cc` hands the regex to a Boost.Iostreams filter and needs a hand rewrite (geocal changed the same class's behavior); the import test had no module list; nothing else in `../muses-env` uses Boost | F0 step 3, F2 |
| **The `-ffp-contract` claim was false for C++** (probe: fused multiply-adds under both `gnu++14` and `c++23`). It predates the sync | F0 step 3, §10 |
| Ordering: F0 step 3 compared a baseline step 8 recorded later; FT assumed tools F0 provides; FT0 didn't create the progress log | F0 step 3, §4, FT0. **The sanitizer option moves into the pre-FT slice (maintainer, §0 eleventh round)** |
| geocal's triage table: 81 unfixed bugs, not about 40; half had no test because they crash | FT intro, FT7 (a crash gets a subprocess test or a "no test" row; SWIG wrapper gaps go to F5), F0 step 9a |
| `%sub_state_virtual_func` is used in 13 files beyond its own; enums and several directives missing from the converter's list; two listed items not worth doing | F5 step 2, §11 |
| Leftovers: `regex` still in F2's list; a `%define` expander asked for and ruled out in one step; §3.2, §6.4, §7.3 and §8 not updated; §12 missing two rounds; FT8's name for the bug list | Those places |
| Readability: the Blitz table cell, F1 step 5, F0 step 5 and two cut sentences | F0 step 9 (body moved under the table), F1 step 5 and F0 step 5 (bullets), F0 step 2, F1 step 3 |
| The Boost.Test filter given for excluding a disabled case was probably wrong; BLAS thread variables set in the wrapper don't reach a hand run | FT0 (marked as not run) |

**Still not checked by anyone:** the Boost.Test filter syntax; what `solar_absorption_gfit_file/basic` does
under ctest; whether any code loads an archive into an already constructed column-major object; the counts in
§3 that predate the sync; what refractor-muses does beyond what §3.3 recorded on 2026-11-10 (its source was
read then from the installed copy).

### 13.4 Waiting for the next sync (from geocal, 2026-11-13)

**Applied on 2026-11-16 (§13.5).** Kept as it was written:

Not a sync: nothing above was changed for these. geocal finished its "Before Phase 2" step on 2026-11-13 (the
bug triage, a second machine's checks, the first sanitizer and clang builds, the first backport batch) and then
reviewed its own plan. What that means for framework is collected in one table, **§11.1 of the geocal plan**
(`../geocal-repo/claude_notes/cpp_modernization_and_library_plan.md`), each row naming the step here it goes to
(FT, FT0, F0 steps 4, 5, 6 and 9a, F1 steps 3 and 6). Read it at the next sync or before FT0, whichever comes
first, and apply the rows; later geocal phases add rows to the same table. The one item already applied here is
`exception_operator_vptr_note.md`.

### 13.5 Sync of 2026-11-16

geocal on that day (its tree at `2569eaa5`): the "Before Phase 2" step, Phase 2 (library swaps), review pass
1 with its fixes, Phase 3 (GSL removed), Phase 4 (`std::optional`, `std::array`), Phase 5
(`std::shared_ptr`) and three backport batches are done; Phase 6 (nanobind) has its "Before starting" items
done and the converter work in the skeleton. It moved its environment to python 3.14, Boost 1.92 and gcc 16
on the way. Read: §11.1 of its plan (the table kept for framework), its five plan reviews (§0.7 to §0.11),
"Current state and open items", and the log from Phase 4 to the end.

**The main thing geocal's work shows** is not in any one row: every phase after Phase 1 had been written
from the skeleton, where the change was small, and each was rewritten after a "Before starting" check that
ran the phase's script as a dry run and tried what the plan said about the build. F2 to F5 here are in the
same state. That check is now part of how a phase runs (§4), and the converter was tried today (F5 step 0).

**Changed in this plan:**

| Where | Change |
|---|---|
| §4 "How each phase runs" | Baseline is the whole `check_all.sh`; a "Before starting" check by trying; a plan review at each phase end; configurations nobody builds (a second machine: not needed here) |
| FT0 | `ci_local.sh` in a clean environment; geocal's later `coverage.sh` |
| F0 step 5 | The clang build against conda's libstdc++ (wrapper scripts, pkg-config, the Blitz `llvm` config header); names-level API snapshot; `compare_pytest.py` |
| F0 step 6 | Machine-dependent entries marked from the start; entries from fixed numbers; corpus coverage by member type |
| F0 step 8 | Per test results and the names snapshot on every machine while SWIG is installed; the list of tests that test SWIG; the `swig-final` tag and build |
| F0 step 9a | How geocal's triage and three backport batches went |
| F1 steps 3, 5, 6, 9a | What clang and `-Wconversion` found; one `clang-apply-replacements` run; a check left off; `BOOST_FOREACH` over chained calls; exception destructors and the trace in tests; `-pthread` on the exported target |
| Review pass 1 | The probes that found bugs (locale, sizes, half-built copies, damaged archives, file names), each in its own process |
| F2 | What was not mechanical in each swap; one commit per library; the docstring loss with `= delete` |
| F3 | Measured here; `array<rational<int>, N>` needs its own answer; golden entries first; lint as a new check of old code |
| F4 | A "Before starting" list; apply S4's change instead of copying files; `make_shared` numbers; the C++-only coverage baseline |
| F5 steps 0, 1, 2, 7, 11 | The converter's state on framework's files today; fixes go to the skeleton before the copy; what the converter gained; doxygen at build time; acceptance per test |

**Checked and not applicable here:** the python 3.14 `forkserver` change (no `multiprocessing` or `fork` in
framework's Python; it applies to refractor-muses, and goes in the release notes when the environment moves
to 3.14); geocal's maintainer-mode wrapper regeneration (framework's wrappers aren't committed); a second
extension module (framework has one); committed SWIG pickles (none in the tree; the Python tests write their
own); `mktime` in time code (none); the `BZ_HAVE_IEEE_MATH` redefinition (none).

**Not taken, on purpose:** GSL → Eigen (GSL is the core of the solvers here, §1; geocal's notes on getting
GSL's answers back bit for bit are the reference if that is ever reopened); real downstream archives as a
test (no archive has to stay loadable, §0, and refractor-muses has no compiled code to build against
framework); the stub package that loads SWIG-era pickles and shelves (the same reason; the skeleton has it,
`a8b7ebe`, if that changes).

**Good news for the gcc 16 floor:** the skeleton's nanobind build was run in geocal's environment (python
3.14.7, gcc 16.2, Boost 1.92, nanobind 3.1.0): no warnings, C++ and Python tests pass. Until then its
nanobind code had only run with gcc 14.

**Answered by the maintainer, 2026-11-16:**

1. **The converter work waits.** It could start now (it is in the skeleton and needs nothing from FT or
   F0), but no framework work starts until geocal is finished. Its first step is in the skeleton's plan
   (P5 step 1).
2. **No second machine for framework.** geocal has libraries found on one machine only (MSP, ISIS);
   framework does not. §4 changed to say so.
3. **The plan review at each phase end stays**, given what it found in geocal.

### 13.6 Sync of 2026-11-24 (geocal and the skeleton)

geocal on that day (`3b384675`, 2026-11-23): Phase 6 (nanobind) done with review pass 2, its re-review and
three rifle runs (tag `nanobind-1`, 2026-11-19); Phase 10's cheap steps and fix batches 1 to 2c (findings 1 to
30); Phase 7a (GDAL RAII, FFTW to pocketfft, `read_ptr` to `read_into`, `_GLIBCXX_ASSERTIONS` in release
builds); Phase 8 (threading) under way. Read: §11.1 rows dated after 2026-11-16, the log from 2026-11-16 to
2026-11-24, `bug_finding_plan.md`. The skeleton (`743eba8`, 2026-11-23): `framework_prototype_plan.md` is done
except P9 (waits for F6): P0 to P8, P10, P11 and the 300-file measurement; read its §6 log and the 2026-11-23 rows
of `implementation_plan.md` §0 "Notes for geocal (and framework)".

**Changed in this plan:** the header and "Current state"; §0 (the development environment); FT0 (environment
done, the skeleton's CMake options exist, `blitz.pc` checked); F0 step 2 and §8 (tools go in `env/linux`); Phase
FB proposed; Q26 to Q29; a pointer at the start of F1, F5 and F7 to the rows below.

| For | Finding (where) | What framework does |
|---|---|---|
| FT0, F0 step 4 | Skeleton P4: CMake `SKELETON_SANITIZERS`, `SKELETON_COVERAGE` + `coverage` target, `SKELETON_WERROR`; a sanitized shared library from CMake has `libasan.so` as `NEEDED`, so programs linking it need the flags too | Copy the options as `REFRACTOR_*` (FT0 has the first two) |
| FT0 | geocal's `coverage.sh` after `2909b55c`: its clean-up of objects with no source also looked only in the source tree and deleted a generated source's `.gcno` | Take it from `2909b55c` or later (FT0 said `ee8cc081`); framework's SWIG wrappers are generated in the build tree |
| FT0, FB | The skeleton's `ci_local.sh` `locale` configuration: rifle's RHEL 8 has `de_DE.utf8` but `localedef` can't build it (no charmap sources), and `\|\| test -d` hid that; it now uses the system's locale when there is one and checks it works. geocal's locale test skips when `localedef` exits above 1 | framework runs on rifle: use the installed locale; geocal finding 25: write archives and `Exception` text in the classic locale (`serialize_function.cc`, `Exception << 2.5`) |
| FT3(d), F5 | Skeleton P8: `metaclass=abc.ABCMeta` on a subclass of a bound class, a python mixin as a second base, deep copy and pickle of a subclass holding C++ objects, as contract tests (`python_contracts_test.py`); **a subclass's own `__getstate__`/`__setstate__` were ignored by director serialization** (fixed in `_nanobind_support.py` and `director_load`) | FT6's contract suite has the same cases; refractor-muses' observation classes define `__getstate__`, so FT6 tests it under SWIG and F5 keeps it |
| F0 step 6 | Skeleton P2: framework's per-rank Blitz archives are byte for byte the skeleton's; a class with a column-major member converts in its own `load()`; a project's own element types (an `AutoDerivative`) in an optional `<prefix>_blitz_serialize_types.h` | Take `blitz_array_serialize_support.{h,cc}.sample` with the rules copy (F5 step 1); golden files need no change |
| F1 step 5 | Skeleton P1: its `.clang-tidy` now has geocal's general settings, and its header gives the reason for each remaining difference | Take the skeleton's file (one source, the differences written there) |
| F1 step 7 | Skeleton P3: `serialize_macros.py` with 16 tests, the friend line anywhere, `base_object<X>` with commas, `void_cast_register` to `register_serialized_base`; **dry run on framework: 644 changes in 462 files**, one hand line left (`state_mapping_basis_matrix.h:56`, a constructor between the friend line and `serialize`); `SKELETON_BASE_OBJECT`, `SKELETON_EXPORT_IMPLEMENT`, `SKELETON_SERIALIZE_INSTANTIATE` | Use the skeleton's script and `serialize_support.h.sample` as they are now |
| F1 step 6, F0 step 9 | Skeleton P1: **`ArrayAd` breaks `std::swap` and `std::sort`** (`blitz_copy_rule_test.cc`; its copy shares the arrays) | A test here too; only deep-copy classes may be swapped or sorted. Check framework for `std::swap`/`std::sort` over `ArrayAd` |
| F1 | geocal finding 30: comments at definitions in `.cc` files were lost from the docstrings until doxygen's input took the `.cc` files; a doc comment above an anonymous `namespace {` documents the namespace | Doxygen input with the `.cc` files from the start (F5's docstring step) |
| F5 step 0 | Skeleton P5: **the converter runs over all 294 of framework's `.i` files** (it stopped after 34 on 2026-11-16): 99 `HAND CONVERT`, the unmarked problems down from 91 to 19 (all `ostream&` in `print`); `_derived` attributes and in/out overrides converted; frozen-output fixtures from `277b657`; `--summary`, `--dry-run`, per-file failures | The rehearsal starts from the skeleton's converter as it is; the 99 marks are the hand-work list |
| F5 | Skeleton measurement: 300 binding files build in 70 s at `-j30` (34 min serial), 7 MB, import 0.13 s, stubgen 0.3 s; `NB_STATIC` and `NB_SHARED` the same | No split into several modules for build time or size |
| F5 | Skeleton P6: a class-template director and directors of classes derived from an instance (`sub_state_sample_nb.cc`, the `trampoline_tag` dispatch); `Observable<shared_ptr<X>>` and `Observable<vector<...>>` (`observable_value_type`, `SKELETON_EXPORT_OBSERVER_KEY2`); virtual properties (`_v_NAME`, pure and derived); `CXX_PYTHON_RULES_NB_OVERRIDE_INOUT`; an enum used from another file and pickled; python methods on a bound class | The patterns for `%sub_state_virtual_func` (13 files), framework's observers, `_derived` attributes, the 14 enums and 18 `%pythoncode` blocks |
| F5, §6.5 | Skeleton P7: `ArrayAdLike` family bound from one function template over the rank; `blitz::Array<AutoDerivative<double>, N>` as object arrays (7 µs and 2.5 µs per element, debug build) and `blitz::Array<std::string, N>` as lists, in/out too | Answers §12's bindings question on how they cross; the cost decides whether `ArrayAd`'s accessors return object arrays or value and gradient arrays |
| F5 step 1 | geocal Phase 6 and the rules sync of 2026-11-21: the rules library (geocal and skeleton now the same except geocal's `DirChange`): float arrays refused for integer or `bool` parameters (a float image was truncated through an `int` overload), `exception_pickle` (a library error through a `multiprocessing` pool), `is_weak_referenceable` and `dynamic_attr` on every root class, `to_numpy` keeping `self` alive for memory Blitz doesn't own (a use after free with FFTW's buffers), `abstract_init`, `director_load` exception safe, `check_binding_names.py` (a method replaced by a property of the same name, silently) | Copy the skeleton's `cxx_python_rules/` after `743eba8`; `check_binding_names.py` in `check_all.sh` |
| F5, §6.3 | geocal Phase 6 step 4: **nanobind takes a bound base to be at offset 0** in the derived object; the converter had picked a base at offset 8 (behind `Printable<T>`) for six classes, and a base method then got the wrong address (a crash). The converter now takes the header's first non-virtual base; classes whose base isn't at offset 0 bind no nanobind base and record the C++ bases with `cxx_bases` for the stubs | §6.3's 52 multi-base classes: check each offset in the rehearsal (geocal read them from the generated code) |
| F5 | geocal Phase 6: the trampoline's override names (`_v_...`) must be bound somewhere or nanobind's lookup fails at run time, and two were found only on the second machine; the `None` audit through `nb::for_setter`; `ThreadPool`-like objects returned by reference; `make mypy` over the stubs found four runtime bugs | Converter output checked for unbound override names; mypy over `python/refractor` against the stubs in F5 step 8, not only F7 |
| F5 acceptance | geocal Phase 6: the per test comparison against the last SWIG run, with a file of expected differences each naming its reason (`script/compare_pytest.py`, `phase6_pytest_expected.txt`, `phase6_intended_changes.md`), took 2,000 tests through a change of generator | Take `compare_pytest.py`; record the SWIG per test results (F0 step 8) |
| F5 | geocal Phase 6 step 9: configure failed silently to build bindings when an environment lacked nanobind | CMake: `find_package(nanobind REQUIRED)` unless the bindings are switched off |
| F6 | Skeleton P0: `md` is `std::mdspan` with gcc 16 (decided at configure, recorded in the config header), the Kokkos package otherwise; `md::submdspan` is C++26 in libstdc++: slice the Blitz array and take its view; clang 22 parses libstdc++ 16's `<mdspan>` | As §7 planned; no `submdspan` |
| F7 | Skeleton P10: the pip build and a plain `cmake --install` give one layout with the SDK inside the package as a component; a `cmake.prefix` entry point is needed (`refractor/framework/` is too deep for CMake's site-packages search); `pip install --prefix` needs `--ignore-installed` or it uninstalls the environment's copy; a downstream module imports framework first or has an RPATH to it; `configure_file(COPYONLY)`, not `file(COPY)`, for python files (a stale copy made a fork-pool test hang); a dist-info written by `cmake --install` | §16's design holds; copy the skeleton's "Install" section of `CMakeLists.txt`, `pyproject.toml`, `sdk.py`, the consumer tests |
| F0 step 4a | geocal Phase 7a.4: `_GLIBCXX_ASSERTIONS` cost nothing measurable in release builds; `-fhardened` 1 to 1.5%; conda's sysroot (glibc 2.28) limits `_FORTIFY_SOURCE` to 2 | The same measurement here (decided 2026-11-24) |
| F8 | geocal Phase 8: a TSan build (`--enable-sanitizers=thread`, its own directory), `PerThread<T>`, a `ThreadPool` policy (a second python thread waits) and an exact-class check for python-derived objects before running threaded | Reference for F8's threading item; nothing now |
| Process | geocal (2026-11-20): `check_all.sh --clean` before any handoff to another machine, since `make`'s exit status doesn't count warnings; a Boost.Test suite can't have the name of a function its file uses | F0 step 5 |
| — | Checked, not applicable: geocal's perl 5.44 / automake exit 9 (framework is CMake); pocketfft and GDAL RAII (framework has neither); the `blitz.pc` `-DNDEBUG` (FT0 above) | — |

### 13.7 Second sync of 2026-11-24 (geocal)

geocal on that day (`313b45eef` and its uncommitted notes, 2026-11-24 12:30): Phase 8 step 8.5 finished (groups
4 to 9, the read only path caches), next its rifle run and step 8.6. Read: the diff of its plan, log,
`phase8_threading_plan.md` and release notes since `3b384675` (§13.6's commit). Most of the code work is
threading, which is deferred here (§0), but the maintainer had geocal's sessions copy lessons from their
memory into its §11.1, so six of the rows are new and several are not about threading.

**Changed in this plan:** §1 rules 10 and 11; FT0 (expected skips per machine); F0 step 5 (the full check's
time, `--clean`); F8 (the threading method); §13's table (geocal's §11.1 is read at every sync); "Current
state" (reminders). `AGENTS.md` got a "Working practices" section.

| For | Finding (where) | What framework does |
|---|---|---|
| §1, every sync | **Lessons only in a session's memory don't reach the other projects** (geocal's standing rule, maintainer 2026-11-24): each goes into its §11.1 when learned, and the memory index is checked at each phase end | §1 rule 10, the same rule here; §13's table reads §11.1 at every sync |
| F0 step 5 | **Where the full check's time goes** (geocal log, Phase 8 step 8.5 group 9): 2.5 hours, 105 minutes of it clean rebuilds that C++ edits don't need; incremental per commit group, `--clean` at build-system changes, step ends and before a rifle run; ASan and TSan can't share a build, UBSan rides with ASan; two builds in one directory race; a test program not relinked hangs; the targeted checks must build the `-Werror` configuration | F0 step 5, new item |
| FT0 | **Tests skipped by the environment** (geocal §11.1, 2026-10-25): `import cv2` changed `LD_LIBRARY_PATH`, shell subprocesses failed, 40 tests skipped silently | FT0: expected skips per machine with reasons, the count compared after each environment change. framework doesn't import `cv2` (checked 2026-11-24: no match in `python/`); refractor-muses to be checked when it is looked at (end of §5) |
| F1, F7, every upgrade | **Tool upgrades are for the new findings** (geocal §11.1, 2026-10-25): ruff's default rules grew from 10 to 681 reports, and pinning the old set was refused | §1 rule 11 |
| Process | **Working practices for the sessions** (geocal §11.1): no `pgrep -f` wait loops; other projects' builds through `env -i`; `cp` is aliased to `cp -i` on the maintainer's machines, so scripts use `/bin/cp -f`; no editing of sources during a build on them, nor of a running bash script; one session per build directory | `AGENTS.md`, "Working practices" (the first two were there already: CLAUDE.md and `env/Makefile`'s `CLEAN_ENV`) |
| Process | **Upstream code is fixed where it is found** (maintainer, 2026-11-15), in the project's copy, said in the report and listed in a reminders section with the files and the repository to push to; pushes at the end. Work reaches rifle only by a `git pull` there, so each rifle handoff names the branches to pull | "Current state" has a reminders list from now on (empty today except the `rifle` branch fix `83ff05fd`, F0 step 2); rifle handoffs name the branches (framework, the supplement, refractor-muses if touched) |
| F8 | **Threading, geocal Phase 8 steps 8.1 to 8.5:** proof per fix under TSan on the old code; bit for bit comparison with a serial run and object identity checks; lazy caches in `const` functions the main source of races; a `const` function that constructs an observer races on the observed object's list; eager filling moves errors to construction and load (geocal keeps loading and throws when the bad entry is used); setters build the new state first, then swap; a `const` function that changes state through `const_cast` and puts it back becomes non-`const`; a shared immutable cache behind a `shared_ptr<const T>`, replaced not changed, beat a per thread one (workers are new threads per call, and the cache was hundreds of MB); a reviewer who didn't write the fix found real problems three rounds running | F8, new paragraph. Nothing done now |
| F8 | geocal's thread safety claims for classes that copy Blitz array handles assume `BZ_THREADSAFE` Blitz (its configure only warns) | Already here (§13.2: the environment's Blitz is thread safe; `thirdparty/blitz` got `BZ_THREADSAFE` on 2026-11-23). A configure check if F8 is taken up |
| F0 step 9, FT | Found on the way, not threading: `IpiImageGroundConnection::serialize` registered an observer on **save** as well as load; a config reader that didn't mark a cached value stale; a length check missing in a constructor, so a longer list read out of bounds | FT3 and FB: for each class with `serialize` and an observer, a test that saving changes nothing (the observed object's observer count before and after); for each cached value, a test that every setter and reader invalidates it |
| — | Checked, not applicable: GDAL/OGR per thread clones and `AssignAndSetThreadSafe`, the SPICE lock, the AirMSPI classes (framework has none of these) | — |

### 13.8 Sync of 2026-12-02 (geocal's Phases 8 to 11)

Made by a geocal session (the one that wrote geocal's final review of Phase 10 and its review of the Phase 11
fixes), at the maintainer's request. geocal on that day (`024570310`): Phase 8 (threading) done 2026-11-27;
Phase 9 (a wheel) done; Phase 10 (bug finding) done 2026-11-29 with 202 findings; Phase 11 (fix plan 2, steps
P0 to P18) done 2026-12-02, with backport batches 8 and 9 on `maintain_1.28`; the review of those fixes
(`bug_hunt_fix2_review.md`, R1 to R38) written the same day and being fixed (its P19). Open there: rifle
checks, the downstream batch for ECOSTRESS and EMIT, the tools not yet wired into its checks. Read: its §11.1
and §11.2 rows dated after 2026-11-24, the bug hunt records named in the table above, the log's Phase 11
entry. **Not read again:** the skeleton (no sync with it this time; its copy of the rules library is behind
geocal's, see the F5 row).

**Changed in this plan:** the header and "Current state"; §1 rules 12 and 13; §4 (the FB row); Phase FT (a
pointer); F7 (the wheel repair); Phase FB (the long addition, and FB2); §12 (Q30, Q31); §13's table (rows for
FB and for environment updates); `AGENTS.md` "Working practices" (three lines). No code changed.

| For | Finding (where in geocal) | What framework does |
|---|---|---|
| FB | **The whole bug finding phase** (`bug_hunt_fix_plan_2.md` §1, §3; `bug_finding_plan.md` §8): no numeric regression in about 11,000 comparisons of old and new; every wrong number old; the new bugs in the bindings and the build; the highest yield from readers and from conformance tests, the lowest from static tools and the audit of expected values; the rate not falling at the end | Phase FB, "Added 2026-12-02" (Q30, answered) |
| FB | **The final review of the finding** (`bug_hunt_final_review.md`): every "known answer" was made by the code's own inverse; second cases never generated; no method had a measured miss rate; the estimate of what is left was not supportable | Phase FB items 2, 3 and 5 |
| FB2, §1 | **The fix phase and the review of its fixes** (`bug_hunt_fix_plan_2.md` §14, §18; `bug_hunt_fix2_review.md`): decisions and intended number changes listed first; a test per fix that fails on the old code; end checks; a row and a decision for every item seen and not fixed; then an outside review, which found two regressions where a new check refused valid input, about ten fixes one case short, tests that printed or asserted the code's own value, twelve release note lines that didn't match | Phase FB, "The fixing is a phase too"; §1 rules 12 and 13 |
| F0 step 9a, FB2 | **Backports** (geocal's D13 and `bug_hunt_fix2_review.md` §4): no silent number change into the maintenance branch; the "safe" batch still had the two regressions | §0 (Q31, answered); the backport batch is reviewed on the old branch |
| FT, FB | **A conformance test that scans the headers** (`raster_image_conformance_test.cc`): a new subclass fails until it is added or listed with a reason | The form for FB item 3; in FT for any rule of the kind "every X must do Y" |
| FT, F1 | **An exception in a `std::thread` body ends the process**, so one failing test aborts the run (`ThreadErrors::wrap`) | Nothing today (no `std::thread` in `lib/`, checked 2026-12-02); if a test or F8 starts threads, wrap the body and rethrow after the join |
| FT0, F0 step 5 | **A configuration that builds fewer suites lists them as skipped** instead of failing at link time; **a check that every tracked golden and test file is in the source package** (`check_golden_dist.sh`; a tarball lacked one archive, found on the other machine) | The CMake form: the suites of an optional part that isn't built (Lua) reported as skipped; a build from `git archive` or the sdist in `check_all.sh --clean` |
| F0 step 5 | **A targeted check before the full one runs the way the full one does** (geocal 2026-11-24, Phase 8.6): clang-tidy on the changed files without the full check's flags passed, and the full check then failed five ways, hours later | One script for the quick check with the full check's flags and build variants (the `-Werror` build, the clang build, header findings) |
| F0 step 8, any timing | **Timing a change** (Phase 8.8): reference and change built the same way into their own prefixes (a different build recipe alone gave +11 %); code layout moves untouched cases by 6 %, so a 5 % criterion is noise; run alternately, medians, with cases the change doesn't touch | The timing baseline of F0 step 8 is taken that way, and says its noise |
| F5 step 1 | **The rules library moved on in geocal's Phase 11** (its §11.2): `copy_const_ref_v` (a `const&` getter of a bound value class returns a copy, not a view: 28 getters there); `is_c_contiguous` (a blitz array made from a transposed or Fortran order numpy array keeps C storage order, so `data()` was in the wrong order; the serialization had the same test); an XML archive that lost its closing tag ended the process in the archive's destructor; a vector with null pointers didn't unpickle; `py.typed` and the nanobind headers missing from the source package; `check_binding_sweeps.py` | Copy `cxx_python_rules/` only when `diff -r` against geocal's shows nothing unexplained (F5 step 1 says "after `743eba8`": that is too old now). The Fortran order test goes into FT6's contract suite under SWIG first: framework passes `data()` to Fortran, so check what SWIG's typemaps do with `a.T` today |
| F5, F8 | **Relative file names in archives** (Phase 8.7, `ArchivePath`): a load that changed the current directory hid every open of a file by the name as written. framework's `swig_shelve.py` and the Lua `DirChange` change directory | With the rules library copy: run the tests with no directory change first, and take the failures as the inventory |
| F7 | **The wheel** (Phase 9): `STB_GNU_UNIQUE`, `repair_wheel.py`, `auditwheel` refuses gcc 16, the container test needs a C++ extension imported first | F7, the wheel target, new paragraph |
| Every environment update | **Third party changes arrive with the environment** (Phase 10 F14; GDAL 3.10 started threads by default and a plugin gave wrong pixels with no error): keep the old environment, read the release notes of changed packages, run the same operations in both, explain every difference | `env_update_third_party_checks.md` here (written 2026-11-27). FT0's environment item (the move to python 3.14) is the first use |
| FB | **A write that fails is reported as success** (finding 84: libtiff under GDAL on a full disk; `fault.py`, `full_disk.py` make system calls fail under the existing tests) | The same two scripts over framework's HDF5 output classes: does a full disk or a write error reach the caller |
| F8 | **Threading, the rest of Phase 8** (8.8 to 8.10): a `shared_ptr` returned by value in a per point loop is an atomic count every thread shares; find contention by swapping parts for stand-ins; profile with `perf` before guessing; a python loop with one C++ call per item gains more from a batch entry point than from threads; a lock added low down can invert with one above it | Reference for F8's threading item; nothing now. The batch entry point is worth a look for `RadiativeTransferSingleWn`'s loop whatever is decided about threads |
| Process | **For the sessions** (geocal's fix plan 2 §18 and its sessions' memory): one heavy job at a time (a sub-agent that started its own build beside a `-j 12` build); the stronger model for readers and judges, the cheaper for reruns; sub-agents may be unable to write report files, so their reports come back as messages and the lead saves them; reproducers go into the repository, not `/tmp` | `AGENTS.md` "Working practices" |
| — | Checked, not applicable: the pixel edge, real valued image, planet and ISIS decisions (D2, D6, D7, 212, 213); `GDAL_DRIVER_PATH` (no GDAL here); old pickles and shelves staying loadable (§0: none has to); the monthly limit on rifle sessions | — |

**For geocal to do:** its §11.1 has no row yet for the review of its Phase 11 fixes (the FB2 row above); its
standing rule says lessons go there. Told to the maintainer on 2026-12-02.

### 13.9 Sync of 2026-12-06 (geocal's end: the review of its finished work)

geocal on that day (`e697b8477`): its plan is finished. After fix plan 2 (§13.8) came the code quality
follow-up of 2026-12-03 to 12-06, a from-scratch review of the finished tree (about 60 items) and its fixes,
which the maintainer counts as part of the plan; the last item (T1, Python tests by subject) was done on
2026-12-06. Left there: one rifle session (`rifle_handoff_2026_12.md`) and the maintainer's own items. Read: its
§11.1 row of 2026-12-06 and `code_quality_followup_lessons_for_framework.md` (written for framework), the log's
entries from 2026-12-02 on, `code_quality_followup_handoff.md`, `claude_notes/README.md`. Its finished records
moved to `claude_notes/archive/` (companion documents, above). Measured here the same day: the SWIG `OUTPUT`
arguments (FT2) and `librefractor.so`'s soname (unversioned, F1 step 12).

**Changed in this plan:** the header, "Current state", companion documents; §4 (FR, F5 row); FT (test
placement, skips, tests that can't fail; FT2 inventories); F0 step 5 (options, exemptions, linter, warning
comparison); F1 step 12 (licences, vendored copies, soname); F5 step 12 (new); F7 (`mkinit`, wheel licences);
FB (item 8, the kit's end); Phase FR (new); §12 (Q32, Q33); `AGENTS.md` "Working practices" (two lines). No
code changed.

| For | Finding (where in geocal) | What framework does |
|---|---|---|
| FR | **A review of the finished work found what every phase missed** (lessons §1; `archive/CODE_QUALITY_ANALYSIS_2.0_2026-12-03.md`): about 60 items, a decision table, a handoff note at each pause | Phase FR, new; Q33 |
| F5, FT2 | **Output arguments left from SWIG** (lessons §2; `return_value_api_plan.md`): 88 binding lambdas and 132 untyped tuples in geocal; done after its bug phase, five stages | F5 step 12, after acceptance and before review pass 2; FT2 inventory (about a dozen bound functions here); Q32 |
| F5 | **Virtuals split for directors, `_v_name` dispatch that recursed, unbound enums, "not implemented" defaults** (lessons §2) | F5 step 12, the rest of the SWIG-shaped API; FT6's `_v_` tests get a `super()` case |
| FB | **Wrappers that don't forward every virtual; codes that collide** (lessons §2; found 2026-12-06, after the bug phase) | FB item 8; FT2 inventory |
| FT | **Tests that could not fail** (lessons §3): a missing-data test that passed, `try`/`catch` as "not installed", a check on the wrong variable, error paths with no test | FT, "From the 2026-12-06 sync" |
| FT, process | **Test files named after sessions** (lessons §7; T1): 36% of geocal's Python test code, a day to move | FT: tests beside their subject with an `# Origin:` comment; `AGENTS.md` |
| F0 step 5 | **Gaps in the checks** (lessons §4): warnings compared only for files compiled in that run; a configure option no build ran (119 warnings); wide exemptions; scripts without `.py` unlinted; a toolkit switch removed as a dead guard | F0 step 5, four new items. Since the last baseline (2026-11-24), the multi-view work (`759ca0b2`) made the VLIDORT geometry dimensions CMake cache variables, and `THIRDPARTY_DEBUG` exists: both belong to the list of options |
| F1 step 12, F7 | **Packaging** (lessons §5): no licence in the install or the wheel; 91 bundled libraries, two GPL; the soname not bumped; an unmodified vendored `docopt`; `exec` imports in `__init__.py` (`mkinit`); fallback branches for old dependency versions | F1 step 12 (licences, vendored copies, `SOVERSION`); F7 (`mkinit`, wheel licences and the GPL check); FR (version branches) |
| FR | **Documents stale within weeks; one-time scripts left behind** (lessons §6, §7) | FR items 4 and 5; FB (the kit leaves the tree with a tag) |
| Process | **How the follow-up was run** (lessons §7): a brief per sub-agent ending with the full check, read by the lead; an env change allowed only if no existing package changes (`pixi list` before and after) | FR item 3; `AGENTS.md` (the env rule) |
| — | Checked, not applicable: the geocal 2.0 porting guide (lessons §8 when this was written; §9 since that afternoon, when a new §8, "From the fresh review", was put before it: §13.10); MSPI, ISIS, MSP, ECOSTRESS items; GDAL's minimum version | — |

**Ready to start?** Assessed 2026-12-06 for the maintainer. **Two statements below were overtaken the same
afternoon (§13.10):** "geocal has nothing left that could change what FT does" and "every lesson geocal
recorded for framework is now placed in a phase here". geocal's fresh review and the §8 it added to its
lessons note came hours later, and four of its items change FT (the comparison macro, tests with no
assertion, state left between tests, the `FORCE_COPY` test).

*Yes, for FT0 and then FT, once the maintainer says so.* The conditions the plan set are met: the passes
through geocal's notes asked for on 2026-11-24 are made (§13.8, this one), geocal has nothing left that could
change what FT does, no open question in §12 blocks FT (Q24, Q25, Q5, Q32, Q33 belong to later phases), and
framework's environment builds and passes its tests (2026-11-24). Every lesson geocal recorded for framework is
now placed in a phase here or listed as not applicable.

*Three things to do first, all small:*

1. **Rebuild and re-measure on the current tree.** The last build and test counts (204 suites, python 113
   passed) are from 2026-11-24. Since then the multi-view work (2026-11-30 to 12-03: several viewing
   geometries in one LIDORT, VLIDORT and 2stream call, the VLIDORT dimensions as CMake variables) changed
   `thirdparty/`, the RT interfaces and the tests. FT0's first act is a clean build in `build-debug` and the
   counts, recorded in the log; the RT interface changes also matter to §6.6 (the generator must reproduce
   them).
2. **A "Before starting" check of FT0 to FT8 by a fresh session** (§4; §1 rule 7). The last independent review
   of this plan was on 2026-11-12; five syncs since then have added about a third of its text, each written by
   the session that applied it. A review of only the part about to run is cheap and is what geocal's phases
   found most useful; it should also bring "Current state" up to date.
3. **Commit this sync** after the maintainer's reading.

*Risks, none blocking:* the plan is long (about 3,300 lines) and §13 is now mostly record, so sessions should
work from "Current state", §4 and the phase they are in; F0 step 2's temporary state (RT libraries built from
`thirdparty/`) is still open (the `83ff05fd` reminder is done, and `maintain_1.12` is at JPL `master`'s
`a4d71eea`, both 2026-12-06); the skeleton's rules library is behind
geocal's (F5 step 1 already says to diff before copying).

### 13.10 Sync and review of 2026-12-07 (geocal's fresh review; the architecture and API review)

Made at the maintainer's request: review this plan for what is missing, wrong or out of date; look at what
geocal missed at first and found later; and, since 2.0 may break the API, review the architecture, the
interface classes, how geocal changed its API and how refractor-muses uses framework. The record is
`architecture_review_2026-12-07.md` (verdict, how far each claim was checked, the decision table DR1 to
DR37, bugs found), with the eight reviewers' reports unedited in `design_review_2026_12/`.

**geocal on that day** (`6d846307a`, with a third batch uncommitted in its working tree, so a session is
live there). §13.9 was made at its `e697b8477` (2026-12-06, 12:49). The same afternoon geocal ran a second,
fresh review of its finished tree: ten reviewers told not to read the notes (three on design, seven on bugs
by area, one of those on the tests as tests), then four verifiers. 188 verified findings and 36 design
recommendations; `CODE_QUALITY_ANALYSIS_2.0.md` rewritten from it; a new §8 in its lessons note (`99cde6703`,
13:10; the porting guide is §9 now). On 2026-12-07 the maintainer approved its group 1 (regressions,
crashes, wrong results): batch 1 (`8ab4aad2d`, the ten regressions made by the 2.0 work), batch 2
(`6d846307a`, seven crashes from a plain call). **Open there:** the rest of group 1; groups 2 to 6 of its §10
(wrappers, design, 19 recorded decisions to look at again), with no answer yet; the SPICE kernel pool
findings (219, 220); its Embree plan. Its handoff note and README lag its log.

Read: its lessons note §8, `CODE_QUALITY_ANALYSIS_2.0.md`, `fresh_review_2026_12/` (briefs, the reports and
their verifications), `RELEASE_NOTES_2.0.md`, `return_value_api_plan.md`, `archive/phase6_intended_changes.md`,
the log from 2026-12-03 on, the commits since 2026-12-06. The skeleton: one commit since 2026-11-23 (a note,
below).

**Changed in this plan:** the header, "Current state", companion documents; §0 (the direction for the API);
§1 (the goal, the non-goals, rules 14 to 17, the merge rule); §3.3 (refractor-muses from its source); §4
(Phase FD, where design changes sit); FT (the comparison macro first, tests with no assertion, state between
tests, `FORCE_COPY`, FT2 as the design sitting, FT5's and FT6's scope, the wrapper table); FT2's
inventories; F0 steps 9 and 9a; F1 steps 2b and 14 (new); "How a review pass is run" under review pass 1
(new), review passes 2 and 3; Phase FD (new); F5 steps 0, 1, 5a (new), 7, 8a, 12; F6 and §7.4 (Tier C's
list); F7 (`mkinit`); FB (corrections, the waiting probes, items 7 and 8); FR item 1; F8 (deducing `this`);
§6.9; §9; §10; §12 (Q5, Q34 to Q41); §13's table. Outside the plan: the bug list (rows 15 to 22) and a log
entry; `script/bug_hunt/` (two probes); `ft2_triage_table_2026-12-06.md` (section H); `AGENTS.md` (three
lines). **No library code changed.**

| For | Finding (where) | What framework does |
|---|---|---|
| §0, §1, FD | **The plan carried the 1.x API through unchanged.** The architecture is sound; four kinds of change are worth the break: delete what nobody uses before converting it, narrow the few interfaces wider than any user, make hand-kept protocols explicit, fix the value types at the Python boundary (the review, §1) | The direction in §0; Phase FD; F1 steps 2b and 14; F5 step 5a; one ruling per row at FT2 (Q34) |
| §1 rule 16, §4 | **geocal's largest API change was unplanned and done last** (results returned; `geocal_api_changes.md`): 88 binding lambdas and the split-virtual trampolines written and deleted, downstream C++ ported twice, the bug hunt's tests edited. It split no interface and changed no hierarchy; the one fat interface its design review found (39 virtuals, 11 never overridden) is still undecided | Design decisions before FT writes tests and before the bindings are written; FD before F4; F5 step 12 keeps only what needs tuples |
| Review passes, FR, §1 rule 14 | **A second review found three times what the first had** (lessons §8): design reviewers, a tests-as-tests reviewer, reviewers who don't read the notes, then verifiers. Of 10 findings rated high, 2 stayed high; about 30 claims were wrong; 19 recommendations ran into recorded decisions | "How a review pass is run"; FR item 1; rule 14. The 2026-12-07 review here had no verifier pass, and says so |
| FT (now) | **The matrix comparison macro passes on NaN, empty arrays and mismatched shapes** (geocal's TS1: 232 sites, 5 comparing empty arrays, 3 of them Jacobian tests; being fixed there on 2026-12-07, a checking function `matrix_close` in its working tree) | framework's macro is the same expression, 942 uses; run here (`script/bug_hunt/matrix_close_probe.cc`): bug 15, fixed before FT3 |
| FT | **94 Python tests with no assertion; tolerances that can't fail** | The no-assertion script; §1 rule 12 already has the rule |
| FT | **Process-wide state left by one test for the next** (a kernel set loaded by a smoke test, flaky one run in five; found by a random-order run; and finding 219, 120 m off depending on load order, first seen as "fails only in the full run") | The list of such state, restoring fixtures, one random-order run; "passes alone, fails in the full run" is a finding |
| FT3(g), F5 steps 0 and 1 | **The converter drops `FORCE_COPY` on constructors and binds a `T&` constructor to a temporary; value objects were handed to Python overrides by reference** (NB3, NB9, NB2). Fixed in geocal's copies only | Five `.i` files and `AutoDerivativeRef` here; the SWIG-time test; the fixes into the skeleton before the rehearsal; the rules library copied at a geocal commit that has them |
| §1 rule 15, F0 step 9 | **The incomplete fix** is the commonest pattern of the review (about 15: some overloads, one sibling, not the wrapper) | Rule 15, from the first fix, not only in FB2 |
| FT3, FB item 8 | **Wrappers**: more unforwarded virtuals in wrappers a sweep had covered; "one forwarding base and one test ... not a sweep per release" | The wrapper table in FT3; FB item 8 becomes the check of the table |
| FB | **16 things new in 2.0, three in library code** (two from fix steps, one from threading), so "all in the bindings and the build" was too narrow | FB's numbers paragraph corrected; the verifier's "is it on the maintenance branch" for every finding |
| FB, F5 | **`keep_alive` is needed after all** for a class with `enable_shared_from_this`; binding hazards a sweep can find (a reference to a non-copyable class with the default policy; a trampoline name Python can't define) | FB's bullet corrected; FB item 7's sweeps extended; review pass 2 |
| F0 step 5, review pass 3 | **Guards that pass on an empty tree** (three of geocal's); 12 tests that need an optional package and don't skip; 244 files of the old install left in the prefix | Review pass 3; each sweep prints what it scanned and has a known bad case |
| §1 rule 17, F5 step 8a | **About 150 finding tags and 230 references to the notes in code comments; release notes of 3,600 lines mixing user changes with phase numbers** | Rule 17; the upgrade guide kept apart from the record |
| F8 | The skeleton and geocal reviewed deducing `this` for `Printable` (2026-11-30): not doing | F8's item struck |
| §3.3, §9, FT5, FT6 | **refractor-muses read from its source** (`muses_usage.md`): it uses none of framework's factory, executor, solver or output code in live paths; it writes the state vector's counter to place objects, patches three classmethods onto a bound class, stubs two of `RadiativeTransfer`'s pure virtuals in both its implementations, and keeps its own stub package | §3.3 rewritten in part; §9's new rows; FT5's scope; FT6's new contract tests |
| FT2, F1 step 2b | **Code nobody uses, beyond FT2's table** (the reports): the component `clone()` family with seven wrong bodies, two dead solver layers, a second solver stack, observer chains that end nowhere, the executor half of the Python package, 47 unreferenced creators | DR1 to DR9; decided at FT2. **As ruled the same afternoon, most of this list was kept** (the solver layers and the second solver stack, both observer chains, the executor, every creator): F1 step 2b has what is deleted |
| F0 step 9 | **Bugs seen by the reviewers and confirmed by the lead** (run or read) | Bug list rows 15 to 22; the unconfirmed ones are FB's first probes |
| — | Checked, not applicable or decided otherwise there: geocal's raster, SPICE, GDAL and planet items; its Embree plan; non-virtual bases, value types off `GenericObject`, array getters that copy, `std::expected` (all decided against there, and not proposed here); `Level1b` (wide, but left: the review says why) | — |
| F5 steps 0 and 1, FD7 | **geocal reversed on value types off `GenericObject`** (its C7, 2026-12-15: `Time`, `ImageCoordinate`, `FrameCoordinate` move; the rules library gets `is_value_type`, `is_not_value_type`, `value_copy`, `ValueStandIn`, `PrintableValue` and a sweep script, built to framework's seven requirements). Read for framework on 2026-12-15, two objections sent | `geocal_c7_value_types_read_2026-12-15.md`: what F5 needs from it. **Ruled 2026-12-15 (§0): no framework type moves in 2.0**, for the small gain here, not because geocal decided against it (the row above was written when it had). **`ArrayAdWithUnit` at the Python boundary also ruled (§0): not a value, as `ArrayAd`, arrays read only from Python**; the copy of a shared by-value result is left for F5 step 0. geocal's rules library changes for the two objections are made (skeleton `4764374`, `3bbb269`), read and found as promised, with one case left (a derived class's rule behind a base with the default rule): the note's section 2 |

**For geocal to know** (told to the maintainer, 2026-12-07): its two fixes that framework depends on (the
converter's `FORCE_COPY` and `T&` constructor handling; `override_arg` in the rules library) are in its tree
only, "not pushed" to the skeleton (in the skeleton since `a65cc4a`, 2026-12-12, §13.11); and its design groups 2 to 6 touch code the three projects share (keyword
names, exception classes, the observer names), which Q39 and Q40 here ask about too.

**Not done by this review, on purpose:** no code was changed and nothing was built except two probe programs;
no row of the table was decided; the reviewers' scratch scripts for the counts were not kept (FT2's
inventories say which to write properly); today's OCO code and the refractor instrument repositories were
not read (they are not on this machine), so every "no caller" is for framework, its Python, the Lua files
under `input/` and refractor-muses. (An old checkout of OCO's `level_2`, `../Level2` at 2015-06-09, is here,
and was read later that day for one question, where `clone()` came from: the review's §3.2a.)

### 13.11 Sync of 2026-12-12 (geocal's code quality follow-up steps 1 to 4; the rules library in the skeleton)

Made at F0's end, with the phase-end plan review. geocal on that day: its code quality follow-up (the maintainer's
answers of 2026-12-11 to its design groups 2 to 9, `CODE_QUALITY_ANALYSIS_2.0.md` §10 and
`code_quality_review_2026_12_07.md` §9) ran steps 1 to 4, to `c059233a3`, with uncommitted work in its tree (a
session live). Its step 2, the rules library batch, is in the skeleton (`modernize`, `a65cc4a`, `d75aa3e`,
`17ae028`; committed, not pushed), first noted here the same day by another framework session (its "Reminders"
paragraph, folded into the reminders and this section). Read: geocal's lessons for framework §10 and §11,
`rules_library_step2_design.md` and its reviews, `igc_nonvirtual_experiment_2026_12.md` and its review, the
commits `bfe5eee06` to `c059233a3`, its `CLAUDE.md`, `code_quality_followup_handoff.md` and `watch_jobs.py`; the
skeleton's three commits; `cxx-python-rules`' log. **Every claim below was checked against the trees by two
read-only sub-agents and the lead** (§1 rule 14): of the sync review's fifteen proposals, ten were taken as they
stood or with small corrections, four were corrected in a key fact, and parts of two were dropped (the
"Corrected" column).

**Changed in this plan:** "Current state" (three rows, the reminders); F1 steps 3, 6, 7, 9a, 14; Phase FD, FD0;
F5 steps 0, 1, 4, 5a, 8, the FR line before step 12; F7 (licences); §1 rule 12; §6.1 (the exception row); §10 (two
rows); §13.10's closing paragraph; §14. Outside the plan: `AGENTS.md` (two working practices) and
`script/watch_jobs.py` (geocal's machine checks), each its own commit. **No library code changed.**

| For | Finding (where) | What framework does | Corrected |
|---|---|---|---|
| "Current state", F1, F5 | **geocal's design groups 2 to 9 answered 2026-12-11.** DR29 (b), lower snake case keywords, and DR30, Python exception classes, are joint decisions carried out in geocal (`c24ea7892`, `7d9139202`) and in the shared rules library | The rows; F1 steps 3 and 6, F5 step 5a | — |
| F1 step 6, F5 step 5a, §6.1 | **`exception_class<T>(m, "Name", doc, {bases...}, Raise)`** (`cxx_python_rules_nb.h:295-299`): base `{PyExc_RuntimeError}`, subclasses `{base, PyExc_IndexError}`; the list in the project registry capsule; a change to it a version bump (`nanobind/README.md:210-213`). Names (geocal Q1, maintainer 2026-12-12): Python base under the user-facing name, bound C++ class `CppException`. A Python subclass reaches C++ as its registered base | Replaces `register_exceptions` in step 5a and §6.1; each subclass gets a `std::string` constructor in F1 step 6 | The proposal said a subclass *needs* the constructor: without one the default `Raise` is null and the Python exception passes through (`:286-292`); framework gives it one so C++ callers catch the C++ type. The register call is in step 5a, not step 2 |
| F1 step 3 | **Keywords from C++ names** (`keyword_names.py`): lower snake case, a Python keyword gets a trailing `_` automatically; a table (`--keyword-table`) for exceptions. `check_keyword_names.py --min-names`. A rename is safe for case, not for words | F1 step 3's paragraph; the check from F5 on | **`UNUSED()` is not a problem for keywords**: the converter strips `UNUSED(x)` to `x` (`i_to_nanobind.py:454-455`). Counted: 72 lines in 43 headers (not 67), 561 uses in 321 files. SWIG 4.5.1 parses `[[maybe_unused]]` and keeps the name (tried on a scratch interface). Converting is optional: question 56. "A Python keyword gets a table entry" (geocal's lessons §11) is not what the code does |
| FD0, §10, "Current state" | **geocal's 7.3 experiment** (`9105ff164`): the diamond's second base held as a member and forwarded; `base_object<B>` and a member under the same NVP name write the same bytes; old archives load; `isinstance` true. `scan_wpn_archives.py` (`7fe5ebf97`) scans the archives first; old-form archives written first | FD0's second form (b), with framework's caveat: the observer part `StateVector` reaches by pointer can't be a member; only `SubStateVectorArray`'s `coeff`, `cov`, `mapping` can move. Question 59 | `SubStateVectorArray` has no stored "used" flags (the proposal listed them) |
| F5 steps 0 and 1, reminders | **The reminders are overtaken**: `FORCE_COPY` in constructors and `override_arg` are in the skeleton (`a65cc4a`). `diff -rq` of the skeleton's and geocal's `cxx_python_rules`: only `__init__.py` differs | Copy from the skeleton at `17ae028` or later, after the push; step 1 lists what the copy brings and where each lands | **"The skeleton is behind geocal for the serialization code" no longer holds**: `serialize_function.{h,cc}` and `cxx_shelve.py.sample` are identical; `ArchivePath` is geocal's own class (`lib/GeoCalCore/Support/archive_path.h`), not a rules file. F5 step 8, §10 corrected. The "`T&` constructor" fix not found as a separate item (not verified) |
| Reminders, §10 | framework's own fixes to shared rules files (`5c96e422` bug 93, `fc030a0c` bug 94, `4c151a5a` bug 185, `6c275ea8` bug 183) | Nothing to push: at F5 step 1's diff, framework's tests of them go to the skeleton if it lacks them | **Dropped as "in framework only"**: the skeleton and geocal have the same fixes (`CheckedSink`, the read error messages, `PtrSerializeScope`, `#pragma once` in both headers); they came from the skeleton's fix plans (F0 step 9's table). `6c275ea8` changed only `serialize_shared_ptr.h`; `weak_ptr_serialize_support.h` already had a guard |
| F1 steps 7, 9a, F5 step 1 | **The rules version downstream** (geocal DP6, `nanobind/README.md:204-220`): a downstream builds with its own copy at the version it builds against; a mismatch is an `ImportError`. `geocal.pc` has `cxx_python_rules_version`. The check runs in `init_statics()` because a function-local static's initializer runs once per process with gcc (`STB_GNU_UNIQUE`; `type_registry.h:113-119`) | `cxx_python_rules_version` reserved in the CMake package (F1 step 9a); `CXX_PYTHON_RULES_NB_PACKAGE` a compile flag of the module (F1 step 7) | `CXX_PYTHON_RULES_NB_PACKAGE` is a compile flag in geocal (`nanobind.am:41`), not beside the namespace in its config header; geocal has no CMake package, only the `.pc`. The gcc lesson is in geocal's lessons note and code comments, not the README |
| F5 step 5a | **DR33's check** (geocal `04162b37c`, fixed `220026a2e`; skeleton `a65cc4a`, `d75aa3e`): defining `NAME` where a bound base dispatches `_v_NAME` raises `TypeError` at class creation; the hook a per-class closure; undispatched names (`sub_state_identifier`) not checked | Comes with the copy (step 1); step 5a's rule unchanged | The dispatched names are found at run time from the bound classes' `__dict__`, not from `nb::sig` (which gives only the `_v_` stub types) |
| F5 step 4, FT6 | **geocal's DC5** (`a97a4860a`, `c059233a3`): a Python subclass overriding only `_v_parameter` gave C++ an empty `parameter_with_derivative`; found by one conformance suite per family | One conformance suite per `ImpBase` family; the contract test where a base virtual calls another overridable one | framework has no `*_with_derivative` virtual by name; the pairs are listed when the suites are written |
| F5 step 8, §9 | **Director archives record their form** (W1, `bfe5eee06`); geocal wrote old-form golden director archives of both forms first (`65d890819`), which caught 8 failures | Before step 1's copy, a `__getstate__`-form golden director shelf beside the existing `__dict__` one | — |
| F1 step 14 | **A run with no optional packages** (geocal `script/no_optional_packages/sitecustomize.py`, with a pre-check that blocking works, in its `check_all.sh`); **PY23**: the shared sample runs `extra_python_init.py` once with its own globals | Both in F1 step 14; framework's opt-in on top | — |
| F5 step 4, FB, handoff Q30 | **geocal's `check_trampoline_overrides.py`** (`92d0364b3`, in its `check_all.sh`: every virtual overridden or listed with a reason; stale entries and a too-small parse fail) | Taken for F5 step 4; **proposal**: bug 107's SWIG scan as a committed `check_all.sh` script until then (question 57) | The scan behind bug 107 and Q30 is not a committed script; `script/director_virtual_check.py` checks the other direction and isn't in `check_all.sh` |
| §1 rule 12, F5/FR | **geocal's lessons §10**: (a) a new test is run against the code without the fix, not judged by reading; (b) what the SWIG-era plan left out "because SWIG sees it" (`std::filesystem::path`, more `enum class`, `[[nodiscard]]`, defaulted `==`) looked at again after SWIG; (c) "fewer virtual functions, not more classes" | (a) rule 12 says so now; (b) a line before F5 step 12, for FR; (c) **confirmed**: it is already framework's method (DR11 to DR20, Phase FD narrows by moving and deleting virtuals) | — |
| F7 | **Header-only licences in the wheel** (geocal `63c6fd29e`: `repair_wheel.py`'s `HEADER_ONLY`) | F7's licence paragraph | geocal's list also has the Boost headers; Eigen is used here too (`nlls_solver_lm.h`, corrected 2026-12-13) |
| Small rows | (a) geocal's `test_suites.py check --src` (every suite has a fixture; `afb2883a5`). (b) "Compare against a twin asked the same questions" (geocal's log, for an object whose answers depend on what it was asked before). (c) A release candidate tag with the API snapshot and stubs as the freeze before the downstream ports (geocal's 9.1, answered 2026-12-11) | (a) framework has 289 `BOOST_FIXTURE_TEST_SUITE` and no `BOOST_AUTO_TEST_SUITE` in `lib/`, and its `test_suites.py` has only `skips`: the check added to it with F1's `check_all.sh` work (owner F1 step 9). (b) For FB's cache probes (bug 39 was such a cache). (c) **Yes** (question 60, 2026-12-13): FR item 7 | (b) is about hidden state in general, not only caches |
| Reminders | `/data2/smythdata/cxx-python-rules` has had no commit since 2026-11-05 and holds only SWIG-era files, while geocal's §12 says "push the skeleton, then `cxx-python-rules`" | Answered (maintainer, 2026-12-12): `cxx-python-rules` is the eventual source and authority; during the plans the skeleton is, on purpose; synced back after the plans (Reminders) | — |

**Where framework is ahead, for geocal to take** (checked): the hang watcher `script/watch_jobs.py` (framework
`4741015e`, 2026-12-09; geocal's is a copy of 2026-12-11 with machine checks added, now taken back here); the
deletion-by-ruling discipline of F1 step 2b (one ruling per item, the "no caller" search repeated on the day of the
deletion). **Not ahead, contrary to the proposal:** the empty-tree guard (geocal has it, `guard_scripts_test.py`;
here it is a plan requirement for review pass 3, not yet built) and the `swig_rules/lib` fixes (the same in all
three copies).

**Questions for the maintainer from this sync** (handoff, 56 on): 56 (`UNUSED()` or `[[maybe_unused]]`), 57 (bug
107's scan as a `check_all.sh` script until F5), 58 (`cxx-python-rules`; answered 2026-12-12, Reminders), 59 (which forms FD0's sample tries), 60
(an RC tag as the freeze).

### 13.12 Sync of 2026-12-18 (geocal's code quality follow-up steps 4 to 13, C7, Embree, its handoff audit)

Asked for by the maintainer. geocal on that day: `develop_2_0` at `b12953b44` (clean, 296 commits ahead of its
remote), its follow-up at step 13 (the API snapshot and `UPGRADING_2.0.md`), only its question P1 open. The
skeleton: `modernize` at `65e5413` (clean, 69 ahead). Read: geocal's lessons for framework §12 to §23 (new since
§13.11), its `maintainer_decisions_2026_12_13.md` and `_14.md`, the `CLAUDE.md` and plan §12 changes since
`c059233a3`, `catch2_vs_boost_test.md`, `handoff_audit_2026_12_18.md`; the skeleton's nine commits since `17ae028`
(its "Notes for geocal (and framework)" table has no new row). **Each claim used below was checked in the trees**
by four read-only sub-agents and the lead (§1 rule 14): the "Corrected" column has what didn't hold. C7 (the value
types) was read on 2026-12-15 and 16 and has its own note, `geocal_c7_value_types_read_2026-12-15.md`.

**Changed in this plan:** the Reminders; §4 (the second machine bullet); F5 steps 1, 4, 5a, 7; FB item 7; F7 (the
wheel target); FR items 8 and 9; §11 (the P5 row); §13's table; §14. Outside the plan: handoff questions 61 to 65.
**No library code changed.**

| For | Finding (where) | What framework does | Corrected |
|---|---|---|---|
| Reminders, F5 step 1 | **The rules library since `17ae028`**: `e76a50b`, `ae54b9b`, `d6677cc`, `4764374`, `3bbb269`, `0101d27` (value types), `d4048b4`, `a75abcb` (the step 8 helpers and a read error for a newer archive); geocal's `rules-sync` diff of the two trees is empty; `CXX_PYTHON_RULES_VERSION` still 2 | Copy at `a75abcb` or later; step 1 lists what it brings; a `rules-sync` step in `check_all.sh` from F5 step 1 | `65e5413`, the skeleton's last commit, is only its `ci_local.sh` dropping an active environment from `PATH`: framework's `env/Makefile` and `test_build.sh` run under `env -i` already |
| F5 steps 0 and 1, §0 | **C7, value types off `GenericObject`** (lessons §15; the note): the hierarchy rule (all classes have a copy rule or none, checked by `check_value_types.py` through `_cxx_copy_rule`); the tracking pin, the stand-in and the map's version only matter when a type moves | Ruled 2026-12-15: no framework type moves; `ArrayAd` and `ArrayAdWithUnit` not values. Step 1 has the rest | **The converter gives no help**: `i_to_nanobind.py` has no value type handling (geocal's handoff audit 1.10) |
| F5 step 4, FD | **The trampoline guard by parameter types; the conformance suites' registry rule; the interface dump** (lessons §12; `check_trampoline_overrides.py`, `cxx_virtuals.py`, `dump_python_interface.py`) | Step 4 | The dump is run by hand, in no check. **The shim for a virtual turned pure** (the old Python name called for one release, a `FutureWarning` at class creation) has no case planned here: FD's changes to virtuals are rows of the upgrade guide; it is the tool if question 62 is answered with yes |
| F5 steps 0 and 5a, question 61 (answered) | **`printable` gives a `__repr__`** (lessons §13; `cxx_python_rules_nb.h`, `printable_repr`); assign, don't `def`, a second one | Question 61 | geocal's note says it changes "what framework's tests print in failure messages only": here the prints are long and nested, so it is a choice |
| F5 step 5a (DR31) | **`value_equality` and `unpackable`**, the split by what each does; no `__getitem__`; old unpacking code that still runs, wrongly (lessons §13, §21) | DR31's written rule uses them; the guide's grep for the old form | — |
| F5 step 5a (DR33, DR13, DR21) | **Warnings from class creation hooks by `skip_file_prefixes`** (`binding_extension.py:34-38`); "bound class" by module name is a guess (lessons §12) | Step 5a | The marker in each bound class's `__dict__` is geocal's proposal, not in the library: its hook still goes by `__module__`. framework's Python has four `warnings.warn` calls and none gives a `stacklevel` |
| F5 step 5a (DR28), F2, the FR line before step 12 | **geocal did what §13.11's row (b) listed** (its step 10c, `2e5f31c7c`, `498546ee3`): 41 enums to `enum class` with `using enum`, `[[nodiscard]]` on 203 functions, file names as `std::filesystem::path` | DR28's list in step 5a. For FR's line: `[[nodiscard]]` goes on declarations, not on a result struct's `operator=`, and a dozen tests that call only to see a throw need `(void)`; a path has no `operator+`, `ostream << path` quotes it, `std::format("{}", path)` doesn't compile with this libstdc++, and an `nb::overload_cast` changes with the header | The scripts that made the `[[nodiscard]]` and enum changes were not committed (geocal's log: "in the batch's scratch"), so there is nothing to take but the rule. framework: 19 plain enums, no `enum class` (as this plan counted) |
| F5 step 7 | **`\| None` in a stub is per property; `mypy --check-untyped-defs`** (lessons §14, §19) | Step 7 | — |
| FB item 7 | **The zero-argument sweep** (lessons §13; `binding_smoke_test.py:141-182`) | FB item 7 | The table's keys are `Class.method` or a bare method name (`pop`, `read_all`), not all per class |
| F7 | **A check of the limited API compile; the wheel target refuses what the wheel mustn't link** (lessons §14, §18; `check_limited_api.py`) | The wheel target's paragraph | Three files are compiled now (the commit message says two) |
| FR items 8 and 9 | **The omission audit; the snapshot as a checked contract; the guide checked against the old names by tool; the classifier's static methods** (lessons §21, §23; `make api-check`, `api_compare_1x.py`, `doc/api/`) | FR items 8 and 9. "Decide public or private before freezing": F1 step 14 does it for Python (`__all__` in every module) | The audit gives no single count of items read (51 notes, three readers). FR item 7 already has the snapshot as the contract |
| §4 | **The second machine after eleven days** (lessons §22) | The "No second machine" bullet: a step says what waits for a configuration it couldn't run | framework's decision stands (no library that exists on one machine only); `rifle` is used for the JPL issues (§17) |
| §2, FT0 | **Boost.Test stays, for framework too** (maintainer, 2026-12-17; `catch2_vs_boost_test.md:3`): 232 test files here, no dependency removed | Nothing: §2 says so. The helper geocal plans (`GEOCAL_CHECK_THROW_MSG`, not written yet) exists here: `CHECK_THROW_EXCEPTION` and `CHECK_THROW_EXCEPTION_CONTAINS` (`unit_test_support.h:222, 236`). `BOOST_TEST(a == b)` in new tests where both values help (its section 4); no use in `lib/` today | Told to geocal |
| Question 62 (answered) | **geocal's rename policy** (its step 10's question 1, `maintainer_decisions_2026_12_14.md`): a C++ rename is a hard break; a Python rename keeps the old name one release with the package's own warning class, an error in its own tests; a method that became a property can't be kept. Old module paths through a meta path finder (lessons §19, §20) | Question 62. Today: no general policy; old names go and are rows of the guide (§6.9), two items stay one release (DR13, DR21), the names that move to `rf.heritage` get no alias (F5 step 5a, §6.9) | The decision was geocal's own, not a joint one |
| Question 63 (answered) | **One rule for optional libraries** (lessons §17; `doc/optional_dependencies.md`): always compiled and bound, throws naming the library, `have_x()` and a Python `have_x` flag | Question 63. Today: OSS sources are dropped without the library (`lib/Implementation/CMakeLists.txt:291-306`), Lua is `#ifdef HAVE_LUA` in about 150 files, the Python tests probe with `hasattr(rf, "LuaState")` and `hasattr(rf, "OssMasters")` | "Run each flag's other side" is met: the Lua and OSS variants are builds of their own ("Current state") |
| F1 step 9a, question 64 (answered: a prefix here too) | **One include directory** (RV25; `geocal.pc.in:30-40`): geocal's headers are `geocal/x.h` only, because a project using both libraries had same-named headers in two directories | Nothing has to change: framework exports one directory (`include/refractor`, bare names; `CMakeLists.txt:404-406`, `lib/CMakeLists.txt:18,28`) and has no `.pc`; geocal's change removes the clash from its side; step 9a's consumer test already builds with only what the package exports. Whether framework's headers get a prefix too: question 64 | The lessons say "framework should drop its own second `-I`": it has none. The "17 header names" are listed nowhere (six examples in geocal's RV25) |
| F1 steps 2b, 12, 13 | **No site paths as defaults, checked at every place a variable is set** (lessons §17) | Found by the sweep made for this sync: `lib/fmodel_create.py:9,70` (`/home/smyth/Local/framework/`; question 65), and seven probes in `script/bug_hunt/` with `/data2/smythdata/refractor-framework` written in (reproduction scripts; one reads `srcdir` first). No `/groups/`, `/project/` or JPL path in `lib/`, `cmake/` or `python/` | — |
| Small rows | (a) **Folding a class into its base** can keep the archive bytes (`using Old = Base;`, a placeholder type where the folded class wrote a base element; lessons §14). (b) A check that lists files with `git ls-files` misses the file just added: `--cached --others --exclude-standard`. (c) A test that mirrors the library's formula cancels its error; a finite difference in a variable that rounds divides by the step taken. (d) What a comparison's tolerance lets through is measured (geocal's projection test passed a DEM 5 m too high). (e) Two major versions of one C library in a process: `nm -D` both before choosing a package; a new class name is grepped in the downstream trees. (f) A go/no-go measurement goes before most of the work, against a baseline taken once. (g) A count constant in a test (`== 14`) | (a) Not needed for FD1's and FD6's folds: nothing has to stay loadable (§0), the golden files are regenerated. (b) For the "every golden and test file is in the source package" check of §13.8 when it is written (F1 step 9); `check_all.sh:281` lists only tracked files, for ruff. (c) The derivative tests seen perturb state elements; no finite difference in time was found in `lib/` (`Time` is one double of seconds, so it would round the same way). (d) Bug 124's tolerance (handoff question 47) is the open case. (e), (f) For F8's threading work and any new dependency. (g) Step 5a | (c) is a grep of the tests, not a proof |
| Not for framework | The raster rules (lessons §14: reads in the image's own type, `writable()`), Embree itself, the JPL test data variables | — | — |
| Downstream | geocal's scans of framework and refractor-muses for its removed names, keywords and `None` lists found nothing; its `doc/class_usage.md` has one column for both trees (framework at `ce1f9747`) | Nothing: neither tree uses geocal (no file of refractor-muses' source names it; framework's mentions are comments) | The column counts name matches (`ArrayAd` 362, `Printable` 110): framework's own classes of the same names, not uses of geocal |
| §11 | The P5 row still said the RT interface `.i` files "must convert with no hand work" (on geocal's plan §12 list) | Struck: they are generated (2026-11-19) | — |

**Where framework is ahead, for geocal to take:** the exception message helpers (above); `Gperftools_FOUND` is
defined for the library and tested nowhere in `lib/` (`lib/CMakeLists.txt:56-58`; found by the sweep, an F1 step
9 item, not geocal's).

**Questions for the maintainer from this sync** (handoff, 61 on), **all answered 2026-12-18 as recommended** (§0):
61 (which repr the component classes get: the first line of the print; F5 steps 0 and 5a), 62 (deprecated Python
names for one release: no, only a warning class for the deprecations that exist; F5 step 5a), 63 (the optional
library rule: `rf.have_oss` now, always compiled decided at F5 step 0), 64 (a `refractor/` prefix for the
installed headers: yes; F1 step 9a), 65 (`lib/fmodel_create.py`: deleted with F1 step 2b).

## 14. Changes to this plan

| Date | Step | Result |
|---|---|---|
| 2026-11-10 | Evaluation | `code_quality_evaluation_2026-11-10.md` |
| 2026-11-10 | Plan, first pass | This document. Not yet reviewed independently (§1 rule 7) |
| 2026-11-10 | Maintainer's answers | §0. Lua kept (cost measured, §15); RT interface generator traced to `ae76592f`; `ABCMeta` removed downstream; framework a peer of the skeleton and geocal; commits allowed for this plan, stop at each phase end |
| 2026-11-10 | Maintainer's answers, second round | §0: gcc 16 floor (no minimums build; `std::mdspan`, §7); Lua compile-only, not in conda or Python, may lag (§15.6); no archive has to stay loadable (golden files are a change detector) |
| 2026-11-10 | Versions and branches decided | 8.0.0 is current; `maintain_8.0`; branch renamed to `develop_9_0` (local), to become 9.0.0; `pyproject.toml` replaces `setup.py` with CMake's version |
| 2026-11-10 | Third round, continued | Recipe version and tag `v1.09` left as they are; macOS best effort, drives nothing |
| 2026-11-10 | Seventh round | Serialization guards to be deleted; `mdspan` Tiers A to C planned; `namespace std` overloads documented and left; Python test and install style unchanged; generator choice deferred to F1 |
| 2026-11-10 | Sixth round | `.travis.yml` to be deleted; luabind recipe moves to the supplement; a VLIDORT conda recipe is to be created (it is built from `thirdparty/` today, which also explains the missing `vlidort_pars_m.mod`) |
| 2026-11-10 | Fifth round | `thirdparty/` stays (staleness check in F0, no testing); old build files to be removed in F1; `claude_notes/*.html` ignored |
| 2026-11-10 | Eighth round | clang-format and clang-tidy use the skeleton's and geocal's rules unchanged; `thirdparty/` excluded from both (§0, F1 steps 4 and 5) |
| 2026-11-10 | Review of the plan by a later session (§1 rule 7) | A pre-FT slice of F0 (environment, VLIDORT fix, coverage option; FT0); F0 step 10 before step 9; fixture scripts run under SWIG in F0 step 6; timing and numerical baselines (F0 step 8); FT's bugs sized into F0 step 9; clang against libstdc++ 16 checked first; FT3(d) list frozen before the `.i` files go; documentation step F5 10a; Q20 (F4 and F5 on a side branch) proposed; stale references corrected |
| 2026-11-10 | Ninth round | Q20 answered: F4 then F5 on `develop_9_0`, no side branch; a broken state in between is acceptable |
| 2026-11-10 | Fourth round | Backports wait for the FT/F0 bug list; geocal's test goals as the start; no CI; `env/`; threading not a goal (RT codes checked: not reentrant, F8) |
| 2026-11-13 | Threading revisited | Considered and deferred to future work. The RT codes are thread-safe by design but not as built (`-frecursive` and 100 to 200 MB of stack per thread); framework's C++ needs a copy per thread. Cheap support goes in as we pass; no work towards full thread safety until it is decided to be worth it (§0, F8, `threading_evaluation_2026-11-13.md`) |
| 2026-11-10 | Generator run | LIDORT/VLIDORT/Spurr scripts work on Python 3.13 with three start-up workarounds; 18 of 24 files identical, 6 differ by listed hand edits only; 2stream and first order scripts broken. §6.6 rewritten, Q19 restated |
| 2026-11-12 | Sync with geocal (§13.1) and review of §11 | geocal's Phase T, 0 and 1 results applied to FT0, F0 steps 4 to 9a, F1 steps 3 to 10, F2, F4; the Blitz serialization fix for column-major members reopened; §11 replaced by a table of the skeleton's steps P0 to P9 (`../cxx-python-skeleton/claude_notes/framework_prototype_plan.md`, new); three proposals for the maintainer. No code changed |
| 2026-11-12 | Tenth round | The three proposals of §13.1 accepted: geocal's `.clang-tidy` settings where the reason holds; sanitizer and clang builds by hand at phase ends; a separate progress log |
| 2026-11-12 | Independent review of the sync and of the skeleton's prototype plan (§13.2) | Applied to both. The Blitz serialization conclusion reversed (the skeleton's fix fits); `boost::regex` moved to F0 step 3; the Blitz copy rule widened; manual-build contradictions removed; one bug list with columns; §11 table rewritten from the revised P0 to P9 |
| 2026-11-12 | Second independent review (§13.3), and the eleventh round | `ArrayAd` is not swap-safe; the regex move made executable (`ifstream_cs.cc` by hand); the `-ffp-contract` claim removed; the sanitizer option moved before FT (approved); geocal's triage results (81 bugs, crashes need subprocess tests); F1 step 5, F0 steps 3, 5 and 9 restructured; this section moved ahead of §15 |
| 2026-11-16 | Packaging decided | A pip-built Python package (`scikit-build-core` over CMake), an optional C++ SDK with a consumer test, numerics in C++. §0, §16; F1 steps 9a, 12, 13; F5 step 6a; §8, §9, §10; Q21, Q22; wheel prototype in F8. From `pip_package_assessment_2026-11-16.md` |
| 2026-11-16 | Packaging, second answers | No self-contained wheel for now (§16.5 rewritten: packaging-only later, habits that keep it so); the recipe keeps running the C++ tests; the "numerics in C++" rule was recorded as decided by mistake and is now an open proposal (Q23); the skeleton prototypes the pip build (its P10) and already has the SDK install to copy (F1 step 9a) |
| 2026-11-16 | Skeleton's `ci_local.sh` noted | It exists now (§0 CI row); four findings to copy listed under the `ci_local.sh` bullet in §3 notes (own source copy per configuration, environments one at a time, `-Werror` dropped from compile commands, clang Blitz shim) |
| 2026-11-16 | Q23 answered: no | The rule is "C++ for performance where needed"; physics in Python is fine. The proposal and its risk row are removed; §16.3 says the SDK holds only what is C++, and that this is accepted |
| 2026-11-16 | Installed data; wheel bundle tried | Run-time data (about 10 MB) stays in the package; taking the test and example data (about 78 MB) out of the install is to be considered near the end (§0, F1 step 13, F8, new §16.6 with the file list and users). A hand-made bundle of the SWIG build ran in a bare container with a renamed `libstdc++` (§16.5; assessment §8, which also weighs a JPL-internal wheel against the conda package: not decided). SWIG size figures recorded for F5 step 0 (§11) |
| 2026-11-16 | Second sync with geocal (§13.5) | Its Phases 2 to 5, review pass 1 and Phase 6's start applied to §4, FT0, F0 steps 5, 6, 8, 9a, F1 steps 3, 5, 6, 9a, review pass 1, F2, F3, F4 and F5. A "Before starting" check and a plan review per phase. The converter tried on framework's 302 `.i` files: it still stops |
| 2026-11-17 | Distribution targets; SDK inside the package | Three targets from one build: pip (also the conda package), wheel, and the SDK as an install component that is on by default (§16.1). The SDK moves into the Python package, so there is one install layout, and is found through a helper and a `cmake.prefix` entry point (§16.3). The wheel moves from "not now" to a step of F7 (§16.5). §0; F1 step 9a; F5 step 6a; F7; F8; §8; §10; Q24 |
| 2026-11-17 | Skeleton's P10 revised | It now prototypes the one layout, the SDK inside the package and its discovery (F5 step 6a, §16.4). The wheel is not prototyped in the skeleton: nothing has to go through it except where that is useful |
| 2026-11-13 | Pointer added (§13.4) | geocal's findings since the 2026-11-12 sync are in §11.1 of its plan, to apply at the next sync or before FT0. Nothing else changed |
| 2026-11-19 | RT interface generator decided | Keep and repair it, in this repository, output made small, full field interface kept, all four interfaces (`rt_interface_alternatives_2026-11-19.md`). Tried the same day: the 2stream and first order scripts run after a two-template repair, and all five scripts run on the maintained `fparser` (`fparser.one`) with byte-identical output. §0; F1 step 2a and steps 3, 4; F4 step 1b; F5 step 2a; F6; F8; §6.1; §6.6 rewritten; §7.3; §8; §10; Q19 closed, Q25 added |
| 2026-11-19 | Generator: subtree merge, and `fparser.two` | It comes into `script/rt_interface_generation/` by a subtree merge from the clone on this machine (complete: checked), history kept. Its parser is ported to `fparser.two`, behind a model module of its own, with byte-identical output against an `fparser.one` baseline as the test; `fparser.two` read all 85 input files in a trial (two after the CMake placeholders were filled). §0; F1 step 2a; §6.6; §8; §10; Q25. The skeleton's `framework_prototype_plan.md` updated (P5 item 5, §5) |
| 2026-11-10 | Generator found | `../rt_interface_generation` read (not run): last commit 2023-02-09, output has drifted from framework's files (`a3e6da54`, `21454b28`). §6.6 updated, Q19 added |

---
| 2026-11-22 | `master` at 1.12.0 merged; versions and branches revised | `master` set the release to 1.12.0 as the single CMake version (`efeeeff9`) and tags `v1.0.0` to `v1.12.0` were made, so the new version is **2.0.0**, the branch is renamed back to **`develop_2_0`**, the maintenance branch is **`maintain_1.12`**, and the release notes are `RELEASE_NOTES_2.0.md`. Also from `master`: the token-printing lines are gone (F0 step 1 keeps only the rotation); `graphify-out/` untracked (F5 step 10a); the AbscoAer `valid_range` fix (`87e94d71`, negative and too-large cross sections read as zero) changes absorption optical depths, so the numerical baselines of F0 step 8 are taken after this merge. §0, header, §1, F0 step 1, F1 step 12, F5 step 10a, §12, §16 |
| 2026-11-22 | `lidort` and `vlidort` packages checked | The supplement already rebuilt them from `v1.12.0` (`lidort` build 4, `vlidort` build 1, `MAX_SURFACEWFS` = 7) and locked them. Only the env update and a framework rebuild are left, deferred until geocal is done. Header, F0 step 2, §8 |
| 2026-11-22 | luabind package noted | The supplement has the converted `luabind` recipe and package (`luabind-0.92-h07d0ec3_0`), left out of the lock on purpose; install it from the channel for Lua work. F0 steps 1 and 2 (Lua check), F1 step 2, §8 |
| 2026-11-23 | The skeleton's prototypes are done (all but P9) | Results applied from its `framework_prototype_plan.md`: FT0 and F0 step 4 (CMake options exist to copy; the `blitz.pc` flags), F0 step 5 (clang 22 against libstdc++ 16 works), F0 step 9 (project element type list; archives byte for byte the same), F1 steps 5 and 8 (`.clang-tidy`; `register_serialized_base`, 644 changes), F5 steps 0, 2, 4, 6a, 11 (the converter runs: 99 `HAND CONVERT`; director patterns; the pip build's findings; `cmake --install` in the recipe), §6.4, §6.5, §6.8 (300-file measurement), §7.1, §8, §9, §11 (results table), §16.4. No code changed here |
| 2026-11-24 | Own development environment; sync with geocal and the skeleton | Maintainer: framework builds get an environment separate from `muses-env`. `env/` made (Makefile, `linux/pixi.toml`, lock; environment `../framework-build/pixi-env`), first FT0 item done, bug 1 (`distutils`) found; the progress log and "Current state" started (§1 rule 9). §13.6: what geocal (Phase 6, Phase 10's cheap steps, 7a, 8) and the skeleton (P0 to P8, P10, P11) found since 2026-11-16; Phase FB proposed; Q26 to Q29. Header, "Current state", §0, FT0, F0 step 2, §5 (FB, pointers in F1, F5, F7), §8, §12, §13.6 |
| 2026-11-24 | Maintainer's answers to Q26 to Q29 | FB is a phase (§5); wait before starting anything, one more pass through geocal's notes first; F0 step 4a measures the hardening flags as geocal's 7a.4 did; environments as geocal's (default on the newest packages, a locked `env/minimums`, the canary). Header, "Current state", §0, §2, §4, F0 steps 2, 4 and 4a, FB, §12, §13 |
| 2026-11-24 | `rifle2` merged into `develop_2_0` | The two lines of plan edits (2026-11-23 here, 2026-11-24 on `rifle`) joined. `env/` was made before the second `rifle` merge, so its RT packages are older than `thirdparty/`: `env/Makefile` now builds the three RT libraries from `thirdparty/` by default (`BUILD_THIRDPARTY_RT=yes`). Header, FT0, F0 step 2 |
| 2026-11-24 | Second sync with geocal that day (§13.7) | geocal's Phase 8 step 8.5 is done and its §11.1 now holds lessons copied from its sessions' memory. §1 rules 10 (lessons go in the plan, not only memory) and 11 (tool upgrades are for the findings); FT0 (expected skips per machine); F0 step 5 (the full check's time, `--clean`); F8 (the threading method); §13 table; reminders in "Current state"; `AGENTS.md` "Working practices" |
| 2026-12-02 | Sync with geocal after its bug finding and fixing phases (§13.8) | Phase FB extended from geocal's whole Phase 10 (what found bugs, where they were, seven changes to the method) and given a fix part, FB2, from its Phase 11 and the review of its fixes; §1 rules 12 (a test's expected value) and 13 (fixes reviewed by a session that fixed nothing); the wheel repair (F7); pointers in FT and §13's table; Q30 (the full FB) and Q31 (the backport default), both answered yes the same day (§0). Header, §0, "Current state", §1, §4, FT, F7, FB, §12, §13.8; `AGENTS.md` |
| 2026-12-06 | Sync with geocal's end (§13.9) | geocal's review of its finished work and its follow-up: Phase FR (review of the finished work, Q33), F5 step 12 (return values in place of output arguments, Q32), FT (test placement, skips, tests that can't fail, FT2 inventories), F0 step 5 (check gaps), F1 step 12 (licences, vendored copies, soname), F7 (`mkinit`, wheel licences), FB item 8 (wrappers, colliding codes); the readiness assessment at the end of §13.9. Header, "Current state", companion documents, §4, §12; `AGENTS.md` |
| 2026-12-07 | Review of the plan, the architecture and the API, at the maintainer's request (§13.10) | `architecture_review_2026-12-07.md` and eight reviewers' reports (`design_review_2026_12/`). The architecture is sound; the plan had carried the 1.x API through unchanged. New: the direction in §0 ("take full advantage" of the break) with **37 design items as proposals for the FT2 sitting** (Q34 to Q41); **Phase FD** (design changes under the old bindings, after review pass 1); F1 step 2b (the deletions decided at FT2) and step 14 (the package namespace); F5 step 5a (the binding-side API); "How a review pass is run" (design reviewers, verifiers) for review passes 1 to 3 and FR; §1 rules 14 to 17; FT's additions (the comparison macro first: bug 15); §3.3 and §9 from refractor-muses' source; §13.10 for geocal's fresh review, which §13.9 had not seen. Bug list rows 15 to 22. No library code changed |
| 2026-12-07 | The first design item ruled on: `clone()` | The maintainer asked whether the component `clone()` has any consumer left and whether it should go; checked again by the lead (the review's §3.2a: its consumer, OCO's `RegisterOutput` classes, left in 2019). **Decided: removed in 2.0**, the value types' `clone()` kept. §0 (new row), "Current state", FT (no test of `clone()`), F1 step 2b (the order of the work, and the `pstart` trap in the replacement), FB item 3, §6.9, §9, §12; the bug list's row 21. The other 36 design items are still proposals |
| 2026-12-07 | The FT2 sitting, round 1 (how the work is organized) | Q35: Phase FD after review pass 1 and before F2, with a review at its end. Q33: Phase FR confirmed, its readers also reading refractor-muses' usage. Q32: return values at scope (b), every public function whose non-const arguments are results. Q25: the old `rt_interface_generation` repository is kept and maintained until 2.0 is merged to `master`, then gets a last commit pointing to framework, outside this plan. Header, "Current state" (the sitting's rounds, a row, a reminder), §0, F1 step 2a, Phase FD, F5 step 12, Phase FR, end of §5 (the reminder), §12 |
| 2026-12-07 | The FT2 sitting's rulings carried into the steps (after round 7) | Every ruling of the two tables' last columns (DR1 to DR37; the triage rows, with section H's corrections) and of the progress log's bug list (rows 4 to 35) put into the step that carries it out; nothing ruled was changed and nothing unruled added. Header and "Current state" (the sitting done; next: bug 15, the fixture check, the probes, FT3 to FT7; the open table with owners for bugs 23 to 35); §0 (seven rows: what is deleted, what is kept and why, the working rule "kept means built, working and tested", interfaces, state vector, the Python surface, James McDuffie; the `Heritage` row's members); §3.3 (two rows); FT2 (held, what it left), FT3(a), (e), (f), FT4, FT5, FT6, FT7 (the tests the rulings call for); F0 steps 1, 2a (the OSS variant, new), 6a (the fixture check, new), 8a (the three long tests, new), 8b (the probes, new), 9 (DR27's index check in the binding; a table of owners for every open bug); F1 steps 2, 2b (the list of what was ruled deleted, with conditions; the fixtures regenerated once), 2c (the complete member list), 6, 9 (the test problems stay), 12, 12a to 12c (new: the HDF5 diff driver, the solar tables program, `run_rf_config.py`), 14 (DR34's specification, the whole `mkinit` mechanism); review pass 1; Phase FD (every step rewritten to its ruling, FD6 struck); F5 steps 0, 4, 5, 5a (rewritten to the rulings), 6, 7, 8, 12; F6; F7 (`mkinit` rerun only; the GMAO item moved to F1 step 2b); FB's waiting probes; "After the framework work"; §6.3, §6.4, §6.9; §9 (the design rows to the rulings, new rows); §10 (three rows new, two updated); §12 (Q34, Q41, Q5 answered). Disagreements found between the sources are listed in the session's report, not resolved here unless a last column settles them |
| 2026-12-08 | Phase FT done; its phase-end review ruled; FT9 added | FT stopped for review (`ft_phase_end_2026-12-08.md`), ruled the same day (bug 37 to F5, DR32; two JPL issues; bug 86 to James's list; backports where cheap). **FT9, change-detection coverage** (the maintainer's extension): C++ 92.3% by the C++ tests alone, python 82.6%. Header, "Current state", FT |
| 2026-12-08 | The old JPL issues | Reviewed against the plan, the reviewer's nine recommendations accepted: F0 step 9 closes #130, FD1 tests #63, F1 step 2b closes #10 and #11 (all of `hdf_band_name`), FD4 passes `Skip_jacobian`; §17 (rifle keeps the issues current). "Current state", F1 step 2b, FD1, FD4, §17 |
| 2026-12-08 | Standard directory names | F1 step 12c (new): `python/test` → `python/tests`, `support/` deleted; the other names kept, with reasons |
| 2026-12-09 | ReleaseFast deleted | The maintainer: "an unmaintained experiment". It hung 12 RT suites for 11 hours and was no faster than Release (F0 step 3). The RT libraries are built at the normal flags whatever the build type. `RELEASE_NOTES_2.0.md`; F0 step 3; `AGENTS.md` |
| 2026-12-09 | Hardening decided (§0, Q27) | Measured in F0 step 4a: `_GLIBCXX_ASSERTIONS` in every build type (cache option `REFRACTOR_GLIBCXX_ASSERTIONS`, on), `-fhardened` not taken (+0.7 to +1.6%); `_FORTIFY_SOURCE=2` in Release left for the maintainer (handoff question 43). §0, F0 step 4a |
| 2026-12-09 | Golden archives binary | The maintainer: "rework it as binary" (size): `.bin.gz` in LFS, compared byte for byte, XML only on a difference; the fixtures' XML copies outside the repository (question 44). F0 step 6 |
| 2026-12-09 | Working practices from F0 | Watch long jobs against an estimate (`script/watch_jobs.py`, the maintainer); keep frenchpeas' load near 12 (`ninja -j 11`, ctest 11); ctest limits (one hour per C++ suite, four hours python). `AGENTS.md` |
| 2026-12-10 | The clang configuration (F0 step 5) | `env/clang16` and `VARIANT=clang16`, by hand in `ci_local.sh` (as asan and coverage); no wrapper script; the Blitz forwarding header written by `CMakeLists.txt`; lint stays on the gcc build's converted compile commands. Questions 33 to 37 |
| 2026-12-10 | The OSS variant (F0 step 2a) | `REFRACTOR_OSS`, `env/oss`, `VARIANT=oss` in `ci_local.sh`'s default set; tests against refractor-muses' output in place of the TES cases. Questions 38 to 42 |
| 2026-12-10 | Memory on frenchpeas | pytest at most `-n 4` by hand (2 to 3.6 GB a process); the asan configuration at 6 jobs (`ninja -j 6`, ctest 6). `AGENTS.md` |
| 2026-12-10 | After the framework work | Update refractor-muses' Se TODO in `cost_function.py` (the maintainer; bug 113). End of §5 |
| 2026-12-11 | Sanitizer limits | A suite's limit is four hours with sanitizers (one hour elsewhere); the golden suites run with fast unwinding under ASan (`40c73cd7`). F0's sanitizer run, `ci_local.sh` |
| 2026-12-11 | F0 ends | Every step done but step 8's tag and kept build (before F4) and bug 124's tolerance; the rulings of 2026-12-10 and 11 carried out; handoff `f0_handoff_2026-12-10.md` with questions 29 to 55 |
| 2026-12-12 | F0's phase-end plan review (§4) | Header and "Current state" rewritten for the end of F0; the open table's owners (bug 37 ruled, 10 to 12 and F0 step 9's rows done, the environments against their locks, new rows for the phase-end checks, the corpus count, the XML copies and `BUILD_THIRDPARTY_RT=no`); status lines for F0 steps 1, 2, 3, 6a, 8b, 9a; F1 step 1 (`vlidort_rt.cc` already compiles with Lua); F1's "Before starting" (new); this table's F0 rows. Memory index read (§1 rule 10) |
| 2026-12-12 | Sync with geocal and the skeleton (§13.11) | geocal's code quality follow-up steps 1 to 4 and the rules library batch in the skeleton (`a65cc4a`, `d75aa3e`, `17ae028`): the exception classes, the keyword rule, FD0's second form, the copy from the skeleton at `17ae028`, the rules version downstream, the trampoline guard, director archive forms, the no-optional-packages run, wheel licences; reminders rewritten (the staged paragraph of another framework session folded in); questions 56 to 60. "Current state", F1 steps 3, 6, 7, 9a, 14, FD0, F5 steps 0, 1, 4, 5a, 8, F7, §1 rule 12, §6.1, §10, §13.10 |
| 2026-12-15 | geocal's C7 value types read (§0, §13.10) | `geocal_c7_value_types_read_2026-12-15.md`. Ruled: no framework type moves off `GenericObject` in 2.0; `ArrayAdWithUnit` not a value at the Python boundary, as `ArrayAd`, arrays read only from Python |
| 2026-12-18 | Sync with geocal and the skeleton (§13.12) | geocal's code quality follow-up steps 4 to 13, C7, Embree and its handoff audit; the skeleton to `65e5413`: the copy at `a75abcb` or later with a `rules-sync` check, the value type sweep, `finish_module`, `__repr__`, the zero-argument sweep, the limited API check, an omission audit and tool checks of the snapshot and the guide before the tag; the P5 row struck. Handoff questions 61 to 65 |
| 2026-12-18 | Questions 61 to 65 answered (§0) | The first line of the print as the repr of the classes that aren't value types (F5 steps 0, 5a); no alias rule for old Python names, a warning class for the existing deprecations; `rf.have_oss`; installed headers as `refractor/x.h` (F1 step 9a); `lib/fmodel_create.py` deleted with F1 step 2b |
| 2026-12-27 | Plan review at F1's end | The header's status, "Current state and open items" and the open items' owners brought up to date; F1's leftovers given owners; the rulings of 2026-12-13 that no step held carried out (progress log); `_FORTIFY_SOURCE=2` stays in Release (the maintainer) |

## 15. Lua: what keeping it costs

Measured on 2026-11-10 with a scratch build (`../framework-build/build_lua_probe`, gcc 16.2, CMake 4.4, Debug,
`-std=gnu++14`, Python bindings off). Nothing in the repository was changed.

### 15.1 What is there

`lib/Lua/` (3.1k lines: `LuaState`, `LuabindObject`, `LuaCallback`, `RegisterLua`, Blitz converters,
`L2FpConfigurationLua`), a `REGISTER_LUA_*` block in 146 files (543 macro uses, 2,380 lines inside
`#ifdef HAVE_LUA`), 13 `.lua` files under `input/` and the test data, two C++ test files, one Python test, four
`.i` files, and vendored Lua 5.2.2 and luabind (the Oberon00 fork, commit `c0b9359`, with one local patch). The
registration is centralized: the holder type and the class boilerplate are in six macros in `register_lua.h`.

### 15.2 State today

| Check | Result |
|---|---|
| Normal build and the released conda package | Lua off: no luabind in the environment or in the recipe's requirements |
| Vendored luabind build (`-DBUILD_LUABIND=ON`) | **Fails**: luabind's `cmake_minimum_required` is older than CMake 4 accepts. Also, with Ninja the vendored Lua and luabind are `ExternalProject`s with no declared byproducts, so `ninja refractor` stops with "`liblua.so` ... no known rule to make it" unless they are built first by name |
| luabind built by hand (`-DCMAKE_POLICY_VERSION_MINIMUM=3.5`) | Builds with gcc 16.2, as C++14 **and as C++23**, 0 errors, 3 to 5 warnings |
| framework with `HAVE_LUA` | Every C++ file compiles **except `vlidort_rt.cc`**: luabind's templates reject its ten-parameter `luabind::constructor<...>` ("no matching function for call to `invoke_normal`"). The likely cause is luabind's arity limit (`LUABIND_MAX_ARITY`, 10, which has to cover more than the parameters); not run down further. `lidort_rt.cc`, with a shorter constructor, compiles |
| Link, and the Lua tests | **Not reached**: the probe's build directory couldn't find `vlidort_pars_m.mod` (unrelated to Lua; F0 step 2). So whether the Lua tests pass today is unknown |

So the Lua code has rotted very little in the time it wasn't compiled: one file. The build around it has rotted
more than the code.

### 15.3 Cost by phase

| Phase | Work | Size |
|---|---|---|
| F0 | A way to build with Lua on, in its own environment (a luabind package, the vendored build repaired with the CMake policy flag and byproducts, or luabind built by hand); in F1 step 1, make `vlidort_rt.cc` compile (raise `LUABIND_MAX_ARITY` when building luabind, or comment that constructor out of the registration) | Small, once |
| F0 | luabind's headers as system headers, in place of the global `-Wno-deprecated-declarations` | Small |
| F1 | The registration blocks go through clang-format and clang-tidy like other code. A check that changes a constructor's parameter types breaks the matching `luabind::constructor<...>` line, which only the Lua build sees | Small, recurring |
| F1 step 2b, FD (added 2026-12-07) | A deleted class loses its registration block; a narrowed interface or a changed constructor leaves registrations that name what is gone, which the Lua compile check reports. Each is removed or left behind with a dated note (§15.6); none is rewritten to keep a Lua configuration working. The `.lua` files under `input/` that call a deleted class (the Connor solver, DR3, is the main one) then no longer run, which the compile-only scope already accepts. **The design changes are not held back for Lua** (§15.4, condition 4): if a row can't be done without rewriting a large part of the registrations, that is the moment to ask whether Lua goes | Small per row; the Connor chain is the one row where Lua's own configuration is the user |
| F2 | `boost::function`/`boost::bind` stay where luabind's interface needs them | None |
| F4 | The six macros change to `std::shared_ptr` holders with `luabind/std_shared_ptr_converter.hpp` (the fork has it). **Unknown**: whether it works with `enable_shared_from_this` on a virtual base, and with `weak_ptr` identity. A small probe answers it (§11, the luabind probe, done here) | Small if it works; the first place the cost could jump |
| F5 | Nothing: the four Lua `.i` files are deleted and not converted (§0) | None |
| Always | A third description of each class, which may lag (§15.6). luabind has had no maintainer for years: each new compiler, Boost or Lua release is a risk, carried by the canary build | Ongoing |

Not costed, because not needed: moving to a maintained binding library (sol2 is the obvious one). The 543
registrations are regular enough to convert by script if luabind ever fails.

### 15.4 When to let it go

Keep Lua while each of these holds; if one fails, stop and ask rather than spend more:

1. luabind builds on the minimum and the newest toolchain with at most a small patch that doesn't touch its API.
2. The `std::shared_ptr` holder works without changes inside luabind (F4).
3. (Dropped in the second round: the Lua tests need not pass.)
4. Keeping the registrations in step costs minutes per class change, not a design constraint on the C++.

### 15.5 What Lua does not block

Nothing in the nanobind, `mdspan`, serialization or tooling work depends on the decision. The one coupling is
the holder type in F4.

### 15.6 Scope as decided (second round, 2026-11-10)

The aim is only that this code could be brought back into use one day, which may never happen. So:

* **Required:** the library compiles with `HAVE_LUA` in a special environment, checked by `ci_local.sh` and
  reported, not blocking.
* **Not required:** linking a Lua-enabled program, passing the Lua tests, the conda package having Lua, Lua
  from Python, or a registration matching its class. No improvement of the Lua code.
* **When a change breaks a registration's compile:** fix the line if that takes a minute (a renamed type, a
  holder). Otherwise comment the constructor or method out of the `REGISTER_LUA` block with a dated
  `// Lua registration out of date:` note saying what changed. `grep` for that note is the list of what a
  future revival has to redo.
* The sections above were written before this decision; where they say "tests" or "standing build", this
  section wins.

---

## 16. Packaging: a Python package with a C++ SDK inside it, and a wheel

Decided 2026-11-16 and 2026-11-17 (§0). The assessment, with the facts it rests on, is
`pip_package_assessment_2026-11-16.md`; this section is the design the steps point at.

### 16.1 What is delivered

Three targets from one CMake build (decided 2026-11-17):

| Target | Made by | Contains | For |
|---|---|---|---|
| **pip** | `pip install --no-deps --no-build-isolation .` (scikit-build-core runs CMake), in an environment that has the toolchain and libraries. The conda recipe makes the same thing, and `ninja install` gives the same files without pip's record | `refractor/framework/`: the Python code, the extension module, `lib/librefractor.so`, the data, and the SDK. Third-party libraries come from the environment | Every user today; the conda package; developers |
| **wheel** | `script/build_wheel.sh`: the pip build without the SDK, then a repair step (§16.5) | The same package with every third-party library copied in | Users outside the MUSES environment, inside JPL for now |
| **sdk** | Not a build of its own: the `sdk` install component, on by default in the pip target (`REFRACTOR_INSTALL_SDK`) | `refractor/framework/include/refractor/` and `refractor/framework/lib/cmake/Refractor/` (3.3 MB of headers today) | A future C++ user |

**One layout.** All three put their files under the package directory, so the build has no switch between
a package layout and a prefix layout. The SDK is in the pip target by default and is not a separate package:
it is small, it is only valid with the exact library it was built with (§16.3), and a separate pip package
would need its own metadata and a version pin for no gain. It is left out of the wheel, whose private
`libstdc++` and copied libraries nothing can compile against.

Why this shape: nothing compiles against `librefractor` today except framework's own tests (§3.3, §0), every
user enters through `import refractor.framework`, and F1 and F5 already rewrite the files involved.

### 16.2 What goes away, and what replaces it

| Today | After |
|---|---|
| `setup_fp_env.sh`, conda activate scripts, `REFRACTOR_INPUT_PATH` required | Data inside the package, found by `importlib.resources`; the variable is an override only (F1 step 13) |
| `<prefix>/etc/refractor/{input,template}` | `refractor/framework/data/` |
| `LD_LIBRARY_PATH` set by the setup script | RPATH (`$ORIGIN` in the package form) |
| `rm $(cat install_manifest.txt)`, stale files in `site-packages/refractor/` | `pip uninstall`, exact from the `dist-info` record |
| `bin/*.py` copied to `<prefix>/bin` | `[project.scripts]` entry points |
| `setup.py` (version read from CMake since 1.12.0) | `pyproject.toml`, version read from CMake |
| `share/refractor/swig` | Nothing (§6.8) |

ABSCO tables stay outside, passed by path. The C++ test data stays in the source tree.

### 16.3 The C++ SDK

Kept because it is cheap and may prove useful; there are no C++ users now (§0). It rests on two things:

1. `librefractor` has no Python in it and `test_all` tests it without Python (true today; §6.8 keeps it).
2. The installed SDK: headers, library, `find_package(Refractor)` giving `refractor::refractor`, and the
   consumer test that proves a second project can build against it (F1 step 9a).

**Where it is, and how a downstream build finds it** (decided 2026-11-17). Inside the Python package, which
is then an ordinary CMake prefix: `refractor/framework/lib/cmake/Refractor/RefractorConfig.cmake`, with
the library in `lib/` and the headers in `include/` beside it, so the exported paths are relative and the
package can be moved. pyarrow and torch do the same. Ways to find it, all pointing at the same files:

| Way | For |
|---|---|
| `python -m refractor.framework --cmakedir`, or `get_cmake_dir()`, `get_include()`, `get_library_dir()` in `refractor.framework` (the pybind11 and nanobind idiom) | Any build: the consumer sets `Refractor_DIR` from it, by hand or with `execute_process` |
| A `cmake.prefix` entry point in `pyproject.toml` naming `refractor.framework` | A consumer built with scikit-build-core: `find_package(Refractor)` with no hint |
| A stub config in `<env>/lib/cmake/Refractor` that redirects into the package | Plain CMake in a conda environment with no hint. Not done unless asked for (F8): the stub must find site-packages, whose path holds the Python version |

A consumer's own shared library needs an RPATH to `refractor/framework/lib` (CMake sets it in the build
tree; an installed consumer sets it itself), or it relies on `import refractor.framework` having loaded
`librefractor.so` first, as pyarrow's users do.

Limits, to be stated in the README: it is not a stable ABI (Blitz, Boost.Serialization and `std::shared_ptr`
are in the headers, so a consumer uses the same compiler and libraries, in practice the same conda
environment); it comes with the pip target and the conda package, not with the wheel; and it holds only
what is written in C++. Configuration (the factory and creators, 7.9k lines) and some physics (in
refractor-muses, as Python subclasses of C++ bases, §3.3) are Python, by choice: the rule is C++ for
performance where needed (§0). A C++-only user builds the object graph by hand or from a serialized
archive, as the C++ tests do. That gap is accepted and is dealt with if a C++ user ever appears.

### 16.4 Build mechanics

* `pyproject.toml`: `build-backend = "scikit_build_core.build"`; version by its regex provider from
  `REFRACTOR_MAJOR_VERSION` in `CMakeLists.txt`; `wheel.packages` naming `python/refractor`; a fixed
  `build-dir` so a repeated pip build is incremental.
* One layout (§16.1): library, data and SDK in the package directory, RPATH `$ORIGIN/lib`. One CMake
  variable holds where the package directory is under the install root (site-packages itself under pip,
  the environment's site-packages path under a plain CMake install). Two install components, `python` and
  `sdk`. Under pip (`SKBUILD`) no tests, docs or Lua are built.
* `librefractor` stays a shared library and its own CMake target (`test_all` links it). Linking it statically
  into the extension is not done now: director serialization needs default visibility (F5 step 6), and only a
  wheel would gain from it.
* Daily work is unchanged: build directory, `ninja all`, `ninja test_all`, `ninja install`. Python tests run
  against the installed package (§0).
* **Timing.** Metadata, entry points, data lookup and the SDK repair are F1 (steps 9a, 12, 13); they do not
  depend on the binding technology. The backend switch and the in-package library are F5 step 6a, written
  together with the nanobind CMake: doing them under SWIG would be redone.
* **Prototyped in the skeleton first**: step **P10** of its `framework_prototype_plan.md` (added
  2026-11-16, revised 2026-11-17 for the one layout) builds the CMake reference build through
  scikit-build-core with the library and the SDK inside the package. It settles, on a small tree before
  F5: the RPATH, the relocatable CMake package, the SDK as a component that can be left out, discovery by
  the helper and by the `cmake.prefix` entry point (a consumer for each), what a downstream library's link
  needs, and how the recipe installs. It first checks the three scikit-build-core mechanisms this plan
  wrote from memory. **Done 2026-11-23:** all of it works on the small tree, the three mechanisms hold,
  and the recipe's form is `cmake --install` from the tested build; the details are in F5 step 6a.
  **The wheel is not prototyped there** (decided 2026-11-17): its hard parts are
  framework's own libraries and compiler, and the one unknown was tried on framework's build already.

### 16.5 The self-contained wheel target

Decided 2026-11-17: to be explored and probably supported beside the pip and conda form for a while, as a
target of its own (§16.1), built late (F7). On 2026-11-16 the answer had been "no for now"; what was checked
then still holds: **no decision in this plan makes it harder, and it is a change to packaging only**, with
one question outside packaging (redistributing the RT codes). The wheel is the pip build without the SDK,
plus a repair step that copies the third-party libraries in, so the two forms share the build, the layout
and the Python tests. What it takes, each item a build or release matter:

| Item | Kind | Note |
|---|---|---|
| gcc 16 floor against manylinux's `libstdc++` limits | Build | The only decision here that costs a wheel anything. Build in the pixi environment and either copy `libstdc++` in under another name (worked in the hand-made bundle of 2026-11-16, no change to the build) or link `libstdc++` and `libgfortran` statically (the environment has `libstdc++.a`; not tried) |
| `librefractor.so` separate from the extension | Build | With a static `libstdc++` one shared object is safer than two. A link option at that time (§16.4), no source change |
| Third-party libraries | Build | `auditwheel repair` copies them from the environment into the wheel. A second HDF5 and OpenBLAS then sit beside h5py's and numpy's in one process: usually fine, to be tested |
| Size (library 49 MB, SWIG bindings 78 MB, 87 MB of data; PyPI's default limit is 100 MB) | Release | Most of the data is test and example data that need not be installed (§16.6), which leaves about 10 MB; the bindings shrink under nanobind by an amount F5 step 0 measures. One function finds the data (F1 step 13), so a split touches one place |
| Wheels per Python version | Build | One per platform: nanobind's stable ABI option, Python 3.13 floor |
| LIDORT and VLIDORT state GPL v3 in their sources | Not packaging | JPL's answer on redistribution is needed first |

**Habits that keep it a packaging change** (cheap, and good for the package form anyway):

* no install path compiled into the library (true today: the only absolute paths in `librefractor.so` are
  source file names in error messages);
* data reached only through the one lookup function, never by a path relative to the prefix;
* nothing at import or run time that needs an activated conda environment or an environment variable
  (ABSCO's location stays an argument);
* a new native dependency is a decision, since each one is another library a wheel would have to carry.

The steps are in F7. A bundle made by hand from the SWIG build on 2026-11-16
ran in a bare container once the copied `libstdc++` was renamed; `pip_package_assessment_2026-11-16.md` §8
has that, and the case for and against a JPL-internal wheel in place of the conda package.

**While both forms exist:**

* They are the same distribution (`refractor-framework`, same version), so an environment has one or the
  other. The conda package must carry the `dist-info` that pip writes (the recipe installs through pip, or
  the choice in F5 step 6a provides it), so pip sees it as installed and does not fetch the wheel over it.
* The conda `refractor-muses` package goes on depending on the conda `refractor-framework` package. The
  wheel is for use outside that environment, and is tested inside it as well (F7 step 3).
* The SDK comes only with the pip target and the conda package.
* Which form is kept in the end is Q24 (§12).

### 16.6 What is in `input/`, and who uses it

Read on 2026-11-16 from framework and from the packages installed in `muses-env` (`refractor.muses`,
`refractor.omi`, `refractor.tropomi`, py-retrieve); their source repositories were not searched. No C++
library code reads any of it (in `lib/` only `*_test.cc` files do); access at run time is through
`input/paths.py`, the absorber creator and one script.

| Data | Size | Used at run time by | Used by tests and examples |
|---|---|---|---|
| `cross_sections/` (8 files) | 9 MB | refractor-muses (`refractor_fm_object_creator.py`, `absorber_xsec`, taken when the ILS method is not `APPLY`); `refractor.omi`'s `base_config.py` | `xsec_table_*_test.cc`, `ascii_table_file_test.cc`, test configurations |
| `reference_atmosphere.h5` | 0.3 MB | The `GasVmrApriori` and `GasVmrAprioriMetL1b` creators, as the default when no file is given | (the C++ test has its own copy) |
| `template/optical_properties_template.nc` | small | `bin/write_optical_properties.py` | Deleted with the program (F1 step 2b, DR7), after a fresh search |
| `l2_aerosol_combined.h5` (git LFS) | 65 MB | None found; `paths.py` names it and nothing reads the name | `l_rad_driver_test.cc`, the example base configurations (Python and Lua) |
| `l2_solar_model.h5` (git LFS) | 8 MB | None found | Five C++ tests, `oss_forward_model_test.py`, the example configurations |
| `solar_merged.108`, `solspec.composite.atl1_1.txt`, `solar_continuum_params.h5` | 5 MB | None: inputs of `support/utils/create_solar_tables.py`, which makes the solar model | |

Decided (§0): the first three rows stay in the package. The last three are to be considered for removal from
the install near the end of the plan (F8): they would stay in the source tree for the tests, or move to
the test data, and a user who wants them passes a path, as for ABSCO.

## 17. Keeping the JPL issues current

Added 2026-12-08 (maintainer). Work on this plan finds bugs and settles old questions, and the JPL repository
(`github.jpl.nasa.gov/refractor/framework`) should show that. frenchpeas can't reach it, so **a session on the
`rifle` branch (rifle can reach JPL) files, updates and closes the GitHub issues**, from what is recorded here:

* **A bug that outlives the plan**, or needs a scientist or another person, gets an issue (as #130 to #132 did
  on 2026-12-08); its bug-list row names the issue number.
* **A step that closes an issue** writes "closes #N" and the check that shows it in its progress-log entry
  (`github_issues_open_2026-12-08.md` lists the open ones and which step closes each); the rifle session closes
  the issue with a comment pointing at the commit.
* **A decision that answers an issue** (as the 2026-12-08 rulings on #9, #47) is recorded the same way, and the
  issue closed with the reason.
* Issues inform the plan, they don't decide it: a change an issue suggests is a new row for the maintainer.

A session running the plan keeps a list of what the rifle session should do with the issues in
`claude_notes/github_issue_actions.md` (issue number, action, reason, commit); the rifle session marks each done.

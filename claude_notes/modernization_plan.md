# ReFRACtor framework: modernization plan

**Date:** 2026-11-10, last revised 2026-12-06. **Branch:** `develop_2_0` (cut from `master` at `0521a2dd` as `develop_9_0`, renamed on 2026-11-22; the commits since then are this plan and the notes, the merge of the `rifle` branch on 2026-11-20, `d7ddc15c`, and the merge of `master` at release 1.12.0, `4519caea`, on 2026-11-22).
**Status (2026-11-24):** plan, with the maintainer's answers applied (§0), synced with geocal and the skeleton
four times (§13; the latest, §13.6 and §13.7, on 2026-11-24) and reviewed twice by fresh sessions. **No library code has
been changed by this plan.** The first FT0 item is done: framework has **its own development environment**,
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

## Current state and open items (2026-12-06)

**Phase FT is under way** (started 2026-12-06 at the maintainer's word). **FT0 is done** and **FT1 is done**
except two numbers that come with FT3 (round-tripped serializable classes, python calls of wrapped methods).
**FT2 waits for the maintainer**: the triage table is `ft2_triage_table_2026-12-06.md`. The record of each step
is the progress log (2026-12-06 entries); in short:

* One environment per build directory (`env/Makefile`); `env/linux` on the newest packages (python 3.14),
  `env/minimums` locked at python 3.13; builds `build-debug`, `build-release` (old lock), `build-debug-minimums`,
  and the variants `build-debug-multiview`, `-asan`, `-coverage`.
* The C++ tests are found at ctest time, a suite passes only with Boost's "No errors detected", skips print their
  reason and are checked against `test/unit/expected_skips/` (default, multiview, long, really long, timing), a
  Build ID guard, a check that every `*_test.cc` is built or listed. Per case junit on every run;
  `script/compare_pytest.py` compares runs test by test.
* Baselines: Debug 644 cases pass and 34 skip with reasons (676 cases before the two new ones); python 120 passed,
  17 skipped; every built test runs in some configuration except the Lua ones and bug 4's disabled case. Timing,
  warnings (5,411 lines in Debug, 93% in three generated headers), a sanitizer run, files written: recorded.
* **Coverage (FT1): hand-written C++ 67.4% from the C++ tests alone, 70.3% with python; the python package 43.7%**
  (`ft1_coverage_2026-12-06.md`).
* **The bug list has 14 rows**: 1 to 3 and 6 fixed; open: 4 (a Fortran `stop` in a disabled case), 5 and 10 to 12
  (long and timing cases that fail the first time they run), 7 (a GSL minimizer never freed), 8, 9, 13, 14 (test
  bugs).

**Next:** the FT2 sitting with the maintainer (the triage table, plus the questions below), then FT3 to FT7.

**Open, each with its owner:**

| Item | Owner |
|---|---|
| FT2 decisions: the triage table (test, delete, accept; five questions) | Maintainer, at the FT2 sitting |
| Bugs 10 to 12: are the long cases' expected values stale, or the code wrong? | FT2 (decide how to tell), then F0 step 9 |
| Bug 14 (`error_analysis/basic` checks nothing), the four never-built test files | FT2 |
| Bugs 4, 5, 7, 8, 9, 13: open, each with its row | F0 step 9 (backport column per row) |
| `pixi-env-release`, `-asan`, `-coverage`, `-multiview` are still on the python 3.13 lock | Recreated when next used (`make recreate-env BUILD_TYPE=... VARIANT=...`) |
| The supplement's `build_conda*.txt` and `muses-env` are no longer framework's development path; the supplement still builds framework that way for MUSES (`BUILD_FRAMEWORK=yes`) | Nothing to do now; F0 step 2 says what changes there |
| A `jpl_master` push from the maintainer | Merged into `develop_2_0` as its own step when it comes (§1) |

**Reminders** (things to push or pull elsewhere, kept as geocal's §12 is; §13.7): ~~`rifle` branch commit
`83ff05fd` (the two `MAXBRDF_IDX` checks) to be pushed and pulled by James~~ done: it is in JPL's `master`
(PR #127, checked 2026-12-06). **The maintenance branch is `maintain_1.12`** (renamed 2026-12-06 from a
`maintain_1.28` that had arrived here by a push, probably from rifle, and fast-forwarded to JPL `master`'s
`a4d71eea`, PR #128, which holds every `master` change merged into `develop_2_0`); if rifle or JPL's GitHub
has a `maintain_1.28`, rename or delete it there too. The RT packages rebuilt
in the supplement once `thirdparty/` is settled (at a commit with `a4d71eea` or later: James's multi-view work of
2026-11-30 to 12-03 changed `thirdparty/vlidort-2.8` after his 2026-11-23 answer below), then `BUILD_THIRDPARTY_RT=no` in `env/Makefile` and the
`BUILD_*` flags out of the supplement's `build_conda*.txt` (F0 step 2). A rifle handoff names the branches rifle
must pull.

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
| Hardening flags in release builds (2026-11-24, Q27) | **Measure, as geocal did** (its Phase 7a.4), before deciding: F0 step 4a. It will probably reach geocal's conclusion (`_GLIBCXX_ASSERTIONS` in every build, not `-fhardened`), but that has to be checked on framework's code |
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
| Installed data (2026-11-16) | **Run-time data stays in the package** (cross sections, reference atmosphere, the template: about 10 MB), since it is small. **Test and example data (about 78 MB) is to be considered for removal from the install**, near the end of the plan (F8, §16.6). It is of the same kind as the ABSCO tables, only smaller |
| Commits | For this plan's work: commit as the work goes, several commits per phase as needed, never push. **Stop at the end of each phase for review.** Everything else in the repository stays stage-only (`AGENTS.md`) |

Phases here are named F-something so they can't be confused with the skeleton's S/R/F/T/E steps or geocal's
numbered phases. Where a step is the same as one of theirs, the step names it instead of repeating it.

---

## 1. Goals, limits, branches

**Goal.** Bring the framework to the state the skeleton reached: C++23, `std::shared_ptr`, Boost only where it
earns its place, nanobind in place of SWIG, `mdspan` at the boundaries where a buffer is passed, strict warnings,
clang-format and clang-tidy, a checked test suite, and environment and packaging files that are true. The
result is delivered as a pip-built Python package with a C++ back end and a C++ SDK inside it, and as a
self-contained wheel made from the same build (§0, §16).

**Not goals** (decided for the skeleton and geocal, and they hold here with more force):

* Replacing Blitz as the numerical array type. `ArrayAd` and `AutoDerivative` are built on it (§7.5).
* Replacing Boost.Serialization or Boost.Test.
* Replacing GSL. This differs from geocal: GSL is the core of the solvers here (412 uses in 26 files).
* Moving off CMake.
* A hand rewrite. Changes are mechanical or tool-driven wherever possible.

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
  before** clang-format (F1 step 4), the clang-tidy fixes (F1 step 5), the pointer conversion (F4) and the
  binding generation (F5 step 3), and after those steps merge `master` by re-running the step's script over
  the incoming change where one exists (the formatter, the pointer script), rather than resolving conflicts
  by hand. A merge that changes `thirdparty/` or the RT interfaces also reruns the numerical baseline (F0
  step 8) once it exists, and checks the generator reproduces the interfaces (§6.6). A merge of `master` is
  a step of its own: it is never mixed into a commit of plan work, and it doesn't start while a build or check
  is running.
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
   against the unfixed code. A fix that adds a check is tested on valid input that lacks the optional parts.
13. Work that fixes bugs is reviewed by a session that fixed none of them, before it is called done, and so is
   a backport batch (§13.8: geocal's review of about 230 fixes found two regressions in the batch chosen as
   "changes no result").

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

Read from the copy installed in `../muses-env` (`refractor/muses`, `muses_py_fm`, `omi`, `tropomi`,
`old_py_retrieve_wrapper`, `osr_ml`: 180 files, 77k lines). Counts are `grep` counts.

| Use | Found | What it means for the plan |
|---|---|---|
| Entry point | `import refractor.framework as rf` in 73 files; 119 distinct `rf.` names | The `refractor.framework` package name must stay. The extension module's name can change behind it |
| Most used types | `DoubleWithUnit` 164, `Unit` 102, `SpectralDomain` 94, `StateMapping*` about 130, `Spectrum` 60, `Pressure` 47, `StateVector` 41, `SpectralRange` 39, `ArrayAd_double_1` 39, `ForwardModel` 37, `ArrayWithUnit` 37, `AutoDerivativeDouble` 23 | FT's Python tests start with these |
| **Python subclasses of C++ classes** | About 33 subclassings over 20 bases: `ObservationSvImpBase` 4, `ForwardModel` 4, `ObserverMaxAPosterioriSqrtConstraint` 3, `RadiativeTransferImpBase` 2, `GenericStateImpBase` 2, `Altitude` 2, `AbsorberXSec` 2, `LinearInterpolateAutoDerivative` 2, and one each of `StateMapping`, `StandardForwardModel`, `StackedRadianceMixin`, `SpectrumSampling`, `SpectralWindow`, `RamanSiorisEffect`, `ObserverStateVector`, `ObserverPtrNamedSpectrum`, `NLLSMaxAPosteriori`, `Level1bSampleCoefficient`, `CacheInvalidatedObserver`, `MusesUipSimConfig` | Directors are the main contract with downstream. Each of these bases needs a trampoline and a test with a Python subclass |
| **`metaclass=abc.ABCMeta` on a subclass of a C++ class** | `class MusesObservation(rf.ObservationSvImpBase, metaclass=abc.ABCMeta)` | **Fails under nanobind.** Tried today against the skeleton's build: `TypeError: metaclass conflict`. nanobind classes have the metaclass `nb_type`. Decided: remove `ABCMeta` downstream (§0, §6.7) |
| Python mixin next to a C++ base | `class OmiLevel1RadianceFile(rf.Level1bSampleCoefficient, OmiLevel1File)`; framework's own `output/*.py` does the same | Works under nanobind in either base order (tried today) |
| Virtual properties overridden in Python | `_v_num_channels` 12, and six other `_v_` names | The `_v_<name>` pattern must survive, as it does in the skeleton (`%python_attribute_with_set_virtual`); here it is also `%python_attribute_abstract` and `_derived` |
| Pickling and deep copies of objects that hold C++ objects | `pickle.dump([self, kwargs])` of a whole retrieval, `copy.deepcopy(self)` on a Python subclass of a C++ class, `__reduce__` / `__getstate__` on observation classes | Pickling a Python subclass that holds C++ objects is the case the skeleton's second review found broken (nested write loses `weak_ptr`s). F0 step 9 and FT cover it |
| `None` for a `shared_ptr` argument | `rf.SolarReferenceSpectrum(sol_rad, None)` (twice) | The `None` audit (F5 step 5) must allow it there; the C++ default is already a null pointer |
| Observers from Python | 26 `add_observer`-family calls, 35 `notify_update` mentions | `CXX_PYTHON_RULES_NB_OVERRIDE_REF` for the overrides (a plain override gets a copy of the Observable) |
| `isinstance` against C++ classes | 10, all `StateMapping*` | These are primary bases, so they keep working. `isinstance(x, SecondaryBase)` becomes `False` |
| Shelves | One `read_shelve`; no `.db` names; no `serialize_*` calls | The sqlite deprecation costs muses nothing |
| Lua, threads, `.this` | None | — |
| Its own compiled code against framework | None found: the only extension module under `refractor/` is framework's `_swig_wrap.so` | Cross-module binding (a second extension module using framework's types) is not needed: the older instrument repositories need not build against `develop_2_0` (§0) |

---

## 4. Phase overview

| Phase | What | Python bindings | API |
|---|---|---|---|
| **FT** | Test expansion: measure, then test what the later phases will change | SWIG | unchanged |
| **F0** | Baseline and safety net: environment, C++23, tooling, golden archives, known bugs | SWIG | bug fixes only |
| **F1** | Cleanup: dead files out, warnings, clang-format, clang-tidy, `Exception`/`Printable`, serialization macros, CMake targets, packaging | SWIG | small |
| *Review 1* | Fresh review of `lib/` and the rules library, fix plan | | |
| **F2** | Boost → `std` where it isn't in the API | SWIG | unchanged |
| **F3** | Types that cross serialization and SWIG: `optional`, `array` | SWIG | small |
| **F4** | `std::shared_ptr` | **broken** | break |
| **F5** | nanobind, renames, SWIG removed; then return values in place of output arguments (step 12) | nanobind | break |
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
`support/utils` programs).

**Inventories for later phases (added 2026-12-06, §13.9)**, each a small script kept in `script/` so the count
can be repeated, its result recorded in the progress log:

* **Output arguments**: non-const reference and pointer parameters of public functions in the installed
  headers, buffers and streams told apart from results. Measured roughly on 2026-12-06: 29 SWIG `OUTPUT`
  typemap lines in 12 `.i` files, about a dozen bound functions (`CostFunction::cost_gradient`,
  `NLLSProblem` and `CostFuncDiff` pairs, `MaxAPosterioriSqrtConstraint::get_state` with seven,
  `Absco*::wn_extent`/`wn_index`, `L2FpConfiguration::output`, `IlsFunction::calc_function`), and more in
  C++ that SWIG never bound. Far fewer than geocal's 88; the inventory sizes F5 step 12.
* **Wrapper and decorator classes**: every class that holds an object of the interface it implements and
  forwards to it (caches, scaled or composite state mappings, `*WithCache`, `*Fixed*` wrappers), with the
  base's virtuals against the wrapper's overrides. geocal found a missing forward in nearly every wrapper it
  checked (FB item 8).
* **Base defaults that throw "not implemented"** where a pure virtual belongs, **result codes returned as
  `int`** and compared with bare integers in Python, and **code spaces shared by several enums** (FB item 8).
* **SWIG-shaped API**: virtuals split in two for directors, `_v_name` properties (FT6 already lists the
  overridden ones), functions renamed or hidden only because SWIG couldn't bind them (F5 step 12).

**FT3. Generic, table-driven tests.** These give the most cover per line written and are aimed at exactly what
F3 to F5 change.

* (a) **One instance of every serializable class** in a table (geocal's `serialize_all_instances`): write, read
  back, compare, and print. The same table feeds the golden archives in F0 step 6. Entries can be built from the
  existing serialized configuration fixtures, which already hold a full object graph.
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
* (f) **Observers**: registration in a constructor, in `load()`, from Python; notification; removal on
  destruction; the serialized observer lists.
* (g) **Arrays across the boundary**: each element type and rank the `.i` files use, row-major, column-major,
  strided, read-only, wrong dtype, wrong rank; arrays returned by reference and by value; lifetime (the three
  cases in the skeleton's `numpy_sample_test.py`); `blitz::Array<AutoDerivative<double>, N>` both ways.
* (h) **The vector templates**: each `vector_*` type built from a list, indexed, mutated, passed and returned.

**FT4. Targeted C++ tests**, ordered by what later phases touch: `Exception` and `Printable`; `Observer` and
`StateVector`; serialization support (`weak_ptr`, Blitz arrays of every order, `boost::rational`, `optional`,
`boost::array`); `HdfFile` and the output classes; `fp_gsl_matrix` and the solver wrappers; the RT drivers'
argument passing; then the largest uncovered files from FT1.

**FT5. Targeted Python tests**: the factory and creators (`factory/creator/*.py`, most of the package and what
refractor-muses builds on), the executor, `swig_shelve.py`, the output classes.

**FT6. A downstream contract suite**, `python/test/downstream_contract_test.py`: the patterns in §3.3, written
against framework alone. Each of the 119 names exists; each of the 20 subclassed bases with a subclass shaped
like the muses one (including a Python mixin as a second base; the `ABCMeta` case is recorded as passing under
SWIG and becomes an expected, documented failure in F5); `_v_` overrides; deep copy and pickle of a Python subclass holding C++
objects; `None` where muses passes it; keyword arguments if muses uses any (to be checked). This is how a break
for refractor-muses is seen without running refractor-muses.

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

### Phase F0: baseline and safety net

1. **Maintenance branch and housekeeping that waits for nothing.**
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
     uses (`python/test/swig_shelve_test.py` is the only one found so far).
2. **Environment.** (The package additions and the VLIDORT fix are done before FT, see FT0.) framework's own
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
3. **C++23.** `CMAKE_CXX_STANDARD 23`, `CMAKE_CXX_EXTENSIONS OFF`.
   * **First, before the switch:** record step 8's numerical baseline (radiances and Jacobians of each
     configuration fixture) in the Release and `ReleaseFast` builds, so there is a "before" to compare.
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
     files convert directly (`output_hdf.cc`, `log_timing.cc`, `fstream_compress.cc`): their patterns use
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
4. **CMake baseline.** Raise `cmake_minimum_required` (the skeleton uses 3.27), export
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
4a. **Hardening flags, measured** (§0, 2026-11-24; geocal's Phase 7a.4, log 2026-11-20, and its §10 open item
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
5. **Checking tools**, adapted from the skeleton and geocal:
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
     run takes 24 minutes against 20 seconds). clang 22 needs `-Wno-c2y-extensions` for the Boost.Test files.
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
6. **Golden archives, as a change detector.** Nothing has to stay loadable (§0), so this is not a compatibility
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
7. **No build without serialization** (§0). Delete framework's `FP_HAVE_BOOST_SERIALIZATION` guards (253
   lines in `lib/` name the macro) by script, keeping the guarded code; one commit, golden archives unchanged.
   The shared rules files keep their own guard, since the skeleton and geocal still support the build without
   serialization; framework always defines it.
8. **Record the SWIG-era Python results** (API snapshot, FT3(d) to (h), FT6): the F5 acceptance target. Two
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
9. **Fix the known bugs**, one commit each, each with a test that failed first. **Done after step 10**: several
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
9a. **Triage what is left** (added 2026-11-12 from geocal's "Before Phase 2" step). When step 9 ends, a table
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
    is before F2 starts replacing libraries, and the last sensible time is before F4 changes every
    signature; each is a re-write in C++14 with its test.
    geocal's experience since (2026-11-13 to 15): its 81 rows were worked off in one day once each had an
    outcome; 105 fixes were backported by hand in a day, 10 and 3 more in two later batches. Each port was
    checked by running its new test against the unfixed installed library first (it must fail), and built
    with the old compiler as well, which found one more bug. The ports found two bugs in the old release
    nobody had reported. Functions added in a port are `static`, not in an anonymous namespace (the old
    doxygen settings put those into SWIG docstrings SWIG couldn't parse). A fix on `develop_2_0` gets its
    line in the bug list's backport column in the same commit.
10. **Copy the rules from the skeleton's last SWIG state** (commit `277b657`, as geocal's step 4a), after step 3
    (it needs C++20) and **before step 9**. framework's `swig_rules/` is older than geocal's. Diff file by file; framework-only content
    (the CMake files, `SWIG_TYPE_TABLE=refractor`, `fp_common.i`'s macros) must survive. Regenerating wrappers is
    automatic here (they aren't committed). Step 9 then ports by hand the later fixes that were made to files
    already converted to `std::shared_ptr` and nanobind.

### Phase F1: cleanup and hygiene

**From the 2026-11-24 sync:** the §13.6 rows marked F1 apply to this phase.

1. **Lua stays, compile only** (§0, §15.6). What F1 does for it: make `vlidort_rt.cc` compile with Lua on (the
   one file that doesn't), by fixing its registration if that is quick and by commenting the constructor out of
   the registration with a dated note if not; keep the `REGISTER_LUA` blocks through clang-format (check the
   macro blocks format sensibly, or fence them with `// clang-format off`). `LuaCallback`, `LuaState` and
   `LuabindObject` leave the Python bindings in F5. The vendored Lua and luabind tarballs are
   left in place (§0: `thirdparty/` stays).
2. **Delete dead files.** Decided (§0): `environment.yml`, `Dockerfile`, `configure.sh`, `python.sh`,
   `requirements.txt`, `.travis.yml`, `conda_recipe/` (its luabind recipe has moved to the supplement, done
   2026-11-22, F0 step 2; its `lidort`, `twostream` and `first_order` recipes are worth a look when writing the VLIDORT one), and
   the mentions of them in `AGENTS.md` and the README. `thirdparty/` stays whole. Still
   to decide (Q5): `atmosphere_legacy`, `old_constant.h` if unused.
2a. **The RT interface generator comes into the repository** (§0, §6.6; before step 3, which is the first
   scripted change to its output). In this order, each its own commit:
   * **Subtree merge** of the generator into `script/rt_interface_generation/`, history kept (§0):
     `git subtree add --prefix=script/rt_interface_generation ../rt_interface_generation master`, without
     `--squash`. **The source is the clone on this machine** (maintainer, 2026-11-19): it was checked that
     day and is complete (not shallow, 48 commits back to the first import of 2018-02-21, `git fsck`
     clean, nothing uncommitted, `master` and `rifle` both at `5223b2d`), and `5223b2d` is what the trials
     of §6.6 used. The JPL GitHub repository is not needed, and holds nothing
     newer: the maintainer confirmed on 2026-11-19 that its head is the same commit
     (`5223b2debadc866496cb70e8f986f6a387e0454a`). Then drop the first order 1.4 script: framework
     uses the 1.5 sources.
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
     the regenerated VLIDORT files change: record it.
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
3. **Warnings.** Project-owned flags on the library target, not conda's: first what the debug build has today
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
4. **clang-format**, as its own commits: the shared `.clang-format` copied from `../cxx-python-skeleton` with its options unchanged (§0), a `.clang-format-ignore` (`thirdparty/**`, `bindings/**`, `lib/Support/boost/**` until step 6 deletes it, upstream copies in the rules library), `format` and
   `format-check` targets that take their file list from `lib/`, `bindings/python/` hand-written sources and `test/` only, so `thirdparty/` is left out twice: by the list and by the ignore file. The generated RT interface files are formatted like the rest; the generator runs clang-format on what it writes as its last step, so regenerated files are already formatted (step 2a). Check with `git diff --stat -- thirdparty` that the format commit touches nothing there. 411 files have tabs today, so this touches nearly everything: do it when no other
   branch is open.
5. **Mechanical idiom fixes with clang-tidy**, one directory per commit, measured scope from the evaluation.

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
6. **`Exception` and `Printable`**, copied from the skeleton's `skeleton_exception.{h,cc}` and `printable.h`:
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
7. **Configuration header.** `fp_config.h` and `refractor_config.h` become one small installed header with only
   project macros, carrying `CXX_PYTHON_RULES_NAMESPACE` (today `-DSWIG_MAPPER_NAMESPACE=FullPhysics` on two
   targets only, so an installed header used without it is wrong) and the serialization macro. Two things
   geocal met: `swig_rules/create_python_init.py` writes `#include "<module>_config.h"` into the generated
   `swig_wrap.cc` for its `HAVE_*` tests (framework's copy does the same, line 32), so when the `HAVE_*`
   macros move to a private build header that include must follow, or the conditional modules silently drop
   out of the Python package while the C++ tests still pass; and release builds define
   `BOOST_DISABLE_ASSERTS` empty on the command line.
8. **Serialization macro layer** (skeleton E2, E3; needs F0 step 6): `FP_SERIALIZABLE()`, `_SPLIT()`,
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
9. **CMake to targets.** `target_include_directories`, `target_compile_definitions`, `target_link_libraries`
   with imported targets instead of directory-scope settings and `PARENT_SCOPE` lists; `FILE_SET HEADERS` for the
   install; drop `FindNumPy.cmake` and `FindEigen.cmake`; keep the installed CMake package for downstream but
   export real targets (`refractor::refractor`). Put the nine NLLS test problems in the test target if nothing
   in Python needs them. This prepares F5, where `nanobind_add_module` wants a clean library target.
9a. **The C++ SDK as an install component** (§0, §16.3). The headers, the library's development files and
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
10. **Class design idioms** through step 5's checks: `explicit`, default member initializers, rule of zero,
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
11. **"Thread safety:" lines** in class comments, only for the classes that hold statics
    (`AccumulatedTimer` users, `ConnorSolver::rcond`, `Logger`, `rayleigh_greek_moment`'s cache), and one
    statement in the README that framework is one retrieval per process because the RT codes as built, and
    framework's own caches, are not reentrant (F8). Threading is deferred (§0), so no sweep over every class.
12. **Packaging metadata.** (The build backend changes in F5 step 6, §16.4: here the file is metadata, written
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
    The three `bin/*.py` scripts become `[project.scripts]` entry points (those that survive Q5).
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
13. **Data found from the package, not from the environment** (§16.2). `input/` is installed inside the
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

### Review pass 1

After F1, before the API break, while fixes are cheap: a session that didn't do the work reads `lib/` and the
rules library, runs clang-tidy with a wide check set as a probe (report only), confirms each finding with a small
program, and writes a fix plan with intended behavior changes and decisions. The fix plan is itself reviewed.

**What found bugs in geocal's pass** (2026-11-14, `code_review_pass1_2026-11-14.md` there): the analyzer and
the wide clang-tidy run found none. Probes at the boundaries did, each run in its own process:

* **a non-C locale** (`de_DE`, built with `localedef` into a scratch directory and used through `LOCPATH`):
  numbers written and read through locale-dependent functions were silently wrong. Here the candidates
  are the 42 `boost::lexical_cast` uses (no `strtod`, `atof`, `sscanf` or `std::stod` in `lib/`, checked
  2026-11-16), the stream reads in `AsciiTableFile` and the other text readers, and the Lua and Python
  configuration values;
* **negative and zero sizes** (a Blitz array with a negative extent is a segmentation fault; an empty one
  has a null data pointer and `resize` adds an offset to it, which UBSan reports);
* **copies of half-built objects** (null pointer members);
* **archive reads of missing and damaged files**; archive writes that leave a partial file (geocal now
  writes to a temporary file and renames; in the skeleton as `cc41fb7`);
* **file names with spaces.**

The header files get their own clang-tidy run (geocal's first run had skipped them).

### Phase F2: Boost to `std`, not in the API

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
  goes before step 1 (F0 step 9a).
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
1. **Copy** the skeleton's current `cxx_python_rules/` (diffed, not blind: geocal found the copy would have
   undone fixes made in its own copy of the rules, so fixes made here since F0 step 10 go into the
   skeleton first), its `cmake` pieces, and the Python
   support files; delete `swig_rules/include` and the SWIG helpers. Add `nanobind` to the
   supplement's environment and to the recipe. No `mdspan` package (§7); if the Kokkos one is ever needed, the
   skeleton pins the snapshot `0.6.1.dev20260223`, not `0.6.0`. Pin nanobind: the forked caster has a `static_assert` on its version.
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
4. **Trampolines** for the director classes (50: `LuaCallback` is not bound, §0), with `CXX_PYTHON_RULES_NB_OVERRIDE_REF`
   for overrides that take a reference to a bound class (the observer callbacks whose `T` is a class; for the two
   whose `T` is a `shared_ptr` or a vector of them the macro as written is wrong for the `shared_ptr`: the skeleton's `observer_nb.h` now passes it with `NB_OVERRIDE_NAME`, and an opaque vector by reference, P6 item 1, §6.4), the non-virtual dispatch
   lambda for each bound virtual, no `nb::new_` for director classes, and
   `CXX_PYTHON_RULES_NB_DIRECTOR_SERIALIZATION` for the 48 that had `%fp_director_serialization`.
5. **The `None` audit.** The converter adds no `.none()`. Add it by hand where C++ accepts null: the
   `shared_ptr` parameters that default to `NULL` or an empty pointer in the headers (`absorber_vmr_level.h`,
   `solar_reference_spectrum.h`, `hres_wrapper.h`, `l_rad_rt.h`, and more to be listed), and where framework's
   Python or refractor-muses passes `None`. Everywhere else `None` becomes a `TypeError`, and the C++ function
   checks its pointer and throws.
6. **Module and names.** One extension module, `refractor.framework_cxx._bindings`, built with
   `nanobind_add_module`; the binding files compiled **without** `-fvisibility=hidden` (director serialization
   needs it; nanobind's own source keeps it); one `init_<name>` per header, called base classes first, declared
   in one header. `refractor.framework` still re-exports everything, and `from refractor.framework import *`
   is tested. Rename `swig_shelve.py` → `cxx_shelve.py` and the macros (`SWIG_MAPPER_NAMESPACE` →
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
8. **Serialization on the Python side**: `__reduce__` with the Boost binary blob (kept as `bytes`), the renamed
   in-memory functions (`serialize_write_binary_string`, `serialize_read_binary_generic_string`), the per-thread
   archive base directory instead of `chdir`, with a temporary `DirChange` in the read functions until every
   class that opens a file named in an archive uses `resolve_archive_path` (list them first: ABSCO and HDF
   readers that reopen files in `load()`).
8a. **Release notes for refractor-muses** (§9): every break seen in the FT6 contract suite and in §6.9, each
   with the change that fixes it, starting with `ABCMeta`.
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
12. **Return values in place of output arguments** (added 2026-12-06, §13.9; geocal's
    `return_value_api_plan.md` is the design, `code_quality_followup_lessons_for_framework.md` §2 the
    traps). After acceptance, so the per test comparison with SWIG is made first: in steps 3 and 4 a
    function with SWIG `OUTPUT` arguments gets a binding lambda that returns the tuple SWIG returned, so
    Python sees no change in F5; this step then changes the C++ to return the values and the lambdas go,
    with Python still unchanged (or changed only as listed in §6.9). It comes before review pass 2 and well
    before FB's full steps, as geocal's lesson asks (geocal did it after its bug phase and redid tests).
    Scope from FT2's inventory (Q32). geocal's conventions: two or more plain values are a `std::tuple` or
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

### Review pass 2

The binding files, the rules library, the Python package and the build, as the skeleton's second review.

### Phase F6: `mdspan` at the boundaries

See §7 for the design. Decided (§0): Tier B (the C and Fortran boundary) first, then Tier C (the narrow data
interfaces of §7.4, each one a planned step with its tests). Tier A comes with F5. Not the numerical API.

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
the `exec("from .%s import *")` loop in `__init__.py`, the sqlite shelve removed once nothing uses it. How the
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

**Remove framework's GMAO reader** (added 2026-11-23, asked by James McDuffie: fold it into refractor-muses's
one?). Framework has `input/gmao.py` (`GMAOFinder`, `GMAOReader`, `GMAOSupplier`, 235 lines, from 2021,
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
`repair_wheel.py` with its licence part. Run the wheel's container test after every phase that adds tests,
not only when the wheel changes: geocal's found eleven tests that needed an optional module and didn't skip.

### Review pass 3

The boundaries: I/O errors, the environments actually built (the lock, the canary, the Lua compile check), copied files against their
sources, star imports, the conda package built by the supplement's recipe and tested in a fresh environment,
the pip install in a fresh environment, the SDK consumer test and the wheel in a bare container (§16).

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
* **What geocal's probes found that framework is likely to have too:** an object holding a C++ reference to
  another after python drops the owner (fix: hold `owner = x.weak_from_this().lock()`, not `nb::keep_alive`);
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
   `InstrumentCorrection`, `Ils`, `RadiativeTransfer`, `SolarModel`): clone equals the original; the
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
   package.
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
(output arguments, here moved earlier to F5 step 12). Confirmed or reshaped by the maintainer at Q33.

1. **The review.** After FB2 and its review, a session that wrote none of the code reads the whole tree from
   scratch (not a diff, not a phase's own review) against plain questions: what would a new maintainer trip
   over; what exists only because of SWIG, Lua's old needs or the old build; what the notes, `AGENTS.md`,
   `CLAUDE.md` and `RELEASE_NOTES_2.0.md` state that is no longer true. Readers on the stronger model, one area
   each, findings in groups (bugs, C++, bindings, Python, build, docs, tests) with file and line. geocal's
   groups and decision table (`archive/CODE_QUALITY_ANALYSIS_2.0_2026-12-03.md` §12) are the form.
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
* Deducing `this` for `Printable<T>`, after the skeleton does it.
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
* GMAO (F7): its OMI configuration's creators onto its own `GmaoReader`, and whether
  `self.qv = gmao_d["QV"][:, :lat_ind, :lon_ind]` in `gmao_reader.py` is the slice it looks like (ask James
  McDuffie if not fixed by then).
* Repeat the searches that were made on installed packages only (GMAO imports, F7; the `input/` data,
  §16.6) on its source, if they were not repeated earlier.
* Then decide what of this plan's approach (tests first, lint, typing) is worth carrying over to it: a plan
  of its own, not part of this one.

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
| `swig_exception.i` | `register_exceptions`: `Exception` → `RuntimeError`, `TypeError` → `TypeError`, a Python exception raised in an override comes back unchanged |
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

### 6.4 Directors (50)

Mechanical, but framework has four shapes the skeleton's samples may not cover (check, and add samples there
first):

* **Template instances as directors**: `Observer<StateVector>`, `Observer<IterativeSolver>`,
  `Observer<MaxAPosterioriSqrtConstraint>`, `Observer<NamedSpectrum>`,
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
are the C++ parameter names; `TypeError` for wrong-type errors and new `cpp_exception` / `cpp_source`
attributes; `Array_*` classes from `boost::array` gone (numpy arrays instead); a non-const `blitz::Array&`
argument rejects read-only and converted arrays; SWIG-era pickles can't be loaded (`.xml` and `.bin` shelves
are expected to still load, with no promise; `.json` shelves get no shim); `weak_ptr` to a Python-only director object expires at once;
`swig_shelve` → `cxx_shelve`; `LuaCallback`, `LuaState` and `LuabindObject` are no longer in the Python module.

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
files, raw `double*`/`int*` in `l_rad_driver.cc` (37), `radiant_driver.cc` (23), the three `absco_*.cc` (which
`const_cast` into Blitz storage), `pca_eigensolver.cc`, `rayleigh_young.cc`, `ground_brdf.cc`, and the GSL
wrappers in `fp_gsl_matrix.cc`. Nothing checks that the array is contiguous, in the order the callee expects, or
of the size the callee assumes; a slice or a row-major array passed by mistake gives wrong numbers, not an error.

Proposal: two small helpers, new code next to `blitz_mdspan.h` (which only makes `layout_stride` views today);
whether they live in framework or in the shared rules library is decided in the skeleton's P9:

* `fortran_view(A)` returns a `layout_left` `mdspan` over a Blitz array and throws if the array isn't contiguous
  and column-major; `fortran_copy(A)` makes a column-major temporary when a copy is acceptable.
* the `extern "C"` wrappers take `mdspan`s (extents visible in the signature) and pass `data_handle()` on.

The hand-written drivers (`l_rad_driver`, `radiant_driver`, `first_order_driver`, `twostream_driver`,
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
tests; otherwise start with `AsciiTableFile`.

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
| F1 | The recipe and `build_conda*.txt`: `-DREFRACTOR_INSTALL_SDK=ON` if the default is ever not enough; the `sed` on `RefractorTargets.cmake` removed once F1 step 9a's package needs none (check by building the package and running the consumer test against it) |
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
| `metaclass conflict` at import | `muses/muses_observation.py:135`, `class MusesObservation(rf.ObservationSvImpBase, metaclass=abc.ABCMeta)` | Drop the metaclass (§6.7) |
| Pickles written by the SWIG build don't load | `refractor_retrieve_class.py` (`pickle.dump([self, kwargs])`), observation caches in `muses_reflectance_observation.py` | Rewrite the pickles with the new build; `.xml`/`.bin` archives are unaffected |
| `None` for a `shared_ptr` argument is a `TypeError` unless C++ accepts null | `rf.SolarReferenceSpectrum(sol_rad, None)` (two places) is allowed; others to be found by the contract suite | Pass a real object, or framework adds `.none()` where null is meaningful |
| `isinstance(x, SecondaryBase)` is `False` | None found (the ten checks are on `StateMapping*`, primary bases) | Test against the primary base or use `hasattr` |
| Keyword arguments use the C++ parameter names | To be checked | Rename the keywords |
| `refractor.framework_swig` and its per-file modules are gone | None found (all imports are `refractor.framework`) | Import from `refractor.framework` |
| `swig_shelve` module renamed `cxx_shelve` | `read_shelve` is imported from `refractor.framework` (one place), which keeps working | — |
| `setup_fp_env.sh` and the conda activate script are gone; data is found from the package (§16.2) | Whatever sources `setup_fp_env.sh` or reads `REFRACTOR_INPUT_PATH`, `REFRACTOR_TEMPLATE_PATH`, `REFRACTOR_INSTALL_PATH` (none found in the installed refractor-muses packages, grep of 2026-11-16; its run scripts not checked) | Drop the sourcing; ask `refractor.framework` for the data directory. `REFRACTOR_INPUT_PATH` still works as an override |
| `refractor.framework`'s GMAO reader and its creators (`PressureGMAO`, `TemperatureProfileGMAO`) are gone (F7) | `omi/config/retrieval_base_config.py:141-149`, when `GMAO_PATH` is set | Creators built on refractor-muses's `GmaoReader` |
| A Python subclass's own `__getstate__`/`__setstate__` are used when it is inside a C++ archive (the SWIG build wrote and restored `__dict__` and ignored them; fixed in the rules library from the skeleton's P8, 2026-11-23). Outside an archive nothing changes | The observation classes that define `__getstate__` (to be listed by the contract suite) | Normally none: the state written is now the one the class chose. A `weak_ptr` held in a Python subclass's `__dict__` to an object of the outer archive still comes back null (pinned by a strict `xfail` in the skeleton) |
| Overrides of observer callbacks now get the real object, not a copy | 35 `notify_update` mentions | Normally none; code that relied on a private copy must copy explicitly |
| Not a framework change, but arrives with the same environments: **python 3.14 starts `multiprocessing` with `forkserver`, not `fork`** (framework's default environment moved to 3.14 on 2026-12-06), so a `Process` argument must pickle | `muses/refractor_retrieve.py:213` passes `args` and the `RefractorRetrieve` object to a `Process` (several soundings); framework's own python uses no `multiprocessing` (checked 2026-12-06) | `multiprocessing.get_context("fork").Process` where it relies on fork, or make the arguments picklable; geocal hit the same (its §11.1) |

The FT6 contract suite is the early warning: each entry above is a test there, marked with the expected result
under SWIG and under nanobind.

## 10. Risks

| Risk | Handling |
|---|---|
| The broken-bindings window is long (302 `.i` files) | The rehearsal (F5 step 0); nothing else lands in the window; `master` serves downstream throughout |
| The converter doesn't cover framework's macros | Extend it before F4, found by the rehearsal; in the skeleton where a small sample settles it, here otherwise (§11) |
| An archive changes without anyone noticing | Golden files compared byte for byte, the rewrite test, XML copies of the binary fixtures, all in place before F1 step 8. A change is allowed (§0) but must be seen, understood and recorded |
| The binary fixtures can't be regenerated while the bindings are broken | No change to serialized class layouts in F4 and F5; regenerate and compare as F5 step 9 |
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
| **P5** | The converter. **It aborts on framework's files today** (10 of 302 raise, then an unknown base class stops the rest) and silently mis-converts `_derived` attributes and `%rename`. First make it survive and report per file, then tests (against its own frozen output), then framework's macros, with a specific rule for `%sub_state_virtual_func` (used in 13 files beyond its own); the RT interface `.i` files must convert with no hand work | F5 step 0 (step 1 as early as possible) | item 1 |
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

**Still open.** Each needs an answer from the maintainer, or a measurement the plan names. None blocks FT.

* **Q24 (for the end of F7).** With both forms built and tested: keep the conda package and the wheel, or
  one of them? If the wheel alone, refractor-muses' conda package can no longer depend on framework (a conda
  package cannot depend on a wheel), and the SDK exists only in a source build.

* **Q25 (for F1 step 2a; the first half is answered, above).** What becomes of the `rt_interface_generation`
  repository (the clone here and the one on JPL's GitHub) once framework holds the generator: suggested, a
  last commit pointing to framework.

* **Q32 (for FT2 and F5 step 12; new 2026-12-06, §13.9).** The scope of the change to return values: (a)
  only the functions SWIG bound with `OUTPUT` (about a dozen), (b) every public function in the installed
  headers whose non-const arguments are results, not buffers, or (c) none. Suggested: (b), sized by FT2's
  inventory, since the C++ SDK is part of the 2.0 API break anyway and geocal found the C++-only ones as
  awkward as the bound ones.

* **Q33 (new 2026-12-06, §13.9).** Phase FR as written (a from-scratch review of the finished tree after FB2,
  a decision per item, then fixes)? It is taken from the maintainer's statement in geocal's lessons note;
  this asks only to confirm it for framework, and whether FR's readers also read the refractor-muses usage
  (§3.3) for API that only exists because of SWIG.

*What can be deleted*

* **Q5.** `atmosphere_legacy`, `old_constant.h`, the NLLS test problems in the library, `lib/Example`, programs
  in `bin/` and `support/utils`, the OSS forward model director code if OSS now lives in muses. (FT2 brings the
  list with coverage numbers.)

*Bindings*

* How should `blitz::Array<AutoDerivative<double>, N>` and `blitz::Array<std::string, N>` cross into Python
  (§6.5)? To be answered by recording today's behavior in FT3(g).
* Which of the 52 multi-base classes need a different bound base than the first non-virtual one (§6.3)? The
  rehearsal's table brings the proposal.

*Design*

* `AutoDerivative<T>` has a virtual base through `Printable`. Is its cost worth measuring during this work, or
  is that a separate performance question?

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
| FB, FB2 | `bug_finding_plan.md` §4 and §8, `bug_hunt_final_review.md`, `bug_hunt_fix_plan_2.md` §3, §9, §14 and §18, `bug_hunt_p16_decisions.md`, `bug_hunt_fix2_review.md` | Which steps found what and at what cost; what no step looked at; the decisions asked of the maintainer; what the review of the fixes found |
| Every environment update | `third_party_testing_plan.md` §4 and §7 (here: `env_update_third_party_checks.md`) | The procedure: old environment kept, release notes read, both compared |
| Always | The skeleton's "Notes for geocal (and framework)" table | New rows |
| Always | geocal's plan §11.1 ("What geocal learned, for framework"), which geocal keeps current for this purpose (its standing rule of 2026-11-24) | New and extended rows; they include lessons that were only in its sessions' memory |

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
| — | Checked, not applicable: the geocal 2.0 porting guide (lessons §8: framework doesn't use geocal); MSPI, ISIS, MSP, ECOSTRESS items; GDAL's minimum version | — |

**Ready to start?** Assessed 2026-12-06 for the maintainer.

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
| `template/optical_properties_template.nc` | small | `bin/write_optical_properties.py` | |
| `l2_aerosol_combined.h5` (git LFS) | 65 MB | None found; `paths.py` names it and nothing reads the name | `l_rad_driver_test.cc`, the example base configurations (Python and Lua), `lib/fmodel_create.py` |
| `l2_solar_model.h5` (git LFS) | 8 MB | None found | Five C++ tests, `oss_forward_model_test.py`, the example configurations |
| `solar_merged.108`, `solspec.composite.atl1_1.txt`, `solar_continuum_params.h5` | 5 MB | None: inputs of `support/utils/create_solar_tables.py`, which makes the solar model | |

Decided (§0): the first three rows stay in the package. The last three are to be considered for removal from
the install near the end of the plan (F8): they would stay in the source tree for the tests, or move to
the test data, and a user who wants them passes a path, as for ABSCO.

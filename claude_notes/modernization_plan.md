# ReFRACtor framework: modernization plan (first pass)

**Date:** 2026-11-10. **Branch:** `develop_9_0` (at `0521a2dd`, the same commit as `master`; nothing has started).
**Status:** first pass, with the maintainer's answers of 2026-11-10 applied (§0). **No code has been changed.**
geocal finishes first; this plan is updated from what geocal finds (§13 says what to re-read). §12 lists the
questions still open. Work starts with Phase FT when the maintainer says so.

Companion documents:

* `claude_notes/code_quality_evaluation_2026-11-10.md`: the evaluation this plan follows from (measurements, defects).
* skeleton (`../cxx-python-skeleton`): `claude_notes/implementation_plan.md` (plan of record there, §0 "Notes for
  geocal (and framework)", §2.1 nanobind probes, §2.3 framework survey, §13 decisions), the four reviews and three
  fix plans, `serialization_blitz_plan.md`, `local_ci.md`, `cxx_python_rules/README.md`,
  `cxx_python_rules/nanobind/README.md`, `cxx_python_rules/lib/DirectorNotes.md`.
* geocal (`../geocal-repo`): `claude_documents/cpp_modernization_and_library_plan.md` ("the geocal plan"),
  `test_expansion_plan.md` (Phase T), `test_expansion_notes.md`.

## 0. Decisions from the maintainer (2026-11-10)

| Topic | Decision |
|---|---|
| The skeleton's and geocal's decisions (§2) | Accepted for framework. Any of them can be revisited if framework needs it |
| Relation to the other two | **framework is a peer**, not controlled by the skeleton or geocal. Much of what is in the skeleton came from geocal's needs, and framework's needs count the same way. The skeleton is small, so prototype there where that answers a question cheaply; it is not a gate |
| Lua | **Keep it if the cost stays reasonable.** OCO, which framework was forked from, still uses Lua and the two may be connected again. It is a nice-to-have: if it becomes too expensive, let it go. Cost measured in §15 |
| Generated RT interface files | **Treat as source.** The generator was in this repository until commit `ae76592f` (2026-01-27), which removed `support/code_generation/` as "outdated", saying it lives in a separate `rt_interface_generation` repository. That repository is at `../rt_interface_generation` (looked at 2026-11-10): last commit 2023-02-09. It was run on 2026-11-10: the LIDORT, VLIDORT and Spurr scripts work and reproduce framework's files except for known hand edits; the 2stream and first order scripts are broken (§6.6) |
| Old instrument repositories | Need not build against `develop_9_0`. Breaking the API there is fine |
| `ABCMeta` on subclasses of C++ classes | Remove the `ABCMeta` use. No workaround in the bindings |
| refractor-muses | Out of scope, used only as a reference for how the API is used. Breaking it is acceptable; **every break and its fix is recorded in the release notes** (§9) |
| Maintenance branch | Yes: cheap, though less needed than geocal's (F0 step 1) |
| Backports to `maintain_8.0` (fourth round, 2026-11-10) | **Left open on purpose.** After FT and the F0 bug fixes, give the maintainer the list of bugs found; the backports are chosen then |
| Test goals (fourth round) | Start from geocal's targets. Judge how reasonable they are for framework once into FT, and propose changes with numbers |
| CI (fourth round) | **Out of scope.** JPL has a CI that works through refractor-build-supplement and will be used. During development the tests are run by hand. The `ci_local.sh` in this plan is only a script for that hand run; no workflow is added |
| Extra environments (fourth round) | Under `env/` in this repository, as geocal does |
| Threading (fourth round) | **Not a goal.** The RT codes are not thread-safe (checked, §5 F8), so there is little use for threads in framework. Do what is cheap in passing; nothing more |
| Versions and branch names (third round, 2026-11-10) | CMake's number is the real one: the current code is **8.0.0**. The maintenance branch is **`maintain_8.0`**. The development branch is **`develop_9_0`** (renamed locally from `develop_2_0` on 2026-11-10; it was never pushed) and its CMake version becomes **9.0.0**. The `setup.py` files (which say 1.0.0) are replaced by `pyproject.toml`, with the version agreeing with CMake. **Left alone on purpose:** the conda recipe's date version (`20260902` style) and the old tag `v1.09` (2020); neither matches 8.0.0, both are historical, no new tag is added |
| macOS (third round) | **Best effort.** Wanted someday, not required, not regularly tested. Do what is cheap to keep it possible; it does not drive any decision (the gcc 16 floor and `std::mdspan` stand) |
| Compiler floor (second round, 2026-11-10) | **gcc 16.** No older-gcc build. `std::mdspan` and range formatting can be used |
| Lua scope (second round) | **Keep it compiling, nothing more.** The aim is only that the code could be picked up again one day. Not in the conda package, not reachable from Python, registrations may lag their classes, no updating beyond what compiling needs. A special environment for the compile check is fine |
| Archives (second round) | **Nothing has to stay loadable.** framework's archives are intermediate files; unlike geocal there is no saved corpus. Try not to change the format, but a change is allowed |
| Commits | For this plan's work: commit as the work goes, several commits per phase as needed, never push. **Stop at the end of each phase for review.** Everything else in the repository stays stage-only (`AGENTS.md`) |

Phases here are named F-something so they can't be confused with the skeleton's S/R/F/T/E steps or geocal's
numbered phases. Where a step is the same as one of theirs, the step names it instead of repeating it.

---

## 1. Goals, limits, branches

**Goal.** Bring the framework to the state the skeleton reached: C++23, `std::shared_ptr`, Boost only where it
earns its place, nanobind in place of SWIG, `mdspan` at the boundaries where a buffer is passed, strict warnings,
clang-format and clang-tidy, a checked test suite, and environment and packaging files that are true.

**Not goals** (decided for the skeleton and geocal, and they hold here with more force):

* Replacing Blitz as the numerical array type. `ArrayAd` and `AutoDerivative` are built on it (§7.4).
* Replacing Boost.Serialization or Boost.Test.
* Replacing GSL. This differs from geocal: GSL is the core of the solvers here (412 uses in 26 files).
* Moving off CMake.
* A hand rewrite. Changes are mechanical or tool-driven wherever possible.

**Branches.**

* `develop_9_0` takes all of this work and may break the C++ and Python API.
* `master` keeps serving the MUSES stack. The supplement's conda recipe
  (`../refractor-build-supplement/muses-package/refractor-framework/recipe.yaml`) pins a framework commit, and
  `BUILD_FRAMEWORK=no` builds use that package, so nothing downstream sees `develop_9_0` until the recipe or
  `Makefile.local` points at it. A maintenance branch is cut from `master` in F0 step 1 (decided).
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

---

## 2. What is already decided elsewhere and carries over

From the skeleton's §13 and fix-plan decisions, and geocal's §10. Accepted for framework on 2026-11-10 as the
starting point; any of them can be reopened if framework's case differs (Lua already has been).

| Topic | Decision |
|---|---|
| Language | C++23. **Changed for framework (§0): gcc 16 is the minimum** (the skeleton and geocal use gcc 14), so `std::mdspan` and range formatting are allowed. The shared rules files stay written for gcc 14, since the other two use them |
| Minimums | gcc 16, python 3.13 (the nanobind rules need `Py_IsFinalizing`), Boost at whatever the supplement's lock has when F0 starts (1.92 today). The locked environment is the minimum, so there is no separate minimums build; an unpinned newest-toolchain canary stays |
| Smart pointers | `std::shared_ptr`; no `boost::shared_ptr` support kept; the SWIG layer is not ported, so **the Python bindings are broken from the pointer conversion until nanobind lands** |
| Bindings | nanobind, hand-maintained after a one-time conversion from the `.i` files; Python API changes are accepted and recorded |
| `GenericObject`, `Printable`, virtual inheritance | Kept. `GenericObject : std::enable_shared_from_this<GenericObject>`; forked `shared_ptr` caster and type registry from the rules library |
| Observers | Ownership-agnostic `this_obj`, built with the aliasing constructor; copying deleted |
| Serialization | Boost.Serialization stays; macro layer keeps Boost's name out of class code; archives are trusted input |
| Arrays | Blitz stays; `mdspan` behind the rules' alias header at interfaces that pass a buffer, including column-major. **For framework the alias points at `std::mdspan`** (§7); the skeleton and geocal use the Kokkos snapshot |
| Tests | Boost.Test stays |
| Stack trace | `std::stacktrace`, Boost.Stacktrace fallback; the vendored `boost/backtrace` goes |
| Formatting and lint | clang-format with the shared `.clang-format`; clang-tidy checks taken one at a time |
| CI | None added (§0: JPL's CI through the supplement is used). `script/ci_local.sh` is a script for running the checks by hand |
| Names | `swig_rules/` → `cxx_python_rules/`, `refractor.framework_swig` → `refractor.framework_cxx._bindings`, `swig_shelve.py` → `cxx_shelve.py` |
| Sqlite shelve | Deprecated; only `.xml` and `.bin` going forward |
| Build | CMake stays for framework; the skeleton's `CMakeLists.txt` is the reference for the nanobind part |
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
| The SWIG macro vocabulary is larger than the skeleton's: `%fp_shared_ptr` 570, `%base_import` 381, `%python_attribute_abstract` 88, `%python_export` 50, `%fp_director_serialization` 48, `%python_attribute_nonconst` 37, `%python_attribute_derived` 29, `%sub_state_virtual_func` 13, `%array_ad_template`, `%map_interpolate_template`, 7 local `%define`s, 28 `%pythoncode`, 22 `%extend`, 11 `%typemap` | `i_to_nanobind.py` knows some of these and not others (no mention of the `_derived`, `_nonconst`, `sub_state`, `array_ad`, `map_interpolate` macros). It needs extending in the skeleton before it is run here (F5 step 2) |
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
| Its own compiled code against framework | None found: the only extension module under `refractor/` is framework's `_swig_wrap.so` | Cross-module binding (a second extension module using framework's types) is not needed: the older instrument repositories need not build against `develop_9_0` (§0) |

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
| **F5** | nanobind, renames, SWIG removed | nanobind | break |
| *Review 2* | Bindings, rules library, Python package, build | | |
| **F6** | `mdspan` at the C and Fortran boundaries and at narrow data interfaces | nanobind | additive |
| **F7** | Python package: typing, lint, stubs | nanobind | small |
| *Review 3* | Boundaries: I/O errors, environments, copies, imports | | |
| **F8** | Later and optional | | |

FT comes first at the maintainer's request for geocal, and for the same reason here: during F4 and F5 the C++
tests are the only tests, and after F5 the Python tests are the only proof the bindings match the old ones.

Order within the table follows the skeleton's working order (geocal plan §0.1): S0 → ST → S1 → S2 → S3 → S5
(samples) → S4 → S6 → S7. **F4 and F5 are rehearsed together on a throwaway branch before either is done for
real** (F5 step 0), so the broken window on `develop_9_0` is as short as it can be. The skeleton's window was one
day; with 302 `.i` files this one is the largest risk in the plan.

**How each phase runs** (as geocal §5): record a baseline before starting (test counts, coverage, warnings, lint
findings, API snapshot, golden comparison) and add known bugs as strict `xfail` tests; write down the intended
behavior changes; at the end the API snapshot and golden comparison differ only by those, each recorded in
`RELEASE_NOTES_9.0.md`; `script/check_all.sh` over the configured builds; a phase doesn't lower C++ coverage.

---

## 5. The phases

### Phase FT: test expansion

The model is geocal's `test_expansion_plan.md`. There it took coverage of the C++ library by the C++ tests from
57% to 89%, found about 100 library bugs, and found whole test files that had never run (an `#ifdef` on a macro
whose header wasn't included). Nobody knows framework's numbers yet.

**FT0. Fix what blocks measuring.**

* A clean build from the supplement's committed lock, then run everything once and record it: `ninja test_all`,
  `ninja all_test` with the full ABSCO tables, and the long tests (`L2_FP_LONG_CHECK`). Record which tests fail or
  are skipped today, and why. The build directories hold no ctest results now.
* Lua is not part of the test baseline (§0: compile only). If the Lua-enabled build links cheaply in F0, run
  its tests once and record the result as information; nothing depends on it.
* List the tests that never run: tests behind `#ifdef`, tests skipped
  unconditionally (36 `skip` mentions in `python/test`), tests that need data nobody has.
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

**FT3. Generic, table-driven tests.** These give the most cover per line written and are aimed at exactly what
F3 to F5 change.

* (a) **One instance of every serializable class** in a table (geocal's `serialize_all_instances`): write, read
  back, compare, and print. The same table feeds the golden archives in F0 step 5. Entries can be built from the
  existing serialized configuration fixtures, which already hold a full object graph.
* (b) **Printing every class**: `print_to_string` is non-empty and names the class. This test would have caught
  the four `print` overrides that don't override (evaluation §4.2), and it catches the `"blah"` bug with a
  one-character case.
* (c) **Derivatives against finite differences** for every class that returns an `ArrayAd` or `AutoDerivative`
  from a state-vector update: one helper (geocal's `derivative_test_support.h`), applied through the table.
* (d) **A Python smoke test for every wrapped class**: construct (from the table, through a serialized instance
  where the constructor is awkward), `str()`, pickle round trip, and every `%python_attribute` read once. Generated
  from the `.i` files, so the list can't go stale. Its recorded result is the F5 target.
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
opened or written, truncated archives, out-of-range indices. Bugs found are recorded for F0 step 9 with strict
`xfail` tests, not fixed silently.

**FT8. Re-measure and record.** Exit criteria: geocal's, as the starting point (§0); FT1's numbers and the
experience of FT3 to FT5 decide whether each is reasonable here, and any change is proposed to the maintainer
with the numbers, not made silently. FT8 also delivers **the list of bugs found**, from which the backports to
`maintain_8.0` are chosen (§0). The starting criteria: C++ tests alone ≥ 80% of
the hand-written library, every serializable class round-trips, every wrapped class constructed, printed and
pickled from Python, every director base exercised by a Python subclass, no unconditional skips, the Python
package ≥ 80%.

FT can stop at any checkpoint with the gain kept, and can be split by area across sessions as geocal did.

### Phase F0: baseline and safety net

1. **Maintenance branch and housekeeping that waits for nothing.**
   * Versions and branches (§0). Cut **`maintain_8.0`** from `master`; it keeps CMake's 8.0.0. On
     **`develop_9_0`** set `REFRACTOR_MAJOR_VERSION` to `9.0.0` in `CMakeLists.txt`, the single source of the
     version from now on (the Python version follows in F1 step 12). The maintenance branch stays C++14 with the current
     dependencies and takes bug fixes only. Say in the README which branch serves what. Which of step 9's fixes
     are backported is decided per fix; a backport is a re-write in C++14, not a cherry-pick.
   * Remove the two lines in `.github/workflows/trigger-downstream.yml` that print the token, and rotate the token
     (evaluation §4.1). This belongs on `master` too.
   * Take the sqlite shelve `FutureWarning` from the skeleton's `cxx_shelve.py.sample` and list framework's `.db`
     uses (`python/test/swig_shelve_test.py` is the only one found so far).
2. **Environment.** Recreate the build environment from the supplement's committed lock, so the baseline matches
   what the files describe. Add to the supplement (`linux/pixi.toml`, then `make update-lock`, then
   `touch ../muses-env`; and `muses-package/refractor-development-tools/recipe.yaml`): `clang-tools`, `gcovr`,
   `pytest-cov` now; `nanobind` in F5 (no `mdspan` package: `std::mdspan`, §7). Keep SWIG and doxygen until F5.
   * **No minimums environment** (§0): the supplement's lock, gcc 16, is the floor. Keep **a canary** (newest of
     everything, unpinned, reported but not blocking), under `env/` here (§0).
   * **A Lua compile check** (§15.6): its own environment or build directory with Lua and luabind (a recipe
     exists in `conda_recipe/luabind`; or the vendored build repaired; or luabind built by hand as the probe
     did). It compiles the library with `HAVE_LUA`. Run by `ci_local.sh`, reported, not blocking.
   * Check that the environment's Blitz defines `BZ_THREADSAFE`.
   * A clean build in an empty directory. The Lua probe's build directory could not find `vlidort_pars_m.mod`
     (it is not in the environment's `include/`, where `lidort_pars_m.mod` is; `build_conda_debug` has a copy in
     its `modules/` directory that is older than its last build). Find out where it comes from.
3. **C++23.** `CMAKE_CXX_STANDARD 23`, `CMAKE_CXX_EXTENSIONS OFF`. Fix `output_hdf_iteration.cc:52` (the one file
   that fails). Then a full build including the SWIG wrappers, and all tests. SWIG parses header syntax, not the
   `-std` flag: until F5, keep out of SWIG-parsed headers what SWIG can't read (defaulted `operator<=>`, `requires`
   clauses, `consteval`, `using enum`; re-test with SWIG 4.5). Replace the global `-Wno-deprecated-declarations`
   (there for luabind's `auto_ptr`) by treating luabind's headers as system headers, and see what Boost, HDF5 2.2
   and the standard library then report. The Lua compile check is C++23 too (luabind itself compiles as C++23
   with gcc 16, §15).
4. **CMake baseline.** Raise `cmake_minimum_required` (the skeleton uses 3.27), export
   `compile_commands.json`, drop the forced compiler IDs, and add options: `REFRACTOR_SANITIZERS`
   (ASan and UBSan; check the flags really are on the compile lines, and drop `-DBZ_DEBUG` with UBSan as the
   skeleton does), `REFRACTOR_COVERAGE`, `REFRACTOR_WERROR`, and `-D_GLIBCXX_ASSERTIONS` in Debug. Check what a
   Debug build really gets: in geocal, conda's activation left `-DNDEBUG` in `CPPFLAGS`. Here the flags come from
   `DEBUG_CXXFLAGS` and the build log shows `-DBZ_DEBUG`; confirm there is no `-DNDEBUG`. Deeper CMake cleanup
   is F1 step 9.
5. **Checking tools**, adapted from the skeleton and geocal: `script/check_all.sh` (build, warnings against a
   recorded baseline, tests, golden check, format check, lint; one summary), `script/api_snapshot.py` (every
   Python class, signature, docstring, property), `script/run_clang_tidy.sh`, `script/ci_local.sh` with
   framework's configurations (default, canary, sanitizers, clang with conda's libstdc++, style, Lua compile). Break
   a test on purpose once and see `check_all.sh` fail.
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

   No archives from MUSES runs: none need to be kept (§0).
7. **A build without serialization?** The skeleton and geocal keep `--without-boost-serialization` working.
   framework has `FP_HAVE_BOOST_SERIALIZATION` guards but no CMake switch and no build that proves them. Either
   add the switch and a standing build, or delete the guards (Q6).
8. **Record the SWIG-era Python results** (API snapshot, FT3(d) to (h), FT6): the F5 acceptance target.
9. **Fix the known bugs**, one commit each, each with a test that failed first.

   | Bug | Source of the fix | framework notes |
   |---|---|---|
   | Archive write errors lost; possible hang on `.gz` | Skeleton third fix plan T2 (`CheckedSink`, `close()` after the archive is destroyed), plus the write-side open check R3.3 | `/dev/full` confirmed here. Re-implement on framework's copy of `serialize_function.cc`; tests in subprocesses with a timeout |
   | Nested serialization loses `weak_ptr`s | Second fix plan F1.1 (`PtrSerializeScope`, per-thread stack of mark sets) | **Matters here**: framework serializes observer lists as `weak_ptr`s, and refractor-muses pickles Python subclasses holding C++ objects |
   | Observer registered in `load()` is added twice | Skeleton S5: `observer_serialize_support.h` splits `Observable::serialize` and merges | Five such `load()`s in framework. Archive format unchanged; prove with the golden files |
   | Copying an `Observer`, `CacheInvalidatedObserver` or `Observable` copies the self pointer or the list | R1.2: delete copying | Fix `chapman_boa_rt.cc` (`unique_ptr` elements, `auto&`) and make the `cache` members `%immutable` in the `.i` files; then repeat the trial build |
   | Blitz serialization: column-major, reversed, strided arrays; loading into a column-major target | R1.1 and R3.2: the rank-generic `blitz_array_serialize_support.{h,cc}.sample`; throw on a nonzero base | framework's copy has diverged (`to_c_order` on save). **Check first** whether the load side scrambles the LIDORT and VLIDORT interface arrays; a test with a column-major member decides it. Check for nonzero-base arrays before taking the throw |
   | `print` overrides that don't override | — | `InstrumentDoppler`, `FluorescenceEffect`, `RamanSiorisEffect`, `Cloud3dEffect`: match the base signature. Look at the other `-Woverloaded-virtual` sites |
   | `"blah"` seed in `Printable` and `Exception`; `Exception` copy leaves the stream at position 0; `what()` can return null | ST.7 | `printable.h` (two places), `fp_exception.h`. F1 step 6 rewrites `Exception` anyway, but this is a bug now |
   | `serialize_shared_ptr.h` has no include guard | F1.2 | Same file |
   | `skip_weak_ptr_handling(true)` uses stale marks; array typemaps crash on bad input | ST.5, ST.3 | Come with the rules copy (step 10) |
   | `boost_rational_serialize_support.h`: the guard's `#define` names another macro | found by the C++23 check | One line |
   | jsonpickle `DeprecationWarning` | `keys=True` | `swig_shelve.py`; check old `.json` shelves still load |

   Not here: `None` for a `shared_ptr` argument (F5's audit; add C++ null checks sooner where a crash is
   reported), and the archive-load `chdir` (F5).
10. **Copy the rules from the skeleton's last SWIG state** (commit `277b657`, as geocal's step 4a), after step 3:
    it needs C++20. framework's `swig_rules/` is older than geocal's. Diff file by file; framework-only content
    (the CMake files, `SWIG_TYPE_TABLE=refractor`, `fp_common.i`'s macros) must survive. Regenerating wrappers is
    automatic here (they aren't committed). Step 9 then ports by hand the later fixes that were made to files
    already converted to `std::shared_ptr` and nanobind.

### Phase F1: cleanup and hygiene

1. **Lua stays, compile only** (§0, §15.6). What F1 does for it: make `vlidort_rt.cc` compile with Lua on (the
   one file that doesn't), by fixing its registration if that is quick and by commenting the constructor out of
   the registration with a dated note if not; keep the `REGISTER_LUA` blocks through clang-format (check the
   macro blocks format sensibly, or fence them with `// clang-format off`). `LuaCallback`, `LuaState` and
   `LuabindObject` leave the Python bindings in F5. The vendored Lua and luabind tarballs are replaced by
   packages if Q7 says vendored builds can go.
2. **Delete dead files** (Q5, Q7): `.travis.yml`, `Dockerfile` and `environment.yml` (or make them true),
   `configure.sh`, `python.sh`, `requirements.txt`, the `conda_recipe/` entries for other repositories;
   `thirdparty/` copies the build no longer needs; `atmosphere_legacy`, `old_constant.h` if unused.
3. **Warnings.** Project-owned flags on the library target, not conda's: first what the debug build has today
   (`-Wall -Wextra`), then the skeleton's set one flag at a time, each only once framework is clean for it:
   `-Wpedantic -Wshadow -Wold-style-cast -Wsuggest-override -Wnon-virtual-dtor -Wconversion -Wsign-conversion`,
   then `-Wduplicated-cond -Wduplicated-branches -Wlogical-op -Wcast-qual -Wformat=2 -Wdeprecated-copy-dtor`.
   Third-party headers as `SYSTEM`. `-Wold-style-cast` (305 sites) and `-Wconversion` will be the expensive
   ones; geocal skipped the cast rewrite, so decide per flag. The generated RT interfaces are
   source now (§6.6): fix their 2,690 `-Wignored-qualifiers` by script.
4. **clang-format**, as its own commits: the shared `.clang-format`, a `.clang-format-ignore` (`thirdparty/`, upstream copies in the rules library), `format` and
   `format-check` targets. 411 files have tabs today, so this touches nearly everything: do it when no other
   branch is open.
5. **Mechanical idiom fixes with clang-tidy**, one directory per commit, measured scope from the evaluation:
   `modernize-use-override` (about 2,000 sites; do this **first**, it is what turns §4.2-style bugs into compile
   errors), `use-equals-default` (243 empty destructors), `use-nullptr` (27), `use-using` (214), `use-noexcept`,
   `make-shared` with `MakeSmartPtrFunction: boost::make_shared` (336 `new` sites; carries over unchanged to
   `std::` in F4), `loop-convert` and a script for `BOOST_FOREACH` (104), `deprecated-headers`. Then the
   skeleton's added checks one at a time: `google-explicit-constructor`,
   `cppcoreguidelines-pro-type-member-init` (it found 13 uninitialized members in the skeleton where a review saw
   4), `prefer-member-initializer`, `use-default-member-init`, `bugprone-*`, `performance-*`,
   `special-member-functions`. **Not yet**: checks that change signatures SWIG sees (`modernize-pass-by-value`,
   `performance-unnecessary-value-param`), which wait for F5; they also change what the Lua registrations name
   (`luabind::constructor<...>` lists the parameter types), which the Lua compile check then reports; a registration may be left behind with a note (§15.6). **Never**: blanket `auto` on Blitz expressions
   (it holds an expression template that can dangle). C++ inside `.i` files isn't seen by clang-tidy; check by hand.
6. **`Exception` and `Printable`**, copied from the skeleton's `skeleton_exception.{h,cc}` and `printable.h`:
   `std::stacktrace` with the Boost.Stacktrace fallback (a CMake check as in the skeleton's `CMakeLists.txt`,
   `-lstdc++exp` with `-Wl,--exclude-libs,libstdc++exp.a` on the library's own link line, since geocal and
   framework may share one Python); message, location and trace in shared copy-on-write data so copies can't
   throw; a format-string constructor with `std::source_location`; `operator<<` kept, and it keeps stream state
   between calls (framework uses `e << std::setprecision(8) << ...`); `range_check` and friends as function
   templates with a defaulted `std::source_location`; `gsl_check` likewise; a `TypeError` class; a generic
   `std::formatter` for `Printable`; `Printable<T>`'s constructor private with `T` a friend (catches a wrong CRTP
   argument, which geocal had). Delete `lib/Support/boost/backtrace.*`. Measure the memory cost of the first
   trace in a debug build once. The 192 `Exception e; e << ...; throw e;` sites are converted only when touched.
7. **Configuration header.** `fp_config.h` and `refractor_config.h` become one small installed header with only
   project macros, carrying `CXX_PYTHON_RULES_NAMESPACE` (today `-DSWIG_MAPPER_NAMESPACE=FullPhysics` on two
   targets only, so an installed header used without it is wrong) and the serialization macro.
8. **Serialization macro layer** (skeleton E2, E3; needs F0 step 6): `FP_SERIALIZABLE()`, `_SPLIT()`,
   `_WITH_SPLIT()`, `FP_BASE_OBJECT_NVP`, `FP_SPLIT_SAVE_LOAD`, applied to the whole tree with
   `script/serialize_macros.py --prefix FP` (the skeleton's estimate: about 640 lines in 260 files;
   `FP_OBSERVER_SERIALIZE` needs the same hand edit as the skeleton's observer macro). Golden archives byte for
   byte before and after (a macro rewrite should change nothing, so here a difference is a bug). Then `script/check_engine_names.py` with framework's allow-list.
9. **CMake to targets.** `target_include_directories`, `target_compile_definitions`, `target_link_libraries`
   with imported targets instead of directory-scope settings and `PARENT_SCOPE` lists; `FILE_SET HEADERS` for the
   install; drop `FindNumPy.cmake` and `FindEigen.cmake`; keep the installed CMake package for downstream but
   export real targets (`refractor::refractor`). Put the nine NLLS test problems in the test target if nothing
   in Python needs them. This prepares F5, where `nanobind_add_module` wants a clean library target.
10. **Class design idioms** through step 5's checks: `explicit`, default member initializers, rule of zero,
    `#pragma once` (also stops guard clashes with geocal's headers of the same name: `printable.h`,
    `generic_object.h`, `observer.h`), `mutable` instead of `const_cast`, `GenericObject` copy protected,
    `[[nodiscard]]` on the `serialize_read*` family. Stop declaring math overloads in `namespace std`
    (`auto_derivative.h`) if a way is found that Blitz's expression templates still accept; test it in
    isolation first, since this is the base of the whole derivative system (Q14).
11. **"Thread safety:" lines** in class comments, only for the classes that hold statics
    (`AccumulatedTimer` users, `ConnorSolver::rcond`, `Logger`, `rayleigh_greek_moment`'s cache), and one
    statement in the README that framework is one retrieval per process because the RT codes are not
    reentrant (F8). Threading is not a goal (§0), so no sweep over every class.
12. **Packaging metadata.** One `pyproject.toml` per Python package with `[project]`, the real version (from
    CMake), `requires-python >= 3.13`, true dependencies (no `future`, `six`, `pytest`, `setuptools`); delete the
    `setup.py` files (decided, §0). CMake stays the one place the number is written: either `pyproject.toml` is
    configured from a `.in` file as `version.py` already is, or it declares `dynamic = ["version"]` and reads the
    generated `version.py`; pick whichever the supplement's recipe installs cleanly. A test asserts that
    `importlib.metadata.version("refractor-framework")` equals `refractor.framework.__version__`, so the two
    can't drift again. Check the license text against `LICENSE.txt` (the skeleton and geocal both had a wrong one).
    Remove a stale `build/` directory before a normal install (pip reuses it and reinstalls deleted modules).

### Review pass 1

After F1, before the API break, while fixes are cheap: a session that didn't do the work reads `lib/` and the
rules library, runs clang-tidy with a wide check set as a probe (report only), confirms each finding with a small
program, and writes a fix plan with intended behavior changes and decisions. The fix plan is itself reviewed.

### Phase F2: Boost to `std`, not in the API

`BOOST_FOREACH` (done in F1 step 5), `lexical_cast` (43; `std::to_string`, `std::from_chars`, `std::format`),
`boost::bind`/`boost::function` (42; lambdas and `std::function`; the uses inside `lib/Lua` stay if luabind's
interface needs them), `regex` (23), `filesystem` (22),
`posix_time`/`gregorian` (18, in `fp_time`; chrono calendar types), `timer`/`chrono` (14), `noncopyable` (11;
`= delete`), `any`/`variant` (9), and the single uses of `spirit`/`phoenix`/`fusion`, `lambda`, `geometry` and
`units` (rewrite each by hand). Then remove the compiled Boost components the link line no longer needs
(`regex`, `date_time`, `filesystem`, `system`, `timer`). `boost::rational` (37) and `boost::operators` stay.

### Phase F3: types that cross serialization and SWIG

`boost::optional` → `std::optional` (18 uses in 7 files), then `boost::array` → `std::array` (9 in 6), each
against the golden archives. Write golden archives with the `boost::` types before converting. The typemaps came
with F0 step 10; the Boost #319 workaround in `serialize_shared_ptr.h` is needed as soon as a `std::optional` is
serialized; always include `boost/serialization/array.hpp`. A returned `std::array` becomes a numpy array in
Python: record it.

### Phase F4: `std::shared_ptr`

Before starting: all tests pass under SWIG; F0 step 8's Python results are recorded; the golden shelves with
Python subclass objects exist; **the F5 rehearsal (F5 step 0) has shown the bindings can follow quickly**.

1. `../cxx-python-skeleton/script/boost_to_std_ptr.py --dry-run`, then for real: about 2,850 `shared_ptr`
   uses in the library and tests, `weak_ptr`, `make_shared`, `dynamic_pointer_cast`. Fix what it reports and the
   standard includes Boost's headers used to bring in.
2. Copy the skeleton's `serialize_shared_ptr.h` (same archive form: `px`, version 1, `track_never`) and
   `null_deleter.h` (aliasing `to_ptr`), and change `Observer::this_obj` and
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
6. Acceptance: the C++ tests (through `ninja test_all` and the `unit/` ctests only), the golden archives load
   and rewrite byte for byte (the skeleton kept the `px` form through this change, so a difference here is
   unexpected; examine it, though it is not forbidden), **the 30 test files that read the `.bin.gz` fixtures still pass unchanged**, ASan
   clean. The SWIG targets are off (`BUILD_PYTHON_BINDING=OFF`); `check_all.sh` runs in a C++-only mode.

Nothing else lands on `develop_9_0` between F4 and F5.

### Phase F5: nanobind

Details of the design are in §6. Steps:

0. **Rehearsal, before F4 is merged.** On a scratch branch: run the pointer script (it is repeatable), copy the
   rules library, run the converter over all 302 `.i` files, and get as far as a module that imports and passes
   FT3(d). The purpose is to find what the converter can't do, size the hand work, and decide the order of the
   real run. Feed converter gaps back to the skeleton (§11). The rehearsal's hand-converted files are kept and
   reused.
1. **Copy** the skeleton's current `cxx_python_rules/` (diffed, not blind), its `cmake` pieces, and the Python
   support files; delete `swig_rules/include` and the SWIG helpers. Add `nanobind` to the
   supplement's environment and to the recipe. No `mdspan` package (§7); if the Kokkos one is ever needed, the
   skeleton pins the snapshot `0.6.1.dev20260223`, not `0.6.0`. Pin nanobind: the forked caster has a `static_assert` on its version.
2. **Extend the converter** (in the skeleton, with samples and tests there) for framework's vocabulary:
   `%fp_shared_ptr`, `%base_import`, `%fp_director_serialization`, the `_abstract`, `_derived`, `_nonconst` and
   `_derived_nonconst` attribute macros (all are `_v_<name>` virtuals plus a property),
   `%python_export`, expansion of file-local `%define` macros (`%sub_state_virtual_func`, `%array_ad_template`,
   `%map_interpolate_template`), explicit `template<> class X<T>` specializations, nested enums used across
   files (`Pressure::TypePreference`), `%rename`, `%set_output`. Whatever it can't convert it must mark
   `HAND CONVERT` and count.
3. **Generate**, keep the pristine output in one commit, then hand-fix: 22 `%extend`, 28 `%pythoncode`, 11
   `%typemap`. The skeleton's hand changes were 92 of 2,327 lines; expect a larger share here.
4. **Trampolines** for the director classes (50: `LuaCallback` is not bound, §0), with `CXX_PYTHON_RULES_NB_OVERRIDE_REF`
   for overrides that take a reference to a bound class (all the observer callbacks), the non-virtual dispatch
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
7. **Docstrings and stubs.** `doxy2nanobind.py` (the constant-data table, replaced only when its contents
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
    supplement. Then take the signature-changing clang-tidy checks deferred in F1.
11. **Acceptance.** FT3(d) to (h) and FT6 match the recorded SWIG results except for the listed API changes; the
    golden archives and shelves load, Python subclass objects included; the whole Python suite under
    AddressSanitizer (a wrong pointer adjustment can return the right answer by luck); the canary
    passes; `RELEASE_NOTES_9.0.md` has the Python API changes (§6.9).

### Review pass 2

The binding files, the rules library, the Python package and the build, as the skeleton's second review.

### Phase F6: `mdspan` at the boundaries

See §7 for the design and for how far this should go (Q15). In short: the C and Fortran boundary first, then
narrow data interfaces. Not the numerical API.

### Phase F7: Python package

Type hints and `mypy` against the generated stubs, `ruff check` and `ruff format`, `__all__` in place of the
`exec("from .%s import *")` loop in `__init__.py`, the sqlite shelve removed once nothing uses it, an editable
install of the pure-Python package (the extension module is always a full install), and the Python tests run
against the build tree so `ninja install` isn't needed for every edit.

### Review pass 3

The boundaries: I/O errors, the environments actually built (the lock, the canary, the Lua compile check), copied files against their
sources, star imports, the conda package built by the supplement's recipe and tested in a fresh environment.

### Phase F8: later and optional

* C++ threading: **not a goal** (§0). The Fortran RT codes are not thread-safe, checked on 2026-11-10 in
  `thirdparty/`:
  * The build turns OpenMP off for Fortran on purpose (`-fno-openmp`, top `CMakeLists.txt`), because
    `-fopenmp` implies `-frecursive`, which puts LIDORT's large local arrays on the stack and overflows it.
    Without it gfortran gives large local arrays static storage, so those routines share their work arrays
    between calls and cannot run twice at once.
  * VLIDORT 2.8 has explicit `SAVE` work arrays (32 in `vlidort_miscsetups.f90`), and the surface-leaving
    supplements of LIDORT, VLIDORT and 2stream keep a `SAVE`d fluorescence table with a loaded flag.
  * File I/O uses fixed Fortran unit numbers. No OpenMP directives anywhere; no `COMMON` blocks.

  The released build takes LIDORT and VLIDORT from conda packages (`muses-vlidort` and others), not from
  `thirdparty/`; those were not inspected, but the same sources and the same flag reasoning apply. So
  parallelism stays at the process level. What is done in passing because it is cheap: no new non-const
  statics, the comments of F1 step 11, and the `mutable` caches left as they are.
* Deducing `this` for `Printable<T>`, after the skeleton does it.
* Reflection-generated `serialize()` bodies (C++26, gcc 16 minimum).
* RAII wrappers for the GSL handles (34 `malloc`/`free` sites).
* HDF5 through HighFive, or at least a pass over the HDF5 2.x deprecations.
* Regenerating the RT interfaces if LIDORT or VLIDORT is upgraded (§6.6).
* `std::submdspan` when the language level moves to C++26 (libstdc++ 16 has it only there).
* Free-threaded Python.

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
| 298 generated wrapper files compiled at build time | About 300 hand-maintained binding files; no generator in the build |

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
  `shared_ptr` or a vector as `T`, so `notify_update(const T&)` passes a `const shared_ptr<...>&`: check the
  override macro handles that.
* **A class template with virtuals** as a director: `SubStateVectorArray<InstrumentCorrection>`, and the
  `ImpBase` classes built on `SubStateVectorArray<T>` (`PressureImpBase`, `TemperatureImpBase`,
  `AbsorberVmrImpBase`, ...). The `.i` files handle these with `%sub_state_virtual_func(TYPE)`; in nanobind it is
  one function template that binds the `SubStateVectorArray<T>` part of any class.
* **Directors deep in a virtual-inheritance diamond**: `ObservationSvImpBase`, `GenericStateImpBase`,
  `StackedRadianceMixin`.
* **Directors with abstract virtual properties** (`%python_attribute_abstract`, 88 uses): the trampoline
  overrides `_v_<name>`.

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

### 6.6 The generated RT interface bindings

`lidort_interface_*.i`, `vlidort_interface_*.i`, `spurr_interface_*.i`, `twostream_interface.i`,
`first_order_interface.i`: about 7.5k lines of `.i`, almost all plain accessors on structs with column-major
arrays. They are the best case for the converter (regular) and the worst for hand work (huge). Convert them by
tool only, and keep them in a separate object library so their compile time stays apart.

**They are source now (§0).** The generator (`support/code_generation/`: `create_lidort_interface-3.6.py`,
`create_2stream_interface.py`, `fp_interface_tools.py`, templates; it needed the F2PY G3 `fparser`) was removed
in `ae76592f`; the commit message says the current one lives in a separate `rt_interface_generation`
repository. Consequences:
drop the "auto-generated" and `MANUAL CHANGE` marks, format the files with everything else (F1 step 4), and fix
their warnings (2,690 `-Wignored-qualifiers`, one sed-sized change: `const int f()` → `int f()`) so they don't
need their own warning settings. If LIDORT or VLIDORT is upgraded later, the choice between regenerating and
hand-editing comes back; that is outside this plan.

**The generator at `../rt_interface_generation`, read and run on 2026-11-10.** Nothing in that repository or in
framework was changed; output went to a scratch directory.

* 48 commits, the last on 2023-02-09 (`5223b2d`). Scripts for LIDORT 3.8, VLIDORT 2.8, the common Spurr abstract
  interface, 2stream and first order 1.4 and 1.5; Jinja2 templates. Its Fortran inputs are in this repository
  (`thirdparty/lidort-3.8`, `thirdparty/vlidort-2.8`, `thirdparty/2stream`).
* **Getting it to start on Python 3.13** took three things, none of them a change to the generator: the old
  F2PY G3 `fparser` (`github.com/pearu/f2py`) can't be pip-installed (its build needs `numpy<1.23`), so its
  source was put on `PYTHONPATH`; it needs `six`; and it imports three text-colouring helpers from
  `numpy.distutils`, which no longer exists, so a ten-line stand-in module was supplied.
* **LIDORT, VLIDORT and Spurr: the scripts run unchanged and write 24 files. 18 are identical to framework's**
  (all eight Fortran files, both `_serialization.cc`, both `_types_test.cc`, all VLIDORT masters and `.i` files,
  three of the four Spurr files). The six that differ, differ only by hand edits made in framework and not
  carried back:

  | File | Lines differing | Cause |
  |---|---|---|
  | `lidort_interface_types.h`, `vlidort_interface_types.h` | 25 each (the same edit) | `21454b28` (2026-09-22): the bool-array setters sized from the wrong array |
  | `spurr_interface_masters.h` | 16 | `21454b28`: `public virtual Printable<...>` → `public Printable<...>` on eight classes |
  | `lidort_interface_masters.h` | 58 | Eight `print_to_string()` methods removed by hand (and a final newline) |
  | `lidort_interface_masters.i` | 25 | `be8a954d` (`print_parent` added), `c3952edf` (`%fp_shared_ptr` → `%shared_ptr`) |
  | `lidort_interface_types.i` | 4 | `c3952edf` |

  So `a3e6da54`, which an earlier version of this section listed as drift, was carried back; the drift is small
  and fully listed here. Two things this shows about framework's files: the LIDORT `.i` files got SWIG cleanups
  that the matching VLIDORT `.i` files did not (VLIDORT still has `%fp_shared_ptr` and no `print_parent`), and
  `lidort_interface_types.i:13` reads `/%shared_ptr(FullPhysics::Lidort_Pars);` with a stray `/` (from
  `c3952edf`). Both go on the FT list to check from Python.
* **2stream and first order: the scripts do not run.** They ask for templates `interface_masters.h` and `.i`,
  which were renamed `interface_masters_concrete.*` in December 2022; with the old names restored in a scratch
  copy they fail further on (`CharWrapper.c_get_accessor_sig() got an unexpected keyword argument 'abstract'`).
  The scripts were last touched in 2018 and 2021, before the abstract-interface work changed the shared code
  under them. So `twostream_interface.*` and `first_order_interface.*` (about 8k lines of header) cannot be
  regenerated today, and framework's copies have had hand edits since (`ec3c4be5`, `be8a954d`, `c3952edf`).
  `lidort_interface_masters_test.cc` and `twostream_interface_test.cc` are not generator output.
* It writes what the modernization removes: `boost::shared_ptr`, SWIG `.i` files, Boost.Test cases in the old
  style.

**What this means for the plan.** "Treat as source" stands for all of them and is the only choice for 2stream
and first order. For the LIDORT, VLIDORT and Spurr files there is now a real alternative (Q19): about 70k lines
come from 18 templates and 3.3k lines of Python that work, so the modernization of those files (`override`,
`std::shared_ptr`, the `-Wignored-qualifiers` fix, the nanobind bindings in place of `.i`) could be made in the
templates, after carrying the hand edits above back into them. Whichever is chosen, the `.i` template is the
best description of the patterns the converter must handle.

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
units replace 298 SWIG ones, and they are much smaller: measure the build time before and after. No downstream
C++ extension module has to be supported (§0), so the `share/refractor/swig` install goes with nothing replacing
it; the type registry stays shareable only because the rules library is shared with geocal.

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
(for example on `__cpp_lib_mdspan`), to be added in the skeleton so the three copies stay the same file. One
difference to watch: `std::submdspan` is C++26 and libstdc++ 16 provides it only with `-std=c++26`, while the
Kokkos snapshot has it in C++23. If `blitz_mdspan.h` or the Tier B code needs sub-views before the move to
C++26, build them through Blitz (slice the `blitz::Array`, then take the view) or keep Kokkos for that one use.
Also `blitz_mdspan.h` gives a view of a `blitz::Array` (`layout_right`, `layout_left`, or
`layout_stride` for slices) and builds a `blitz::Array` over an `mdspan`'s memory. In C++23 mode index with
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

Proposal: two small helpers in framework (not the rules library), built on `blitz_mdspan.h`:

* `fortran_view(A)` returns a `layout_left` `mdspan` over a Blitz array and throws if the array isn't contiguous
  and column-major; `fortran_copy(A)` makes a column-major temporary when a copy is acceptable.
* the `extern "C"` wrappers take `mdspan`s (extents visible in the signature) and pass `data_handle()` on.

The hand-written drivers (`l_rad_driver`, `radiant_driver`, `first_order_driver`, `twostream_driver`,
`pca_eigensolver`) are converted one at a time, each against its existing regression test. The generated
RT interface files are source now (§6.6), so they can be converted too, last and by script. The skeleton's `lib/raster_sample.{h,cc}` is the worked
example for "raw pointer plus sizes → `mdspan`", including the contiguity check and the temporary.

### 7.4 Tier C: narrow data interfaces (F6, as touched)

Interfaces that only move a block of numbers and gain from accepting any storage: `HdfFile` read and write (the
1,030-line header is templated on Blitz rank and type), the `Output*` classes, `AsciiTableFile`, the ABSCO table
readers, `linear_algebra.h` wrappers over GSL. For these, add an `mdspan` overload and make the Blitz one a thin
wrapper, as geocal plans for `RasterImage::read_ptr`. No caller has to change. This is opportunistic: do it when
the file is being changed anyway.

### 7.5 Tier D: the numerical API (not planned)

`Pressure::pressure_grid()`, `ForwardModel::radiance()`, `StateVector::state()` and the rest keep returning Blitz
arrays and `ArrayAd`. Replacing them would touch every class and every downstream caller for no gain in
correctness, and `ArrayAd` (value plus a rank+1 Jacobian with shared storage and `.reference()` rebinding, 304
uses) has no `mdspan` equivalent. What would reopen this is written in the skeleton's
`cxx_python_rules/README.md` ("Why Boost.Serialization and Blitz"): Blitz failing to build on a compiler we need,
with no patch that leaves its API alone.

### 7.6 Blitz itself

Use the conda `libblitz` (the supplement already does). Remove `thirdparty/blitz/blitz-7bcf9cf.tar.gz` and
`FindBlitz.cmake`'s fallback build unless a build without conda is still needed (Q7); first check whether commit
`7bcf9cf` differs from 1.0.2 in anything framework uses. Code must build against conda-forge's unpatched 1.0.2.

---

## 8. Changes in `refractor-build-supplement`

| When | Change |
|---|---|
| F0 | `linux/pixi.toml` and lock (`make update-lock`, then `touch ../muses-env`): `clang-tools`, `gcovr`, `pytest-cov`. `refractor-development-tools` recipe: the same |
| F0 | `support_files/build_conda*.txt`: `-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`; new files for the sanitizer and coverage builds if they are driven from the supplement |
| F0 | The recipe: drop the `pytest <8.2` pin once FT0 fixes the test support |
| F0 | Lua: nothing in the released package (§0). Remove `-DLUABIND_ROOT_DIR=$PREFIX` from the recipe, which names a luabind the package never had. The Lua compile check's environment is separate (a `luabind` package in the channel is one way to make it, not required) |
| F4 | A `BUILD_PYTHON_BINDING=OFF` configuration for the broken window, and no `develop_9_0` builds in the docker CI until F5 |
| F5 | `nanobind` added (no `mdspan` package, §7); `swig` removed (`doxygen` stays: the docstrings are generated from it at build time); the install target removes `refractor/framework_swig` and the stale files under `site-packages/refractor/`; the recipe's `RefractorTargets.cmake` `sed` checked against the new exported targets |
| F5 | `Makefile`: the note that framework is never installed editable can be revisited (F7) |
| After F5 | The recipe's pinned commit moves to a `develop_9_0` commit only together with a refractor-muses that has been ported (out of scope here) |

The supplement's docker CI builds framework from source (`BUILD_FRAMEWORK=yes`); it follows `master` until then.

---

## 9. What refractor-muses will have to change

Out of scope as work; in scope as a record (§0). `RELEASE_NOTES_9.0.md` gets a section "Porting refractor-muses"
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
| Overrides of observer callbacks now get the real object, not a copy | 35 `notify_update` mentions | Normally none; code that relied on a private copy must copy explicitly |

The FT6 contract suite is the early warning: each entry above is a test there, marked with the expected result
under SWIG and under nanobind.

## 10. Risks

| Risk | Handling |
|---|---|
| The broken-bindings window is long (302 `.i` files) | The rehearsal (F5 step 0); nothing else lands in the window; `master` serves downstream throughout |
| The converter doesn't cover framework's macros | Extend it before F4, found by the rehearsal; in the skeleton where a small sample settles it, here otherwise (§11) |
| An archive changes without anyone noticing | Golden files compared byte for byte, the rewrite test, XML copies of the binary fixtures, all in place before F1 step 8. A change is allowed (§0) but must be seen, understood and recorded |
| The binary fixtures can't be regenerated while the bindings are broken | No change to serialized class layouts in F4 and F5; regenerate and compare as F5 step 9 |
| A binding returns the right answer through a wrong pointer | ASan on the Python suite at every F5 step |
| Old bugs carried through | F0 step 9 first; three review passes |
| Tests don't cover what is converted | Phase FT, with coverage measured rather than guessed |
| The auto-derivative core breaks subtly (`namespace std` overloads, `auto` on expressions) | Leave it alone unless tested in isolation; FT3(c) finite-difference checks over every class |
| Fortran interop changes numbers | Tier B one driver at a time against regression data; no change to the generated interfaces by default |
| refractor-muses breaks | Accepted (§0). FT6 contract suite finds the breaks; §9 and the release notes record each with its fix; the recipe's pin moves only with a ported muses |
| Lua's cost grows (luabind is unmaintained; a third description of every class stays) | Scope cut to compile-only, registrations may lag (§15.6); the stop conditions in §15.4 |
| The three copies of the shared rules diverge | Exchange by diff, in either direction; a framework change to a shared file is offered back to the skeleton and geocal with its test |
| macOS rots unseen (no regular build) | Best effort only (§0): don't add Linux-only constructs where a portable one costs the same (no GNU-only flags without a compiler check, `std::stacktrace` and `<mdspan>` behind the feature-test macros the rules already use, keep the `osx/` pixi files and `Manifest_osx.yml` in the supplement rather than deleting them). No macOS build is run by this plan; what a first macOS build would need is listed in the release notes as it is noticed |
| A shared rules file picks up something only gcc 16 has, and breaks the skeleton or geocal (gcc 14) | Keep gcc-16-only features out of `cxx_python_rules/`; framework's own code may use them. The other two's minimums builds catch a slip when the file is offered back |

---

## 11. What is worth prototyping in the skeleton

framework is a peer of the skeleton and geocal (§0), so none of this is a gate. The skeleton is small and has
every build flavor and check already, which makes it the cheap place to settle a question about the shared rules
library before doing it 300 times here. Candidates (to be checked against its current samples; some may already
be there). Anything that is only framework's concern is done here instead:

1. Converter support for the macros in F5 step 2, each with a sample `.i` and expected output.
2. A director that is a class-template instance with virtuals other than `Observer<T>`
   (`SubStateVectorArray<T>`), and `Observer<T>` with `T` a `shared_ptr` and a `vector<shared_ptr>`.
3. Abstract virtual properties (`%python_attribute_abstract`) overridden from Python.
4. A class-template family bound from one function template over rank (`ArrayAd<T, N>`).
5. `blitz::Array<AutoDerivative<double>, N>` across the Python boundary, or the decision not to support it.
6. A test that documents the `ABCMeta` conflict, so the behavior is pinned (§6.7).
7. A Python subclass with a Python mixin as a second base, pickled and deep-copied while holding C++ objects.
8. A column-major array as a serialized member, loaded into a column-major target (the framework variant of
   R1.1).
9. The CMake reference build kept at parity with autotools for everything in the rules library (sanitizers,
   stubs, docstrings, the stacktrace check), since framework will copy from it.
10. `fortran_view`-style checked `layout_left` views, if they belong in the shared rules library.
11. `luabind` with `std::shared_ptr` holders and `enable_shared_from_this` on a virtual base (§15): a
    twenty-line probe, and it decides F4 step 4.

---

## 12. Questions

**Answered 2026-11-10** (recorded in §0): the carried-over decisions hold (was Q1); a maintenance branch is
wanted (Q2, first half); Lua is kept while affordable (Q5, first part); the instrument repositories need not
build (Q11); `ABCMeta` is removed (Q10); the RT interface files are source (Q12); commits are allowed for this
plan's work, with a stop at each phase end.

**Answered 2026-11-10, fourth round** (recorded in §0): backports wait for the bug list after FT and F0 (Q2,
rest); geocal's test goals are the start, to be judged in FT (Q4); no CI is added (Q1a); extra environments
live in `env/` (Q13); threading is not a goal.

**Answered 2026-11-10, third round** (recorded in §0): versions and branch names (Q2, first half); the recipe's
version and the old tag stay as they are; macOS is best effort (Q3, second half).

**Answered 2026-11-10, second round** (recorded in §0): gcc 16 is the floor (Q3, first half); no archives need
to stay loadable, so no corpus from MUSES runs and no shim for old shelves (Q8, Q9); Lua is not in the conda
package (Q16), not in the Python bindings (Q17), and may lag, compile-only (Q18).

**Still open.** Each needs an answer from the maintainer, or a measurement the plan names. None blocks FT.

* **Q19 (measured 2026-11-10, §6.6; choice still open).** For the LIDORT, VLIDORT and Spurr interface files,
  the generator works. (a) Keep hand-maintaining them, as §0 says now; the generator repository is left as it
  is and drifts further. (b) Modernize by converting the files as planned, and afterwards port the templates
  and carry the hand edits back, so a LIDORT or VLIDORT upgrade can regenerate. (c) Carry the hand edits back
  first, then modernize those files through the templates and regenerate. (c) changes a second repository and
  leaves 2stream and first order to be converted by hand anyway, but it keeps generator and files in step and
  replaces the conversion of about 70k lines by edits to 18 templates. Suggested: decide at F1, when the
  first template-shaped change (`override`, the qualifier warnings) arrives; try that one change both ways on
  the LIDORT types file and compare. Until then (a). Also to decide: whether the generator's three start-up
  problems (uninstallable `fparser`, `six`, `numpy.distutils`) and the two broken scripts are worth fixing in
  that repository.

*What can be deleted*

* **Q5.** `atmosphere_legacy`, `old_constant.h`, the NLLS test problems in the library, `lib/Example`, programs
  in `bin/` and `support/utils`, the OSS forward model director code if OSS now lives in muses. (FT2 brings the
  list with coverage numbers.)
* **Q6.** A build without Boost.Serialization: wanted (then add the switch and a standing build), or delete the
  `FP_HAVE_BOOST_SERIALIZATION` guards?
* **Q7.** `thirdparty/` (LIDORT, VLIDORT, 2stream, Blitz, Lua and luabind tarballs) and the `Find*` fallback
  builds: is a build without conda still needed? And `environment.yml`, `Dockerfile`, `.travis.yml`,
  `configure.sh`, `python.sh`, `requirements.txt`, `conda_recipe/`: fix or remove?

*Bindings*

* How should `blitz::Array<AutoDerivative<double>, N>` and `blitz::Array<std::string, N>` cross into Python
  (§6.5)? To be answered by recording today's behavior in FT3(g).
* Which of the 52 multi-base classes need a different bound base than the first non-virtual one (§6.3)? The
  rehearsal's table brings the proposal.

*Build*

* Should the Python tests run against the build tree, and the pure-Python package be installable editable (the
  supplement's `build_conda*.txt` notes say this was found confusing)?

*Design*

* **Q14.** The `namespace std` overloads in `auto_derivative.h`: fix (with the risk to Blitz's lookup) or
  document and leave?
* **Q15.** How far should `mdspan` go (§7): Tier A and B only, or Tier C as a goal with a list of interfaces?
* `AutoDerivative<T>` has a virtual base through `Printable`. Is its cost worth measuring during this work, or
  is that a separate performance question?

---

## 13. Updating this plan from geocal

geocal runs the same phases first. Re-read before each framework phase:

| Before | Read in geocal | Looking for |
|---|---|---|
| FT | `test_expansion_plan.md` §5–§8, §10; `test_expansion_notes.md` | How the table-driven tests were built; what the subagent split looked like; kinds of bugs found |
| F0 | Its Phase 0 results, step 9 especially | Each bug fix as actually ported to SWIG-era code; the golden corpus layout; `check_all.sh` baseline mechanics |
| F1 | Phase 1 items 3, 5, 6, 11 | Which warning flags and clang-tidy checks were worth it and which were dropped; the `Exception` port; `serialize_macros.py` leftovers |
| F4 | Phase 5 | What `boost_to_std_ptr.py` missed at scale; how long the window was |
| F5 | Phase 6, and its review pass | Converter fixes, the hand-conversion share at 230 files, the `None` audit method, compile times, the shim for old shelves |
| F6 | Phase 7 `read_ptr` | The `mdspan` overload pattern in real code |
| Always | The skeleton's "Notes for geocal (and framework)" table | New rows |

Each sync ends with a dated note here saying what changed in this plan.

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
| F0 | A way to build with Lua on, in its own environment (a luabind package, the vendored build repaired with the CMake policy flag and byproducts, or luabind built by hand); make `vlidort_rt.cc` compile (raise `LUABIND_MAX_ARITY` when building luabind, or comment that constructor out of the registration) | Small, once |
| F0 | luabind's headers as system headers, in place of the global `-Wno-deprecated-declarations` | Small |
| F1 | The registration blocks go through clang-format and clang-tidy like other code. A check that changes a constructor's parameter types breaks the matching `luabind::constructor<...>` line, which only the Lua build sees | Small, recurring |
| F2 | `boost::function`/`boost::bind` stay where luabind's interface needs them | None |
| F4 | The six macros change to `std::shared_ptr` holders with `luabind/std_shared_ptr_converter.hpp` (the fork has it). **Unknown**: whether it works with `enable_shared_from_this` on a virtual base, and with `weak_ptr` identity. A small probe answers it (§11 item 11) | Small if it works; the first place the cost could jump |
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

### 15.5 What Lua does not block

Nothing in the nanobind, `mdspan`, serialization or tooling work depends on the decision. The one coupling is
the holder type in F4.

---

## 14. Progress log

| Date | Step | Result |
|---|---|---|
| 2026-11-10 | Evaluation | `code_quality_evaluation_2026-11-10.md` |
| 2026-11-10 | Plan, first pass | This document. Not yet reviewed independently (§1 rule 7) |
| 2026-11-10 | Maintainer's answers | §0. Lua kept (cost measured, §15); RT interface generator traced to `ae76592f`; `ABCMeta` removed downstream; framework a peer of the skeleton and geocal; commits allowed for this plan, stop at each phase end |
| 2026-11-10 | Maintainer's answers, second round | §0: gcc 16 floor (no minimums build; `std::mdspan`, §7); Lua compile-only, not in conda or Python, may lag (§15.6); no archive has to stay loadable (golden files are a change detector) |
| 2026-11-10 | Versions and branches decided | 8.0.0 is current; `maintain_8.0`; branch renamed to `develop_9_0` (local), to become 9.0.0; `pyproject.toml` replaces `setup.py` with CMake's version |
| 2026-11-10 | Third round, continued | Recipe version and tag `v1.09` left as they are; macOS best effort, drives nothing |
| 2026-11-10 | Fourth round | Backports wait for the FT/F0 bug list; geocal's test goals as the start; no CI; `env/`; threading not a goal (RT codes checked: not reentrant, F8) |
| 2026-11-10 | Generator run | LIDORT/VLIDORT/Spurr scripts work on Python 3.13 with three start-up workarounds; 18 of 24 files identical, 6 differ by listed hand edits only; 2stream and first order scripts broken. §6.6 rewritten, Q19 restated |
| 2026-11-10 | Generator found | `../rt_interface_generation` read (not run): last commit 2023-02-09, output has drifted from framework's files (`a3e6da54`, `21454b28`). §6.6 updated, Q19 added |

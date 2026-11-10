# ReFRACtor framework: code quality and modernization evaluation (2026-11-10)

Branch `develop_2_0` at `0521a2dd` (the same commit as `master`; no modernization work has started). Read on
frenchpeas. **This is an evaluation, not a plan: no code was changed, and no order of work is proposed.** It follows
the form of the skeleton's `claude_notes/code_review_2026-11-09_fresh_look.md` and geocal's
`claude_documents/cpp_modernization_and_library_plan.md` §1–§2, and uses their decisions as the yardstick for
"modern".

## 1. Verdict

**The design is good and the code is carefully written, but it is C++03 code compiled as C++14.** It does not look
like C++ written today, in almost any file. Nearly every C++11-and-later feature is absent: 12 `override` against
2,193 `virtual`, one `nullptr`, no `std::shared_ptr`, no `unique_ptr`, no `std::move`, no `enum class`, no
`= delete`, 59 `auto`.

The good news is that the gap is in idiom, not in soundness:

* The hand-written code is **almost warning-free under `-Wall -Wextra` with gcc 16.2** (§5.1).
* **480 of the 481 library and test sources already pass a C++23 syntax check unchanged** (§5.2). The language
  level can move at once; the idioms then follow mechanically.
* The architecture (interfaces, implementations, state vector and observers, auto-derivatives, units) is coherent
  and consistently applied. Nothing found here calls for a redesign.

Where it falls short of "a project started today", in rough order of weight:

1. **Idiom**: `boost::shared_ptr` everywhere, raw `new` into smart pointers, no `override`, stream-built exceptions,
   macros where the language now has features (§6).
2. **Three hand-maintained descriptions of every class**: the header, the SWIG `.i` file, and a Lua registration
   block. The Lua one is dead code in the normal build (§7).
3. **Build, packaging, environment files and CI** are stale and disagree with each other and with the environment
   actually used (§9).
4. **No tooling**: no formatter, no linter, no sanitizer build, no coverage number, no CI that runs tests (§9, §10).
5. **Old foundations kept on purpose** elsewhere (Boost.Serialization, Blitz, Boost.Test, GSL): the same trade the
   skeleton and geocal made, and it applies here with more force (§8).

Five defects turned up along the way, three confirmed by running them (§4). One is not about code quality and
needs attention now: **a GitHub Actions workflow prints a personal access token into the job log** (§4.1).

## 2. What was looked at

| Check | Result |
|---|---|
| Reference documents | skeleton: `CLAUDE.md`, `modernization_ideas.md` (all, incl. §10–§11 on framework), `implementation_plan.md` §0, §2.3, §2.4, `code_review_2026-11-09_fresh_look.md` §1–§3. geocal: `cpp_modernization_and_library_plan.md` header, §0, branch strategy, §1, §3.1, §7, §8, §10; `CODE_QUALITY_ANALYSIS.md` outline |
| Source read | Core support classes (`GenericObject`, `Printable`, `Exception`, `Observer`, `AutoDerivative`, `ArrayAd`), one implementation class end to end (`PressureSigma`: `.h`, `.cc`, `.i`), Blitz serialization, the generated RT interfaces by sampling, all CMake files at top level, `lib/`, `thirdparty/`, `bindings/python/`, the packaging and CI files |
| Counts | `grep` token counts over tracked `lib/**/*.{h,cc}`, generated RT interface files excluded: 656 source files (74.9k lines) and 192 test files (25.0k lines). Token counts, not semantic analysis |
| Existing debug build log | `../framework-build/build_conda_debug/ninja_build.log` (full build, 598 steps, gcc 16.2, `-Wall -Wextra` from conda's debug flags, `-std=gnu++14`) |
| Experiment: C++23 | Every `lib/` source and test (481 files) recompiled with `-fsyntax-only -std=gnu++23`, same flags otherwise, output to a scratch directory |
| Experiments from Python | Three probes against the installed debug build (§4) |

**Not done:** the C++ and Python test suites were not run (the build directories hold no ctest results), coverage
was not measured, clang-tidy was not run, C++17 and C++20 were not checked separately, the Fortran and the Lua
configuration files were not reviewed, and performance was not measured.

## 3. Size and shape

| | |
|---|---|
| Hand-written C++ in `lib/` | 656 files, 74.9k lines; about 376 classes |
| C++ tests | 192 files, 25.0k lines; 635 test cases in 208 suites (one ctest per suite) |
| Generated C++ RT interfaces (`*_interface*.{h,cc}`) | about 42k lines; the generator is not in the repository (§7.3) |
| Fortran in `lib/` | 42 files, 65k lines (the Fortran side of those interfaces, plus a few solvers) |
| SWIG | 302 `.i` files, 18.7k lines; about 520 class declarations, 51 directors, 1,380 `%python_attribute`, 257 `%pickle_serialization`, 52 classes with two or more bases |
| Python | 58 files, 7.9k lines in `refractor.framework`; 27 test files, 67 test functions |
| Lua | 3.1k lines in `lib/Lua`, 543 `REGISTER_LUA` blocks in 146 files, 13 `.lua` files |
| Vendored `thirdparty/` | LIDORT 3.8, VLIDORT 2.8, 2stream, a Blitz tarball, Lua, luabind (15 MB) |
| Test data | 305 MB in `test/unit/data`, plus the ABSCO tables kept outside the repository |

## 4. Defects found

"Confirmed" means reproduced today against the installed debug build.

### 4.1 The downstream-trigger workflow leaks its token (not a code issue; act on it first)

`.github/workflows/trigger-downstream.yml` (added 2026-07-09) ends with:

```
echo ${{ secrets.DOWNSTREAM_PAT }} > secrets.txt
cat secrets.txt | base64 | tr 'A-Za-z' 'N-ZA-Mn-za-m'
```

On every push to `master` this writes the personal access token to the job log, base64 then ROT13 encoded, which
gets it past GitHub's log masking. Anyone who can read the Actions logs can recover it. It looks like debugging that
was left in. The two lines should go, and **the token should be treated as exposed and rotated**.

### 4.2 Confirmed

| Defect | Evidence |
|---|---|
| **`print` overrides that don't override.** `SpectrumEffect` and `SpectrumEffectImpBase` declare `print(std::ostream&, bool Short_form = false)`; `InstrumentDoppler`, `FluorescenceEffect`, `RamanSiorisEffect` and `Cloud3dEffect` declare `print(std::ostream&)`. That is a different function, so it is never reached through `Printable`. | `str(rf.InstrumentDoppler(1.0, 'm / s'))` gives `'SpectrumEffectImpBase'`. gcc reports it (`-Woverloaded-virtual`, 7 distinct declarations, also `RadiativeTransferImpBase::print`, `CostFuncState::set`, `ProblemState::set`, `CacheInvalidatedObserver::cache_valid_flag`; not all are bugs). `override` would have made each of these a compile error. |
| **Archive write errors are lost.** | `rf.serialize_write('/dev/full', obj)` returns with no error. (A nonexistent directory does raise.) Same code and same bug as geocal (geocal plan §0.2, pass 3; there the `.gz` case with a large archive hangs, not tried here). |
| **`None` for a `shared_ptr` argument kills Python.** | `rf.RelativeHumidity(None, None, pressure)` aborts the process (Boost's `px != 0` assertion in this debug build; a null dereference in a release build). Same as geocal's SWIG bindings. |

### 4.3 Found by the C++23 check

`lib/Implementation/output_hdf_iteration.cc:52`: `subset(data) = 0` is instantiated for
`blitz::Array<std::string, N>`, which constructs a `std::string` from a null pointer. C++23 deletes that
constructor, so this is the one file that fails to compile. The comment above the line says it "WILL die for string
types"; today it would do so at run time.

### 4.4 Inherited from the shared heritage, same code, not re-tested here

The skeleton's reviews confirmed these in code that came from geocal and framework. framework's copies were read
and are unchanged:

* **`"blah"` seed** in `Printable::print_to_string`, `print_parent` and `Exception` (`printable.h`,
  `fp_exception.h`): output shorter than four characters comes out wrong. The Mac OS 10.4 and Ruby comments around it
  are twenty years out of date.
* **`Exception`**: hand-written copy constructor with `catch(...)`, an `ostringstream` member, `what()` that
  rebuilds its text on every call and returns a null pointer on failure, `throw()` specifications, and a vendored
  `boost/backtrace.{hpp,cpp}` (not part of Boost) as a base class.
* **Copying an `Observer` copies its self pointer** (`this_obj = to_ptr(*this)`, no copy constructor), so
  registering the copy registers the original. framework uses observers far more than geocal: 129 `add_observer`
  calls, 34 self-registrations.
* **An observer that registers itself in `load()` is added twice** (`FP_OBSERVER_SERIALIZE`; skeleton plan §0,
  S5).
* **Loading an archive changes the process's working directory** (`DirChange` in
  `swig_rules/lib/serialize_function.cc`).
* **Blitz array serialization.** framework's copy has diverged from the skeleton's: `save` converts with
  `to_c_order`, but `load` resizes the target and reads straight into its storage. If the target is column-major,
  that is the skeleton's "load into a column-major target" scramble. **This matters more here than in geocal**: the
  LIDORT and VLIDORT interface types hold column-major arrays (about 170 uses in each header) and have serialization code. Not
  tested; worth checking early.

## 5. Readiness, measured

### 5.1 Warnings today (gcc 16.2, `-Wall -Wextra`, `-std=gnu++14`, debug build)

| Warning | Count | Where |
|---|---|---|
| `-Wignored-qualifiers` | 2,690 | All in the generated RT interface headers (`const int f()` style accessors) |
| `-Woverloaded-virtual` | 36 (7 declarations) | Hand-written code; §4.2 |
| `-Wcast-function-type`, `-Wconversion-null`, `-Wsign-compare` | 7 | SWIG-generated wrappers and `swig_rules` |

So the hand-written library has **seven warning sites**. That is a real strength, with two caveats. The project
itself sets no warning flags: these come from conda's `DEBUG_CXXFLAGS`, so a release build compiles with none. And
`CMakeLists.txt` adds `-Wno-deprecated-declarations` globally "because luabind uses auto_ptr", which hides every
deprecation warning from Boost, HDF5 and the standard library.

### 5.2 C++23 syntax check

| | |
|---|---|
| Files checked | 481 (`lib/` sources and tests, `swig_rules/lib`) |
| Compile unchanged as `gnu++23` | **480** |
| Fail | 1 (`output_hdf_iteration.cc`, §4.3) |
| New warnings | 45 `-Wunused-but-set-variable` (generated interface tests), 1 `-Wheader-guard` (`boost_rational_serialize_support.h`: the guard's `#define` names a different macro) |

This is syntax only, with deprecation warnings off and the SWIG wrappers not included; it says nothing about
behavior. But it does mean the jump from C++14 to C++23 that the skeleton plan called "bigger" (§2.3) costs almost
nothing in source changes.

## 6. Scorecard

| Area | State | Comment |
|---|---|---|
| Architecture | Good | Interface / implementation split applied consistently; observer-driven state; auto-derivative and unit types used throughout rather than in pockets |
| Documentation in code | Good | Doxygen comment on nearly every class and method; long design notes where they matter (`Observer`, `AutoDerivative`) |
| Consistency | Good | One naming style, one file layout (`foo.h`, `foo.cc`, `foo.i`, `foo_test.cc`), one error-reporting style |
| Warning hygiene | Good | §5.1 |
| Technical debt markers | Low | 6 `TODO`/`FIXME`, no `#if 0`, no `goto` |
| C++ language level | **Dated** | C++14 set in CMake; code is C++03 in style (§7.1) |
| Ownership and memory | Dated but safe | No raw owning pointers to speak of; all `boost::shared_ptr`, mostly built from raw `new` |
| Error handling | Dated | One exception type (good), built by streaming (192 sites), old `Exception` class (§4.4) |
| Class boilerplate | Heavy | Each class is declared three times and carries serialization and Lua blocks (§7.2) |
| Python bindings | Dated | SWIG, with an old copy of `swig_rules` (§7.2) |
| Lua configuration layer | **Dead code** | Not compiled in the normal build (§7.2) |
| Generated RT interfaces | Weak point | 42k lines of generated code, hand-edited, generator absent (§7.3) |
| Serialization | Dated by necessity | Boost.Serialization, as in the skeleton and geocal |
| Arrays and autodiff | Dated dependency, deep | Blitz is the type of the whole numerical core (§8) |
| C++ tests | Reasonable, unmeasured | 635 cases; coverage unknown (§10) |
| Python tests | Thin | 67 test functions for about 520 wrapped classes |
| Python package | Dated | No type hints, no linter or formatter configuration, `setup.py` (§9) |
| Build (CMake) | Works, old style | Directory-scope settings and variable lists instead of targets (§9) |
| Packaging and environment files | **Stale** | Contradict each other and the real environment (§9) |
| CI | **Absent** | The only workflow triggers a downstream build (and leaks a token) |
| Tooling | **Absent** | No clang-format, clang-tidy, sanitizers, coverage, or check script |
| Repository hygiene | Mixed | Tabs in 411 of 848 files, trailing whitespace in 600; dead files (`.travis.yml`, `Dockerfile`, `configure.sh`, `python.sh`); recipes for other repositories under `conda_recipe/` |

## 7. Where the code is dated

### 7.1 Language and idiom (hand-written `lib/` sources; tests in parentheses where they matter)

| Idiom | Count | What is expected today |
|---|---|---|
| `boost::shared_ptr` | 2,218 in 361 files (+633) | `std::shared_ptr`. `std::shared_ptr`, `unique_ptr`, `std::move`: 0 |
| `boost::make_shared` vs `new` | 89 vs 336 (+72 / +335) | `std::make_shared`; raw `new` only where a constructor is private |
| `const boost::shared_ptr<T>&` parameters | 885 | Fine to keep; noted because the conversion touches them all |
| `virtual` vs `override` | 2,193 vs 12 | `override` on every override, enforced by the compiler or clang-tidy. §4.2 shows what its absence costs |
| Empty `virtual ~X() {}` | 243 | `= default`, or nothing |
| `NULL` / `nullptr` | 27 / 1 | `nullptr`. Some `NULL`s are default arguments of `shared_ptr` type |
| `typedef` / `using` alias | 214 / 2 | `using` |
| `enum` / `enum class` | 18 / 0 | `enum class` |
| `explicit` | 6 | Single-argument constructors are implicit conversions almost everywhere |
| `noexcept` / `throw()` | 1 / 2 | `noexcept` |
| `auto` | 59 in 21 files | More, with care: `auto` on a Blitz expression holds an expression template, not an array (geocal plan §8.4) |
| Range `for` / `BOOST_FOREACH` / index `for(int` | 13 / 104 / 553 | Range `for` for containers; the index loops over Blitz arrays stay |
| `push_back` / `emplace_back` | 314 / 0 | Minor |
| C-style casts `(double)`, `(int)` | 305 in 78 files | `static_cast`; geocal chose to skip this one |
| `const_cast` | 24 in 9 files | Most are GSL and Blitz boundaries; `absco*.cc` repeat the same three |
| `std::endl` | 288 | `'\n'` |
| Include guards / `#pragma once` | 306 / 0 | Either; the skeleton uses `#pragma once` |
| `using namespace` in headers | 5 headers (`blitz`, `H5`) | None in headers |
| `Exception e; e << ...; throw e;` | 192 in 66 files | A format-string constructor with `std::format` and `std::source_location` (the skeleton's `Exception`) |
| `range_check` macros | 185 | A function taking `std::source_location` |
| `UNUSED(x)` macro | throughout | Unnamed parameter or `[[maybe_unused]]` |
| Boost with a direct `std` replacement | `BOOST_FOREACH` 104, `lexical_cast` 43, `function` 28, `regex` 23, `filesystem` 22, `optional` 18, `posix_time`/`gregorian` 18, `bind` 14, `timer`/`chrono` 14, `noncopyable` 11, `array` 9, `any`/`variant` 9 | `std::` equivalents. Small next to geocal's list; none is deep |
| Boost with one or two uses | `spirit`/`phoenix`/`fusion` (1 file), `lambda`, `geometry`, `units` (1 each) | Heavy headers for single uses |
| Raw `malloc`/`free` | 34 in 14 files, 16 in `fp_gsl_matrix.cc` | RAII wrappers around the GSL handles |
| Lambdas | about 19 | Would replace the `boost::bind` sites and the small functor classes (`PointerEqual` in `observer.h`) |
| `[[nodiscard]]`, `constexpr`, `string_view`, `std::optional`, `std::variant`, `std::array`, `static_assert`, concepts, `std::format`, `std::span` | 0 or 1 each | Used where they help |

Smaller things seen while reading:

* `auto_derivative.h` declares overloads of `sqrt`, `log`, `exp`, `pow` and others **inside `namespace std`**. The
  standard doesn't allow that. It works with gcc, and Blitz's lookup is the reason, but it is the kind of thing a
  newer compiler or library can break.
* `AutoDerivative<T>`, the scalar of the auto-derivative system, derives from `Printable`, so each value has a
  virtual base and a vtable pointer, and holds its gradient in a heap-allocated `blitz::Array`. This is a design
  observation, not a finding: nothing was measured.
* Shared mutable statics: `AccumulatedTimer` in `Absorber`, `Aerosol`, `RtAtmosphere` and `RadiativeTransfer`;
  `ConnorSolver::rcond`; `SpurrRt::serialize_full_state`; a function-local cache in `rayleigh_greek_moment.cc`; the
  `Logger` singleton. Harmless for one retrieval per process. They would have to be dealt with before any C++
  threading, as would the Fortran RT codes.
* Copy-paste: `absco_coeff.cc` and `absco_hdf.cc` share about two thirds of their text; `lidort_rt.cc` and
  `vlidort_rt.cc` most of theirs. Not widespread.
* Nine NLLS test problems (`bard_nlls_problem.h`, `rosenbrock2_nlls_problem.h`, ...) live in the production library
  and are wrapped for Python.

### 7.2 Three descriptions of every class

A typical class (`PressureSigma`) is described in `pressure_sigma.h`, again in `pressure_sigma.i` for SWIG, and
again in a `REGISTER_LUA_DERIVED_CLASS` block in the `.cc`, next to its `serialize` template and export macros. The
header is the only one the compiler checks against the code.

* **SWIG.** The `.i` files copy the declarations by hand, so they can drift from the headers without any error.
  `swig_rules/` is an old copy: it differs from geocal's in 7 files and has none of the skeleton's fixes. The
  framework has the hardest binding surface of the three repositories: 51 directors (including `Observer<T>`
  template instances), 52 multi-base classes, 152 virtual-base declarations (`StateVectorObserver` 23, `NLLSProblem`
  13, `NLLSProblemState` 11). The skeleton sized its nanobind design for this, and replaced SWIG entirely.
* **Lua.** The normal build finds no luabind (`LUABIND_LIBRARY-NOTFOUND` in the build cache), so `HAVE_LUA` is
  undefined and none of it compiles: `lib/Lua` (3.1k lines), 2,380 lines of registration blocks in 145 other
  files, the Lua tests, 13 `.lua` files under `input/`, the vendored Lua and luabind, a luabind conda recipe, and
  the global `-Wno-deprecated-declarations` that exists only for luabind. The maintainer has already said this is
  old and not needed (skeleton `modernization_ideas.md` §10.4). It is the largest block of dead code in the tree,
  and it is uncompiled, so it is rotting.
* **Serialization** adds a `friend class boost::serialization::access`, a private default constructor, a
  `serialize` template in the `.cc` and two macros per class (about 495 files). The skeleton hides Boost's name
  behind its own macros but keeps the shape.

### 7.3 The generated RT interfaces

`lidort_interface_*`, `vlidort_interface_*`, `twostream_interface.*`, `first_order_interface.*` and
`spurr_interface_*` are marked "auto-generated": about 42k lines of C++, their `.i` files, and the Fortran side.
Three problems:

* **No generator was found in the repository.** If it exists elsewhere, the repository doesn't say where.
* `twostream_interface.{h,i}` carry 30 `MANUAL CHANGE` marks, so regenerating would lose edits.
* They produce 2,690 of the 2,733 build warnings and set the style floor: one 10,676-line header.

Any modernization either regenerates these (which needs the generator) or treats them as hand-written from now on.
That choice should be made knowingly.

## 8. Third-party libraries

| Library | Use here | Compared with geocal and the skeleton |
|---|---|---|
| Blitz | `Array<` 3,441 uses in 368 files; `ArrayAd` 844; `AutoDerivative` 844; `Range::all` 319; `.reference()` 304; tensor index notation 183; column-major in the RT interfaces | **Keep**, as decided there, and with more reason: the auto-derivative system is built on it. `mdspan` at interfaces must handle Fortran order here |
| Boost.Serialization | About 495 files | Keep (decided there). XML archives are the compatibility concern |
| Boost.Test | 635 cases, shallow use | Keep (decided there) |
| GSL | 412 uses in 26 files: the NLLS solvers, minimizers, sparse matrices, integration | **Differs from geocal**, which is removing GSL. Here it is the core of the solvers; removal would be a project of its own and is not suggested |
| Eigen | 14 uses in 2 files | Present, barely used |
| HDF5 C++ API | 85 uses in 5 files, behind `HdfFile` | Contained. The environment has HDF5 2.2, a major version beyond what the code was written for, with deprecation warnings off |
| LIDORT, VLIDORT, 2stream, first order | Fortran, through the generated interfaces | Vendored copies in `thirdparty/` and conda packages; the normal build uses the conda ones |
| Lua, luabind | §7.2 | Leave behind (decided there) |
| Vendored `boost/backtrace` | Base class of `Exception` | Replace with `std::stacktrace` (the skeleton's choice) |

## 9. Build, packaging, environment, CI

* **CMake** works and has good parts: Ninja builds, one ctest per Boost.Test suite (so the C++ tests already run in
  parallel, which geocal had to plan for), install of a CMake package for downstream repositories. In style it is
  CMake 3.12 of 2018: `include_directories` and `add_definitions` at directory scope, source lists passed up
  through `PARENT_SCOPE` variables, compiler IDs forced into the cache, ten hand-written `Find*.cmake` modules (two,
  for NumPy and Eigen, are no longer needed), no `compile_commands.json`, no project-owned warning flags, no
  sanitizer or coverage option. The Python package is not an editable install, so every Python edit needs
  `ninja install`.
* **The files that describe the environment are wrong.** `environment.yml` asks for `python<3.9` and `swig<4.0`
  from the `defaults` channel, while `bindings/python/CMakeLists.txt` requires SWIG 4.0.2 or newer and the
  environment actually used (pixi, from `../refractor-build-supplement`) has Python 3.13, SWIG 4.5.1, gcc 16.2, Boost
  1.92 and HDF5 2.2. `Dockerfile` builds from that `environment.yml`. `.travis.yml` targets Ubuntu Trusty with
  gcc 4.8 and Python 3.6. `configure.sh` and `python.sh` are the legacy venv path. A new developer reading the
  repository would be misled by every one of them; `AGENTS.md` is the only accurate description.
* **Packaging.** Two `setup.py` files, both `version='1.0.0'` while CMake says 8.0.0. Runtime requirements include
  `future`, `six`, `pytest` and `setuptools`. No `pyproject.toml`. `conda_recipe/` holds recipes for other
  repositories (`refractor-oco`, `refractor-cris`, `refractor-omps-nm`) and for tools (`ninja-build`, `ptpython`).
* **CI.** Nothing builds or tests the code on a push. The one workflow is §4.1.
* **Tooling.** No `.clang-format`, `.clang-tidy`, `.editorconfig`, ruff or mypy configuration. The skeleton has
  all of these plus a strict warning set on three compilers, sanitizer builds, golden archives, an API snapshot and
  one `check_all.sh`; none exists here yet.

## 10. Tests

* **C++**: 635 cases in 208 suites, run as one ctest per suite. Heavy use of comparison against stored expected
  results (about 900 references to expected-data readers) and of `BOOST_CHECK_MATRIX_CLOSE` (928), so the numerical
  core is pinned by regression data. 174 of the 317 library `.cc` files have no `_test.cc` beside them; many are
  covered indirectly, but **nobody knows the coverage number**. geocal measured 57% before its test expansion and
  found about 100 library bugs raising it; there is no reason to expect framework to be very different.
* Many tests need the full ABSCO tables, and the long ones are off unless an environment variable is set, so a
  default run exercises less than the suite contains.
* **Python**: 67 test functions for a wrapped API of about 520 classes and 1,380 properties. The Python
  configuration layer (factory, creators, executor: most of the 7.9k lines) has few direct tests.
* **Failure paths** are thin in both (21 `BOOST_CHECK_THROW`), which is where the skeleton's reviews found most of
  their bugs, and where §4.2's two boundary bugs sit.
* No golden-archive test guards the XML archive format. The skeleton's experience is that this is the check that
  makes the `std::shared_ptr` and serialization changes safe.

## 11. Python package

7.9k lines, clear structure (`config`, `factory`, `executor`, `output`, `input`, `director`). 3 of 456 functions
have a return annotation. No formatter or linter is configured. `swig_shelve.py` is the same file the skeleton
found the most defects in and has now deprecated in part (the sqlite shelve). `version_util.py` still has
`from __future__ import print_function`. The SWIG module gives no type stubs, so nothing checks Python calls into
C++.

## 12. How framework differs from geocal and the skeleton

What carries over unchanged from decisions already made there: C++23 with gcc 14 as the floor; `std::shared_ptr`
with no Boost pointer support kept; Boost to `std` where there is a direct equivalent; keep Boost.Serialization,
Blitz and Boost.Test; nanobind in place of SWIG, with `GenericObject : enable_shared_from_this`, the type registry
and the forked `shared_ptr` caster; the aliasing-constructor `this_obj` for observers; clang-format; `mdspan` for
buffers at interfaces; CMake stays for framework; Lua is left behind.

What is different here, and so is not answered by the other two:

| Topic | framework |
|---|---|
| Language jump | C++14 to C++23, not 17 to 23. Measured cost: one file (§5.2) |
| Auto-derivatives | `AutoDerivative`, `ArrayAd` and the `std`-namespace overloads have no counterpart in the skeleton's samples |
| Fortran | Column-major arrays, the generated interfaces and their missing generator (§7.3) |
| GSL | Core here; being removed in geocal |
| Observers | Central (`StateVector`, 129 registrations), serialized, and the subject of two inherited bugs |
| Binding surface | 51 directors, 52 multi-base classes, 152 virtual bases: several times geocal's |
| Lua | A whole dead layer to delete; geocal has nothing like it |
| Downstream | Instrument repositories build against the installed headers, `.i` files and CMake package, and the MUSES stack is built by `../refractor-build-supplement`. An API break here lands on all of them |
| Build | CMake; the skeleton's CMake file is a reference, not a drop-in |
| Starting tooling | None; geocal already had autotools checks and now has formatting and lint |

## 13. Questions the evaluation raises

Not a plan, only the things a plan would need answered:

1. Where is the generator for the RT interface files, and are those files to be regenerated or adopted as source?
2. Can the Lua layer be deleted outright, including `input/**/*.lua` and the vendored Lua and luabind?
3. Do `thirdparty/` LIDORT, VLIDORT, 2stream and Blitz still need to be in the repository, given the conda packages?
4. Which downstream repositories must keep building during the work, and is a maintenance branch (geocal's
   `maintain_1.28` pattern) wanted for them?
5. Which XML archives matter here, for the golden-archive corpus?
6. Should the stale files (`environment.yml`, `Dockerfile`, `.travis.yml`, `configure.sh`, `python.sh`,
   `requirements.txt`) be fixed or removed?
7. Is test expansion wanted before the conversion, as geocal did with its Phase T?

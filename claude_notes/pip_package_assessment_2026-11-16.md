# framework as a pip-installable Python package: assessment

**Date:** 2026-11-16. **Status:** accepted the same day: level A and the optional C++ SDK (§6a) are in the
modernization plan (its §0 and §16); level B was undecided then. **Changed 2026-11-17 (§9):** the wheel is to
be explored as a second target, and the SDK goes inside the Python package. No code changed. The plan is the
authority where the two differ.
**Question:** can framework become a Python package with a C++ back end (like numpy or scipy), installed with
`pip install`, instead of a C++ library that also has Python bindings (geocal's shape)?

## 1. Short answer

Yes, and it fits framework better than it would fit geocal. There are two levels, and they differ a lot in cost:

| Level | What it means | Cost | Opinion |
|---|---|---|---|
| **A. pip-built** | `pip install .` in an environment that already has the compilers and libraries (the pixi env). pip drives CMake through `scikit-build-core`; the result is a normal Python package with its `.so` files inside it | About a week, most of it folded into F1 step 12 and F5 | Do it |
| **B. Self-contained wheel** | `pip install refractor-framework` on a bare Linux machine, no conda, no compiler. Every native library is copied into the wheel | One to two more weeks for Linux x86_64, plus upkeep at every release | Only if there are users outside conda; keep it possible |

Level A is nearly all build work. Level B is where the real obstacles are (§4).

## 2. Why it fits

Facts read from the repository and the environment on 2026-11-16:

* **Nobody uses `librefractor.so` from C++.** refractor-muses has no compiled code against framework (plan
  §3.3), old instrument repositories need not build against `develop_9_0` (plan §0), and nothing else under
  `$MUSES_DIR` has `find_package(Refractor)`. The only C++ users are framework's own `test_all` and the Lua
  compile check. The 359 installed headers, `cmake/RefractorConfig.cmake` and `share/refractor/swig` serve no
  one today; the plan already drops the last (§6.8).
* **Every user comes in through `import refractor.framework`** (73 files in refractor-muses).
* **The plan is already rewriting the pieces involved**: `pyproject.toml` replaces `setup.py` (F1 step 12), the
  binding build is rewritten for nanobind (F5 step 6, §6.8), stale files in `site-packages/refractor/` are to
  be cleaned (F5 step 6).
* "Moving off CMake" is a non-goal of the plan, and this keeps it: `scikit-build-core` is a thin PEP 517
  front end that runs the existing CMake build.

## 3. What changes for level A

### Build and install

1. `pyproject.toml` at the top of the repository with `build-backend = "scikit_build_core.build"`. The version
   is read from CMake's `REFRACTOR_MAJOR_VERSION` by scikit-build-core's regex provider, which settles the
   "one place for the version" choice left open in F1 step 12.
2. **Install layout.** Today the install writes into the prefix: `lib/librefractor.so`, `include/refractor/`,
   `cmake/`, `etc/refractor/{input,template,config}`, `setup_fp_env.sh`, `bin/`, and the package in
   `site-packages`. As a package everything goes under `site-packages/refractor/framework*/`:
   the extension module, `librefractor.so` next to it (or linked statically into it, see 4), and the data.
3. **RPATH** becomes `$ORIGIN` for the extension to find `librefractor.so`. The third-party libraries are
   still found in the env's `lib/` (pip-built in conda keeps the env RPATH, as it does today).
4. **One `.so` or two.** `test_all` needs the library without Python, so keep `librefractor` as a CMake
   target. Simplest: keep it shared and install it inside the package. Static linking into the extension is
   possible later (it helps level B) but director serialization needs default visibility (plan F5 step 6), so
   it is not free; don't start there.
5. **A switch for what is built.** A wheel build wants only the library, the extension and the data.
   `test_all`, the docs and the Lua check stay in the developer build directory. This is one CMake option
   (`SKBUILD` is defined when pip drives the build).
6. `bin/*.py` (three scripts) become `[project.scripts]` entry points.
7. `setup_fp_env.sh` and the conda activate script go away: nothing is left for them to set (see data below).
   `LD_LIBRARY_PATH` is not needed already, given the RPATH.

### Code changes (small, but not zero)

1. **Data lookup.** `input/` (87 MB: `common` 78 MB, `cross_sections` 9 MB) is found through
   `REFRACTOR_INPUT_PATH`, set by `setup_fp_env.sh`. Only 9 lines mention it; the Python side is two places
   (`input/paths.py`, `factory/creator/absorber.py`). Change the default to the package's own data directory
   (`importlib.resources`), keeping the environment variable as an override. No C++ library code reads these
   variables (only the test fixture does).
2. **ABSCO stays external.** GBs, distributed separately, passed by path. Unchanged, but with
   `setup_fp_env.sh` gone, `abscodir` is purely a test setting.
3. **Stale-file problem goes away.** A pip install has a `dist-info` record, so uninstall and upgrade are
   exact. This replaces `rm $(cat install_manifest.txt)` and the F5 "remove the old directory first" steps.
   It does **not** fix the conda-package-plus-source-build overlap in one prefix (`AGENTS.md`); that stays
   until the supplement's recipe and the dev install are the same kind of install (below).

### Developer workflow and the supplement

* The build directory with `ninja all && ninja test_all` stays as it is for C++ work. `ninja install` can stay
  as a thin wrapper around `pip install --no-deps --no-build-isolation .`, or stay a plain CMake install into
  the same layout. Python tests keep running against the installed package (plan §0), unchanged.
* pip builds in a fresh temporary directory by default: a full rebuild, ~10 minutes. Set
  `build-dir` in `[tool.scikit-build]` to reuse a directory, or keep `ninja install` for day-to-day use.
* The supplement's recipe becomes `pip install . --no-deps --no-build-isolation` plus the test run, the usual
  conda shape for a Python package. The `sed` on `RefractorTargets.cmake` and the activate scripts are deleted.
  `scikit-build-core` is added to the env (not there today).
* The C++ unit tests are not part of a pip install. The recipe still runs them from a CMake build, or runs
  only the Python tests on the installed package. That is a choice for the maintainer.

### What is lost

* The C++ SDK (headers, CMake config). Can be kept as an optional CMake install component if wanted; nothing
  uses it now. This is the one real change of stance versus geocal, and it is already implied by §0's
  "old instrument repositories need not build".
* Lua: unaffected, it is a compile check in its own build (§15).

## 4. What level B (a self-contained wheel) adds

`auditwheel repair` copies every non-system library into the wheel. `librefractor.so` needs: libgfortran, GSL,
OpenBLAS, HDF5 C++, four Boost libraries, LIDORT, VLIDORT, 2stream, libstdc++. The obstacles, hardest first:

1. **gcc 16 against manylinux.** The floor is gcc 16 (plan §0); manylinux images ship gcc 14 at best, and
   auditwheel rejects a wheel whose `libstdc++` symbols are newer than the tag allows. Ways out: link
   `libstdc++` and `libgfortran` statically (works best with one `.so`, item 4 above), or build with the conda
   compilers and accept a recent `manylinux_2_xx` tag after checking what auditwheel says. Not tried; this is
   the item that needs a prototype before promising level B.
2. **Building the dependencies for the wheel.** LIDORT, VLIDORT, 2stream and first order have no pip form.
   Either the wheel build compiles them from `thirdparty/` (which then stops being "kept revivable, not
   tested" and becomes a maintained build path), or the wheel is built inside the pixi env from the conda
   libraries and repaired from there. The second is much cheaper and is what I would do.
3. **Licence.** LIDORT 3.8's sources state GPL v3 (read in `thirdparty/lidort-3.8/lidort_def/*.f90`).
   framework's own licence is Caltech's. Linking at a user's site and redistributing one binary that contains
   both are different things; a public wheel with LIDORT inside needs a licence answer from JPL first. The same
   question exists for the conda package only if that is distributed outside JPL.
4. **Duplicate libraries in one process.** The wheel's private HDF5 and OpenBLAS sit beside h5py's, netCDF4's
   and numpy's copies. This normally works (names are mangled by auditwheel) as long as no HDF5 handle crosses
   between copies; BLAS thread pools multiply (the plan already pins BLAS threads for tests).
5. **Size.** Library 49 MB + bindings (78 MB under SWIG, smaller under nanobind) + 87 MB of `input/`. PyPI's
   default limit is 100 MB per file. Split the data into a second package (`refractor-framework-data`) or ask
   for a limit increase. Irrelevant for a JPL-internal index.
6. **Wheel count.** nanobind supports the stable ABI from Python 3.12, and the floor is 3.13, so one wheel per
   platform. Linux x86_64 only; macOS is best effort (§0) and would roughly double the work.
7. **A source distribution is not useful to outsiders**: it needs gcc 16, gfortran and ten libraries. Level B
   means binary wheels or nothing.

## 5. Opinion

* **Level A: a good idea, do it.** It matches how the code is really used, deletes more than it adds
  (`setup_fp_env.sh`, activate scripts, the header and CMake-config installs, manifest-based uninstall), gives
  clean upgrades, and makes the conda recipe ordinary. The cost is low because F1 and F5 already rewrite these
  files. The main care needed is not to slow the edit-build-test loop (keep the build directory workflow).
* **Level B: worth doing only for a reason.** If the audience is MUSES and JPL users on conda, a wheel adds
  release work and the licence question for no gain; conda already delivers binaries. If the aim is outside
  users (`pip install` into a plain venv, a notebook, a class), it is realistic for Linux x86_64. numpy and
  scipy are the right comparison in kind but they carry one bundled library; this is closer to h5py or
  netCDF4 with Fortran added.
* Level A done properly (everything inside the package, data found without environment variables, one switch
  for a library-only build) is exactly the preparation level B needs, so B can be decided later at little
  extra cost.

## 6. Where it would go in the plan (if accepted)

* **F1 step 12**: `pyproject.toml` with the scikit-build-core backend instead of a metadata-only one; version
  from CMake; `scikit-build-core` into the env through the supplement.
* **F1 (new step)**: data lookup by package location with `REFRACTOR_INPUT_PATH` as override; entry points.
* **F5 step 6 and §6.8**: write the nanobind CMake for the in-package layout from the start (`$ORIGIN`,
  `librefractor.so` inside the package, no header/CMake-config install, no `setup_fp_env.sh`). Doing the
  layout change under SWIG first would be work F5 throws away.
* **Supplement**: recipe to `pip install .`, after F5.
* **F8 (optional)**: level B prototype: build a wheel in the pixi env, `auditwheel repair`, install in a bare
  `python:3.13` container, run the Python tests. Preceded by the licence answer.
* Release notes: `setup_fp_env.sh`, the headers and `RefractorConfig.cmake` no longer installed.

## 6a. Keeping an optional C++ SDK (added 2026-11-16, second question)

The maintainer's reason: Python may not stay the favoured language, and a core usable from C++ is the hedge.

**What gives that protection is the source, not the install.** It holds as long as `librefractor` builds and
is tested without Python (plan §6.8 already says it "stays free of Python"; `test_all` proves it at every
build) and function does not move into Python-only code. An installed SDK adds one thing on top: a second
project can compile against framework without framework's source tree. That is cheap to keep.

**What the SDK is.** Three things, all existing today: the headers (`include/refractor`, 359 files), the
library, and a CMake package so `find_package(Refractor)` works.

**Work to keep it, as a CMake install component (`COMPONENT sdk`, option `REFRACTOR_INSTALL_SDK`):**

1. **Two install layouts from one build.** A plain CMake install (developer build, conda recipe) puts the
   library in `<prefix>/lib`, headers in `include/`, config in `lib/cmake/Refractor`, as now. A pip build
   puts the library inside the package and skips the SDK. One variable for the library destination and the
   extension's RPATH; this switch is needed for level A anyway.
2. **Repair the CMake package; it is not really usable now.** Read from the installed files:
   * `RefractorTargets.cmake` holds absolute paths of the build machine (`/data2/.../libgsl.so`, and the
     build directory's `_swig_wrap.so`); the conda recipe patches it with `sed`.
   * It names targets (`hdf5-shared`, `Boost::regex`) without any `find_dependency`, so a consumer must find
     them first and in the right way.
   * The `refractor` target carries no include directory, language level or flags; consumers get variables
     (`REFRACTOR_INCLUDE_DIRS`) and a `link_directories` call.
   The fix is the standard one: `target_include_directories` with `BUILD_INTERFACE`/`INSTALL_INTERFACE`,
   `target_compile_features(cxx_std_23)`, imported targets for the dependencies, a namespaced
   `Refractor::refractor`, `find_dependency` in the config, the Python extension out of the export set.
   F1's "CMake targets" step does most of this for the build itself.
3. **A consumer test**, so it can't rot unseen (plan §1 rule 4): a ten-line project under `test/sdk_consumer/`
   that does `find_package(Refractor)`, builds one small program against the installed prefix and runs it.
   Run by `ci_local.sh`. Without it the SDK would be in the state it is in today: installed, and unknown.
4. **Header hygiene**: installed headers must not include Python or nanobind headers. True today for `lib/`;
   the nanobind binding headers and the Python-facing part of the rules library stay out of the install.

**Cost:** one to two days on top of level A, most of it item 2, which F1 wants anyway. Upkeep is the consumer
test. It does not conflict with level A.

**Limits to state plainly:**

* **It is not a stable ABI.** Blitz, Boost.Serialization and `std::shared_ptr` are in the headers, so a
  consumer needs the same compiler, standard and library versions: in practice the same conda environment.
  That is the normal position of a C++ library delivered by conda, and is what geocal has.
* **It belongs to the conda and source installs, not to a level B wheel.** A manylinux wheel with a
  statically linked `libstdc++` is not something to compile C++ against. (Headers can be shipped inside a
  wheel, as numpy and pyarrow do with `get_include()`, but only pyarrow-style care makes that usable; not
  worth it here.)
* **The C++ core is not the whole product today.** Configuration lives in Python: the factory and creators
  (7.9k lines) replaced the Lua configuration, and refractor-muses implements about 33 subclasses of C++
  bases in Python. A C++-only user gets the classes and builds the object graph by hand (as the C++ tests
  do from serialized fixtures). If the hedge matters, the rule that serves it is "new physics and numerics
  go in C++; Python holds configuration and glue", and it costs nothing to adopt now.

**Opinion:** keep it. It is cheap, the repair work is already wanted, and with the consumer test it is honest.

## 7. Questions for the maintainer, and the answers (2026-11-16)

1. Who is level B for? **No self-contained wheel for now; possibly later.** It stays a packaging-only change
   (plan §16.5).
2. C++ SDK: **keep it, as an optional install component** (§6a).
3. Should the conda recipe keep running the C++ unit tests? **Yes.**
4. JPL's position on shipping LIDORT/VLIDORT (GPL v3) binaries in a public wheel: not needed until a wheel is
   wanted.
5. The rule "numerics in C++, configuration in Python" suggested in §6a: **no.** The rule is "C++ for
   performance where needed"; physics in Python is fine and often ideal. That such code is missing for a C++
   user is accepted until there is one. §6a's last limit and its closing suggestion are superseded by this.

## 8. A JPL-internal self-contained wheel instead of the conda package (third question, 2026-11-16)

**Status:** explored, not decided. Nothing in the plan is changed by this section.

The idea: deliver framework inside JPL as one self-contained wheel (level B, LIDORT/VLIDORT/2stream copied
in), and by staying internal put off the question of redistributing the GPL v3 RT codes.

### 8.1 Tried

The installed SWIG build from `muses-env` (gcc 16.2, Release) was made into a relocatable bundle by hand, the
way `auditwheel repair` would: `refractor/framework`, `refractor/framework_swig`, and beside them a
`refractor_framework.libs/` holding `librefractor.so` and its whole closure (38 libraries), every RPATH set to
`$ORIGIN` with `patchelf`, the `libpython` dependency removed. It was then run in
`python:3.13-slim-bookworm` (glibc 2.36, gcc 12 `libstdc++`, no conda, no compiler) with pip's numpy, h5py,
scipy, netCDF4, matplotlib and jsonpickle.

| Variant | Result |
|---|---|
| Bundled `libstdc++.so.6` under its own name, numpy/h5py imported first | **Fails**: the system `libstdc++` (loaded by numpy) is already in the process under that soname, ours is never loaded: `CXXABI_1.3.15 not found` |
| Same, framework imported first | Works, but depends on import order, so not usable |
| Bundled `libstdc++` renamed (`libstdc++-rf16.so.6`, `patchelf --replace-needed` in every bundled library) | **Works** in either order. Two `libstdc++` in the process |

"Works" means: `import refractor.framework`, `HdfFile` opens a file from `input/` with h5py's and netCDF4's own
HDF5 copies loaded in the same process (three HDF5 libraries), a C++ exception arrives as a Python
`RuntimeError`, unit conversion runs. **Not run:** the Python test suite, and nothing that calls LIDORT.

Facts found:

* glibc is not the obstacle. conda's compilers build against a glibc 2.28 sysroot; the library needs
  `GLIBC_2.22`, LIDORT `GLIBC_2.27`. That is the `manylinux_2_28` floor (RHEL 8 and later).
* `libstdc++` is the obstacle, as §4 item 1 guessed. `auditwheel` never copies `libstdc++`, so the repair step
  is ours: either the rename above (a short script after `auditwheel repair`, or instead of it), or a static
  `libstdc++` (`libstdc++.a` and `libgfortran.a` are in the env under `lib/gcc/x86_64-conda-linux-gnu/16.2.0/`).
  The rename is proven by the test and needs no change to the build; static is tidier and wants one `.so`.
* `libgsl` needs `libcblas.so.3`, which in conda is a link to OpenBLAS that `ldd` does not list. A repair step
  has to add it.
* conda-forge's HDF5 2.2 brings `libaws-c-*` (10 libraries), `libs2n` and `libcrypto` for its S3 driver. They
  come into the wheel. A private `libcrypto` is something to keep patched; an HDF5 built without ROS3 for the
  wheel would avoid it.
* Size, uncompressed: libraries 154 MB (`librefractor` 49, OpenBLAS 42, `libstdc++` 24, `libgfortran` 11),
  SWIG bindings 87 MB, data 82 MB.
* Python dependencies have to be declared: `import refractor.framework` needs matplotlib and jsonpickle at
  import time (`plot.py` is star-imported).

### 8.2 What it means for the pixi environment

pixi is not the alternative to a wheel: it installs wheels (`[pypi-dependencies]`, from a path, a URL or an
index; the supplement's `linux/pixi.toml` already has that table). The choice is **conda package or wheel,
both consumed by pixi**.

* The rest of the MUSES stack stays conda (`py-retrieve`, `muses-oss`, `muses-vlidort`, `muses-rrs`, ...), so
  a framework wheel does not take conda out of a MUSES user's life.
* The conda `refractor-muses` package depends on the conda `refractor-framework` package, and a conda package
  cannot depend on a PyPI one. Either refractor-muses becomes a pip package too (it has no compiled code
  against framework), or its recipe drops the dependency and the environment file carries it.
* In the conda env the wheel's private libraries sit beside conda's (a second OpenBLAS, HDF5, Boost,
  `libstdc++` 16 twice). Expected to work, by the container test; to be confirmed with the MUSES tests.

### 8.3 For and against, against the conda package

For the wheel:

* One file that installs into any Python >= 3.13 on glibc >= 2.28: venv, uv, pixi, conda, a container, a
  notebook. No channel to serve; a release asset on the JPL GitHub is enough.
* Not tied to conda-forge's pins. The conda package is built for one Boost, HDF5, numpy and Python
  (`np23py313`) and must be rebuilt at each migration; the wheel carries its libraries. Under nanobind's
  stable ABI it is one wheel for all Python versions (under SWIG, one per version).
* Ends the "conda package and source build in one prefix" overlap (`AGENTS.md`): pip owns the files.
* The same LIDORT, BLAS and HDF5 binaries wherever it runs.

Against:

* A repair step of our own to maintain (the `libstdc++` rename or static link, the `libcblas` alias), with a
  bare-container test in `ci_local.sh` to keep it honest.
* Bundled libraries are frozen until the next wheel, `libcrypto` included.
* Duplicate native libraries in one process: memory, and BLAS thread pools multiply.
* No C++ SDK in it (8.4).
* The refractor-muses dependency chain has to change (8.2).
* Linux x86_64 only. The supplement's channel also has `osx-arm64`; a macOS wheel is the same work again
  with `delocate`.
* If the conda package is kept as well, there are two delivery forms to release and test.

### 8.4 The C++ SDK

Separate, as §6a and plan §16.3 already say. A wheel with a private `libstdc++` is not something to compile
C++ against. The SDK stays with the prefix install (`cmake --install`, `COMPONENT sdk`) from source in an
environment with the toolchain, tested by the consumer test. If the conda package were dropped, that source
install would be the only SDK form; with no C++ users that is acceptable.

### 8.5 LIDORT and VLIDORT

* Staying inside JPL is what puts the licence question off, **for the conda package just as much as for a
  wheel**. The supplement already has `lidort`, `lidort-twostream` and `vlidort` recipes (marked
  `GPL-3.0-only`) in the internal channel. The format is not what avoids the question.
* What the wheel changes: it needs no *separate* LIDORT package on the installing side. The wheel build still
  needs the libraries, most cheaply from those conda packages in the pixi env.
* For a later public release the two forms differ the other way: conda keeps the GPL codes as separate
  packages, so a BSD framework package can be published with the RT codes obtained separately; a wheel is one
  binary holding both. A wheel that is right for JPL now is the wrong form to publish later without the
  licence answer.
* Where "internal" ends (Caltech, NASA centres, contractors, university partners) is a question for JPL, not
  one this note can answer.

### 8.6 Opinion

Feasible, and cheaper than §4 feared: a working bundle of the existing build needed only `patchelf` and no rebuild.
It is a reasonable short and middle term choice **if someone at JPL uses framework outside the MUSES conda
environment, or if the rebuilds forced by conda-forge pins are a real burden**. If every user is inside the
MUSES pixi env, the wheel replaces a delivery that works with one that needs its own repair step, and the gain
is small.

Order of work either way: level A first (the in-package layout, F1 and F5 step 6a), since the wheel is that
build plus the repair step. Then the wheel is days: build in the pixi env, repair, test in a bare container.
Doing it before nanobind is possible but gives a `cp313`-only wheel with 87 MB of SWIG bindings.

Questions: (1) is there a JPL user outside the MUSES env; (2) would the wheel replace the conda package or sit
beside it; (3) is refractor-muses free to become a pip package.

## 9. Three targets, and the SDK inside the package (fourth question, 2026-11-17)

**Status:** decided; in the plan (§0, §16.1, §16.3, §16.5, F5 step 6a, F7). This supersedes §6a item 1
("two install layouts"), §6a's "not worth it here" on shipping headers in the package, and the open state
of §8.

The question: support both ways of distributing for a while (the pip and conda form, and the wheel), as
separate targets; and is the SDK always part of the pip form, or a target of its own?

* **Three targets from one build**: pip (also what the conda recipe makes), wheel (the pip build without
  the SDK, plus the repair of §8.1), and the SDK as an install component, on by default. scikit-build-core's
  `install.components` setting selects components per build (from memory; to be checked in the skeleton's
  P10).
* **The SDK is always in the pip form**, not a separate package: the headers are 3.3 MB, they are only valid
  with the exact library build, and pip cannot add a component to an installed package, so a separate target
  would be a second distribution with a version pin. Never in the wheel (§8.4).
* **The SDK is inside the Python package** (`refractor/framework/{include,lib,lib/cmake/Refractor}`), as
  pyarrow and torch do. The package directory is then a CMake prefix and one layout serves pip, conda, the
  wheel and `ninja install`. Found by `python -m refractor.framework --cmakedir` (and `get_cmake_dir()`),
  and by a `cmake.prefix` entry point for consumers built with scikit-build-core. A redirect stub in
  `<env>/lib/cmake/Refractor`, for plain CMake with no hint, is left until someone asks.
* **Timing**: not needed before the plan is complete. The layout and discovery come with the nanobind
  CMake (F5 step 6a); the wheel target is the last part of F7.
* Still open (plan Q24): which form is kept once both exist.

## 10. The wheel: `libstdc++` and size, options (fifth question, 2026-11-17)

**Status:** explored, nothing decided. The plan is not changed by this section.

Measured on the installed Release SWIG build in `muses-env` (gcc 16.2, `libstdc++.so.6.0.36`).

### 10.1 Which gcc can make a wheel that uses the system's `libstdc++`

The compiler version is not what decides it. What decides it is the newest `GLIBCXX_` and `CXXABI_`
symbol version the binaries ask for, against what the target system's `libstdc++` has. `auditwheel` checks
exactly this against a table per tag (read from its `manylinux-policy.json` on 2026-11-17):

| Tag | Systems | `GLIBCXX` up to | `CXXABI` up to | Runtime of |
|---|---|---|---|---|
| `manylinux_2_28` | RHEL 8 and later | 3.4.24 | 1.3.11 | gcc 7 |
| `manylinux_2_34` | RHEL 9, Ubuntu 22.04 | 3.4.29 | 1.3.13 | gcc 11 |
| `manylinux_2_39` | RHEL 10, Ubuntu 24.04, Debian 13 | 3.4.33 | 1.3.15 | gcc 14 |
| `manylinux_2_42` | newest distributions | 3.4.34 | 1.3.15 | gcc 15 |

What the build asks for:

| Library | `GLIBCXX` | `CXXABI` | Note |
|---|---|---|---|
| `librefractor.so`, `_swig_wrap.so` | 3.4.26 | 1.3.15 | Three symbols in all: two `stringstream` constructors (gcc 9) and `__cxa_call_terminate`, which gcc 14 and later emit themselves |
| conda-forge's Boost (serialization, thread, filesystem, timer) | 3.4.32 | 1.3.15 | Built by conda-forge with gcc 14 |
| conda-forge's `libhdf5_cpp` | 3.4.21 | 1.3.15 | |

* **The gcc 16 conda build as it is fits `manylinux_2_39` with no `libstdc++` in the wheel.** Not tried in
  a container. It would not run on RHEL 8 or 9.
* **The official manylinux images have gcc 14 at most** (`2_28`, `2_34` and `2_39` alike, their README of
  2026-11-17). On the RHEL 8 and 9 images that gcc 14 is Red Hat's toolset, whose `libstdc++` is the
  system's old shared library plus a static part for everything newer, so its output runs on the system
  library and passes `manylinux_2_28`. That is how other projects build modern C++ without shipping
  `libstdc++`. gcc 16 that way waits for Red Hat to ship a gcc 16 toolset. A build there also means
  building Boost, HDF5, GSL and the RT codes in the image; conda's are not usable.
* conda's gcc has no such split library. With conda's gcc 13 our own two libraries would ask for gcc 9's
  runtime only, but conda-forge's Boost and HDF5 would still ask for gcc 14's.
* The numbers are for today's code. C++23 library use may add symbols; `auditwheel` reports it if so.

So: RHEL 8 or 9 as a target with gcc 16 means carrying `libstdc++` (renamed, §8.1) or linking it
statically. RHEL 10, Ubuntu 24.04 or Debian 13 as the oldest target means nothing has to be carried.
Stripped, the carried `libstdc++` is 2.8 MB (1.0 MB compressed), so size is not the reason to avoid it; the
reasons are the second copy in the process and the repair step.

### 10.2 What the size is made of

A wheel is a zip file, so the download is the compressed size. MB, `strip --strip-unneeded`, `gzip -6`:

| Part | Installed | Stripped | In the wheel, stripped | Note |
|---|---|---|---|---|
| `_swig_wrap.so` | 78.2 | 66.6 | 18.2 | `.text` 34, relocations 9, data 8 |
| `librefractor.so` | 48.9 | 34.6 | 9.8 | `.text` 17, exported names 7 |
| OpenBLAS | 41.5 | 40.2 | 12.7 | Kernels for every x86 CPU |
| `libstdc++` | 23.9 | 2.8 | 1.0 | conda's is not stripped |
| `libgfortran`, `libquadmath`, `libgcc_s` | 13.4 | 4.0 | 1.5 | |
| HDF5's S3 chain: `libcrypto`, `libs2n`, ten `libaws-c-*` | 11.5 | 10.0 | 3.8 | |
| `libhdf5`, `libhdf5_cpp`, compression libraries | 8.6 | 8.0 | 3.2 | |
| LIDORT, VLIDORT, 2stream | 8.0 | 7.8 | 2.9 | |
| GSL | 3.8 | 3.4 | 1.3 | |
| Boost (ten libraries) | 1.6 | 1.2 | 0.4 | |
| Libraries, total (no `libpython`) | 239 | 178 | 54 | 69 in the wheel if not stripped |
| Data (`input/`) | 82 | | 70.5 | `l2_aerosol_combined.h5` 67.5 (60.4 compressed), `l2_solar_model.h5` 8.4: HDF5 files hardly compress |
| Python files | 6 | | 1 | 4.2 of it SWIG's generated `.py` |
| **Whole wheel** | **about 325** | **about 265** | **about 125** | about 140 if not stripped |

### 10.3 Ways to make it smaller, largest first

| Change | Wheel | Installed | Cost |
|---|---|---|---|
| Test and example data out of the install (plan §16.6, already to be considered) | −69 | −76 | None found for users; the two files stay in the source tree for tests |
| Strip the libraries (`auditwheel repair --strip`) | −15 | −61 | Poorer native backtraces; a debug build is a source build anyway |
| nanobind in place of SWIG | not measured (F5 step 0 does) | | Planned already |
| GSL's own `libgslcblas` (0.4 MB) in place of OpenBLAS | −12.7 | −40 | **Only GSL uses OpenBLAS, and only through CBLAS**: `librefractor`, LIDORT, VLIDORT and 2stream take no symbol from it (`librefractor` names it as needed without using it). GSL's linear algebra gets slower; `gsl_multifit` is what framework uses, so the solvers have to be timed. Also removes one BLAS thread pool from the process. Middle way: an OpenBLAS built for three or four CPU kinds |
| HDF5 built without the S3 driver | −3.8 | −10 | Our own HDF5 build for the wheel. Also ends having a private `libcrypto` to keep patched |
| Hidden symbol visibility, or one shared object | −2 to −3 (estimate) | −10 (estimate) | Against the default visibility director serialization needs (plan F5 step 6); not worth it for this alone |
| `-O2` or `-Os` for the bindings only | small | some | Bindings are not hot code; the library stays `-O3` |
| Data as its own wheel | 0 | 0 | Only moves it; helps if a size limit per file matters |

Taken together, as estimates: about 125 now (stripped); about 56 without the test data; about 43 with
`libgslcblas` as well; 25 to 35 after nanobind, depending on what F5 step 0 measures.

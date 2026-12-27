# AGENTS.md — Coding Agent Guidelines for ReFRACtor Framework

## Project Overview

ReFRACtor (Reusable Framework for Retrieval of Atmospheric Composition) is a multi-instrument Earth science atmospheric composition radiative transfer and retrieval framework. It transforms radiance data from co-located instruments into physical quantities (e.g., ozone VMR) using optimal estimation-based retrieval.

## Build and Test

The framework is normally built by the sibling deployment repo `../refractor-build-supplement` (its own CLAUDE.md covers the full MUSES stack), into a pixi conda environment.

### Framework's own environment (`env/`, the default for framework work since 2026-11-24)

`env/` has framework's development environment, separate from the supplement's `muses-env`: `env/linux/pixi.toml` and its lock, made by `env/Makefile` (see `env/README.md`). It holds the toolchain (gcc/g++/gfortran 16, cmake, ninja, swig, gdb), the libraries, the RT packages from the supplement's channel (`../refractor-build-supplement/muses-conda-channel`), and the test and lint tools (pytest, gcovr, clang-tools 22), but nothing from the MUSES stack, so there is no conda `refractor-framework` package for a `pixi install` to put back over `ninja install`.

```bash
make -C env configure BUILD_TYPE=Debug    # ../framework-build/pixi-env-debug and build-debug (also Release)
cd ../framework-build/build-debug
pixi run --manifest-path ../pixi-env-debug bash -c "ninja all && ninja install && ninja test_all"
```

- Add a package by editing `env/linux/pixi.toml`, then `make -C env update-env PIXI_LOCKED=no` (this updates Debug's environment, `pixi-env-debug`, and solves the whole manifest again: compare `pixi list` before and after), build and test, and `make -C env update-lock`; bring the other builds' environments to the lock with `make -C env update-env BUILD_TYPE=...`. `configure` never deletes an environment; `recreate-env` deletes it and its build directory. conda-forge packages newer than the `exclude-newer` date in the manifest are left out.
- The build area (`../framework-build` here and in the scripts' documentation) is a developer's choice: `BUILD_AREA` in `env/Makefile.local` or `FRAMEWORK_BUILD_AREA`; scripts take it from `script/build_area.sh` (`env/README.md`, "Where the builds go").
- `env/Makefile.local` (not committed) holds local settings, e.g. `ABSCO_DIR=/bigdata/smyth/absco` (rifle) for the full ABSCO tables.
- The Makefile runs pixi and cmake under `env -i`; do the same (or use a fresh shell) when running by hand, so an active `muses-env` doesn't leak its flags.
- On rifle, `$MUSES_DIR` is `/home/smyth/Local` = `/ldata/smyth`.

The supplement's path below is still how framework is built for the MUSES stack.

### Layout (the supplement's MUSES build)

```
$MUSES_DIR/                         # /data2/smythdata on this machine
├── refractor-framework/            # this repo; ../framework is a symlink to it
├── refractor-build-supplement/     # Makefile that drives env creation + builds
├── muses-env/                      # pixi env; prefix is muses-env/.pixi/envs/default
└── framework-build/
    ├── build_conda.txt             # cmake config script (Release)
    ├── build_conda_debug.txt       # cmake config script (Debug)
    ├── build_conda/                # Ninja build dir, Release
    └── build_conda_debug/          # Ninja build dir, Debug
```

Both build dirs install straight into the conda env (`CMAKE_INSTALL_PREFIX=$CONDA_PREFIX`), use `-DABSCO_DIR=$MUSES_ABSCO_DIR`, and are not editable installs (`PIP_DEVELOP_MODE=OFF`). The Python package is used from the env's site-packages after `ninja install`, so **Python/SWIG changes are not visible until you reinstall**.

### Pixi environment

- The env and build area are a development area: modify them and add packages as useful, with `pixi add --manifest-path ../muses-env <pkg>`. Then carry the change back into the supplement with `make update-lock`, which writes `linux/pixi.toml` and `linux/pixi.lock`, so recreated envs get it. After that, run `touch ../muses-env`, because the supplement's env target runs `rm -rf` on the env whenever `linux/pixi.toml` is newer than it.
- The env has the full toolchain (cmake, ninja, swig, conda gcc/gfortran, gdb) from the `refractor-development-tools` package. Run builds through `pixi run --manifest-path ../muses-env ...` so the conda compilers and `CONDA_PREFIX` are used.
- The conda `refractor-muses` package depends on the conda `refractor-framework` package, so both the conda framework and the source build end up installed in the same prefix. `ninja install` overwrites the conda files in place, but a `pixi install` that reinstalls the conda package will silently undo it. If `import refractor.framework` fails with an undefined `FullPhysics::...` symbol, the SWIG wrapper and `librefractor.so` come from different builds, so reinstall from the build dir.
- Build config belongs in the supplement's `support_files/build_conda*.txt`, which get copied into `framework-build/`. They pass `-DPython3_EXECUTABLE=$CONDA_PREFIX/bin/python`, because framework's old `cmake_minimum_required(3.12)` left FindPython3 preferring the newest Python on the system (e.g. `/usr/bin/python3.14`) over the env's (3.27 since F0 step 4, which takes the first one found; the option stays harmless).

### Building

Via the supplement (`BUILD_FRAMEWORK=yes`, `BUILD_FRAMEWORK_DEBUG=yes|no`, `RUN_CTEST=yes` set in its `Makefile.local`):

```bash
cd ../refractor-build-supplement
make install-refractor-framework    # configure if needed, ninja all && ninja install [&& ninja all_test]
```

Note this target's prerequisite **wipes and recreates both `framework-build/build_conda*` dirs** when `support_files/build_conda*.txt` or the env changes. For day-to-day work, build in place instead:

```bash
cd ../framework-build/build_conda_debug     # or build_conda
pixi run --manifest-path ../../muses-env bash -c \
  "ninja all && ninja install"
# Reconfigure only if needed: source build_conda_debug.txt (runs cmake)
```

Build types: `Release` (default), `Debug` (adds `-DBZ_DEBUG` Blitz++ range checking). LIDORT, VLIDORT and 2stream are optimized even in a Debug build (`-DTHIRDPARTY_DEBUG=ON` builds them with debug flags). A full rebuild takes ~10 minutes. To remove an install: `rm $(cat install_manifest.txt)`.

### Testing

All tests run from a build dir, inside the pixi env:

```bash
ninja test_all                                   # C++ test binary (excluded from `all`)
./test/test_all --log_level=test_suite --run_test=<suite>[/<test_case>]
CTEST_PARALLEL_LEVEL=20 CTEST_OUTPUT_ON_FAILURE=1 ninja all_test   # everything (needs install)
ninja unit_test          # C++ only (ctest -R ^unit[/_]), then the skip check (script/test_suites.py skips) unless RUN_TESTS is set
ninja python_test        # pytest on python/tests/ (runs install first)
ninja full_test          # full tests in test/full/
RUN_TESTS=<regex> ninja all_test    # test/ctest_wrap.sh passes this as ctest -R
```

- C++ unit tests live next to the code as `lib/*/foo_test.cc` (fixtures in `*_fixture.h/.cc`), each listed in the `target_sources(refractor_test_objects ...)` of that directory's `CMakeLists.txt`. `test/unit/` has only the `test_all.cc` driver and test data. Each Boost suite is a ctest named `unit/<suite>`.
- `test/ctest_wrap.sh` sets `abscodir`, `srcdir` and `LUA_PATH`; `test/pytest_wrap.sh` sources `<prefix>/setup_fp_env.sh` (sets `abscodir`, `PYTHONPATH`, `LD_LIBRARY_PATH`) before running pytest. Do the same when running `test_all` or `pytest` by hand.
- Without full-size ABSCO tables (`MUSES_ABSCO_DIR`, `/data2/smythdata/Absco` here) many unit tests fail; the default `ABSCO_DIR` points at reduced tables in `test/unit/data/in/absco`.
- Long/timing tests are skipped unless `L2_FP_LONG_CHECK`, `L2_FP_REALLY_LONG_CHECK` or `L2_FP_TIMING_CHECK` is set.

## Architecture

## Git Workflow

**IMPORTANT: Claude should NEVER commit or push git changes directly.**

When making changes to the repository, Claude should:
1. Make the requested code changes
2. Stage files with `git add` 
3. **Stop before committing** - The user will manually review and commit

The user retains full control over commit messages and timing.

**Exception: the modernization plan** (`claude_notes/modernization_plan.md` §0, "Commits", maintainer
2026-11-10). Work that carries out that plan on `develop_2_0` is committed as it goes (several commits per phase
as needed), **never pushed**, and **stops at the end of each phase** for the maintainer's review before the next
phase starts. Merges of JPL's `master` (`jpl_master`) are their own commits. The plan's backports to
`maintain_1.12` (T28) are committed on that branch the same way, never pushed (maintainer 2026-12-19). Everything
else in the repository stays stage-only, as above.

## Documentation Practices

### Planning and Analysis Documents

Store planning documents, analysis notes, and technical discussions in the `claude_notes/` directory. This keeps detailed design work separate from code and provides a reference for future sessions.

When completing substantial planning or analysis work, save it to a markdown file in `claude_notes/` for future reference.

The `.md` files in `claude_notes/` are the authority. Any `.html` files there are generated by emacs for display only: ignore them (they may be out of date), never read them in place of the `.md`, never edit them, and never add them to git (`.gitignore` excludes them).


### Core Design Principles

1. **Interface-Driven**: Abstract interfaces (`lib/Interface/`) separate contracts from implementations (`lib/Implementation/`). Allows swapping implementations without modifying existing code.

2. **Auto-Derivatives**: Augmented classes automatically compute Jacobians (∂radiance/∂parameters) alongside forward calculations. Eliminates error-prone hand-coded derivatives and is faster than finite differences.

3. **Unit System**: Arrays carry units; automatic conversions prevent unit mismatch errors.

4. **State Mapping**: The `StateVector` and state mapping system handle optimal estimation parameter updates, supporting both direct and composite mappings.

5. **Multi-Step Retrieval**: Chain multiple NLLS solver configurations, each minimizing different species/spectral regions while holding others fixed. A posteriori info from one step becomes a priori for the next.

### Directory Structure

```
lib/
├── Interface/          # Abstract base classes defining contracts
├── Implementation/     # Concrete implementations of interfaces
├── RadiativeTransfer/  # RT-specific code (LIDORT, 2Stream, etc.)
├── StateMapping/       # State vector mapping system
├── Support/            # Utility classes (units, arrays, logger, etc.)
├── Heritage/           # Code kept for history or compatibility
├── Lua/                # Lua configuration support
├── Example/            # Example code
├── swig_rules/         # SWIG helper rules
└── *.i                 # Common SWIG interface files (fp_common.i, fp_shared_ptr.i)

python/refractor/framework/  # Core Python framework code: config, factory, executor, heritage and programs are
                              # imported by name, director and input with the package
python/tests/                 # Python tests (pytest)

test/
├── unit/              # test_all.cc driver + test data (C++ tests themselves are lib/*/*_test.cc)
├── full/              # Full integration tests (list in full/test_regular_list.cmake)
└── offline/           # Offline tests

bindings/python/       # Generated SWIG Python bindings (build output)
```

### Key Components

**Radiative Transfer**: Core RT solvers (LIDORT for multi-scatter, 2Stream, etc.) behind abstract `RadiativeTransfer` interface. Fortran implementations wrapped with zero-copy C++ layer.

**NLLS Solvers**: Multiple Non-Linear Least Squares implementations (Connor, Levenberg-Marquardt variants) behind `ConnorSolver` interface. Different solvers make different state assumptions.

**Absorber/Aerosol/Ground**: Atmospheric component models with state vector integration. Each implements appropriate interfaces for RT and retrieval.

**Configuration Layer**: Lua-based configuration system (in separate instrument repos) connects components. Python configuration layer also available via SWIG.

### State System

The retrieval state is managed through:
- `StateVector`: Central parameter vector being optimized
- `StateVectorObserver`: Components that depend on state subscribe to updates
- `SubStateVectorArray`: Maps subset of state to component parameters
- `StateMappingComposite`: Applies transformations (e.g., log-scale) during retrieval

State elements push updates when `StateVector` changes; use `observer_ptr` (non-owning) to avoid circular ownership.

## Working practices

From geocal's and the skeleton's sessions, where each was hit at least once (modernization plan §13.7):

- Wait for a long command by its completion, a file it writes or its PID, never with `pgrep -f` (see CLAUDE.md).
- **Watch a long job against an estimate, don't only wait for it** (the maintainer, 2026-12-09; geocal's sessions
  hit it several times, each found only when the maintainer asked). While a build or test run is going, keep
  `script/watch_jobs.py` running in the background: it exits, which notifies you, when one of your build or test
  processes runs past the estimate for its kind or stops using CPU. Then look at once: what it is, whether its
  output still moves, whether the same thing takes seconds in another build. Over the estimate isn't a reason to
  kill, only to check; start the watcher again after looking. framework's F0: twelve LIDORT/VLIDORT suites spun
  for 11 hours in a `ReleaseFast` build (since deleted) before anyone looked.
- Run another project's build through `env -i` (as `env/Makefile` does): a shell with one project's pixi environment active leaks its flags into the other's build.
- `cp` is aliased to `cp -i` on the maintainer's machines, so scripts use `/bin/cp -f`.
- Don't edit sources while a build or check runs on them, and never edit a bash script that is running (bash reads it as it goes).
- One environment prefix has one installed build: each build directory has its own `pixi-env-<build>` (`env/README.md`), because the tests load the installed library, not the build directory's.
- One build directory has one user at a time. Two builds started in the same directory race and look like a compile failure; a second session gets its own build directory or waits.
- Keep the load near 12 on frenchpeas (12 cores; the maintainer, 2026-12-09: "much above 14 or 15 the system is
  sluggish"). Builds use `ninja -j 11` and ctest `CTEST_PARALLEL_LEVEL=11`: ninja's default of cores + 2 put the
  load at 34. `script/test_build.sh` does both (`NINJA_JOBS`, `CTEST_PARALLEL_LEVEL` override); give `-j 11` by
  hand to any other `ninja` that compiles, and count a sub-agent's job in the same budget.
- Memory is the other limit (frenchpeas has 31 GB): the python tests that build the example configurations take
  2 to 3.6 GB a process, so `pytest -n 11` by hand ran the machine into 51 GB of swap and stalled for 15 minutes
  (much of it, found 2026-12-19, was `swig_smoke_test.py` loading all eight configuration fixtures, 4.6 GB, at
  collection in every worker; since fixed, the progress log's bug 220)
  (2026-12-10). The build's `python_test` runs pytest serially; by hand use at most `-n 4` and watch `free -g`.
  The sanitizer suites take 2 to 3.3 GB each, so the asan configuration runs 6 at a time (`ninja -j 6`, ctest 6;
  `script/ci_local.sh asan`'s default; 11 used 30 GB and swapped, 2026-12-10), and another user's test job on
  the machine counts against the same memory. `script/watch_jobs.py` reports the machine when available memory drops
  below `--min-avail` GB (default 3), swap grows by `--swap-growth` GB or the 5-minute load passes `--max-load`
  (default 15), with the top processes of every user.
- One heavy job at a time on a machine (a build, a full test run, a fuzz or sanitizer run). A sub-agent doesn't start its own build beside the lead's; the lead says which builds exist and who may use them.
- Two projects share frenchpeas (a geocal session may be building or testing): check `uptime` before a heavy job; a
  side agent (a study, an experiment) builds at `-j 2` or not at all; a reviewing session never builds or tests
  while a batch runs; each brief names the one build directory the agent owns; commits stage named paths, never
  `git add -A`. (Written by geocal's session on 2026-12-11 from these practices and an overload, a `-j 12` check
  beside a side agent's build at load 23: its `code_quality_followup_handoff.md`, "Working practices for the
  batches".)
- Exception tests use `BOOST_CHECK_EXCEPTION(expr, Type, predicate)` with a predicate on the message, or
  `BOOST_CHECK_THROW(expr, Type)` when the type alone tells the cases apart; never a try/catch with
  `BOOST_CHECK(true)`, which passes for any exception of the type (taken from geocal's rule, its `CLAUDE.md` test
  pattern 4, the maintainer, 2026-12-12).
- Sub-agents that read code for bugs or judge results use the stronger model, routine reruns the cheaper one (geocal's maintainer, 2026-11-29). A sub-agent may not be able to write its report file: ask for the report in its reply and save it yourself.
- Programs that reproduce a finding go into the repository (`script/bug_hunt/`, which exists since 2026-12-07), not a scratch directory under `/tmp`.
- A reviewer's claim is not a fact until it is checked: reproduce the crash or the number, repeat the grep, look on `maintain_1.12`, search the plan for an earlier decision (geocal's fresh review, 2026-12-06: of ten findings rated high two stayed high, and about thirty claims were wrong). A review has a verifier pass by sessions that didn't write the reports, and "no caller" is checked again on the day a deletion is made (plan §1 rule 14).
- A fix covers the siblings: the other overloads, the classes that copied the pattern, the wrapper, the deprecated twin, each with its test (plan §1 rule 15).
- Comments in library code give the reason, not a finding or step number; `Origin:` comments belong in tests (plan §1 rule 17).
- Two builds' timings are compared by running them in alternation, several times each: a short test an hour apart
  differs by 3% with the same program (F1 step 9). Check which `librefractor.so` each one loads.
- A new test goes beside what it tests (`<class or module>_test.py`, or the class's `foo_test.cc`), never in a file named after the step or session that found it, with an `# Origin:` (or `// Origin:`) comment naming the plan step and bug-list row (geocal, 2026-12-06: it spent a day moving 36% of its Python test code out of session-named files).
- A sub-agent adding a package to an environment may do so only if no existing package changes: compare `pixi list` before and after, and restore and report otherwise (geocal's code quality follow-up). A planned environment update (new versions) is a step of its own and follows `claude_notes/env_update_third_party_checks.md`.
- When work stops before a phase ends, write a handoff note in `claude_notes/` (where things stand, the queue in order, numbered open questions for the maintainer); the next session resumes from it.
- A lesson learned (a preference of the maintainer, a tooling trap, a design finding) goes into `claude_notes/modernization_plan.md` or this file, not only into Claude's memory: sessions of the other projects read these files and can't see the memory.

From the FT2 sitting (2026-12-07, the progress log has the detail):

- Before the maintainer is asked to rule on a row of a review's table, its facts are checked by a session that didn't write the row: each "no user" claim by a search of framework's C++, its Python, the creators, Lua and refractor-muses' *source* (`../refractor-muses`, not the copy installed in `muses-env`). Of the rows checked that day about a third had a wrong or overstated claim, and the lead's own bug 14 was false.
- "Kept" means built, working and tested (maintainer). Code kept for history or compatibility goes to `Heritage` (`lib/Heritage`, the `heritage` Python subpackage) when the maintainer names it (plan §0, F1 step 2c); other kept code that nothing uses yet stays in the active code; `lib/Lua` is the one special case.
- The maintainer rules on a deletion item by item and wants, per item: what it is and what it was for, its git history when the purpose isn't plain, who uses it, what deleting touches, and the case for keeping as well as for deleting. A proposal that reaches further than its evidence is offered in a smaller version too.
- A function nothing calls may still be an extension point (an observer hook, a trampoline, an `ImpBase`): ask what a user would lose, not only who calls it today.
- Lookups, greps and experiments during such a sitting go to sub-agents, the cheaper model for routine ones and the stronger for a design check, to keep the lead session small (maintainer). A sub-agent's report exists only in the lead's session: what a later step needs from it is written into the progress log the same day.
- A sub-agent's brief says not to search from `/` or over all of `/data2`. When sub-agents have finished, the lead looks for processes they left running (by PID, not `pgrep -f`).

## Common Development Tasks

### Adding a New Implementation

1. Define interface in `lib/Interface/` if not exists
2. Implement in `lib/Implementation/`
3. Add SWIG bindings (`.i` file) for Python access — `.i` files are globbed automatically
4. Add the `.cc` to `target_sources(refractor ...)` in that subdirectory's `CMakeLists.txt` (e.g. `lib/Implementation/CMakeLists.txt`); sources are listed explicitly, not globbed
5. Add a `foo_test.cc` next to the source and list it in `target_sources(refractor_test_objects ...)` in the same `CMakeLists.txt`
6. Update Python configuration if needed

### CMake targets

Settings go on targets, never on directories (`include_directories`, `add_definitions`) or in `CMAKE_CXX_FLAGS`:
`refractor_build_options` (how framework's own code is compiled: the library, the tests, the SWIG wrapper),
`refractor_sanitizers`, `refractor_thirdparty` (libraries only framework's own code needs), `refractor_lua`, and
`refractor` itself, `PUBLIC` for what its headers use. A new `PUBLIC` library also needs a `find_dependency` in
`cmake/Config/RefractorConfig.cmake.in`; `test/sdk_consumer` (the `sdk` row of `check_all.sh`) fails without it. An
installed header can include only installed headers, by bare name in quotes; headers only the tests use are left out
of the install in `lib/CMakeLists.txt`.

### Python names

Every module ends with a plain `__all__`. The imports in the `__init__.py` files are generated from them: run
`make -C env update-init` after changing one (`check_all.sh`'s step `init` and `python/tests/init_test.py` check).
`import refractor.framework` must not load netCDF4, matplotlib or scipy.

### Generated files

The RT interface files (`*_interface*` of LIDORT, VLIDORT, 2stream and the first order code) are written by
`script/rt_interface_generation`: change its templates and run `script/check_rt_interface.sh --write`, never the files.

### Serialization

Class code reaches Boost.Serialization through framework's macros only (`script/check_engine_names.py` checks):
`FP_SERIALIZABLE();` in the private part of the class (`FP_SERIALIZABLE_SPLIT();` for `save` and `load`,
`FP_SERIALIZABLE_WITH_SPLIT();` for all three), `FP_EXPORT_KEY(Name);` after it; in the `.cc`, `serialize()` with
`FP_BASE_OBJECT_NVP(Base)` and `FP_NVP(member)`, then `FP_IMPLEMENT(Name);`. Add the class to
`serialize_all_instances_*.cc`.

### Debugging Fortran/C++ Interface Issues

- Check memory layout: Fortran is column-major, C++ (Blitz++) can be either
- Verify array bounds match on both sides
- Use `BZ_DEBUG` (Debug build) to catch array access errors
- Check for inadvertent copies vs. references in wrapper layer

### Working with SWIG Bindings

- Interfaces defined in `.i` files (one per header typically)
- Include `fp_shared_ptr.i` for shared pointer support
- Use `%feature("notabstract")` for pure virtual classes used as interfaces
- Rebuild: `make swig_wrap` then reinstall Python package
- SWIG Python files generated in `build/*/bindings/python/`

### Unit System

Arrays can carry units (`DoubleWithUnit`, `ArrayWithUnit`):
```cpp
DoubleWithUnit pressure(100.0, "hPa");  // Automatically converts
double in_pa = pressure.convert("Pa").value;  // Explicit conversion
```

Always check unit expectations at interface boundaries.

## Code navigation: clangd

Use clangd for C++ questions (who calls this, what overrides this virtual, where a type is used), as geocal does. It reads the real compile commands, so it is exact through templates and macros. It covers C++ only: use grep for Python, the SWIG `.i` files, Fortran, Lua and CMake.

- clangd finds `compile_commands.json` at the top of the source tree. That is a link (in `.gitignore`) to a file made from a build directory by `script/make_compile_commands.py`:

  ```bash
  cd ../framework-build/build-debug
  env -i HOME=$HOME USER=$USER PATH=$HOME/.pixi/bin:/usr/bin:/bin \
    pixi run --manifest-path ../pixi-env-debug python ../../refractor-framework/script/make_compile_commands.py
  ```

  The script takes CMake's `compile_commands.json` (always written, `CMAKE_EXPORT_COMPILE_COMMANDS` is set in the top `CMakeLists.txt`) and changes the conda gcc command lines into ones clang accepts, the same way geocal's script does. Rerun it when source files are added or build flags change, and when the build directory it points at is deleted (the link pointed at the supplement's `build_conda_debug` until 2026-12-12, long after that stopped being the development build).
- The link points at one build directory, so clangd sees that build's flags (the Debug one normally, without `HAVE_LUA`).
- `clangd --check=<file>` parses one file from the command line, a quick test that the setup works.
- clangd 22 is in `env/linux` (`clang-tools`, with `clang-22` for the builtin headers): `../framework-build/pixi-env-debug/.pixi/envs/default/bin/clangd`. It is not in `muses-env`, where the system one (`/usr/lib/llvm/22/bin/clangd`) works.

## Notes

- ABSCO tables are large (~GBs) and distributed separately. `link-absco.sh` creates symlinks from `~/refractor/absco` or `~/refractor-dev/absco`.
- Conda environment recommended for dependencies (HDF5, GSL, Boost, etc.)
- The framework is designed to be extended by instrument-specific adaptations in separate repositories.
- Forked from NASA's RtRetrievalFramework (OCO/OCO-2 heritage)

## Local build/test notes (muses-work debug build)

- Debug build tree: `../build/muses-work/framework-build/build_conda_debug` (ninja); env: `../build/muses-work/muses-env/.pixi/envs/default`.
  `test_all` loaded the *installed* `librefractor.so` there (conda's `-rpath` came first); since FT0 group A1 (2026-12-06) `test/CMakeLists.txt` strips the prefix rpath, so `test_all` loads the build directory's, and the ctest test `unit_library_build_id` checks the Build ID. The Python tests still load the installed library (`ninja install` first; `pytest_wrap.sh` checks).
  Run a suite: `./test/test_all --run_test=suite/case` with `srcdir`, `abscodir` set (see `test/ctest_wrap.sh`); full C++ suite: `cd test && bash ctest_wrap.sh -R ^unit/`.
- LIDORT, VLIDORT and 2stream come from the env's conda packages unless `BUILD_LIDORT`, `BUILD_VLIDORT`, `BUILD_TWOSTREAM` are ON.
  For now (2026-11-23, while `rifle` keeps changing them) the supplement's `build_conda*.txt` turn all three on. They are then
  built in place from `thirdparty/` on every `ninja` (edits are picked up, no copy to sync) and installed over the conda files
  in the env's `lib/` at build time. After changing a `*_pars.f90.in`, make sure refractor's `*_interface_*.F90` objects are
  recompiled too (ninja may not track the `.mod` files an ExternalProject writes; delete those objects if in doubt).
- Python tests: `abscodir=<test_data>/framework/absco pytest python/tests` using the env python (`ABSCODIR` is read too).

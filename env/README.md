# The framework development environment

A pixi environment with everything needed to configure, build and test framework, and nothing from the
MUSES stack. It is separate from refractor-build-supplement's `muses-env` on purpose: there the conda
`refractor-framework` package (which refractor-muses depends on) is installed in the same prefix as a source
build, and a `pixi install` silently puts the package's files back over `ninja install`'s. Here the source build
is the only framework in the environment.

The RT packages (`lidort`, `lidort-twostream`, `vlidort`) come from the supplement's conda channel, so a
checkout of refractor-build-supplement (with git-lfs) is expected next to this repository. Everything else is
conda-forge. You need [pixi](https://pixi.sh).

For now (since 2026-11-23, while `thirdparty/` is newer than those packages) `make configure` turns on
`BUILD_LIDORT`, `BUILD_VLIDORT` and `BUILD_TWOSTREAM`, so the three libraries are built from `thirdparty/` and
installed over the packages' files in the environment. `BUILD_THIRDPARTY_RT=no` uses the packages.

    make -C env configure BUILD_TYPE=Debug       # ../../framework-build/pixi-env-debug (from linux/pixi.lock)
                                                 # and ../../framework-build/build-debug
    cd ../framework-build/build-debug
    pixi run --manifest-path ../pixi-env-debug ninja all install
    pixi run --manifest-path ../pixi-env-debug ninja test_all

**Each build directory has its own environment** (`pixi-env-<build>` beside `build-<build>`). A build installs
into its environment, and its tests load the installed `librefractor.so` and RT libraries (`test_all`'s RPATH has
the environment's `lib/` first), so two builds sharing an environment would each test whichever was installed
last. `VARIANT=<name>` (with its options in `CMAKE_EXTRA`) names a variant of a build type, such as `asan`, `coverage` or
`multiview`: `build-debug-asan` and `pixi-env-debug-asan`. `multiview` builds VLIDORT with 5 viewing zenith angles
and 5 relative azimuths (`VLIDORT_MAX_USER_VZANGLES`, `VLIDORT_MAX_USER_RELAZMS`; both default to 1; the variant also
sets `REFRACTOR_TEST_VARIANT=multiview`, so the skip check of `ninja unit_test` reads that expected file), so the 12 C++
cases and 2 python tests that use 5 views run instead of skipping (needs the RT built from `thirdparty/`; its
expected skips are `test/unit/expected_skips/multiview.txt`, `test_suites.py skips --config multiview`).

**Testing a build: `script/test_build.sh <build name>`** (e.g. `debug`, `debug-multiview`) runs `ninja all`,
`ninja install`, `ninja unit_test` (the C++ tests and the expected-skips check for the build's variant) and the
python tests in a clean environment, one line per step, logs in `../framework-build/logs/test_build-<name>/`. Before
a phase ends run it for `debug` and then `debug-multiview` (one heavy job at a time), so the multi-view paths are
tested as routinely as the rest (plan FT9). The multiview build stays a variant, not the default: its VLIDORT
dimensions have to match the VLIDORT library framework links, and the conda `vlidort` package refractor-muses
uses is built with 1 view.

Put local settings in `env/Makefile.local` (not committed), for instance the full size ABSCO tables the tests
need: `ABSCO_DIR=/bigdata/smyth/absco` (default: `$MUSES_ABSCO_DIR`; empty uses the reduced tables in
`test/unit/data/in/absco`). Other settings: `BUILD_AREA` (below), `ENV_DIR`, `BUILD_DIR`, `CONDA_PACKAGE_DIR`,
`CMAKE_EXTRA`. `make` runs pixi and cmake from a clean environment (`env -i`), so an environment active in the
calling shell doesn't leak its flags into the build.

**Where the builds go** is each developer's choice. The build directories, their environments and the logs are in
`../framework-build` beside the checkout by default. For builds inside the checkout, put `BUILD_AREA=$(SRC_DIR)/build`
in `env/Makefile.local` (`.gitignore` has `/build*`, but `git clean -x` deletes it), or set the environment variable
`FRAMEWORK_BUILD_AREA`. All the scripts follow it (`script/build_area.sh` prints it); read `../framework-build` in the
documentation as that directory. A build directory or environment can't be moved: configure again after a change. Plain
`cmake -S . -B build` works too, inside an active environment, without these scripts.

**An environment is never deleted by `configure`.** It is made when missing; `configure` stops when its
manifest or lock differs from the committed one (`check-env`), and says to run `update-env` (in place) or
`recreate-env`, which deletes the environment *and its build directory* (objects built against the old packages)
and makes the environment again. `VARIANT` takes `asan`, `coverage`, `multiview`, `lua`, `clang16`, `oss` (these three have their own environments, below) or `nobindings` (the C++ library without the Python bindings), which set their own CMake options; other
options go in `CMAKE_EXTRA`.

`make -C env git-hdf5-diff` makes `git diff`, `show` and `log -p` say what changed in the HDF5 and netCDF files kept in LFS
(one line for each dataset and attribute, from `script/hdf5_summary.py`), in this clone only. It needs the files' contents:
for a commit whose LFS objects aren't here and can't be fetched, use `git log -p --no-textconv`.

To move to newer packages: `make -C env update-env PIXI_LOCKED=no` (Debug's environment by default; this
solves the whole manifest again, so compare `pixi list` before and after), build and test, then `make -C env
update-lock`; the other builds' environments then follow the lock with `make -C env update-env BUILD_TYPE=...`.
After an `update-env`, run `ninja` in the build directory before any test: the update can put a conda RT library
back over the one built from `thirdparty/`. conda-forge packages published after the `exclude-newer` date in `linux/pixi.toml` are left out;
move the date forward (to a week before the update) when updating. The committed files name the supplement's
channel `fake-muses-conda-channel`; the Makefile replaces it with the real path.

## Other environments

`linux/` is the default. Others go in their own directory here, named with `ENV_NAME` (the environment is then
`framework-build/pixi-env-<type>-<name>` and the build `build-<type>-<name>`). A directory without a `pixi.lock` is
solved for the newest packages when its environment is made (a canary), and `check-env` then compares only the
manifest. A variant that needs packages the other builds must not have has its own directory too, chosen by the
variant (`VARIANT=lua` uses `lua/`); `ENV_NAME` can't be given with it.

| Directory | Purpose | Locked |
|---|---|---|
| `linux/` | Default: gcc 16, Boost 1.92, python 3.13 (the minimums), SWIG, the RT packages, gcovr, clang-tools 22 | yes |
| `minimums/` | The oldest versions framework supports: python 3.13, gcc 16, Boost 1.92 (copied from `linux/` on 2026-12-06, before `linux/` moved to python 3.14). `make -C env configure ENV_NAME=minimums` | yes |
| `newest/` | The canary (plan F0 step 2): `linux/`'s packages with no lock and no `exclude-newer`, python, clang and the compilers (floor 16) left free, so it is solved for conda-forge's newest packages. Reported, not blocking. `make -C env configure ENV_NAME=newest`, then `script/test_build.sh debug-newest`; `make -C env recreate-env ENV_NAME=newest` solves it again (an existing environment is not solved again by `configure`). First run 2026-12-08 (python 3.15.2, clang 23, gsl 2.9, otherwise as `linux/`): everything passes, C++ 283 of 283 (36 expected skips), python 2425 passed, 6 skipped, 184 xfailed; new are about 300 warnings `'_POSIX_C_SOURCE' redefined` (python 3.15's `pyconfig.h` has 202405L, HDF5's CMake target 200809L) | no |
| `clang16/` | The clang configuration (plan F0 step 5): `linux/`'s lock plus conda-forge's `clang` and `clangxx` 22 (nine packages added, none changed). `make -C env configure VARIANT=clang16` | yes |
| `oss/` | The AER OSS classes (plan F0 step 2a): `linux/`'s lock plus `muses-oss` (1.05 build 3, the supplement's channel, `muses-package/muses-oss`) and its dependency `netcdf-fortran` (two packages added, none changed). `make -C env configure VARIANT=oss` | yes |
| `lua/` | The Lua compile check (plan F0 step 2, §15.6): `linux/`'s lock plus `lua` (conda-forge, 5.5) and `luabind` (0.92, the supplement's channel, `muses-package/luabind`). `make -C env configure VARIANT=lua` | yes |

### The Lua compile check

Framework compiled with `HAVE_LUA` (`lib/Lua`, the `REGISTER_LUA_*` blocks), so the Lua code doesn't rot
unnoticed; only compiling is required (plan §15.6), linking and the Lua tests are a bonus.

    make -C env configure BUILD_TYPE=Debug VARIANT=lua   # pixi-env-debug-lua (from lua/pixi.lock), build-debug-lua
    cd ../framework-build/build-debug-lua
    pixi run --manifest-path ../pixi-env-debug-lua ninja all

`VARIANT=lua` points CMake at the environment's `lua` and `luabind` (`LUABIND_ROOT_DIR`, `LUA_INCLUDE_DIR`,
`LUA_LIBRARY`), so a system Lua (e.g. `/usr/lib64/liblua5.4.so`) isn't taken. `luabind` and `lua` are kept out of
`linux/` on purpose: any build that finds luabind turns `HAVE_LUA` on. `lua/pixi.lock` was made from `linux/`'s
lock with a `pixi install` (not `--frozen`) after adding the two packages, so every other package is the same
as `linux/`'s; when `linux/` is updated, do the same here (copy `linux/pixi.lock` into the environment, `pixi
install`, compare `pixi list` with `pixi-env-debug`'s, `make -C env update-lock VARIANT=lua`). luabind 0.92 is built
against Lua 5.5 and Boost 1.92, so it ties this environment to Boost 1.92 until the package is rebuilt.

Result on frenchpeas, 2026-12-08 (`script/test_build.sh debug-lua`, python bindings on): `ninja all` compiles and
links the library with `HAVE_LUA` (604 compile lines with `-DHAVE_LUA`), `vlidort_rt.cc` included (its registered
constructor was cut to 9 arguments on 2026-11-12, under luabind's arity limit), and installs. The C++ tests pass
(285 of 285, the `lua`, `lua_state` and Lua configuration fixture suites among them; 36 skipped cases as
`default.txt` expects). Python: 2426 passed, 3 failed, all Lua from Python, which §15.6 doesn't require:
`lua_test.py::test_config` (surface pressure 102911.6 against the expected 96716.6249), `lua_test.py::test_callback`
(`lib/Lua/lua_callback.i` calls `inspect.getargspec`, gone since Python 3.11), and
`swig_smoke_test.py::test_every_class_accounted_for` (its `NOT_IN_MODULE` lists the five Lua classes, which a
Lua build does have).

### The clang configuration

Framework's C and C++ built with clang 22 against conda gcc 16's libstdc++, C++23 as the gcc builds; the
Fortran (lib/'s and the RT codes from `thirdparty/`) stays gfortran 16. Run by hand at the end of a phase and
before a review pass, not in `ci_local.sh`'s default set (`script/ci_local.sh clang16`).

    make -C env configure BUILD_TYPE=Debug VARIANT=clang16   # pixi-env-debug-clang16 (from clang16/pixi.lock), build-debug-clang16
    script/check_all.sh --no-style debug-clang16             # or script/test_build.sh debug-clang16

- CMake is given conda-forge's clang drivers named for the target, `x86_64-conda-linux-gnu-clang` and
  `-clang++`. Each reads a config file beside it (`x86_64-conda-linux-gnu-clang++.cfg`: the environment's
  sysroot, `-isystem <env>/include`, its `lib/` as `-L` and rpath) and finds conda's gcc 16 beside it
  (`lib/gcc/x86_64-conda-linux-gnu/16.2.0`, so its libstdc++ and conda's `ld`), so no wrapper script with
  `--gcc-install-dir` and `--sysroot` is needed, as it was for the skeleton and geocal.
- `CC` and `CXX` stay conda's gcc. Conda's `pkg-config` wrapper runs `basename $CC`, and for a name with a target
  triplet runs `$CC -print-sysroot`, which clang doesn't know: with `CC` set to the clang driver the wrapper would
  add the system's `.pc` files. CMake finds HDF5 through its `hdf5-config.cmake` and GSL through `GSL_ROOT_DIR`,
  both the environment's (check `HDF5_DIR`, `GSL_LIBRARY` in `CMakeCache.txt` after a change).
- Conda's `DEBUG_CXXFLAGS` and `DEBUG_CFLAGS` have gcc's `-fvar-tracking-assignments`, which clang refuses;
  `CMakeLists.txt` drops it when the compiler is clang.
- Blitz's `bzconfig.h` includes `blitz/llvm/bzconfig.h` under clang, and conda-forge's `libblitz` has only the gnu
  one: `CMakeLists.txt` writes a forwarding header into `<build>/blitz_clang_shim` (only when the package has
  none; `cmake/Modules/FindBlitz.cmake`, which is installed with the CMake package, does the same for code
  built against framework with clang).

### The OSS configuration

`REFRACTOR_OSS=ON` compiles the C++ AER OSS classes (`lib/Implementation/oss_*`: `OssMasters`, the fixed and
modified inputs and outputs, `OssForwardModel`, `OssRetrievalFlags`), their SWIG wrappers and their tests, linked
with `liboss.so` from the `muses-oss` package; without it (every other build) none of that is compiled.
`FindOSS.cmake` looks for `liboss` and `oss_ir_module.mod` under `OSS_DIR`.

    make -C env configure BUILD_TYPE=Debug VARIANT=oss   # pixi-env-debug-oss (from oss/pixi.lock), build-debug-oss
    script/check_all.sh --no-style debug-oss             # or script/test_build.sh debug-oss

- The tests read the AIRS OSS files of `refractor_test_data/OSP/OSS_FM` (`OSS_DATA_DIR`, by default
  `../refractor_test_data/OSP/OSS_FM` beside this repository; set it in `Makefile.local` elsewhere), and compare
  with what refractor-muses' `MusesOssHandle` gives for the same input
  (`test/unit/data/expected/oss_interface/oss_airs_reference.h5`, written by `script/make_oss_reference.py` in
  the supplement's `muses-env`, which has the same `liboss.so`).
- `muses-oss` build 2 was made for python 3.13 only; build 3 (2026-12-09) has no python dependency, and is what
  this environment takes.

## Blitz: conda-forge's package, on purpose

framework's environments take conda-forge's `libblitz` (1.0.2), not the patched one geocal uses from the afids
channel (`../afids-conda-package/libblitz`, builds 1000 and up). That is a decision (the maintainer, 2026-12-13,
F0 handoff question 37), not an oversight. The afids package is conda-forge's feedstock with four changes: the
llvm `bzconfig.h` (a second configure with clang), a patch for gcc warnings inside Blitz's headers, configure told
`--with-boost=no` (a build host's system Boost had turned Blitz's serialization on), and recipe tests that the
package is thread safe, has no Boost serialization and compiles with clang. framework needs none of them today:
the clang header is covered by the forwarding header above, which switches itself off when the package has the
real one; Blitz's headers come in as `-isystem`, so its warnings never show (none in either warning baseline);
the Boost problem only arises when building the package itself; and conda-forge's package is built thread safe
(`BZ_THREADSAFE`). Taking the afids package would add a channel to the environment for one package, while the
MUSES stack (the supplement) keeps conda-forge's. Like the skeleton, framework builds against unpatched Blitz.

What would change this: **threading.** If threading is taken up (deferred, plan §0;
`claude_notes/threading_evaluation_2026-11-13.md` §2.1), the planned Blitz change is an atomic reference count in
place of the per-block mutex. That changes the layout of `MemoryBlock`, so the patched Blitz has to be the only
Blitz in every environment that loads framework (framework, geocal, refractor-muses): one package for all of
them, which would also bring the llvm header and retire the forwarding header. Also when conda-forge's
`libblitz` gets the llvm header (geocal plans to send its change upstream), delete the forwarding header.

## A clean build in an empty directory

Checked 2026-12-08: a new build directory against an existing environment configures and builds (`ninja all`,
`ninja test_all`). To do it without touching the environment's installed build, give the build directory and an
install prefix of its own (the RT libraries built from `thirdparty/` are installed into the prefix during the
build):

    make -C env configure BUILD_DIR=$PWD/../framework-build/build-debug-scratch \
      CMAKE_EXTRA=-DCMAKE_INSTALL_PREFIX=$PWD/../framework-build/build-debug-scratch/prefix

With `BUILD_THIRDPARTY_RT=no` the Fortran interface code also compiles in a fresh directory, from the RT packages'
`.mod` files (the old "`vlidort_pars_m.mod` missing" problem is gone), but those are older than `thirdparty/`
(`thirdparty/README.md`).

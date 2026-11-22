# VLIDORT conda package and Lua build check (2026-11-12)

Checks made after the supplement gained a `vlidort` package (`f4e7bac`) and a `luabind` package (`5fbdd42`).
This updates what `modernization_plan.md` says in FT0, F0 step 2 and §15.2; the plan text itself is not
changed here.

## 1. VLIDORT from the conda package

* `muses-env`'s lock already had `vlidort` 2.8.3 (through `refractor-development-tools` 1.07 build 6), but the
  env on disk did not; `pixi install` put it in. It replaced the unowned `libvlidort.so` left by the old
  thirdparty build and added the `.mod` files to `include/`.
* `build_conda` and `build_conda_debug` were both wiped, configured from `build_conda*.txt` and built
  (`ninja all`, `ninja test_all`). Both configure with `Found Vlidort: .../lib/libvlidort.so`, neither builds
  VLIDORT from `thirdparty/`, both build and install. **The "only the first build directory builds" problem
  is gone.** A third directory (`build_lua`, below) builds as well.
* C++ unit tests, with `abscodir` set to the reduced tables in `test/unit/data/in/absco`:

  | Build | Result |
  |---|---|
  | Debug | 199 of 199 pass |
  | Release | 198 of 199: `vlidort_driver_vector_thermal/serialization` fails |
  | Debug with Lua (`build_lua`) | 201 of 201 pass |

### 1.1 The Release failure

`vlidort_driver_test.cc:405`: U (`s(2)`) should be 0 and comes back as about -I in all three scenarios. Only when
`thermal_emission_iqu` runs before `serialization` in the same process; either case alone passes. It follows
the Release `test_all` binary, not the library (it fails the same with the Debug `librefractor.so` installed).
valgrind reports 104 uses of uninitialised values inside VLIDORT for this suite
(`bvp_backsub` -> `dgetrs` -> `dtrsm`, under `vlidort_lps_master`), so the nstokes = 3 thermal case reads
something VLIDORT or the driver never sets, and the answer depends on what was left in memory. Not run down
further. Whether it also failed with the thirdparty-built library is not known (no baseline was recorded).

### 1.2 Things found on the way

* **`MUSES_ABSCO_DIR` (`/data2/smythdata/Absco`) has no `legacy/` or `aer/` directory**, which the unit tests
  read. With the build scripts' `-DABSCO_DIR=$MUSES_ABSCO_DIR`, `ninja unit_test` fails 67 or 68 of 199, all on
  opening those files. The numbers above come from running ctest with `abscodir` pointing at the source
  tree's reduced tables. (AGENTS.md says the opposite.)
* **`test_all` runs against the installed `librefractor.so`, not the build directory's.** conda's `LDFLAGS`
  put `$CONDA_PREFIX/lib` first on the RPATH, ahead of the build `lib/`, and RPATH beats `LD_LIBRARY_PATH`. So
  the unit tests test whichever build was installed last; with Release and Debug sharing the prefix, install
  before testing. `LD_PRELOAD` of the build's library gets around it.
* The normal build (no luabind) finds the system Lua (`/usr/lib64/liblua5.4.so`) and puts
  `-I/usr/include/lua5.4` on every compile line and the library on the link line
  (`thirdparty/CMakeLists.txt`, the `find_package(Lua 5.2)` block adds them whether or not luabind is found).
  The library is not actually linked (no `NEEDED` entry). Not changed.

## 2. luabind

The `luabind` 0.92 package (Oberon00 fork `c0b9359` plus the local patch, built `-O0`) is built against
conda-forge's **Lua 5.5.0**. It is not in `muses-env`: installing it there would make every framework build
find it and turn `HAVE_LUA` on. It is in a side environment, `framework-build/lua_env` (`luabind`, `lua`,
`libboost` 1.92.0 only).

* **luabind itself works.** A standalone program (classes with `boost::shared_ptr` holders, a derived class,
  an 8-argument constructor, `def_readwrite`, `return_stl_iterator`, C++ exception to Lua error and back,
  `call_function`, `object_cast`, table iteration) passes at `-O0` and `-O2`, as `gnu++14` and `gnu++23`.
* In C++23 gcc warns on the `module(L)[a, b]` form: "top-level comma expression in array subscript changed
  meaning in C++23" (`-Wcomma-subscript`). It still compiles and runs. The `REGISTER_LUA_*` blocks that
  register more than one thing inside `[...]` (the `.scope[...]`, `.enum_(...)[...]` lists) will warn the
  same way after the C++23 switch.

## 3. framework with Lua

`framework-build/build_lua.txt` configures `framework-build/build_lua`: Debug, `BUILD_PYTHON_BINDING=OFF`,
its own install prefix, `-DLUABIND_ROOT_DIR` and `LUA_DIR` pointing at `lua_env`.

* One compile error, as §15.2 of the plan found: `vlidort_rt.cc`. The registered constructor had 10
  arguments, which with the object is one more than `LUABIND_MAX_ARITY` (10) allows. **Fixed in framework**
  the way other classes with long argument lists do it: the registered constructor has the same 9 arguments
  as `LidortRt` (default nstokes) and `VlidortRt.create(...)` takes nstokes as well. No Lua config uses
  `VlidortRt`.
* Everything else compiles, links and installs.
* All 201 unit suites pass (run with `LD_PRELOAD` of `build_lua/lib/librefractor.so`, see 1.2), including
  `lua`, `lua_state`, and the six `*_configuration_fixture` suites, which with `HAVE_LUA` load the full Lua
  configurations (`config.lua`, coxmunk, brdf, two broadener) and compare them against the serialized ones.
* Not tested: Lua from Python (`python/test/lua_test.py`, the four Lua `.i` files), since the bindings were
  off, and an optimized Lua build.

## 4. Files outside the repository

In `/data2/smythdata/framework-build`: `lua_env/pixi.toml`, `build_lua.txt`, `build_lua/`, and two helper
scripts `run_build.sh` (wipe, configure, build one directory) and `run_unit.sh` (install, then ctest with the
reduced ABSCO tables). `build_lua_probe/` from 2026-11-10 is superseded by `build_lua/`.

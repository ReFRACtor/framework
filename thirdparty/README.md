# Vendored third party code

What is here, which version, whether it matches what the conda environments provide, and whether our
builds use it. Checked on 2026-12-08 (modernization plan, F0 step 2) against `env/linux/pixi.lock` and
refractor-build-supplement's `muses-package/*/recipe.yaml`. Each piece is a fallback that
`thirdparty/CMakeLists.txt` builds when the package isn't found or its `BUILD_<NAME>` option is on.

| Piece | What | Version here | conda package (env/linux) | Same? | Built from here by |
|---|---|---|---|---|---|
| `lidort-3.8` | LIDORT scalar RT, with the LIDORT first order code (`lidort_focode`, `SFO_*`) and the BRDF/SLEAVE supplements (`sup/`), all in `liblidort` | LIDORT 3.8.3, first order 1.5.3, plus local changes (Ross-thick/Li-sparse kernels, geometry dimensions as CMake options) | `lidort` 3.8 build 4, supplement's channel, from framework tag `v1.12.0` | **No**: 7 files changed since `v1.12.0` (`MAXBRDF_IDX` 21, two new BRDF kernels, `MAXBEAMS`/`MAX_USER_STREAMS`/`MAX_USER_RELAZMS` options; defaults unchanged, 4/4/3) | `env/Makefile` (`BUILD_THIRDPARTY_RT=yes`, the default since 2026-11-23), and the supplement's `build_conda*.txt` |
| `vlidort-2.8` | VLIDORT vector RT, with its first order code (`vlidort_focode`, `VFO_*`) and supplements (`vsup/`), all in `libvlidort` | VLIDORT 2.8.3, first order 1.5.3, plus local changes | `vlidort` 2.8.3 build 1, supplement's channel, from `v1.12.0` | **No**: 11 files changed since `v1.12.0` (`MAXBRDF_IDX` 21, new kernels, first order geometry fixes, `MAX_SZANGLES`/`MAX_USER_VZANGLES`/`MAX_USER_RELAZMS` options; defaults unchanged, 8/1/1). `MAXLAYER` 70 and `MAXATMOSWFS` 7 are the same in both | as LIDORT |
| `2stream` | The 2-stream RT code, `libtwostream` | 2stream 2.4 (the recipe calls it 2.4.1) plus local changes | `lidort-twostream` 2.4.1 build 3, supplement's channel, from framework `86cbfaac` | **No**: 6 files changed since `86cbfaac` (BRDF kernels and supplement for Ross-thick/Li-sparse) | as LIDORT |
| `blitz` | Blitz++ array library (ReFRACtor's fork, `blitz-7bcf9cf.tar.gz`), with `fix-gcc-warnings.patch` | 1.0.3 (its `CMakeLists.txt`; git `7bcf9cf`) | `libblitz` 1.0.2 build 3, conda-forge | **No**, a newer snapshot than the package. The build (`blitz.cmake`) follows afids-conda-package's `libblitz` (thread safe, no serialization); see `blitz/README` | nothing (no `BUILD_BLITZ` in our builds); `-DBUILD_BLITZ=ON` builds it |
| `lua` | Lua interpreter and library (`lua-5.2.2.tar.gz`, built with gentoo's shared library `Makefile` patch) | 5.2.2 | `lua` 5.5.0, conda-forge, only in `env/lua` (the Lua compile check) | **No**: two minor versions apart; the `luabind` package is built against 5.5 | nothing; `-DBUILD_LUA=ON` builds it |
| `luabind` | C++/Lua binding library (the Oberon00 fork, `luabind-Oberon00-c0b9359.tar.gz`, with `luabind_object_ref.patch`) | 0.9 fork at `c0b9359` | `luabind` 0.92, supplement's channel (`muses-package/luabind`, from framework `0521a2dd`), only in `env/lua` | **Yes**: same tarball and patch (unchanged since `0521a2dd`), built `-O0` in both | nothing; `-DBUILD_LUABIND=ON` builds it |

The first order code has no library or package of its own: it is compiled into `liblidort` and `libvlidort`.
`cmake/Modules/FindFirst_order.cmake` is not used by anything, and `env/linux/pixi.toml`'s comment "first_order is
still built from thirdparty/" means this (left as is: changing that file makes `check-env` stop every existing
environment).

## Licences of the RT codes

| Code | Licence | Text |
|---|---|---|
| LIDORT 3.8.3 | GPL 3 or later (Robert Spurr, RT Solutions) | `lidort-3.8/docs/LIDORT_3.8.3_License_statement.txt`, copied from the notice in its sources |
| VLIDORT 2.8.3, the first order code, their LAPACK routines | GPL 3 or later; modified BSD for LAPACK | `vlidort-2.8/docs/` |
| `l_rad` (`lib/RadiativeTransfer/l_rad_fortran`) | framework's: written at JPL (Vijay Natraj) as part of ReFRACtor's development (the maintainer, 2026-12-27). Its sources carry no notice of their own | `LICENSE.txt` |
| 2stream 2.4 | framework's, as `l_rad` (the maintainer, 2026-12-27). **To settle:** the headers of its sources, see below | `LICENSE.txt` |

Both codes were published by NASA in <https://github.com/nasa/RtRetrievalFramework> under Caltech's BSD licence, the
text `LICENSE.txt` has here. Its history and framework's both begin with the import of 2015-12-16, which has both codes
already, so neither shows where they came from. 2stream's headers, there since that import, name Robert Spurr (RT
Solutions) as first author and Vijay Natraj as second, and say that it "comes with a GNU-style license".
What else is known of 2stream (looked up 2026-12-27) points to GPL 3:

* Vijay Natraj's own repository, <https://github.com/vnatraj1/2S-ESS> (2022), has the same 2stream 2.4 (21 of our 32 files
  are identical but for spacing, the other 11 differ in places) under the GPL 3. Its README: "originally developed by Robert
  Spurr (RT Solutions, Inc.) and optimized by Vijay Natraj".
* The paper: R. Spurr and V. Natraj, "A linearized two-stream radiative transfer code for fast approximation of
  multiple-scatter fields", JQSRT 112, 2630-2637, 2011, doi:10.1016/j.jqsrt.2011.06.014. The work was done for JPL's OCO
  project; it says the code "is in the public domain, and may be obtained free of charge" from Robert Spurr.

The GPL text is installed with 2stream, as before.

## The RT packages are stale

The three RT packages were built from framework commits older than `thirdparty/` (the second `rifle` merge,
2026-11-23, plan F0 step 2). That is why `env/Makefile` builds LIDORT, VLIDORT and 2stream from here and
installs them over the packages' files in the environment. To go back to the packages: set the three recipes'
`tag` to a framework release that has today's `thirdparty/`, raise their build numbers, rebuild them into
`muses-conda-channel`, update the locks, and set `BUILD_THIRDPARTY_RT=no`.

## Known broken

Checked 2026-12-08 by building each fallback alone in a scratch build directory with its own install prefix
(`-DBUILD_LUA=ON -DBUILD_LUABIND=ON -DBUILD_BLITZ=ON`, `ninja lua luabind blitz`, against `env/linux`). Framework
itself was not built against the vendored Lua and luabind.

* **luabind under CMake 4 (fixed).** Its `cmake_minimum_required` is older than CMake 4 accepts, so
  `-DBUILD_LUABIND=ON` failed (plan §15.2). `luabind.cmake` now passes `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`, as the
  supplement's luabind recipe does, and installs into `THIRDPARTY_INSTALL_PREFIX` (where `thirdparty/CMakeLists.txt`
  looks for it) rather than `CMAKE_INSTALL_PREFIX`; the two are the same unless `THIRDPARTY_INSTALL_PREFIX` is set.
  It builds with gcc 16 (a few `-Wcast-function-type` warnings). `FindLuabind.cmake` itself works under CMake 4.5
  (the Lua compile check, `env/README.md`, finds the package with it); its `find_package(Lua52 QUIET)` names a
  module that doesn't exist and does nothing, Lua is found by `find_package(Lua 5.2)` before it.
* **No byproducts for Ninja (fixed).** `lua.cmake`, `luabind.cmake` and `blitz.cmake` declared no
  `BUILD_BYPRODUCTS`, so with Ninja a target linking `liblua.so`, `libluabind.so` or `libblitz.so` stopped with "no
  known rule to make it" unless the library was built first by name. Each now names its library, as the RT
  `.cmake` files do.
* **The vendored Lua build is old-fashioned (recorded).** `lua.cmake` uses gentoo's shared library patch, written
  for Lua 5.1.1: it needs a `libtool` on the `PATH` (none in the environment, `/usr/bin/libtool` was used), libtool
  links `liblua.so` with the *system* gcc (`x86_64-pc-linux-gnu-gcc`), not the conda compiler, and the library is
  named `liblua.so.5.1.1` although it is 5.2.2. It builds. Not worth fixing: the Lua compile check uses
  conda-forge's `lua`, and nothing else builds Lua.
* **A system Lua is picked up by every build (recorded).** Without luabind, `find_package(Lua 5.2)` still finds
  e.g. `/usr/lib64/liblua5.4.so` and adds its include directory and library to every target (nothing is linked
  against it in the end). `make -C env configure VARIANT=lua` names the environment's Lua explicitly for this reason.
* **Building against the RT packages compiles but is inconsistent (recorded).** With `BUILD_THIRDPARTY_RT=no`, a
  fresh build directory finds the packages' `.mod` files (FT0 made `FindVlidort` require them) and the Fortran
  interface code compiles, but against `v1.12.0`'s parameters (`MAXBRDF_IDX` 16 in LIDORT and 19 in VLIDORT, not 21) while
  `spurr_brdf_types.h` has the Ross-Li kernels 20 and 21. Use `BUILD_THIRDPARTY_RT=yes` until the packages are
  rebuilt (above).
* **The vendored Lua is 5.2.2, the luabind package uses 5.5.** Nobody has built framework against the vendored pair
  with gcc 16; luabind 0.92 builds against 5.2.2 (above) and against 5.5 (the package).

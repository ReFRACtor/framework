# ReFRACtor framework modernization: progress log

What each step of `modernization_plan.md` did, measured and found (§1 rule 9 there). The plan keeps what each
step is for, a one-line status and what is left; this file keeps the record. Newest entries at the end.

## The bug list

One row per bug from the moment it is found (§1 rule 9). Status: open, fixed, accepted, code deleted. Backport:
undecided, yes, no, not applicable.

| # | Bug | Test that shows it | Found in | Status | Fix commit | Backport |
|---|---|---|---|---|---|---|
| 1 | `bindings/python/CMakeLists.txt` asks `distutils.sysconfig` for the python install directory. `distutils` left the standard library in python 3.12, so without `setuptools` (whose shim answers instead) `PYTHON_INSTALL_DIR` is empty, and `setup_fp_env.sh` and `RefractorConfig.cmake` get no python path; configure only prints a traceback | None yet: configure in an environment without `setuptools` | FT0, env (2026-11-24) | open (worked around: `setuptools` in `env/linux`) | | undecided |
| 2 | `ninja install` runs `pip install --prefix ... <source>` (`bindings/python/CMakeLists.txt`) without `--no-deps --no-build-isolation`, so it downloads the build backend into an isolated environment and installs undeclared run-time dependencies from PyPI into the conda environment, outside the lock: `future`, `nlopt`, `progressbar33` (from `setup.py`'s `install_requires`) on 2026-11-24. It also writes `python/refractor_framework.egg-info` into the source tree (ignored by git), which every build directory shares | None yet: `grep Collecting build.log` after an install | FT0, env (2026-11-24) | open | | undecided |

## 2026-11-24: the framework development environment (FT0, environment)

Maintainer, 2026-11-24: framework builds get their own environment, separate from `muses-env`.

* `env/` (new, as geocal's `env/`): `Makefile` (`create-env`, `recreate-env`, `update-env`, `update-lock`,
  `configure`), `linux/pixi.toml` and `linux/pixi.lock`, `README.md`, `.gitignore` (`Makefile.local`). The
  channel path is written `fake-muses-conda-channel` in the committed files and replaced by the supplement's
  `muses-conda-channel` when the environment is made, as geocal and the supplement do.
* The environment is `../framework-build/pixi-env` (3.6 GB); build directories are
  `../framework-build/build-<type>` (`make -C env configure BUILD_TYPE=Debug`), installing into the environment.
  The old `framework-build/build_conda*` directories (September, `muses-env`) are left alone.
* Contents: gcc, g++ and gfortran 16.2 (the RT packages' `.mod` files need gfortran 16), Boost 1.92 (the
  supplement's `variants.yaml`), python 3.13 (the plan's minimum, so the locked environment is the minimums
  build), SWIG 4.5.1 until F5, `lidort` build 4, `vlidort` build 1 (the `rifle` thermal fixes) and
  `lidort-twostream` from the supplement's channel, and FT0's tools: `gcovr` 8.8, `pytest-cov`, `clang-tools`
  and `clang-22` 22.1. No MUSES package, no conda `refractor-framework`, so `ninja install` overwrites nothing
  that a `pixi install` can put back (the `muses-env` problem in `AGENTS.md`).
* **conda-forge packages published after 2026-11-16 are left out** (`exclude-newer` on the conda-forge channel
  only; a workspace-wide `exclude-newer` also dropped the supplement's `lidort` and `vlidort` to their old
  builds, since those were built on 2026-11-22). The first solve without it had 38 packages less than a week old.
* Found: bug 1 (`distutils`). `muses-env` hid it because it has `setuptools`.
* `pytest` is held below 8.2 there (`<8.2`, as the supplement's recipe): with pytest 9.2 every python test
  module failed to import (`test_support/approx.py` imports `_pytest.python_api`). FT0's fix of the test
  support removes the pin.
* **The Debug build** (`make -C env configure`, then `ninja all install test_all` under `pixi run`; full ABSCO
  tables `/bigdata/smyth/absco` through `env/Makefile.local`): builds and installs. 9,082 lines with `warning:`
  in the build log (not yet sorted: FT0's baseline counts them by file and flag). No `-DNDEBUG` in `build.ninja`.
  `import refractor.framework` works after `source $CONDA_PREFIX/setup_fp_env.sh`.
* Found: bug 2 (`ninja install`'s `pip install` takes `future`, `nlopt` and `progressbar33` from PyPI, and an
  isolated build backend).
* **C++ unit tests** (`ninja unit_test`, `CTEST_PARALLEL_LEVEL=20`, `OPENBLAS_NUM_THREADS=1`): **199 of 199
  suites pass**, 107 s (the longest `first_order_rt_lambertian`, 107 s; `pca_rt` and the two
  `first_order_rt_coxmunk*` about 60 s). So the thermal cases that came with the `rifle` merge pass against
  `lidort` build 4 and `vlidort` build 1.
* **Python tests** (`pytest -n 20 python/test` with `abscodir=/bigdata/smyth/absco`): **109 passed, 17
  skipped**, 12 s, `thermal_rt_test.py` among the passes. The skips: 11 unconditional, 4 for Lua not compiled
  in, 2 "ABSCO aer/coeff test file not found" (the test's path under `abscodir` is to be checked in FT0's list
  of tests that never run).
* Not done here (the rest of FT0): the Release build, the full `ninja all_test`, the long tests, the warning
  and per-suite timing baselines.

## 2026-11-24: `env/` on frenchpeas, RT libraries from `thirdparty/`

After the merge of `rifle2` into `develop_2_0` (`49758c4b`), which put `env/` together with the second `rifle`
merge (Ross-Li BRDF, `MAXBRDF_IDX` = 21): `env/Makefile` has `BUILD_THIRDPARTY_RT=yes` (`4e5155c4`), so
`make configure` passes `-DBUILD_LIDORT=ON -DBUILD_VLIDORT=ON -DBUILD_TWOSTREAM=ON`.

* `make -C env configure BUILD_TYPE=Debug` on frenchpeas made `../framework-build/pixi-env` from the lock and
  configured `../framework-build/build-debug` (ABSCO from `$MUSES_ABSCO_DIR`, `/data2/smythdata/Absco`). cmake
  finds the conda `lidort`, `vlidort` and `twostream` and then reports "Building ... from source" for each.
  It also warns that `CMAKE_INSTALL_LIBDIR` is not used by the project.
* `ninja all && ninja install && ninja test_all` under `env -i`: no errors.
* **C++ unit tests** (`ninja unit_test`, `CTEST_PARALLEL_LEVEL=12`): **204 suites, 203 pass, 1 skipped**
  (`unit/absco_coeff`), 263 s. `ross_li_lidort`, `ross_li_vlidort`, `twostream_driver` and the
  `vlidort_driver_*` suites, which need the new `thirdparty/`, pass.
* **Python tests** (`ninja python_test`): **113 passed, 17 skipped**, 125 s.
* Not looked at: why `absco_coeff` skips here (the earlier run on `rifle` had 199 of 199 passing); the 17
  python skips are the same count as on `rifle`. Both belong to FT0's list of expected skips per machine.

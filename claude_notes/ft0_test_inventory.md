# FT0: tests that never run, skips, files written (2026-12-06)

Read-only inventory for Phase FT0 of `modernization_plan.md` (tree at `edff502b`), made by a sub-agent by
reading and grepping, nothing run; checked by the plan's session where marked. The baseline run (progress
log) confirms or corrects the counts.

## 1. C++ test code that never compiles or runs in the normal build

| Where | Why | Lost |
|---|---|---|
| `serialized_configuration_fixture_test.cc` (8 `#ifdef HAVE_LUA` blocks), all of `lib/Lua/` | `HAVE_LUA` only with Luabind found or `BUILD_LUABIND` | Lua against serialized comparisons; Lua tests (compile-only by decision, §15) |
| `oss_forward_model_test.cc`, `oss_interface_test.cc` | compiled only if `OSS_FOUND`, and both suites `disabled()` | OSS (Q5: delete?) |
| **`lib/RadiativeTransfer/nonuniform_lsi_rt_test.cc`, `lib/Implementation/spectrally_resolved_noise_test.cc`, `lib/Support/state_vector_test.cc`, `lib/Support/string_vector_to_char_test.cc`** | **on disk, in no `TEST_SOURCES`** (checked: 0 matches in their `CMakeLists.txt`; last changed 2019, 2015, 2020, 2020) | four suites never built: FT2 decides test or delete |

`boost_suite_name.sh` misses nothing today: every suite is a `BOOST_FIXTURE_TEST_SUITE` at line start, 19
files have several suites (all found), no duplicate names. It is still made only at configure time (FT0's
consistency check).

## 2. Disabled cases and skips in C++

* `disabled()`: suites `oss_interface`, `oss_forward_model`; case `solar_absorption_gfit_file/basic` ("crashes
  in subroutine solar_pts in the Fortran implementation"). No `enabled_if`, `precondition`, `depends_on`.
* Env-var skips (`unit_test_support.h:145-170`: `BOOST_WARN_MESSAGE` then `return`, reported as passed):
  `is_long_test` (`L2_FP_LONG_CHECK`/`L2_FP_REALLY_LONG_CHECK`: `lsi_rt`, `l_rad_rt` x4, `connor_cost_function`
  x2, `standard_forward_model` x3, `atmosphere_standard` x3), `is_really_long_test` (`lsi_rt` x3),
  `is_timing_test` (`L2_FP_TIMING_CHECK`: `l_rad_rt`, `ils_instrument`, `fluorescence_effect`, `absco_hdf`,
  `atmosphere_standard`); `chapman_boa_rt_test.cc:86` (`L2_FP_RT_GEN`, a generator that overwrites an expected
  file in the source tree).
* **Silent passes** (§3 of geocal's lessons: should skip by name): `absco_coeff_test.cc:16,119` prints "Test
  Skipped." and returns when the NO2 coeff file is missing (it exists in `/data2/smythdata/Absco/coeff`);
  `absco_coeff_test.cc` serialization case and `lidort_driver_test.cc:328` return silently without serialization
  support (always present now: F0 step 7 deletes the guards); the "too few geometries/beams" skips in
  `vlidort_rt_test.cc:128`, `vlidort_driver_test.cc:881,1064`, `lidort_driver_test.cc:952`,
  `twostream_driver_test.cc:924`, `lidort_interface_masters_test.cc:19,28,101,175` use `BOOST_TEST_MESSAGE`,
  invisible at ctest's default log level.
* No C++ test returns when `abscodir` is missing: they fail (as `AGENTS.md` says).

## 3. Python skips

No `conftest.py`, no `xfail`, `importorskip` or `pytest.skip()`. Helpers in `test_support/test_support.py`
(`skip`, `skipif`, `require_serialize`, `require_multi_view`).

| Group | Count | Where |
|---|---|---|
| unconditional `@skip` | 12 decorators | `swig_interface_test.py` x5 (no `HeritageFile`), `lua_test.py:12,38`, `scipy_constrained_test.py:7`, `nlopt_constrained_test.py:8,76`, `director_example_test.py:279` (weak_ptr), `solar_absorption_and_continuum_test.py:7` |
| Lua (`hasattr(rf, "LuaState")`) | 3 | `lua_test.py:44,100,124` |
| data file under `ABSCODIR` | 2 | `absco_aer_valid_range_test.py:11` (aer CH4), `absco_coeff_test.py:11` (coeff O3); both files exist under `/data2/smythdata/Absco`, so the 2026-11-24 skips mean `ABSCODIR` was unset or pointed at the reduced tables (`test_support.py:15` reads `ABSCODIR`, `pytest_wrap.sh` sets `abscodir`: check) |
| `require_serialize` | 14 | always satisfied now |
| `require_multi_view` | 2 | VLIDORT built with fewer than 5 geometries |
| silent optional module | 2 | `swig_shelve_test.py:60,64` (`jsonpickle`), `scipy_constrained_test.py:3-5` |

The 2026-11-24 run reported 17 skips (11 unconditional, 4 Lua, 2 ABSCO); the decorator counts above differ by
one each way: reconcile against the baseline run's `-rs` output.

## 4. Files tests write

C++ into the current directory: `array_ad_io.txt`, `hdf_file_write.h5`, `output_hdf_iteration.h5` (all
cleaned up at exit), **`atm_rayleigh.new`, `atm_zeroext.new` (`atmosphere_standard_test.cc:143,146`) and
`lidort_setup` (`lidort_interface_masters_test.cc:411`), not cleaned up**. No two suites write the same name,
so geocal's per-case run directories aren't needed; the three uncleaned files get `add_file_to_cleanup`.
Writers into the source tree's `expected/` are all behind guards that are off (`OUTPUT_EXPECTED`,
`L2_FP_RT_GEN`, ...). Python: every writer uses the `isolated_dir` fixture or `tmp_path`.

## 5. try/catch as skip

None in C++ or Python tests.

## 6. The pytest pin

`test_support/approx.py:3` imports `_pytest.python_api.ApproxBase` as the base of seven comparators. pytest has
no public `ApproxBase`; replace with plain classes holding `expected`, `rel`, `abs`, `nan_ok` that compare
parts with the public `pytest.approx`. (The sub-agent also reported a bare `approx(...)` at line 74 as a likely
`NameError`; checked: it is the module's own `approx()` at line 102, defined before any call. Not a bug.)

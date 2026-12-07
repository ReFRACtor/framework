# FT2: triage table for the maintainer (prepared 2026-12-06)

For FT2 of `modernization_plan.md` ("for each large untested area: test it, delete it, or accept it"). Prepared
read-only by a sub-agent from FT1's coverage (`ft1_coverage_2026-12-06.md`; per-file data in
`../framework-build/build-debug-coverage/coverage/`), the SWIG `.i` files, framework's python, and the **installed**
copy of refractor-muses in `muses-env` (its source repository and other instrument repositories were not searched:
every DELETE below carries that caveat). Two claims checked by the plan's session: no test references
`MaxAPosterioriSqrtConstraint` while `refractor/muses/cost_function.py:108` constructs it; nothing outside its own
files uses `RadiantDriver`.

"Lines": executable lines. "C++ / +py": coverage from the C++ tests alone / with the python tests. Users: **fw**
framework C++ outside the area, **fwpy** `python/refractor`, **SWIG** bound in a `.i`, **muses** the installed
refractor-muses (`muses`, `muses_py_fm`, `omi`, `tropomi`, `old_py_retrieve_wrapper`, `osr_ml`). Lua registration
counts as no live user (Lua is compile-only, §15).

**Decisions:** the column "Maintainer" is empty until the sitting; the decisions then go to the plan (FT2) and the
progress log.

## A. Suggested TEST (FT3 to FT7)

| # | Area | Lines | C++ / +py | Users | Why | Maintainer |
|---|---|---|---|---|---|---|
| A1 | **`MaxAPosterioriSqrtConstraint`, `ModelMeasureStandard`, `MaxAPosterioriStandard`** | 284 | **0% / 0%** | SWIG; **muses `cost_function.py:108` constructs it**, 7 more files | The muses cost function; no framework test touches it. Highest priority (FT3, FT6) | |
| A2 | **L_rad scalar path** `l_rad_fortran/l_rad_second_ionly.F90` | 1,244 | **0% / 0%** | `l_rad_driver.cc:491` when `nstokes==1`; LRadRt used by muses | The whole I-only second-order branch untested; one scalar case | |
| A3 | L_rad Fortran remainder (15 files, `l_rad_driver_f.F90`) | 4,627 | 56% / 56% | LRadRt | Gaps: `geometry_pool`, `l_surface*`, `l_sscorr_pp` (surface and pseudo-spherical options) | |
| A4 | PCA Fortran, compiled part | 2,405 | 18% / 18% | PCARt (muses, 3 files) | `pca_eigensolvers` 15%, `UVVSWIR_Eofpc_CreateBin` 9% (a training tool); see H4 | |
| A5 | `empirical_orthogonal_function` | 180 | 28% / 28% | SWIG, fwpy, muses OMI | | |
| A6 | `standard_forward_model` | 133 | 41% / 62% | SWIG, fw, fwpy, muses (5 files, subclassed once) | Core class | |
| A7 | `forward_model_with_cloud_handling` | 118 | 63% / 63% | SWIG, fwpy, muses | `.h` 25% (sub state vector overrides) | |
| A8 | `absco_aer` | 365 | 63-70% | SWIG | Changed 2026-11-21; 122 lines uncovered | |
| A9 | `sub_state_vector_array.h`, the `*_direct` classes, `generic_state` | 211 | 41%; 7% / 30%; 0% / 21% | muses (`GenericState`, the `*Direct` classes, `SubStateVectorArray`) | New in 2026 with no C++ tests | |
| A10 | `connor_solver`, `connor_convergence`, `connor_cost_function.h` | 414 | 33-59% | SWIG, fwpy; fw: `error_analysis`, `output_hdf_iteration`, Lua; muses none | Only if kept (D2) | |
| A11 | `nonuniform_lsi_rt_test.cc` (never built) | 161 test lines | — | tests LsiRt, `NonuniformSpectrumSampling` (built, 66%) | Add to `TEST_SOURCES`; both cases really long | |
| A12 | `state_vector_test.cc` (never built) | 66 test lines | — | `StateVector` (core) | Two cases; no reason it was left out | |
| A13 | Small state-vector classes: `ground_emissivity_polynomial`, `ground_*_piecewise`, `radiance_scaling_sv_fit`, `temperature_level_offset`, `absorber_vmr_level_scaled`, `fluorescence_effect.h`, `stokes_coefficient_fraction` | ~330 | 15-48% | SWIG, fwpy creators; muses `TemperatureLevelOffset` | Cheap jacobian and mapping tests (FT3) | |
| A14 | `first_order_rt.cc`, `first_order_interface_serialization.cc` | 835 | 11%; 0% | FirstOrderRt: SWIG, fwpy, muses (2) | The serialization file is never round-tripped (FT3(a)) | |
| A15 | Python `factory/creator/{forward_model,retrieval,absorber,ground,instrument,atmosphere,solar_model,modifier,value}.py` | ~1,500 stmts | 16-47% | **muses: about 40 uses in 10+ files** (`creator.retrieval.NLLSSolverLM`, `creator.forward_model`, `creator.absorber`, `creator.gmao`, `creator.rt`) | The configuration layer downstream code is written against (FT5, FT6) | |
| A16 | Python `refractor_config`, `param`, `process_config`, `read_shelve` | | 76-82% | muses (11, 3, 1 files) | Finish in FT6 | |
| A17 | Python OSS director `director/oss_forward_model*.py` | | 81% | **tropomi uses `rf.director.OSSForwardModel`** | Pure python, not the C++ AER OSS (D1) | |

## B. Suggested DELETE (no user found; installed muses only)

| # | Area | Lines | C++ / +py | Evidence | Last change | Maintainer |
|---|---|---|---|---|---|---|
| B1 | `spectrally_resolved_noise.{cc,h}` and its test | ~150 | not built | In no `CMakeLists.txt`; the test includes `gosat_noise_model.h`, which doesn't exist; no `.i`, no users | 2015-12-16 | |
| B2 | `radiant_driver.{cc,h}`, `radiant2.8_direct.F90` | 91 C++, 586 Fortran | **0%** | Compiled, but no `.i`, nothing references `RadiantDriver`, muses none | 2024 (touch) / 2018 | |
| B3 | `pca_fortran/pca_correction_plus.f90` | 426 | **0%** | Compiled; no `use pca_correction_plus_m` anywhere | 2019-10-03 | |
| B4 | `pca_fortran/Thermal_Eofpc_CreateBin.f90`, `CrossOver_Eofpc_CreateBin.f90` | ~1,900 file lines | not built | On disk, in no CMake list | 2019 | |
| B5 | `atmosphere_legacy` (Q5) | 420 | 40% / 35% | No non-test user; **but it is the reference in three comparison tests against `AtmosphereStandard`** (`atmosphere_standard_test.cc`, `optical_properties_test.cc`, `optical_properties_lsi_test.cc`): save their expected values as data first | 2020-09-10 | |
| B6 | `fd_forward_model`, the `Perturbation` interface | 57 | **0%** | Users only `CompositePerturbation`, `BadSampleNoiseModel`; fwpy, muses none | 2015/2020 | |
| B7 | `nlls_problem_scaled`, `fm_nlls_problem`, `connor_solver_map` | 211 | **0%** | Users only each other and Lua; `connor_solver_map` no `.i`; muses none (OCO-2 L2FP era) | 2020-06-24 | |
| B8 | `connor_iteration_log`, `solver_iteration_log`, `log_timing` | 159 | **0%** | Lua and `ConnorSolver` observers only; muses none; goes with D2 | 2018-2021 | |
| B9 | `hdf_constant`, `apply_instrument_units`, `solar_absorption_gfit_file` (+ `_f.F90`) | 149 | **0%** | Only `register_lua.cc`; gfit reader OCO-era (and bug 4) | 2015-2020 | |
| B10 | `first_order_debug.f90` | 131 | 0% | Debug output routine, compiled, never run (keep as C10 if wanted) | 2020-10-21 | |

## C. Suggested ACCEPT (leave as is, or a cleanup with no test)

| # | Area | Why | Maintainer |
|---|---|---|---|
| C1 | `old_constant.{h,cc}` (Q5) | **Used in 29 files** (RT drivers, absorbers, doppler, spectral domain); constants only. Not deletable; at most merged into `Constant` in F1 | |
| C2 | `lib/Example` (Q5) | 86% / 94%; test fixtures (`Level1bAverage`, `Level1bCache`, `BadSampleNoiseModel`, `met_data_fixture`); move under the test tree at most | |
| C3 | `director_example` | Exists to test SWIG directors; only python reaches it (65-77%) | |
| C4 | NLLS test problems (Q5: bard, brown, freudenstein_roth, helical_valley, jennrich_sampson, meyer, powell, powell_singular, rosenbrock2, the ml problems, `gsl_lsp/mdm/sm_lsp`) | 81% / 89%; the fixtures of the GSL solver tests (deleting them deletes the only tests of `NLLSSolverGSL`); move to the test tree at most; follows D2 | |
| C5 | GSL solver stack (`nlls_solver_gsl*`, `cost_minimizer_gsl`) | 61% / 66%; tested through C4; follows D2 | |
| C6 | 0% `.cc` stubs in `lib/Interface` and `lib/Support` (25 files) | Only `serialize()` templates; covered by FT3(a)'s round trip, nothing to decide | |
| C7 | Template headers (`hdf_file.h`, `auto_derivative.h`, `array_ad.h`, `linear_interpolate_ad.h`) | Counted per instantiation; tested through their users | |
| C8 | `lsi_rt` | 2% / 59%: its suite is all long tests; confirm with FT0's long run | |
| C9 | `raman_sioris`, `pca_rt`, `l_rad_rt`, the generated interface masters | 60-75%; enough for FT | |
| C11 | `python/refractor/framework/test/test_support.py` | A helper shipped in the package; 0% because the tests use their own copy | |

## D. ASK (needs the maintainer's knowledge)

| # | Question | Evidence | Maintainer |
|---|---|---|---|
| D1 | **C++ AER OSS** (Q5): `oss_forward_model`, `oss_interface`, `oss_retrieval_flags`, `oss_configuration_fixture`, `string_vector_to_char`, their two disabled test suites, `FindOSS.cmake` (~1,570 lines) | Built only with `OSS_FOUND` (not here); muses uses its own `muses-oss` through `muses_oss_handle.py` and never calls these. Delete? (Not the python OSS director, A17.) | |
| D2 | **The Lua-era OCO-2 solver families**: `ConnorSolver` (A10), the GSL stack (C5), B7, B8 | muses uses `NLLSMaxAPosteriori` and `NLLSSolverLM`, not Connor or GSL; framework's users are Lua, `error_analysis`, `output_hdf_iteration`. Keep for OCO (§0: OCO may be connected again), or delete? | |
| D4 | `level_1b_cache`, `level_1b_scale_radiance`, `initial_guess_value` (37-62%, 21%) | Only Lua, tests and `merra_aerosol`; muses none | |
| D5 | `ils_fast_apply`, `ils_table` | muses uses both (`refractor_fm_object_creator.py`, `omi/config/base_config.py`): suggested TEST | |
| D6 | Python `executor/`, `output/`, `input/gmao.py` (F7 deletes it), `config/muses_simulation.py`, `muses_osp.py`, `version_util.py`, `plot.py`, `creator/muses.py` (~1,350 stmts, 11-38%) | The executor and output stack is used only by `bin/*.py` and `ComparisonExecutor`; muses: `MusesUipSimConfig` subclassed in `omi`, `creator.muses.*` used in `omi`, `GMAOSupplier` through `creator.gmao`; `version_util.py` runs at configure time. Test, delete, or accept part by part? | |

## E. `bin/` and `support/utils/` (installed by `CMakeLists.txt`; no test runs any of them)

| Program | Problem | Suggested | Maintainer |
|---|---|---|---|
| `bin/construct_config_diagram.py` | `from refractor.executor import ...` (old path; now `refractor.framework.executor`), `pygraphviz` not installed: fails at import | DELETE or fix (ASK) | |
| `bin/write_optical_properties.py` | the same old import; `progressbar` | DELETE (ASK) | |
| `bin/run_rf_config.py` | current imports; the only driver of the executor stack (D6); untested | ASK | |
| `support/utils/l2_fp.py` | python 2: `import imp` (gone in 3.12) | DELETE | |
| `support/utils/l2_fp_fm_errors.py` | `six`, `refractor.fp_perturbation` (doesn't exist) | DELETE | |
| `support/utils/offline_ils.py` | python 2 (`past`, `builtins`) | DELETE | |
| `support/utils/create_solar_tables.py` | `refractor.factory` (old path) | ASK (solar table builder) | |
| `support/utils/compare_hdf`, `timing_summary` (ruby) | unused | DELETE (ASK) | |
| `support/utils/h5diff_git_wrap` (sh) | a git diff driver for HDF files | ACCEPT / ASK | |

## D2. Added after the long run (2026-12-06)

| # | Question | Evidence | Maintainer |
|---|---|---|---|
| D7 | **The long cases that fail the first time they run** (bugs 10 to 12: `lsi_rt` 2.4e-6 against 1e-7; `connor_cost_function` about 1e-4 relative; `standard_forward_model` jacobian 0.06 against 1e-5). Expected values stale, or the code wrong? | Never run before; nothing records where their expected values came from. Suggested: compare against the oldest build available (1.12 on `maintain_1.12`, or an older conda package) before regenerating any value; regenerate only with that evidence | |
| D8 | **`error_analysis/basic` checks nothing** (bug 14: its body is `if (false) {`, since 2022) | Fix it (find why it was switched off) or delete it | |

## F. The four never-built test files

`nonuniform_lsi_rt_test.cc` TEST (A11); `state_vector_test.cc` TEST (A12); `spectrally_resolved_noise_test.cc`
DELETE (B1); `string_vector_to_char_test.cc` follows D1.

## G. Surprises

1. `MaxAPosterioriSqrtConstraint` and `ModelMeasureStandard`: 0% in C++ and python, central to muses (A1).
2. The scalar L_rad path (1,244 Fortran lines) is untested (A2).
3. About 5,200 lines of dead Fortran: `pca_correction_plus.f90`, `radiant2.8_direct.F90` compiled and never called;
   two PCA training files not even in CMake (B2 to B4).
4. `pca_eigensolvers.f90` has a python test (`pca_eigensolver_test.py`) but 15% in both columns: check whether the
   python run collects Fortran counters there, or whether the test reaches it (FT1 follow-up).
5. `atmosphere_legacy` is dead in production but the reference of three comparison tests (B5).
6. `old_constant.h` is used in 29 files: Q5's "if unused" is answered (C1).
7. 7 of the 12 programs in `bin/` and `support/utils/` fail at import, and all are installed (E).
8. tropomi uses the python OSS director, so "OSS lives in muses" holds for the C++ AER OSS only (A17, D1).

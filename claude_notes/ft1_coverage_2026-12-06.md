# FT1: the first coverage numbers (2026-12-06)

`script/coverage.sh` over `build-debug-coverage` (`-O0 --coverage`, tree `e14f2175`, frenchpeas), counters
zeroed before each of the C++ run (1,892 s) and the python run (143 s, `-n 10`); written by a sub-agent, one file
(`fp_time.cc`, 19 of 32 lines) checked by hand against gcov. A line counts as covered when any instance of it ran.
The C++ tests skip the long, really long and timing cases and the multi-view ones (34), so "C++ alone" is low by
what those would add (`lsi_rt.cc` is 3% alone because its suite is all long tests). Below: the script's
`summary.md` as written.


## Hand-written C++ in `lib/` by directory (distinct executable lines)

Files at 0%: no line run by the C++ tests alone. Excluded: tests, fixtures, the generated RT interface, lib's Fortran.

| Directory | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| `lib/Interface` | 161 | 21 | 2,621 | 62.6% | 67.2% |
| `lib/Implementation` | 261 | 26 | 10,541 | 61.8% | 63.7% |
| `lib/RadiativeTransfer` | 67 | 4 | 4,871 | 75.5% | 79.4% |
| `lib/StateMapping` | 20 | 2 | 376 | 65.7% | 71.5% |
| `lib/Support` | 94 | 5 | 3,917 | 74.8% | 77.2% |
| `lib/Example` | 8 | 0 | 220 | 85.9% | 94.5% |
| **Total** | 611 | 58 | 22,546 | 67.4% | 70.3% |

## Separate lines (not in the table above)

| Part | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| Generated RT interface (LIDORT, VLIDORT, Spurr, 2stream, first order) | 22 | 2 | 28,436 | 57.5% | 57.6% |
| `lib/` Fortran, not generated | 28 | 5 | 9,857 | 42.1% | 42.7% |

| Part | Files | Lines | Run by python tests |
|---|---|---|---|
| SWIG wrapper (`bindings/python/swig/*_wrap.cxx`, python tests) | 298 | 1,202,864 | 10.5% |

Hand-written lines by file coverage (C++ tests alone): 1,066 in files at 0%, 3,073 in files at <50%, 10,945 in files at 50-80%, 7,462 in files at >=80%

## The 30 largest hand-written C++ gaps (C++ tests alone)

| Uncovered / lines | Covered | C++ + python | File |
|---|---|---|---|
| 211 / 217 | 3% | 60% | `lib/RadiativeTransfer/lsi_rt.cc` |
| 199 / 332 | 40% | 40% | `lib/Implementation/atmosphere_legacy.cc` |
| 159 / 451 | 65% | 65% | `lib/Support/hdf_file.h` |
| 131 / 131 | 0% | 0% | `lib/Implementation/model_measure_standard.cc` |
| 122 / 335 | 64% | 64% | `lib/Implementation/absco_aer.cc` |
| 110 / 153 | 28% | 28% | `lib/Implementation/empirical_orthogonal_function.cc` |
| 105 / 261 | 60% | 60% | `lib/Implementation/connor_solver.cc` |
| 103 / 103 | 0% | 0% | `lib/Implementation/max_a_posteriori_sqrt_constraint.cc` |
| 97 / 554 | 82% | 82% | `lib/Implementation/absorber_absco.cc` |
| 94 / 94 | 0% | 0% | `lib/Implementation/log_timing.cc` |
| 89 / 317 | 72% | 75% | `lib/RadiativeTransfer/l_rad_rt.cc` |
| 88 / 88 | 0% | 0% | `lib/RadiativeTransfer/radiant_driver.cc` |
| 86 / 320 | 73% | 80% | `lib/Interface/optical_properties_imp_base.cc` |
| 83 / 83 | 0% | 0% | `lib/Implementation/connor_solver_map.cc` |
| 80 / 375 | 79% | 79% | `lib/Support/auto_derivative.h` |
| 78 / 270 | 71% | 71% | `lib/Support/array_ad.h` |
| 78 / 263 | 70% | 70% | `lib/RadiativeTransfer/pca_rt.cc` |
| 67 / 170 | 61% | 61% | `lib/RadiativeTransfer/raman_sioris.cc` |
| 66 / 269 | 75% | 84% | `lib/Implementation/atmosphere_standard.cc` |
| 64 / 176 | 64% | 64% | `lib/Implementation/ground_brdf.cc` |
| 64 / 82 | 22% | 26% | `lib/Implementation/initial_guess_value.cc` |
| 63 / 100 | 37% | 40% | `lib/Implementation/level_1b_cache.h` |
| 61 / 141 | 57% | 57% | `lib/Implementation/absorber_xsec.cc` |
| 59 / 245 | 76% | 76% | `lib/Implementation/nlls_solver_lm.cc` |
| 58 / 219 | 74% | 74% | `lib/Implementation/aerosol_optical.cc` |
| 58 / 181 | 68% | 68% | `lib/Implementation/absco_coeff.cc` |
| 57 / 155 | 63% | 63% | `lib/Support/spectral_domain.cc` |
| 57 / 88 | 35% | 35% | `lib/Implementation/atmosphere_legacy.h` |
| 57 / 60 | 5% | 65% | `lib/Support/director_example.h` |
| 56 / 130 | 57% | 57% | `lib/Support/linear_interpolate_ad.h` |

Files at 0% (C++ tests alone): `lib/Implementation/model_measure_standard.cc`, `lib/Implementation/max_a_posteriori_sqrt_constraint.cc`, `lib/Implementation/log_timing.cc`, `lib/RadiativeTransfer/radiant_driver.cc`, `lib/Implementation/connor_solver_map.cc`, `lib/Implementation/nlls_problem_scaled.cc`, `lib/Implementation/fm_nlls_problem.cc`, `lib/Implementation/solver_iteration_log.cc`, `lib/Implementation/fd_forward_model.cc`, `lib/Implementation/solar_absorption_gfit_file.cc`, `lib/Implementation/connor_iteration_log.cc`, `lib/Implementation/surface_temperature_direct.cc`, `lib/Implementation/pcloud_direct.cc`, `lib/Support/string_vector_to_char.cc`, `lib/Support/director_example.cc`, `lib/Implementation/scale_cloud_direct.cc`, `lib/Implementation/hdf_constant.h`, `lib/Implementation/fd_forward_model.h`, `lib/Interface/generic_state.cc`, `lib/Interface/iterative_solver.cc`, `lib/Implementation/max_a_posteriori_standard.cc`, `lib/Implementation/apply_instrument_units.cc`, `lib/Implementation/ils_fast_apply.h`, `lib/Interface/nlls_problem_state.cc`, `lib/Interface/model_state.cc`, `lib/Interface/cost_func.cc`, `lib/Interface/cost_func_state.cc`, `lib/Interface/cost_func_diff_state.cc`, `lib/Interface/cost_func_diff.cc`, `lib/Implementation/nlls_solver_gsl_lmsder.cc`, `lib/Implementation/nlls_solver_gsl_lmder.cc`, `lib/RadiativeTransfer/radiative_transfer_retrievable.cc`, `lib/Interface/surface_temperature.cc`, `lib/Interface/scale_cloud.cc`, `lib/Interface/perturbation.cc`, `lib/Interface/pcloud.cc`, `lib/Interface/optical_properties.cc`, `lib/Interface/noise_model.cc`, `lib/Support/auto_derivative_with_unit.cc`, `lib/Support/array_ad_with_unit.cc`, `lib/StateMapping/state_mapping_scale.cc`, `lib/StateMapping/state_mapping_offset.cc`, `lib/RadiativeTransfer/radiative_transfer_imp_base.cc`, `lib/Interface/stokes_coefficient_imp_base.cc`, `lib/Interface/observation_sv_imp_base.cc`, `lib/Interface/observation_sv.cc`, `lib/Interface/nlls_solver.cc`, `lib/Interface/iterative_solver_der.cc`, `lib/Interface/cost_minimizer.cc`, `lib/RadiativeTransfer/radiant_driver.h`, `lib/Interface/max_likelihood.cc`, `lib/Implementation/log_timing.h`, `lib/Support/generic_object.cc`, `lib/Implementation/solver_iteration_log.h`, `lib/Implementation/hdf_constant.cc`, `lib/Implementation/connor_iteration_log.h`, `lib/Implementation/reference_vmr_apriori.h`, `lib/Implementation/apply_instrument_units.h`

## Python package `refractor.framework` (python tests)

43.7% (1,953 of 4,471 statements), 58 files. The SWIG-generated `refractor.framework_swig` is not included.

| Subpackage | Files | Statements | Covered |
|---|---|---|---|
| `(top level modules)` | 7 | 708 | 36.7% |
| `config` | 3 | 177 | 31.1% |
| `director` | 5 | 148 | 74.3% |
| `executor` | 5 | 307 | 35.2% |
| `factory` | 3 | 173 | 78.6% |
| `factory/creator` | 24 | 2,421 | 47.0% |
| `input` | 3 | 151 | 46.4% |
| `output` | 6 | 344 | 22.1% |
| `test` | 2 | 42 | 0.0% |

Files with the most statements not run:

| Missed / statements | Covered | Module |
|---|---|---|
| 261 / 335 | 22% | `muses_osp.py` |
| 183 / 279 | 34% | `factory/creator/forward_model.py` |
| 169 / 273 | 38% | `factory/creator/retrieval.py` |
| 144 / 242 | 40% | `factory/creator/absorber.py` |
| 134 / 233 | 42% | `factory/creator/ground.py` |
| 120 / 199 | 40% | `factory/creator/instrument.py` |
| 118 / 158 | 25% | `config/muses_simulation.py` |
| 110 / 125 | 12% | `version_util.py` |
| 106 / 145 | 27% | `factory/creator/muses.py` |
| 106 / 128 | 17% | `executor/strategy_executor.py` |
| 92 / 108 | 15% | `output/radiance.py` |
| 85 / 161 | 47% | `factory/creator/atmosphere.py` |
| 81 / 131 | 38% | `input/gmao.py` |
| 64 / 117 | 45% | `factory/creator/solar_model.py` |
| 55 / 64 | 14% | `output/solver.py` |

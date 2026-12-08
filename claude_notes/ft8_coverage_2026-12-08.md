# FT8 coverage, 2026-12-08 (compare `ft1_coverage_2026-12-06.md`)

Measured by `script/coverage.sh` on `build-debug-coverage` (environment recreated on the current lock, python
3.14; reduced test ABSCO tables), after FT3 to FT7. The C++ run had 2 failing suites and the python run 6
failing tests, all tests new in FT that depended on the full ABSCO tables or timed out at -O0 (being fixed;
their lines are a small part of the totals). The summary below is the script's, unedited.

| | FT1 (2026-12-06) | FT8 (2026-12-08) | FT8 criterion |
|---|---|---|---|
| Hand-written C++, C++ tests alone | 67.4% | **80.3%** | ≥ 80% |
| Hand-written C++, C++ + python | 70.3% | 81.0% | |
| Generated RT interface | 57.5% | 76.9% | |
| `lib/` Fortran (not generated) | 42.1% | 68.1% | |
| Python package `refractor.framework` | 43.7% | **73.2%**; **about 84% without the files F1 step 2b deletes** (`muses_osp.py`, `config/muses_simulation.py`, `factory/creator/muses.py`, `input/gmao.py`, `plot.py`, `test/test_support.py`: 854 statements, 638 not run; FT tests nothing on that list) | ≥ 80% |

# Coverage summary

## Hand-written C++ in `lib/` by directory (distinct executable lines)

Files at 0%: no line run by the C++ tests alone. Excluded: tests, fixtures, the generated RT interface, lib's Fortran.

| Directory | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| `lib/Interface` | 161 | 7 | 2,621 | 74.9% | 75.7% |
| `lib/Implementation` | 271 | 9 | 11,966 | 80.4% | 80.8% |
| `lib/RadiativeTransfer` | 67 | 4 | 4,871 | 81.7% | 83.4% |
| `lib/StateMapping` | 20 | 0 | 376 | 78.5% | 78.5% |
| `lib/Support` | 96 | 2 | 4,190 | 81.4% | 81.8% |
| `lib/Example` | 8 | 0 | 220 | 91.4% | 94.1% |
| **Total** | 623 | 22 | 24,244 | 80.3% | 81.0% |

## Separate lines (not in the table above)

| Part | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| Generated RT interface (LIDORT, VLIDORT, Spurr, 2stream, first order) | 22 | 0 | 28,436 | 76.9% | 76.9% |
| `lib/` Fortran, not generated | 28 | 2 | 9,857 | 68.1% | 68.1% |

| Part | Files | Lines | Run by python tests |
|---|---|---|---|
| SWIG wrapper (`bindings/python/swig/*_wrap.cxx`, python tests) | 299 | 1,204,915 | 9.3% |

Hand-written lines by file coverage (C++ tests alone): 339 in files at 0%, 1,742 in files at <50%, 6,829 in files at 50-80%, 15,334 in files at >=80%

## The 30 largest hand-written C++ gaps (C++ tests alone)

| Uncovered / lines | Covered | C++ + python | File |
|---|---|---|---|
| 199 / 332 | 40% | 40% | `lib/Implementation/atmosphere_legacy.cc` |
| 188 / 217 | 13% | 47% | `lib/RadiativeTransfer/lsi_rt.cc` |
| 164 / 181 | 9% | 9% | `lib/Implementation/absco_coeff.cc` |
| 159 / 451 | 65% | 65% | `lib/Support/hdf_file.h` |
| 97 / 554 | 82% | 82% | `lib/Implementation/absorber_absco.cc` |
| 94 / 94 | 0% | 0% | `lib/Implementation/log_timing.cc` |
| 88 / 88 | 0% | 0% | `lib/RadiativeTransfer/radiant_driver.cc` |
| 78 / 335 | 77% | 77% | `lib/Implementation/absco_aer.cc` |
| 78 / 83 | 6% | 23% | `lib/Implementation/connor_solver_map.cc` |
| 75 / 375 | 80% | 81% | `lib/Support/auto_derivative.h` |
| 68 / 275 | 75% | 75% | `lib/Support/array_ad.h` |
| 66 / 269 | 75% | 75% | `lib/Implementation/atmosphere_standard.cc` |
| 65 / 170 | 62% | 62% | `lib/RadiativeTransfer/raman_sioris.cc` |
| 64 / 320 | 80% | 80% | `lib/Interface/optical_properties_imp_base.cc` |
| 59 / 245 | 76% | 76% | `lib/Implementation/nlls_solver_lm.cc` |
| 58 / 219 | 74% | 74% | `lib/Implementation/aerosol_optical.cc` |
| 57 / 88 | 35% | 35% | `lib/Implementation/atmosphere_legacy.h` |
| 55 / 130 | 58% | 58% | `lib/Support/linear_interpolate_ad.h` |
| 53 / 187 | 72% | 75% | `lib/Implementation/absco_hdf.cc` |
| 53 / 155 | 66% | 66% | `lib/Support/spectral_domain.cc` |
| 51 / 94 | 46% | 46% | `lib/Support/sub_state_vector_array.h` |
| 50 / 263 | 81% | 81% | `lib/RadiativeTransfer/pca_rt.cc` |
| 49 / 114 | 57% | 57% | `lib/Implementation/aerosol_property_rh_hdf.cc` |
| 44 / 341 | 87% | 87% | `lib/RadiativeTransfer/twostream_driver.cc` |
| 43 / 176 | 76% | 76% | `lib/Implementation/ground_brdf.cc` |
| 42 / 102 | 59% | 59% | `lib/Implementation/ground_lambertian.cc` |
| 41 / 141 | 71% | 71% | `lib/Implementation/absorber_xsec.cc` |
| 40 / 195 | 79% | 79% | `lib/RadiativeTransfer/vlidort_rt_driver.cc` |
| 36 / 261 | 86% | 86% | `lib/RadiativeTransfer/spurr_rt.cc` |
| 35 / 113 | 69% | 69% | `lib/Implementation/error_analysis.cc` |

Files at 0% (C++ tests alone): `lib/Implementation/log_timing.cc`, `lib/RadiativeTransfer/radiant_driver.cc`, `lib/Implementation/solver_iteration_log.cc`, `lib/Implementation/connor_iteration_log.cc`, `lib/Support/string_vector_to_char.cc`, `lib/Implementation/hdf_constant.h`, `lib/Interface/cost_func_state.cc`, `lib/Interface/cost_func_diff_state.cc`, `lib/RadiativeTransfer/radiative_transfer_retrievable.cc`, `lib/Interface/perturbation.cc`, `lib/Interface/noise_model.cc`, `lib/RadiativeTransfer/radiative_transfer_imp_base.cc`, `lib/Interface/stokes_coefficient_imp_base.cc`, `lib/Interface/observation_sv_imp_base.cc`, `lib/Interface/observation_sv.cc`, `lib/RadiativeTransfer/radiant_driver.h`, `lib/Implementation/log_timing.h`, `lib/Support/generic_object.cc`, `lib/Implementation/solver_iteration_log.h`, `lib/Implementation/hdf_constant.cc`, `lib/Implementation/connor_iteration_log.h`, `lib/Implementation/reference_vmr_apriori.h`

## Python package `refractor.framework` (python tests)

73.2% (3,271 of 4,471 statements), 58 files. The SWIG-generated `refractor.framework_swig` is not included.

| Subpackage | Files | Statements | Covered |
|---|---|---|---|
| `(top level modules)` | 7 | 708 | 37.0% |
| `config` | 3 | 177 | 33.3% |
| `director` | 5 | 148 | 81.8% |
| `executor` | 5 | 307 | 72.3% |
| `factory` | 3 | 173 | 99.4% |
| `factory/creator` | 24 | 2,421 | 91.8% |
| `input` | 3 | 151 | 46.4% |
| `output` | 6 | 344 | 36.0% |
| `test` | 2 | 42 | 42.9% |

Files with the most statements not run:

| Missed / statements | Covered | Module |
|---|---|---|
| 261 / 335 | 22% | `muses_osp.py` |
| 118 / 158 | 25% | `config/muses_simulation.py` |
| 110 / 125 | 12% | `version_util.py` |
| 106 / 145 | 27% | `factory/creator/muses.py` |
| 81 / 131 | 38% | `input/gmao.py` |
| 59 / 108 | 45% | `output/radiance.py` |
| 54 / 128 | 58% | `executor/strategy_executor.py` |
| 51 / 279 | 82% | `factory/creator/forward_model.py` |
| 51 / 64 | 20% | `output/solver.py` |
| 49 / 67 | 27% | `output/atmosphere.py` |
| 48 / 54 | 11% | `plot.py` |
| 34 / 48 | 29% | `output/base.py` |
| 27 / 46 | 41% | `output/state_vector.py` |
| 24 / 31 | 23% | `test/test_support.py` |
| 23 / 140 | 84% | `swig_shelve.py` |

# Coverage at the end of F1 (2026-12-27)

Written by `script/coverage.sh` on `build-debug-coverage` at `b4e7c804` (reduced ABSCO tables, -O0); all 291 C++ suites
and the Python suite passed. Against the end of F0 (`coverage_f0_end_2026-12-19.md`): hand-written C++ by the C++ tests alone
92.1% to 93.0%, with Python 92.7% to 93.7%, the Python package 84.0% to 97.3%, files at 0% from 11 to 6.

# Coverage summary

## Hand-written C++ in `lib/` by directory (distinct executable lines)

Files at 0%: no line run by the C++ tests alone. Excluded: tests, fixtures, the generated RT interface, lib's Fortran.

| Directory | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| `lib/Interface` | 152 | 2 | 2,591 | 97.3% | 97.6% |
| `lib/Implementation` | 254 | 2 | 12,060 | 91.3% | 92.2% |
| `lib/RadiativeTransfer` | 68 | 2 | 5,378 | 93.3% | 94.2% |
| `lib/StateMapping` | 20 | 0 | 371 | 95.1% | 95.1% |
| `lib/Support` | 99 | 0 | 4,499 | 93.3% | 93.6% |
| `lib/Example` | 6 | 0 | 188 | 96.3% | 97.3% |
| `lib/Heritage` | 27 | 0 | 1,040 | 97.2% | 97.3% |
| **Total** | 626 | 6 | 26,127 | 93.0% | 93.7% |

## Separate lines (not in the table above)

| Part | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| Generated RT interface (LIDORT, VLIDORT, Spurr, 2stream, first order) | 21 | 0 | 29,840 | 76.7% | 77.9% |
| `lib/` Fortran, not generated | 26 | 0 | 9,163 | 73.4% | 74.0% |

| Part | Files | Lines | Run by python tests |
|---|---|---|---|
| SWIG wrapper (`bindings/python/swig/*_wrap.cxx`, python tests) | 294 | 1,192,413 | 19.2% |

Hand-written lines by file coverage (C++ tests alone): 205 in files at 0%, 442 in files at <50%, 1,309 in files at 50-80%, 24,171 in files at >=80%

## The 30 largest hand-written C++ gaps (C++ tests alone)

| Uncovered / lines | Covered | C++ + python | File |
|---|---|---|---|
| 187 / 187 | 0% | 9% | `lib/Implementation/absco_coeff.cc` |
| 164 / 308 | 47% | 58% | `lib/Implementation/atmosphere_legacy.cc` |
| 123 / 362 | 66% | 66% | `lib/Implementation/golden_archive.cc` |
| 98 / 480 | 80% | 81% | `lib/Support/hdf_file.h` |
| 58 / 98 | 41% | 72% | `lib/Implementation/atmosphere_legacy.h` |
| 37 / 330 | 89% | 92% | `lib/RadiativeTransfer/spurr_rt.cc` |
| 37 / 279 | 87% | 88% | `lib/Implementation/nlls_solver_lm.cc` |
| 36 / 154 | 77% | 77% | `lib/Support/snapshot_test_support.h` |
| 31 / 382 | 92% | 92% | `lib/Support/auto_derivative.h` |
| 30 / 186 | 84% | 84% | `lib/Implementation/absco_hdf.cc` |
| 30 / 67 | 55% | 55% | `lib/Implementation/solar_absorption_gfit_file.cc` |
| 27 / 365 | 93% | 94% | `lib/RadiativeTransfer/twostream_driver.cc` |
| 27 / 333 | 92% | 92% | `lib/RadiativeTransfer/pca_rt.cc` |
| 25 / 337 | 93% | 93% | `lib/Implementation/absco_aer.cc` |
| 25 / 276 | 91% | 91% | `lib/RadiativeTransfer/pca_eigensolver.cc` |
| 24 / 241 | 90% | 90% | `lib/Implementation/aerosol_optical.cc` |
| 23 / 318 | 93% | 93% | `lib/Implementation/absco.cc` |
| 22 / 193 | 89% | 89% | `lib/RadiativeTransfer/raman_sioris.cc` |
| 21 / 316 | 93% | 94% | `lib/RadiativeTransfer/l_rad_rt.cc` |
| 21 / 314 | 93% | 95% | `lib/RadiativeTransfer/multiscatt_rt_driver.cc` |
| 20 / 275 | 93% | 93% | `lib/RadiativeTransfer/l_rad_driver.cc` |
| 20 / 21 | 5% | 5% | `lib/Implementation/absco_coeff.h` |
| 17 / 567 | 97% | 97% | `lib/Implementation/serialize_all_instances_implementation.cc` |
| 17 / 199 | 91% | 91% | `lib/RadiativeTransfer/vlidort_rt_driver.cc` |
| 17 / 73 | 77% | 77% | `lib/Implementation/cost_minimizer_gsl.cc` |
| 16 / 193 | 92% | 92% | `lib/Support/derivative_test_support.h` |
| 16 / 156 | 90% | 90% | `lib/Implementation/model_measure_standard.cc` |
| 14 / 597 | 98% | 98% | `lib/Implementation/absorber_absco.cc` |
| 14 / 470 | 97% | 97% | `lib/RadiativeTransfer/first_order_driver.cc` |
| 14 / 201 | 93% | 93% | `lib/Implementation/serialize_all_instances.cc` |

Files at 0% (C++ tests alone): `lib/Implementation/absco_coeff.cc`, `lib/RadiativeTransfer/radiative_transfer_retrievable.cc`, `lib/RadiativeTransfer/radiative_transfer_imp_base.cc`, `lib/Interface/observation_sv_imp_base.cc`, `lib/Interface/observation_sv.cc`, `lib/Implementation/reference_vmr_apriori.h`

## Python package `refractor.framework` (python tests)

97.3% (3,588 of 3,686 statements), 53 files. The SWIG-generated `refractor.framework_swig` is not included.

| Subpackage | Files | Statements | Covered |
|---|---|---|---|
| `(top level modules)` | 4 | 311 | 92.6% |
| `config` | 2 | 10 | 100.0% |
| `director` | 5 | 139 | 97.1% |
| `executor` | 2 | 44 | 100.0% |
| `factory` | 3 | 168 | 100.0% |
| `factory/creator` | 22 | 2,259 | 97.2% |
| `heritage` | 11 | 652 | 99.2% |
| `input` | 2 | 20 | 100.0% |
| `programs` | 2 | 83 | 96.4% |

Files with the most statements not run:

| Missed / statements | Covered | Module |
|---|---|---|
| 45 / 283 | 84% | `factory/creator/forward_model.py` |
| 12 / 121 | 90% | `version_util.py` |
| 11 / 161 | 93% | `swig_shelve.py` |
| 6 / 244 | 98% | `factory/creator/absorber.py` |
| 5 / 112 | 96% | `factory/creator/l1b.py` |
| 4 / 89 | 96% | `director/oss_forward_model.py` |
| 3 / 235 | 99% | `factory/creator/ground.py` |
| 3 / 195 | 98% | `factory/creator/instrument.py` |
| 3 / 83 | 96% | `programs/create_solar_tables.py` |
| 3 / 27 | 89% | `heritage/run_rf_config.py` |
| 2 / 65 | 97% | `heritage/output/solver.py` |
| 1 / 171 | 99% | `factory/creator/base.py` |
| 0 / 241 | 100% | `factory/creator/retrieval.py` |
| 0 / 162 | 100% | `factory/creator/atmosphere.py` |
| 0 / 152 | 100% | `factory/param.py` |

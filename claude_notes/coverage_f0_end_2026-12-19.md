# Coverage at the end of F0 (2026-12-19): F1's baseline

Written by `script/coverage.sh` on `build-debug-coverage` (multiview VLIDORT dimensions, reduced ABSCO tables,
-O0) at `83911a85` plus the two script fixes of that day; the progress log's "2026-12-18: F1 before starting" has
how it was made. One C++ suite, `golden_archive`, ended early on bug 219 (archives written with other RT
dimensions), so the golden and serialization code count a little low. Compare FT9's 92.3% (C++ tests alone) and
82.6% (python package), `ft9_coverage_extension_2026-12-08.md`.

# Coverage summary

## Hand-written C++ in `lib/` by directory (distinct executable lines)

Files at 0%: no line run by the C++ tests alone. Excluded: tests, fixtures, the generated RT interface, lib's Fortran.

| Directory | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| `lib/Interface` | 162 | 3 | 2,694 | 97.3% | 97.6% |
| `lib/Implementation` | 272 | 4 | 12,776 | 90.6% | 91.4% |
| `lib/RadiativeTransfer` | 67 | 4 | 4,993 | 91.8% | 92.3% |
| `lib/StateMapping` | 20 | 0 | 395 | 92.9% | 92.9% |
| `lib/Support` | 98 | 0 | 4,407 | 93.2% | 93.4% |
| `lib/Example` | 8 | 0 | 221 | 96.8% | 97.7% |
| **Total** | 627 | 11 | 25,486 | 92.1% | 92.7% |

## Separate lines (not in the table above)

| Part | Files | Files at 0% | Lines | C++ tests alone | C++ + python |
|---|---|---|---|---|---|
| Generated RT interface (LIDORT, VLIDORT, Spurr, 2stream, first order) | 22 | 0 | 28,430 | 77.0% | 77.6% |
| `lib/` Fortran, not generated | 28 | 2 | 9,880 | 68.1% | 68.1% |

| Part | Files | Lines | Run by python tests |
|---|---|---|---|
| SWIG wrapper (`bindings/python/swig/*_wrap.cxx`, python tests) | 299 | 1,207,563 | 18.2% |

Hand-written lines by file coverage (C++ tests alone): 316 in files at 0%, 449 in files at <50%, 1,292 in files at 50-80%, 23,429 in files at >=80%

## The 30 largest hand-written C++ gaps (C++ tests alone)

| Uncovered / lines | Covered | C++ + python | File |
|---|---|---|---|
| 199 / 332 | 40% | 51% | `lib/Implementation/atmosphere_legacy.cc` |
| 181 / 181 | 0% | 9% | `lib/Implementation/absco_coeff.cc` |
| 123 / 349 | 65% | 65% | `lib/Implementation/golden_archive.cc` |
| 98 / 477 | 79% | 81% | `lib/Support/hdf_file.h` |
| 88 / 88 | 0% | 0% | `lib/RadiativeTransfer/radiant_driver.cc` |
| 56 / 95 | 41% | 74% | `lib/Implementation/atmosphere_legacy.h` |
| 36 / 152 | 76% | 76% | `lib/Support/snapshot_test_support.h` |
| 35 / 258 | 86% | 88% | `lib/Implementation/nlls_solver_lm.cc` |
| 32 / 176 | 82% | 82% | `lib/RadiativeTransfer/raman_sioris.cc` |
| 31 / 377 | 92% | 92% | `lib/Support/auto_derivative.h` |
| 31 / 299 | 90% | 92% | `lib/RadiativeTransfer/spurr_rt.cc` |
| 31 / 187 | 83% | 83% | `lib/Implementation/absco_hdf.cc` |
| 30 / 65 | 54% | 54% | `lib/Implementation/solar_absorption_gfit_file.cc` |
| 25 / 347 | 93% | 93% | `lib/RadiativeTransfer/twostream_driver.cc` |
| 23 / 317 | 93% | 93% | `lib/RadiativeTransfer/l_rad_rt.cc` |
| 22 / 335 | 93% | 93% | `lib/Implementation/absco_aer.cc` |
| 22 / 324 | 93% | 93% | `lib/Implementation/absco.cc` |
| 21 / 305 | 93% | 93% | `lib/RadiativeTransfer/multiscatt_rt_driver.cc` |
| 21 / 244 | 91% | 91% | `lib/RadiativeTransfer/pca_eigensolver.cc` |
| 21 / 22 | 5% | 5% | `lib/Implementation/absco_coeff.h` |
| 18 / 229 | 92% | 92% | `lib/Implementation/aerosol_optical.cc` |
| 18 / 18 | 0% | 0% | `lib/Implementation/hdf_constant.h` |
| 17 / 253 | 93% | 93% | `lib/RadiativeTransfer/l_rad_driver.cc` |
| 17 / 194 | 91% | 91% | `lib/RadiativeTransfer/vlidort_rt_driver.cc` |
| 17 / 113 | 85% | 85% | `lib/Implementation/error_analysis.cc` |
| 17 / 87 | 80% | 80% | `lib/Implementation/ils_instrument.cc` |
| 16 / 263 | 94% | 94% | `lib/RadiativeTransfer/pca_rt.cc` |
| 16 / 176 | 91% | 91% | `lib/Support/derivative_test_support.h` |
| 14 / 538 | 97% | 97% | `lib/Implementation/serialize_all_instances_implementation.cc` |
| 14 / 441 | 97% | 97% | `lib/RadiativeTransfer/first_order_driver.cc` |

Files at 0% (C++ tests alone): `lib/Implementation/absco_coeff.cc`, `lib/RadiativeTransfer/radiant_driver.cc`, `lib/Implementation/hdf_constant.h`, `lib/RadiativeTransfer/radiative_transfer_retrievable.cc`, `lib/Interface/perturbation.cc`, `lib/RadiativeTransfer/radiative_transfer_imp_base.cc`, `lib/Interface/observation_sv_imp_base.cc`, `lib/Interface/observation_sv.cc`, `lib/RadiativeTransfer/radiant_driver.h`, `lib/Implementation/hdf_constant.cc`, `lib/Implementation/reference_vmr_apriori.h`

## Python package `refractor.framework` (python tests)

84.0% (3,784 of 4,504 statements), 58 files. The SWIG-generated `refractor.framework_swig` is not included.

| Subpackage | Files | Statements | Covered |
|---|---|---|---|
| `(top level modules)` | 7 | 726 | 58.8% |
| `config` | 3 | 177 | 33.3% |
| `director` | 5 | 146 | 97.3% |
| `executor` | 5 | 311 | 96.5% |
| `factory` | 3 | 173 | 100.0% |
| `factory/creator` | 24 | 2,434 | 92.6% |
| `input` | 3 | 151 | 46.4% |
| `output` | 6 | 344 | 99.4% |
| `test` | 2 | 42 | 42.9% |

Files with the most statements not run:

| Missed / statements | Covered | Module |
|---|---|---|
| 242 / 335 | 28% | `muses_osp.py` |
| 118 / 158 | 25% | `config/muses_simulation.py` |
| 106 / 145 | 27% | `factory/creator/muses.py` |
| 81 / 131 | 38% | `input/gmao.py` |
| 45 / 282 | 84% | `factory/creator/forward_model.py` |
| 28 / 55 | 49% | `plot.py` |
| 24 / 31 | 23% | `test/test_support.py` |
| 14 / 125 | 89% | `version_util.py` |
| 11 / 157 | 93% | `swig_shelve.py` |
| 11 / 20 | 45% | `executor/testing.py` |
| 10 / 24 | 58% | `factory/creator/gmao.py` |
| 8 / 242 | 97% | `factory/creator/absorber.py` |
| 5 / 111 | 95% | `factory/creator/l1b.py` |
| 4 / 88 | 95% | `director/oss_forward_model.py` |
| 4 / 15 | 73% | `safe_matplotlib_import.py` |

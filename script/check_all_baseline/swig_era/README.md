# The SWIG-era results (plan F0 step 8)

Recorded 2026-12-10 from `develop_2_0` after F0 step 7, with the SWIG bindings, in `build-release` and
`build-debug` (`env/linux`). The acceptance target of F5 and the baseline every later phase compares with
(plan §4, "How each phase runs").

| File | What | Compare with |
|---|---|---|
| `pytest_junit_release.xml`, `pytest_junit_debug.xml` | the python tests, per test (`check_all.sh`'s `check_all_pytest.xml`): Release 2422 passed, 210 skipped; Debug 2438 and 194 | `script/compare_pytest.py BASELINE NEW --expected FILE` |
| `cxx_junit_release.xml` | the C++ suites, per case (`script/merge_boost_junit.py test/junit`, the captured output taken out: 10.8 MB to 151 kB): 1170 cases, 39 skipped; the 20 "failed" are the cases marked as expected failures (known bugs), which Boost's junit calls failures while the suite passes | the same |
| `api_names.txt` | `script/api_snapshot.py --names` (Release install), the names-level API, comparable across the change to nanobind | `diff` |
| `api_full.txt` | `script/api_snapshot.py`, signatures and docstrings too; changes entirely with the generator, so it is for the phases before F4 | `diff` |
| `swig_only_tests.md` | the python tests that test SWIG itself, and those with a SWIG-specific part | read when writing the expected differences for F4/F5 |
| `timing.json` | `script/timing_baseline.py record`, best of 5 (Release) | `script/timing_baseline.py compare` |
| `numbers/*.npz` | `script/numerical_baseline.py record`: radiance, Jacobian and wavenumber of each channel of the 8 configuration fixtures (Release, the full ABSCO tables, `/data2/smythdata/Absco` on frenchpeas; compare with the same tables) | `script/numerical_baseline.py compare` |

Snapshots repeat exactly from run to run (checked). Times depend on the machine (frenchpeas, 12 cores) and the
load: compare on the same machine, idle.

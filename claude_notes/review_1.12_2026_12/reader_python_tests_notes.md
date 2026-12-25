# Review of the 1.12 backports: Python layer, the tests as tests, the release notes

Range `87ebc1d9..58cd57cf` in `/data2/smythdata/refractor-framework-1.12` (HEAD is `58cd57cf`, tree clean). Read only: nothing built, no test suite, pytest or ninja run, no agents started, nothing changed in either tree or in git. Everything below was checked by reading and grep unless it says "suspected". My only files are two saved diffs in `/tmp/claude-1000/s/639148413652/scratchpad/rev3/` (`cxx_tests.diff`, `py_tests.diff`). No process left running.

## What I read

**In full**
- Commits `5ce4e887`, `a39cd1da`, `8b45e025` (source and tests), `1ca1d97e` (code; the four expected files by blob hash only), and row 55's three files in `58cd57cf`.
- The whole C++ test diff of the range (all changed `lib/*_test.cc`, fixtures, `unit_test_support.h`; 5824 lines, 114 new cases in 71 files).
- The whole Python test diff of the range, and `python/test/test_support/*`.
- `RELEASE_NOTES_1.12.md` at `58cd57cf` (74 lines).
- The Python package diff of the range, and a file-by-file diff of `python/refractor/framework`, `bin/run_rf_config.py` and each ported test file against `develop_2_0`.
- `pytest.ini`, `test/CMakeLists.txt`, `test/unit/boost_suite_name.sh`, `test/pytest_wrap.sh.in`, every changed directory's `TEST_SOURCES`.

**Skimmed** (only for a release-note statement or a caller check)
- C++ source diffs of `raman_sioris.cc/.h`, `fp_exception.h`, `max_a_posteriori*`, `linear_interpolate_ad.h`, `state_mapping_gaussian.cc`, `nlls_solver_lm.cc`, `dispersion_fit.cc`, `solar_absorption_gfit_file.cc`, `level_1b_average.cc`, `merra_aerosol.cc`, `spectral_window_range.cc`, `hdf_file.h`, `pca_eigensolvers.f90`, `l_surface.F90`, `bindings/python/CMakeLists.txt`.
- `refractor-muses/python` by grep: creators used, `MusesRaman`, `MusesRayInfo.tbar`, `IlsGrating`, `PCARt`, `range_array`, `bad_sample_mask`.
- The committed `RELEASE_NOTES_2.0.md`, by grep only.
- The 1.12 build's `LastTest.log` and `CMakeCache.txt`.

**Not opened**
- The other C++ and SWIG source diffs (other reviewers' areas).
- `claude_notes/` in the 2.0 tree.
- The fixture binaries and the content of the expected files.
- The row list's rows are cut to about 500 to 700 characters in the file, so I saw only the start of the long ones.

## Findings

### 1. `H5Treclaim` needs HDF5 1.12.0 or later: the library header no longer compiles with HDF5 1.10
- **Severity:** medium (high for anyone who builds 1.12 against HDF5 1.10). Outside my area; found in passing.
- **Where:** `lib/Support/hdf_file.h:275`, in `HdfVlenStrings::~HdfVlenStrings` (rows 213 and 214, commit `6a74f5ba`).
- **What happens:** with HDF5 older than 1.12.0 the call is undeclared, and the header is included almost everywhere, so the build stops. Before the port the tree built with those versions.
- **Why it is a real case:** the same header still has `#if H5_VERSION_GE(1,10,1) ... #else` branches (lines 166, 177), `conda_recipe/Manifest_linux.yml:49` pins `hdf5=1.10.4`, and `thirdparty/CMakeLists.txt:87` asks for no minimum version.
- **2.0 side:** the same call, but 2.0 has its own environment.
- **How checked:** by reading. Not compiled against 1.10 (the 1.12 test environment has hdf5 2.2.0). That `H5Treclaim` arrived in 1.12.0 as the replacement for `H5Dvlen_reclaim` is from memory, not looked up.
- **Fix:** `#if H5_VERSION_GE(1,12,0)` use `H5Treclaim`, otherwise `H5Dvlen_reclaim(type.getId(), space, H5P_DEFAULT, ptr.data())`. Or state the minimum in the notes and in `find_package`.

### 2. Release notes: user-visible changes that are missing
- **Severity:** medium for the first two, low for the rest.
- **Where:** `RELEASE_NOTES_1.12.md`.
- **113** (`max_a_posteriori_sqrt_constraint.cc:124`): after `set_state` the measurement error covariance was empty and the residual divided by an empty array. The row itself is headed "In refractor-muses' path". It is in no section of the notes.
- **120** (`merra_aerosol.cc:191`): `MerraAerosol::add_aerosol` now throws once `aerosol()` has been called, where the call succeeded before (and was silently wrong). It is a new exception and is not among the numbers of "Errors where there was none". The one Lua caller, `input/common/config/config_common.lua:2434-2436`, adds before it makes, so it is not broken.
- **175**: Lua callbacks written in Python work again on Python 3.11 and later (`inspect.getargspec`). Lua users are who stay on 1.12, and the notes don't say it.
- **Python things that now work and are not listed:**
  - 25: `2.0 / rf.Unit(...)` and `1 / AutoDerivativeDouble`.
  - 95: `read_shelve` and `write_shelve` check the name (`TypeError` or `ValueError` where there was `AttributeError`, `IndexError` or "not enough values to unpack"), and accept a `pathlib.Path`.
  - 105: `rf.ObserverNamedSpectrumVector` is exported.
  - 107: a Python subclass of `AbsorberVmrImpBase` can be used by `AbsorberXSec`.
- **C++ things not listed:**
  - 111, 123: an observer that removes itself during a notification, and `add_observer` when `notify_add` throws.
  - 145, 217: `LinearInterpolateAd` and `StateMappingGaussian` when only some inputs have derivatives.
  - 148, 214: `HdfFile` root-level attributes and fixed-length string attributes.
  - 4: `SolarAbsorptionGfitFile` raises an exception where the Fortran stopped the process. Row 4 is in the notes' list of numbers, but nothing says the process no longer ends.
- **2.0 side:** `RELEASE_NOTES_2.0.md` has a line for 25, 95, 105, 107, 120, 214 and 217.
- **Fix:** add one "Also fixed" paragraph with these numbers, and name 113 and 120 in words.

### 3. Release notes: statements that are not accurate
- **Severity:** low.
- **Line 39-41:** 114 and 115 are listed under "Sizes, indexes and wavenumbers that aren't valid throw, with the values in the message".
  - 114 guards an out-of-bounds write in `l_surface.F90` for `NSTOKES = 1`.
  - 115 changes the type of the `fail` argument and the albedo column in `pca_eigensolvers.f90`.
  - Neither adds an exception.
- **Line 47-48:** 45 and 168 are in the list of things that "failed with an `AttributeError`, `NameError` or `TypeError`" and now "work".
  - 45 adds a `ParamError` where `GroundPiecewise` silently returned the wrong indexes: a new error, not a repaired call.
  - 168 changes which type `reference_wn` accepts (finding 4).
- **Line 58:** "so `run_rf_config.py` can run them" is not tested on 1.12 (finding 5).
- **Statements I checked and found true:**
  - 127: `dispersion_fit.cc` took one point past the window.
  - 24: `fzero - grid`.
  - 215: the `.copy()`.
  - 36: a distance in meters gives the same value as before.
  - 49: the old creator passed a float where the wrapper takes a `Ground`, so "failed on every call" holds.
  - 23, 108.
  - 29's sentence about `MusesRaman`: it overrides `apply_effect` and passes its own `tbar`.
  - 169's sentence about refractor-muses: `use_pca=True` is the default of both the OMI and TROPOMI handles.
  - 1, 2, 179, and "the executor doesn't see the solver `LegacyConnorSolver` makes".

### 4. Row 168: `AerosolOptical.reference_wn` now refuses an integer
- **Severity:** low.
- **Where:** `python/refractor/framework/factory/creator/aerosol.py:25`.
- **What happens:** the declaration went from `param.Scalar(int, default=<float>)` to `param.Scalar(float, ...)`, and `Scalar.check_type` is a strict `isinstance` (`param.py:98`). Before, an `int` was the only value a configuration could set; a float got a `ParamError`. Now `reference_wn: 13245` raises "Type of parameter <class 'int'> does not match expected <class 'float'>". A configuration that worked around the old bug with an integer breaks.
- **Users:** none in the 1.12 tree or in refractor-muses (it doesn't use `creator.aerosol`); instrument repositories were not searched.
- **2.0 side:** identical, so 2.0 has it too.
- **Tests:** `test_aerosol_optical_reference_wn` tests floats only.
- **Fix:** `param.Choice(param.Scalar(float), param.Scalar(int))` with a `float()` in `create`, or a sentence in the notes.

### 5. Row 55: the examples' new solver is tested only for being captured, and the test file carries 2.0's leftovers
- **Severity:** low.
- **Where:** `python/test/executor_retrieval_test.py:1-7` and its last test.
- **What happens:** 2.0's `retrieval_run` fixture and `test_run_rf_config_retrieval_lowers_the_cost` (which run `bin/run_rf_config.py` on the lambertian example) were not ported. On 1.12 the only test of row 55 is `test_example_configuration_solver_is_captured` (types and shapes).
- **Leftovers:** the header still says "End to end: a whole retrieval driven from Python through the executor", and `re`, `subprocess`, `sys`, `Dataset`, `chartostring` are imported and unused. `python/test/swig_array_test.py` has the same kind of leftovers.
- **Why the claim is probably still true:** `bin/run_rf_config.py`, `strategy_executor.py` and `output/` are byte-identical to 2.0's. `configuration_interface.py` differs only by the two things left out on purpose.
- **Fix:** port the one end-to-end test, or run it once by hand and say so; trim the header and imports.

### 6. `lua_test.py::test_config` can never run, and nothing with Lua was built or run on the branch that keeps Lua
- **Severity:** low.
- **Where:** `python/test/lua_test.py:38`.
- **What happens:** `1ca1d97e` corrected the expected surface pressure (row 176) and its message says "not run: this build has no Lua". On 1.12 the test is `@skip` without a condition, so it would not run in a Lua build either. 2.0 changed the marker to `skipif(not hasattr(rf, "LuaState"))`; that line was not ported.
- **The wider gap:** `build-debug-1.12/CMakeCache.txt` has `LUABIND_LIBRARY-NOTFOUND`, so none of the ported C++ was compiled with `HAVE_LUA`. Row 175 is tested only by `lua_callback_test.py`, which runs the `.i` file's `%pythoncode` text with stand-in classes. That is a fair test of the logic and can fail, but it is not the wrapper.
- **Checked:** no line inside a `REGISTER_LUA` block changed in the range, and no constructor of a Lua-registered class changed its signature, so I expect a Lua build to compile. Nobody has tried.
- **Fix:** port the `skipif` line; one Lua build of 1.12 before release.

### 7. Tests that pin the code's own output, or can't fail in some builds
- **Severity:** low, each.
- **`python/test/factory_creator_forward_model_test.py:36`:** `assert list(refl) == [1] * 5` asserts 1.12's `np.ones` flags. 2.0 changed these to `np.arange` because `OssRetrievalFlags` takes indexes; that row is not in the list. The assertion fixes in place a value 2.0 calls a bug. Drop the line (the lengths above it are the test of row 50) or port the `arange`.
- **`lib/Implementation/connor_solver_test.cc:126` (`gamma_before_solve`):** builds the solver by placement new in a buffer filled with 0x5a. Suspected: in an optimized build gcc may remove the fill (`-flifetime-dse`), so the test passes with or without the fix. `empirical_orthogonal_function_test.cc:188-190` uses the same idea and returns early under `__OPTIMIZE__`; this one has no guard.
- **`lib/Implementation/cost_minimizer_gsl_test.cc:17,694` (`solve_frees_its_memory`):** uses `<malloc.h>` and `mallinfo()` without a guard, and reads 0 under the address sanitizer (its comment says so), where it can't fail. `hdf_file_test.cc:4` includes `<malloc.h>` unguarded too, though its use is guarded by `__GLIBC__`. On a platform without glibc's `malloc.h` (macOS, which this branch's CMake and `conda_recipe/Manifest_osx.yml` still name) `test_all` would not compile. Suspected, not compiled there.
- **`lib/Interface/aerosol_test.cc:15,69,102` (`dirty_heap`):** relies on the allocator handing back the block just freed. It passes for any allocator once the fix is in, but may not fail without it.
- **`lib/RadiativeTransfer/vlidort_rt_test.cc:314-324`:** hard-coded state indexes 23 to 28, a tolerance of `max(1e-3*|fd|, 5e-9)` and a comment admitting an unexplained 4e-9 difference.
- **`lib/Implementation/fluorescence_effect_test.cc:147`:** the timing case only checks `max(abs) > 0`.
- **`python/test/factory_creator_test.py`, `test_example_config_albedo_initial_guess`:** hard-coded state indexes 35, 37, 39. It does test the fix, against the committed fixture's values at 1e-12.
- **Serialization cases:** many C++ cases return silently when `!have_serialize_supported()`. On 1.12's CMake build serialization is always on, so they run.

### 8. The fixture writer was touched but would write a fixture the C++ tests can't load
- **Severity:** low, suspected.
- **Where:** `test/unit/serialization/serialize_config_fixtures.py`.
- **What happens:** `58cd57cf` gave it an output directory argument and put `LegacyConnorSolver` back, and since row 23 it can run at all. 2.0's `SpectrumEffectListWithNull` was not ported. On 1.12, `creator.forward_model.SpectrumEffectList` (`forward_model.py:168`) puts the Python `SpectrumEffectNone` into a channel without an effect. 2.0's own comment says C++ can't load that (bug 37, not in the row list).
- **Other points:** without an argument the script still writes over the committed fixtures. Nothing on 1.12 runs it, and the fixtures were not regenerated on 1.12.
- **Fix:** port the class, or a comment at the top saying the fluorescence fixture must not be regenerated on 1.12.

## Themes
- **The notes are organised by category with lists of numbers.** Rows that fit no category (113, 120, 175, the "now works" ones) fell out, and a few were filed where the heading doesn't describe them (114, 115, 45).
- **Test files came over as cuts of 2.0's larger files.** Each test kept is real, but headers, imports and one marker (`@skip`) were left as they were on the other branch.
- **Lua.** It is the reason this branch exists, and it is the one configuration never compiled or run here.

## Not findings (looked wrong, are right)
- **Row 49, callers:**
  - The only users of `creator.cloud.GroundWithCloudHandling` are `AtmosphereWithCloudHandling` in the same file and the tests.
  - The three new parameters resolve from the common store (`base.py:48-52`), which is how `AtmosphereWithCloudHandling` gets them without naming them.
  - refractor-muses builds `rf.GroundWithCloudHandling` itself.
  - The creator is identical to 2.0's. The tests check clear versus cloud albedo per channel and that the cloud ground adds nothing to the state vector.
- **Row 23, callers:**
  - `creator.rt.LsiRt` is used by `test/unit/config/example_base_config.py` only; refractor-muses uses `LidortRt` and `PCARt`.
  - `maxmoments_input()` is a method in `lidort_interface_types.i:127`, so the old code failed on every call.
  - Keeping `min(...)` for the low stream is said in the commit message.
- **`MusesRaman` against the ported Raman changes:**
  - It passes `StateMappingLinear()`, so rows 117 and 122 change nothing for it.
  - Its `tbar()` is cut to `pressure.number_layer`, so row 91's new size check holds.
- **refractor-muses' other calls:**
  - `IlsGrating`: it passes a `DoubleWithUnit`.
  - `CrossSectionTableAscii.conversion_factor`: only the default changed, and it passes a float.
  - It never assigns `range_array`.
  - Neither "Maximum allowed" nor "Out of range error" appears in its source (row 153 changed that message).
- **Collection and build of the tests:**
  - Every changed or new `*_test.cc` is in its directory's `TEST_SOURCES`.
  - Each suite is declared on one line as `boost_suite_name.sh` needs.
  - No case sits outside a suite.
  - No new case is behind `L2_FP_LONG_CHECK` or a `disabled()`.
  - No duplicate test function names in any Python test file.
  - All new Python files match `pytest.ini`.
  - The build log shows 230 of 230 unit suites passed after the last commit.
- **The four expected files of `1ca1d97e`:** they have the same blob hashes as 2.0's, and `48356a2d` is an ancestor of `87ebc1d9`. That 1.12's own long cases reproduce them is the commit message's claim, which I did not check.
- **`approx.py` (`5ce4e887`):**
  - Identical to 2.0's.
  - Every subclass defines its own `__eq__` and `__repr__` and uses only `expected`, `rel`, `abs`, `nan_ok`.
  - The one thing pytest's base has that this lacks (`__array_ufunc__ = None`) matters only with a numpy array on the left of one of these comparators, which no test does.
- **`ParamError` is still a `BaseException` on 1.12 (row 202 not ported):** the tests use `pytest.raises(param.ParamError)` or catch it by name, so they are unaffected.
- **`rf.np_to_array_ad` (row 26):** exists at top level and is tested for each sensor.
- **`swig_shelve._shelve_name`:** archive names are recognised before the `file:key` split, as before, for every name the old code accepted.
- **`NLLSSolverLM` (row 101):** the new check is on the accepted point's residual and Jacobian at the start of `iterate()`, where a NaN made the old loop endless. It does not reject trial steps.
- **`creator_support.py`'s session-wide cache of the processed example:** the tests I read build their own creators with `dict(store)` copies.
- **`pca_eigensolvers.f90`'s changed albedo column:** it looked like an unannounced result change, but the two routines have no caller in the C++ library (`PCARt` uses `PCAEigenSolverGeneric`, and `PCAEigenSolverFortran` calls `pca_eigensolver_alb`).

## The change as a whole
The Python-layer port is small and mechanical. Hunk for hunk it equals 2.0's; the remaining differences from 2.0 are rows not in the list or the stated scope limits. I found nothing in it that breaks refractor-muses. The tests are mostly real tests: message predicates, hand-computed values, finite differences, and subprocesses for hangs and crashes.

Three things are larger than a bug fix and are worth the maintainer's eye before users get them:
- **The examples' solver (55):** the example and the committed fixtures now differ by design, held together by an override in a script nothing runs.
- **The pip options (2):** a different install for anyone who relied on pip fetching the dependencies. The notes say it in bold.
- **The HDF5 call (finding 1).**

The result-changing rows (127, 169, 24, 36, 29) are deliberate and are in the notes.

# Review: C++ crash, hang, leak and missing-check ports (6a74f5ba, 815b6809, row 6 of c7bcddee)

No high finding. One medium finding (an HDF5 minimum version the port introduces without saying so) and five low ones. The source hunks of both commits are the same as 2.0's, so nothing was lost or mis-resolved in the copy; what remains is behaviour the fixes bring with them and release-note coverage. Nothing was built or run, so every finding is from reading and grep.

## What I read

**In full**
- The diff of every non-test source file in both commits, and row 6's hunk in `lib/Implementation/ground_ross_li.cc`.
- The surrounding 1.12 code of each new check that throws: `ArrayAd` constructors, `max_a_posteriori_sqrt_constraint.cc`, `model_measure_standard.cc`, `first_order_driver.cc`, `twostream_driver.cc`, `optical_properties_lsi.cc`, `lsi_rt.cc`, `pca_rt.cc`, `absco.cc`, `absco_aer.cc`, `absorber_absco.cc`, `absorber_xsec.cc`, `aerosol_optical.cc`, `spectral_window_range.cc/.h`, `pressure_with_cloud_handling.cc`, `raman_sioris.cc`, `merra_aerosol.cc`, `dispersion_fit.cc`, `observer.h`, `state_mapping_at_indexes.cc`, `state_mapping_basis_matrix.cc`, `hdf_file.h/.cc`.
- `RELEASE_NOTES_1.12.md`.
- The CMakeLists changes, `swig_rules/include/swig_exception.i` and the `PythonException` code.
- Tests: the first 22 test files of 815b6809 (`absco_aer_test.cc` through `lsi_rt_test.cc`); of 6a74f5ba, `cost_minimizer_gsl_test.cc`, `hdf_file_test.cc`, `merra_aerosol_test.cc`, `max_a_posteriori_sqrt_constraint_test.cc`, and the Python `lidort_rt_test.py`, `twostream_rt_test.py`, `pressure_sigma_test.py`, `solver_test.py`, `observer_test.py`.
- refractor-muses callers: `cost_function.py`, `forward_model_combine.py`, `muses_raman.py`, `retrieval_array.py`, `vmr_modify.py`, `muses_optical_depth.py`, `muses_radiative_transfer_vlidort.py`, `muses_levmar_solver.py` (`set_state`), and the altitude and Raman parts of the OMI and TROPOMI object creators.

**Skimmed (assertion lines only)**
- `absco_aer_test.cc`, `l_rad_driver_test.cc`, `pca_eigensolver_test.cc`, `state_vector_test.cc` in 6a74f5ba.

**Not opened**
- The rest of 815b6809's tests: `optical_properties_lsi_test`, `optical_properties_pca_test`, `raman_sioris_test`, `twostream_driver_test`, `state_mapping_*_test`, `array_ad_test`, `auto_derivative_test`, `expandvars_test`, `fp_exception_test`, `linear_interpolate_test`, `spectral_domain_test`, `python/test/hdf_file_test.py`.
- The rest of 6a74f5ba's tests: `absorber_*_test`, `atmosphere_standard_test`, `empirical_orthogonal_function_test`, `ils_grating_test`, `max_a_posteriori_standard_test`, `output_hdf_iteration_test`, `pressure_with_cloud_handling_test`, `first_order_driver_test`, `raman_sioris_test`, `observer_test.cc`, `spectral_range_test`, the body of `derivative_test_support.h`, and the Python `absorber_absco_test`, `atmosphere_standard_test`, `auto_derivative_test`, `spectral_domain_test`, `swig_array_test`, `unit_test`.
- `claude_notes/` in the 2.0 tree, as the brief says.

## Comparison with 2.0

- **6a74f5ba:** per file, the added and removed lines match the 2.0 commits for every source file. For the files with no single 2.0 commit (`hdf_file.h/.cc` rows 213/214, `empirical_orthogonal_function.cc/.h` row 116), a direct diff of the regions against the 2.0 tree shows no difference.
- **815b6809:** every source file matches `a7a9ea5a`. The only files of `a7a9ea5a` not ported are `absorber_vmr_scaled.cc` and `temperature_offset.cc` with their snapshots (row 158, intended), four Interface tests and `unit_test_support.h`.
- **Row 6:** identical to 2.0's `e14f2175`, and right for C++14, which needs the out-of-class definition. I found no other odr-used in-class `static const`.
- **C++14:** a grep of every added line under `lib` in `87ebc1d9..58cd57cf` for C++17-or-later constructs (structured bindings, `if constexpr`, `optional`, `string_view`, inline variables and so on) found none.
- **Registration:** every changed or new `*_test.cc` is in its directory's `TEST_SOURCES`, and no new suite name collides with an existing one. The Lua registrations of the changed classes are untouched, and no signature that Lua binds changed.
- **Unported dependencies:** the remaining 1.12-to-2.0 difference in these files is modernization only; no caller fix that a new check depends on is missing.

## Findings

### 1. Medium: `H5Treclaim` needs HDF5 1.12.0, and the branch still supports 1.10
- **Where:** `lib/Support/hdf_file.h:275`, in `HdfVlenStrings::~HdfVlenStrings` (rows 213/214).
- **What happens:** against HDF5 older than 1.12.0 the header does not compile, because `H5Treclaim` was introduced in 1.12.0 (the HDF5 header in `muses-env` says "\since 1.12.0"). The older call is `H5Dvlen_reclaim`.
- **Why it matters on this branch:** the same files keep `#if H5_VERSION_GE(1,10,1)` branches (`hdf_file.h:166,177`, `hdf_file.cc:351,389`), `conda_recipe/Manifest_linux.yml:49` and `Manifest_osx.yml:39` pin `hdf5=1.10.4`, and `thirdparty/CMakeLists.txt:87` has `find_package(HDF5 REQUIRED ...)` with no minimum. The baseline had no reclaim call at all.
- **2.0 side:** the same call; its environments have a newer HDF5, so it is harmless there.
- **How checked:** grep and the HDF5 header; not compiled.
- **Suggested fix:** `#if H5_VERSION_GE(1,12,0)` `H5Treclaim(...)` `#else` `H5Dvlen_reclaim(...)` `#endif`. Otherwise state the new minimum under "Build and install" in the release notes and in `find_package`.

### 2. Low (both branches): `LsiRt` now requires H2O in the absorber
- **Where:** `lib/RadiativeTransfer/lsi_rt.cc:416` always calls `atm->column_optical_depth(wn, Spec_index, "H2O")`. Row 99's check is at `lib/Implementation/atmosphere_standard.cc:452-458` and `atmosphere_legacy.h:119-124`.
- **What happens:** an atmosphere without H2O now throws "Gas named H2O is not in the absorber". Before, it read gas index -1, which is out of bounds: garbage in Release, a Blitz range error in Debug.
- **Sibling:** `FluorescenceEffect` does the same with "O2" (`fluorescence_effect.cc:83`).
- **2.0 side:** the same.
- **How checked:** by reading. The old value was garbage, so the throw is the better outcome.
- **Suggested fix:** none in code; one line in the release notes, since the generic "indexes that aren't valid" bullet won't lead a reader to "LsiRt needs H2O".

### 3. Low (both branches): a second `measurement()` call throws when the observations carry no uncertainty
- **Where:** `lib/Implementation/model_measure_standard.cc:70-78` and `:120-134`; `MaxAPosterioriSqrtConstraint::measurement_eval` inherits it.
- **What happens:** the first `measurement_eval()` leaves `Se` at size 0. Every later call (`measurement()`, `measurement_size()`, `measurement_jacobian()` in `model_measure.h:346-383`) sees `Se.rows() != msrmnt.rows()`, calls `measurement_error_cov_eval()`, and throws "The observations' uncertainty has size 0, the measurement N". The baseline returned early on every later call.
- **Users:** none found. refractor-muses' observations all carry a NESR, and without `Se` the weighted residual was already unusable.
- **2.0 side:** the same.
- **How checked:** by reading; not run.
- **Suggested fix:** call `measurement_error_cov_eval()` only when the observations have an uncertainty, or let it leave `Se` empty when the summed uncertainty is empty.

### 4. Low (both branches): `PressureWithCloudHandling` refuses a NaN cloud pressure level even with `do_cloud` false
- **Where:** `lib/Implementation/pressure_with_cloud_handling.cc:34,47-53` and `.h:49`.
- **What happens:** construction or the setter throws for a non-finite cloud pressure level even when the cloud is off, where the value was never used before. A configuration that passes a fill value for clear scenes would now fail.
- **Users:** none found. refractor-muses doesn't use the class; framework's `factory/creator/cloud.py` passes a configuration scalar.
- **2.0 side:** the same.
- **Suggested fix:** check when `do_cloud` is true or is switched on, or name it in the release notes.

### 5. Low: release notes miss throws that are not a bad size, index or wavenumber
`RELEASE_NOTES_1.12.md`, "Errors where there was none, or a crash". The generic bullet ("Sizes, indexes and wavenumbers that aren't valid throw … and others") covers most rows. These don't fit under it:
- **Row 120:** `MerraAerosol::add_aerosol` after `aerosol()` throws; this is a call-order error. The Lua configuration calls them in the right order.
- **Row 102:** a NaN or infinite surface pressure in `PressureSigma` throws when the grid is made, so a solver step to NaN now raises out of the state-vector update.
- **Row 59:** `MaxAPosteriori` accessors throw before `parameters(x)` is called.
- **Row 159:** the aerosol uncertainties are now 0 where they were uninitialized; this belongs under "Results that change".
- **Row 214:** fixed-length string vector attributes read correctly now.
- **Row 131's bullet** says "it read past the end of the array". That is true for more VMR rows than the table has broadeners. With fewer rows (one row for a two-broadener table), the old code treated the table as one-broadener (`have_one_broadner()`, `absco.h:39`) and returned a wrong value without reading past the end. That is the case most likely to have "worked" for a user. Suggested wording: "it read past the end of the array or used the table as if it had one broadener".
- Findings 1, 2 and 4 are also absent.

### 6. Low (both branches): two test-only headers are installed, one of which can't compile from the install
- **Where:** `lib/CMakeLists.txt:28-35` installs every `*.h` except `*_fixture.h` and `unit_test*.h`.
- **What happens:** the new `lib/Support/derivative_test_support.h` and `lib/Implementation/model_measure_test_double.h` go into `include/refractor`. `derivative_test_support.h` includes `unit_test_support.h`, which is excluded from the install.
- **2.0 side:** the same exclusion list.
- **Suggested fix:** add `PATTERN "*_test_support.h" EXCLUDE` and `PATTERN "*_test_double.h" EXCLUDE`.

### Minor notes, not rated
- `add_observer_do`'s rollback (row 123, `observer.h`) removes the list entry, but not the effect of a `notify_add(t)` that succeeded before `notify_add()` threw. Same on 2.0.
- `cost_minimizer_gsl_test.cc` measures the leak with `mallinfo()`, which has `int` fields: it wraps above 2 GB and reads 0 under ASan, so the check is vacuous there, as its own comment says.

## Themes

- **The copy is faithful.** Every issue above except finding 1 is the 2.0 fix's own behaviour, present on both branches. Finding 1 is the only place where what 1.12 still supports makes a difference.
- **Every new throw I traced replaces an out-of-bounds read or write, a hang, or a garbage value.** The cases where a call that "worked" now throws are row 131 (documented) and findings 2 to 4, where "worked" meant garbage or an unused value. I found none that breaks refractor-muses or the Lua configuration.
- **Size.** 157 files is a lot for a maintenance branch, but the source changes are local checks and small corrections, and well over half the lines are tests. Nothing in my area is a redesign or pulls in 2.0-only code. The two items I would settle before release are the HDF5 minimum and the release-note additions.

## Not findings (looked wrong, are right)

- **`SpectralWindowRange::grid_indexes` and a negative `sensor_index`:** I first read `spectral_window_range.cc:213` as indexing the mask vector with an unchecked index. The function starts with `range_check(sensor_index, 0, number_spectrometer())`, so it can't. An index past the mask vector's size now means "no mask" where it threw; that is the intended relaxation.
- **Row 91, Raman size check (`raman_sioris.cc:268`):** `compute_raman_sioris` already threw for the same mismatch, so `MusesRaman.apply_raman_effect(spec, ray_info.tbar(), alb)` has no new failure mode.
- **Row 17, `ArrayAd(val, jac)` shape check:** the refractor-muses constructions (`vmr_modify.py:58,92`, `muses_radiative_transfer_vlidort.py:241`, `muses_optical_depth.py:146`, `muses_radiative_transfer_oss.py:274`, `muses_forward_model.py:264,738`, `muses_optical_depth_file.py:297`) are shape-consistent; an empty Jacobian and an empty value pass.
- **Row 19, `SpectralRange` uncertainty size:** the C++ callers (`stacked_radiance_mixin.cc:111`, `observation_level_1b.cc:80`, `level_1b_average.cc`, `level_1b_cache.h`, `spectral_range.cc:42`, `apply_instrument_units.cc`) and the muses ones build data and uncertainty from the same subset; an empty uncertainty still passes.
- **Row 59, `assert_parameter_set`:** the `MaxAPosterioriSqrtConstraint` constructor enforces `Xa.rows() == z.rows()`, so muses' retrieval vector passes.
- **Row 134, `StateMappingBasisMatrix` inverse shape:** muses passes `m_state.T` and `m_pars.T`, which are consistent (`retrieval_array.py:204,231`); its other uses take one argument.
- **Row 132, `StateMappingAtIndexes`:** the new check only replaces an out-of-bounds read; moving `full_state` after the loop doesn't change a successful result.
- **Rows 98 and 152, layer limits:** the FirstOrder, 2stream and LIDORT arrays are sized with `maxlayers`, so `nlayers == max` passes and `>` is the right comparison. `l_deltaus` is (maxlayers, max_atmoswfs), used the right way round.
- **Row 146, `OpticalPropertiesLsi`/`OpticalPropertiesPca`:** `LsiRt` and `PCARt` pass `num_aerosol` consistent with `pack()` (`num_packed_var = 2 + num_aerosol`), so the column checks can't fire in production.
- **Rows 99, 100 and 103, `spec_index` range checks:** `number_spectrometer()` is the altitude vector's size in `AbsorberAbsco`, `AbsorberXSec` and `AtmosphereStandard`, and muses builds one `rf.Altitude` per channel (`refractor_fm_object_creator.py:817-858`).
- **Row 131 inside framework:** `AbsorberAbsco::subset_broadener` and `absorber_absco.cc:88-105` give one row per table broadener, and a table with none is exempt.
- **Row 101:** `solve()` already evaluated the cost and gradient before iterating, so the finite check adds no model run.
- **Row 145:** the `LinearInterpolate` AD change only relaxes a condition.
- **Rows 138, 150 and 154:** the restore and ordering logic keeps the old conditions.
- **Row 147:** `eofbit` alone doesn't trip the text-parse check; `nbound = 0` is accepted; Lua uses the HDF form.
- **Row 118:** the inverted test is now correct; the `read_float_2b` bounds fix affects speed only.
- **Row 115:** the `aer_alb` eigensolvers are not used by `PCARt`, which uses `PCAEigenSolverGeneric`, so no production result changes.
- **Row 127, `DispersionFit`:** `[lower_bound, upper_bound-1]` is the right inclusive window; the result change is in the release notes in bold.
- **Row 16:** `PythonException` and its `catch` in `swig_exception.i` exist on 1.12, so `array_ad.i`'s `IndexError` reaches Python and iteration still ends.
- **`SpectralDomain::add_padding` with fewer than 2 points:** now throws, but nothing calls it in framework or muses apart from its SWIG declaration.
- **`HdfFile::create_attribute` for "/Name":** the root-group case is handled (`hdf_file.cc:512-518`).
- **Changed message texts:** no framework Python or Lua, or muses, code matches on them ("Maximum allowed", "checked field not equal" and the others). Two framework tests match "Out of range error", which is still there.
- **`<malloc.h>`/`mallinfo` in tests:** the baseline tests already use the glibc-only `feenableexcept` (`global_fixture.cc:25`), so no new platform restriction.
- **Tests:** those I read assert exact messages, values and unchanged state, and would fail without the fix.

Nothing was changed in either tree or in git, and no process is left running. The only files I wrote are scratch extracts under `/tmp/claude-1000/s/639148413652/scratchpad/rev1/`.

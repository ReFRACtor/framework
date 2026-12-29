# lib/RadiativeTransfer, script/rt_interface_generation, lib/Heritage, lib/Lua, lib/Example

Reviewer R, review pass 1, `develop_2_0` at 8820685f. Probes are in
`/data2/smythdata/framework-build/review_pass1/scratch/R/` (installed debug build, bounds-checked Blitz, no Lua).

## Coverage

Read in full
- `lib/RadiativeTransfer`: `spurr_rt.{h,cc}`, `spurr_rt_driver.{h,cc}`, `spurr_brdf_driver.{h,cc}`, `spurr_brdf_types.h`,
  `multiscatt_rt_driver.{h,cc}`, `multiscatt_brdf_driver.{h,cc}`, `lidort_rt.{h,cc}`, `lidort_rt_driver.{h,cc}`,
  `lidort_brdf_driver.{h,cc}`, `vlidort_rt.{h,cc}`, `vlidort_rt_driver.{h,cc}`, `twostream_driver.{h,cc}`,
  `twostream_rt.{h,cc}`, `first_order_driver.{h,cc}`, `first_order_rt.{h,cc}`, `l_rad_driver.{h,cc}`, `l_rad_rt.{h,cc}`,
  `l_rad_driver_f.F90`, `lsi_rt.{h,cc}`, `pca_rt.{h,cc}`, `pca_binning.{h,cc}`, `pca_eigensolver.cc`,
  `optical_properties_lsi.cc`, `optical_properties_pca.cc`, `hres_wrapper.{h,cc}`, `radiative_transfer.{h,cc}`,
  `radiative_transfer_fixed_stokes_coefficient.cc`, `radiative_transfer_single_wn.{h,cc}`,
  `radiative_transfer_imp_base.cc`, `radiative_transfer_retrievable.cc`, `chapman_boa.{h,cc}`, `chapman_boa_rt.{h,cc}`,
  `raman_sioris.{h,cc}`, `spurr_failure_message.cc`, `thermal_jacobian_check.h`, `fortran_array_shape.h`,
  `fortran_record_image.h`.
- SWIG: `spurr_rt_driver.i`, `spurr_brdf_driver.i`, `multiscatt_rt_driver.i`, `multiscatt_brdf_driver.i`, `lidort_rt.i`,
  `lidort_rt_driver.i`, `lidort_brdf_driver.i`, `twostream_driver.i`, `twostream_rt.i`, `first_order_driver.i`,
  `first_order_rt.i`, `l_rad_driver.i`, `l_rad_rt.i`, `lsi_rt.i`, `pca_rt.i`, `pca_binning.i`, `pca_eigensolver.i`,
  `raman_sioris.i`.
- `script/rt_interface_generation/templates`: all but `interface_types_abstract.{h,i}`, `interface_types_concrete.i`,
  `interface_masters_{abstract,concrete,flat}.i`, `interface_masters_io.f90`, `interface_abstract_test.cc`.
- `lib/Example`: the three `.cc` files and `example_observation_id.h`. `lib/Heritage`: `README`, `log_timing.{h,cc}`.
  `lib/Lua`: `lua_state.cc`, `dir_change.h`, `l2_fp_configuration_lua.cc`.

Skimmed
- `vlidort_brdf_driver.cc`; samples of the generated `lidort_interface_masters.h`, `lidort_interface_types.h`,
  `twostream_interface.h`; `l_rad_fortran` (the interfaces and the geometry failure paths, not the numerics);
  `pca_fortran/UVVSWIR_Eofpc_CreateBin.f90` (V4, V5), `pca_eigensolvers.f90` (one driver); `raman_sioris.f90`
  (`GET_RAMAN`, `BSPLINE`); `brdf_functions.F90` (interface only).
- Tests: `l_rad_rt_test.cc`, the end of `l_rad_driver_test.cc`, `pca_rt_test.cc`, the start of
  `twostream_driver_test.cc`, and the case lists of the other RT test files.
- `lib/Heritage/connor_solver.cc` (to line 330); `input/common/config/config_common.lua` (the RT creators);
  `python/refractor/framework/factory/creator/rt.py`; `refractor-muses`' `refractor_fm_object_creator.py` (for users).

Not opened
- The Python of the generator (`script/rt_interface_generation/*.py`), so the generator is reviewed through its templates
  and output only.
- `lib/Heritage` other than the above; `lib/Lua`'s `luabind_object.*`, `lua_blitz.cc`, `lua_callback.*`,
  `register_lua.*`, the fixtures and tests.
- The bodies of most `*_test.cc` (LIDORT, VLIDORT, first order and 2stream driver tests, the interface type tests,
  Ross-Li, Raman, Chapman, LSI, the eigensolver), the fixtures, the remaining `.i` files, `vlidort_brdf_driver.h`,
  `pca_eigensolver.h`, `optical_properties_{lsi,pca}.h`, the l_rad and PCA numerics.

## Overall

The solar path of the Spurr family is in good shape: LIDORT, VLIDORT, the first order code, l_rad and 2stream agree with
each other where they should (probe `p10`: LIDORT equals LIDORT multiple scattering plus the first order code to all
printed digits, VLIDORT's Q and U agree with l_rad's first plus second order to 1e-3 with the same signs), Fortran
status is checked and reported with LIDORT's own message and action text, per-call geometry is cached and invalidated
correctly, and the generated interfaces check their record image on load. The weak part is state that a driver keeps
from one call to the next. Six findings are of that kind: an array laid out by the first call (R1), an input copied one
call late (R2), kernels and phase moments left from an earlier configuration (R4, R5), a Stokes sum never cleared (R6),
a flag set by the constructor and not serialized (R7). All of them pass the tests because the tests build a new object
and call it in one fixed order (Jacobian first, driver's `reflectance_calculate` rather than `SpurrRt`'s order).
The second theme is the public boundary of the drivers: sizes are checked by Blitz's debug range checks and by LIDORT's
input check, not by the wrappers, so a release build writes outside arrays for several inputs that the debug build
aborts on (R10, R12). Thermal emission through 2stream (and so through `PCARt`) has no test and is wrong in two ways
(R2, R3).

## Findings

### R1 l_rad surface Jacobian is transposed in memory when the object's first call is without Jacobians
- Where: `lib/RadiativeTransfer/l_rad_driver.cc:243-247` (`clear_linear_inputs`), `:295-299` (`setup_linear_inputs`);
  reached from `l_rad_rt.cc:449` (`stokes_corr`) and `:529` (`stokes_and_jacobian_corr`).
- Severity: high
- Kind: correctness
- What: `jac_surf_f` is a default (row-major) Blitz array. `clear_linear_inputs` gives it its size with
  `resize(number_stokes(), nspars)`, which keeps row-major storage. `setup_linear_inputs` makes the column-major array
  the Fortran needs only "if the shape differs", and the shape now matches, so the Fortran writes
  `Ls_R1(nstokes, nspars)` column-major into a row-major array. Every later Jacobian call of that object returns the
  surface Jacobian scrambled between Stokes components and parameters. If the first call is a Jacobian call the array
  is column-major from then on and all is well, which is the order every test uses (`l_rad_rt_test.cc`
  `jac_first_order`, `lrad_quick_check`: `stokes_and_jacobian` first, then `stokes` for the finite difference).
  It matters when `nstokes > 1` and there is more than one surface parameter: Cox-Munk (4) or the BPDF grounds (5)
  with polarization, the OCO ocean case that `LsiRt(LRadRt(LidortRt))` in `creator/rt.py` and `config_common.lua`
  builds. With one Stokes component (refractor-muses passes `num_stokes = 1`) or a Lambertian ground the two layouts
  coincide. The same pattern in `jac_atm_f`, `l_zmat_f` (lines 239, 267) bites only with exactly one atmosphere
  variable.
- Why it matters: a radiance-only evaluation before the first Jacobian (a simulation, a solver that evaluates the
  residual before the Jacobian) silently gives wrong surface Jacobians of I, Q and U for the rest of the object's life.
- Suggested fix (small): allocate with `reference(Array<double, 2>(..., ColumnMajorArray<2>()))` in
  `clear_linear_inputs` too, for all six arrays, or construct the members column-major; add a test that calls
  `stokes` before `stokes_and_jacobian` with the Cox-Munk fixture.
- Verified: `p03_lrad.cc` part (a), driver called as `LRadRtBase` calls it, Cox-Munk, 3 Stokes. Fresh driver:
  rows `[1.142714e-04 3.772866e-02 1.050911e-01 0]`, `[-4.088210e-05 -1.143034e-02 0 0]`, `[-3.735146e-05 -1.044320e-02 0 0]`;
  the same call after one call without Jacobians: `[1.142714e-04 -4.088210e-05 -3.735146e-05 3.772866e-02]`,
  `[-1.143034e-02 -1.044320e-02 1.050911e-01 0]`, `[0 0 0 0]`. The Stokes values are identical.

### R2 2stream thermal emission uses the surface emissivity of the previous call (zero on the first)
- Where: `twostream_driver.cc:548-549` (`setup_thermal_inputs` copies the scalar emissivity from the BRDF supplement),
  called from `spurr_rt.cc:226` and `:323` before `setup_brdf_inputs` at `:236` and `:330`.
- Severity: high (for thermal use of `TwostreamRt` and `PCARt`; neither framework's configurations nor refractor-muses
  turn thermal emission on for them today)
- Kind: correctness
- What: the comment says "assumes that the brdf_interface setup has been run". `SpurrRtDriver::reflectance_calculate`
  runs it first; `SpurrRt::stokes_geometry` and `stokes_and_jacobian_geometry` run it after. So through `TwostreamRt`
  the emissivity is that of the previous spectral point, and zero for the first point. `FirstOrderDriver` met the same
  order and copies in `calculate_rt` instead, with a comment that says why (`first_order_driver.cc:697-704`); LIDORT
  copies the BRDF outputs in `calculate_rt` and is not affected. `PCARt` passes `do_thermal_emission` to its
  `TwostreamRt` (`pca_rt.cc:53`).
- Why it matters: wrong thermal radiance wherever the albedo changes with wavenumber, and always at the first point.
  `TwostreamRt` with thermal emission is constructed in one test only, to check an exception
  (`twostream_rt_test.cc:354-365`).
- Suggested fix (small): copy the emissivity in `TwostreamRtDriver::calculate_rt`, as the first order driver does; add a
  thermal `TwostreamRt` test against the driver.
- Verified: `p01_ts_thermal_order.cc`, thermal only, Lambertian, one driver called in `SpurrRt`'s order with albedo 0.1,
  0.6, 0.6: `2.12947303e-06, 1.44619131e-05, 1.23511620e-05`; in `reflectance_calculate`'s order
  `4.17363831e-06` (0.1) and `1.23511620e-05` (0.6). LIDORT in both orders: identical.

### R3 2stream returns no thermal Jacobians, and SpurrRt indexes them
- Where: `twostream_driver.cc:687-708` ("jac_surf_temp, jac_atm_temp not available yet"); `spurr_rt.cc:419-440`
  (`state_vector_jacobian`).
- Severity: medium
- Kind: correctness
- What: with thermal emission on and a blackbody that depends on the state (temperature or surface temperature
  retrieved), `state_vector_jacobian` reads `jac_atm_temp(lev, stokes)` and `jac_surf_temp(stokes)`, which 2stream leaves
  empty: an abort in a debug build, a read outside the array in a release build. With a constant blackbody the
  temperature part of the Jacobian is silently absent. `PCARt::stokes_and_jacobian` with thermal emission goes this way.
- Suggested fix (small to medium): until 2stream's thermal linearization is wired, throw from
  `TwostreamRtDriver::setup_linear_inputs` (or `copy_jacobians`) when `do_thermal_emission` is set, and say so in
  `TwostreamRt`'s and `PCARt`'s documentation.
- Verified: `p12_ts_thermal_jac.cc`: LIDORT `jac_surf_temp shape (1)  jac_atm_temp shape (71,1)`; 2stream
  `jac_surf_temp shape (0)  jac_atm_temp shape (0,0)`. The indexing in `SpurrRt` is by reading.

### R4 A change of surface type adds BRDF kernels to the old ones: NaN radiance, then an index past the kernel arrays
- Where: `multiscatt_rt_driver.cc:106-119` (`notify_update`, `initialize_brdf`), `twostream_driver.cc:710-721`,
  `spurr_brdf_driver.cc:40-75` and `:83-87` (`initialize_brdf_kernel` appends at `n_brdf_kernels()`).
- Severity: medium
- Kind: correctness
- What: `notify_update` calls `initialize_brdf_inputs` for the new type, which appends kernels after those of the old
  type and never resets the kernel count, the weighting function counts or the flags, while `setup_brdf_inputs` writes
  the new type's parameters from kernel 0. `notify_update` also dereferences `atm.ground()` without a null check, and
  `ts_n_surface_wfs` is set only at construction. `FirstOrderDriver::notify_update` rebuilds everything instead, which
  is correct for the kernels but silently resets sphericity to line of sight, delta-M to on and downwelling to off.
  The trigger in framework is a `GroundWithCloudHandling` whose clear and cloud grounds differ in type (its
  `spurr_brdf_type()` follows `do_cloud`); refractor-muses builds one, with grounds I could not see the types of.
- Suggested fix (small): reset the counts (and the linearization flags) at the top of `initialize_brdf_inputs`; add a
  driver test that changes the type and compares with a new driver.
- Verified: `p06_driver_state.py` part (2), LIDORT driver, the BRDF driver re-initialized as `notify_update` does:
  `Lambertian driver: n_brdf_kernels 1`, `after change to Cox-Munk: n_brdf_kernels 3 (a new Cox-Munk driver has 2)`,
  `Cox-Munk reflectance after the change nan, on a new driver 6.2542683118e-02`, after the change back 4 kernels and
  `nan` against `9.0000605779e-02`, and at the third change a Blitz abort (`Array index out of range: 4`, length 4).

### R5 Phase function moments of an earlier call stay in the driver when a later call has fewer
- Where: `lidort_rt_driver.cc:126-145` (`phasmoms(rmom, rlay) = ...`), `vlidort_rt_driver.cc:161-195`,
  `first_order_driver.cc:455, 485-488`; the number of moments the Fortran uses is fixed at construction.
- Severity: medium
- Kind: correctness
- What: only rows `0 .. pf.rows()-1` are written. The total phase function has as many rows as the aerosols give
  (3 for Rayleigh alone, `optical_properties_imp_base.cc:612-624`), so a call with fewer rows than an earlier one
  computes with the earlier call's higher moments. Within one `SpurrRt` and one unchanged atmosphere the row count is
  constant; it changes with `AtmosphereStandard::set_aerosol`, and for anyone who reuses a driver.
- Suggested fix (small): zero the rows from `pf.rows()` to the number of moments in use (or the whole array) before
  the copy, in the three drivers and their linearized twins.
- Verified: `p06_driver_state.py` part (1), LIDORT, Lambertian: `17-moment aerosol-like call 6.9300301523e-02, then
  3-moment Rayleigh call 1.0801180578e-01, Rayleigh call on a new driver 9.0000605779e-02`. VLIDORT and first order
  by reading.

### R6 LRadRt without l_rad's first order sums Q and U (and their Jacobians) over the calls
- Where: `l_rad_rt.cc:455-459` and `:535-541` (only element 0 is zeroed), `l_rad_driver.cc:511-525`
  (`stokes_val_f(rpol) += r2(rpol)`, `jac_surf_f(rpol, ra) += ...`).
- Severity: medium
- Kind: correctness
- What: with `Use_first_order_scatt_calc = false` and `Do_second_order = true`, `calculate_first_order` (which
  overwrites the whole Stokes vector) is skipped, I is zeroed by hand, and the second order code adds its Q and U to
  what the previous spectral point left. Each call returns the running sum.
- Who uses it: the option is in the three constructors and the `.i`; framework's creators, `config_common.lua`, the
  tests and refractor-muses all pass `true`. So it is an untested public option that is wrong for more than one Stokes
  component.
- Suggested fix (small): zero the whole Stokes vector and both Jacobian arrays in the driver at the start of
  `calculate_second_order` when the first order was not run (or give the driver a `clear_output()` the RT calls), and
  test the option.
- Verified: `p03_lrad.cc` part (b): call 1 `[-2.410968e-04 -1.866568e-03 -1.696318e-03]`, call 2
  `[-2.410968e-04 -3.733135e-03 -3.392636e-03]`, call 3 `[-2.410968e-04 -5.599703e-03 -5.088955e-03]`; dQ/d(surface)
  doubles on the second Jacobian call.

### R7 A FirstOrderDriver read from an archive has delta-M scaling off
- Where: `first_order_driver.h:100` (`bool do_deltam_scaling_ = false;`), `first_order_driver.cc:14-22` (not in
  `serialize`), `:225` (set to true by the constructor path).
- Severity: medium
- Kind: correctness
- What: every constructed driver has delta-M on; one that was serialized and read back has it off. This is the path of
  `SpurrRt::serialize_full_state = true` for `FirstOrderRt` and for the first order RT inside `PCARt`, and of pickling
  the driver itself. (The default, not full-state, load rebuilds the driver through the constructor and is right.)
  `do_deltam_scaling` is also missing from `first_order_driver.i`, so Python cannot see or repair it.
- Suggested fix (small): add `FP_NVP_(do_deltam_scaling)` with a class version, make the in-class default `true`,
  expose the accessor in the `.i`, and compare a radiance across a round trip in the serialization test.
- Verified: `p04_misc.py` C: `constructed 4.4531608453e-02, same again 4.4531608453e-02, after pickle round trip
  3.7163009507e-02`.

### R8 PCAEigenSolverGeneric: a zero in the optical data gives NaN without an error; no check of the EOF count; non-convergence cannot end
- Where: `pca_eigensolver.cc:276, 293` (`log(gridded_data)`), `:326-354` (the loop and the unreachable "Exception
  handling 2"), `:389-396` (`ksq_ordered(aa)` for `aa < num_eofs`); `pca_rt.cc:134-153` passes the packed gas,
  Rayleigh and aerosol optical depths as they are.
- Severity: medium
- Kind: robustness
- What: (a) one zero among the binned values (a gas optical depth of zero past the end of an ABSCO table, the case
  `lsi_rt.cc:438-442` guards against, or an aerosol with zero extinction in a layer) gives `log(0)`, and the principal
  components of the whole bin come back non-finite with no exception. (b) `num_eofs` larger than the number of packed
  values indexes past `ksq_ordered`. (c) the `while(ier > 0 && not asymtx_failure)` loop multiplies the tolerance by
  ten for ever if an eigenvalue never converges; the check after the loop can never be true. The Fortran original has
  the same loop.
- Suggested fix (small): reject or floor non-positive data with a message naming the variable and layer; check
  `num_eofs` against the packed size; bound the retries (the tolerance passing 1, say) and throw.
- Verified: `p04_misc.py` E1 `principal components finite: False` (exit status 0); E2 abort
  `Array index out of range: 2 ... Length: (2)`. (c) by reading: suspected.

### R9 PCABinning with the V5 method writes past its arrays; the bin count is not checked for it
- Where: `pca_binning.cc:137-142` (V3 requires 9 bins and V4 11, V5 takes any), `pca_fortran/UVVSWIR_Eofpc_CreateBin.f90:284-320`
  (`CURBIN` grows with every profile that differs by more than 10% from the earlier ones; `NCNT_G(0:NBIN)`,
  `NCNT(0:E_Maxbins)`).
- Severity: low (nothing in framework, its creators, Lua or refractor-muses selects V5; it is in the Python enum)
- Kind: robustness
- What: the number of bins V5 makes depends on the data, not on `num_bins`; beyond `num_bins` it writes outside a
  stack and a heap array (and the points of the extra bins are dropped by the C++ unpacking).
- Suggested fix (small): bound `CURBIN` in the Fortran and report the overflow, or drop V5 from the enum if it is not
  wanted.
- Verified: `p11_v5_constpf.py`: 10 profiles and 11 bins construct; 10 profiles and 4 bins:
  `Fortran runtime error: Index '5' of dimension 1 of array 'ncnt_g' above upper bound of 4` (the debug build's bounds
  check ends the process); 0 bins the same at index 2.

### R10 FirstOrderDriver takes any number of moments: heap corruption
- Where: `first_order_driver.cc:30-37` (constructor; layers are range-checked at `:53-60`, moments and streams are
  not), against `lidort_rt_driver.cc:63-64`, which checks both.
- Severity: medium
- Kind: robustness
- What: the interfaces are sized by LIDORT's maxima; `num_moments_` above `maxmoments_input` indexes past them.
- Suggested fix (small): the two `range_check` lines of `LidortRtDriver`, in `init_interfaces`.
- Verified: `p09_boundaries.py`: `FirstOrderDriver(4, 1, 2, 5000)` then one calculation prints `nan` and the process
  ends with `double free or corruption (out)`; with a 5001-row phase function a Blitz range abort.

### R11 LRadDriver::surface_type(int) changes the Fortran's surface type but not the member
- Where: `l_rad_driver.cc:98-101`; the member is read by the accessor (`l_rad_driver.h:38`), `print` (`:563`) and
  `serialize` (`:61`), and `lr_init` is called with it on load (`:79`).
- Severity: low
- Kind: correctness
- What: after `LRadRtBase::notify_update` has passed a new type, the accessor and the print still give the old one, and
  an archive written then restores a driver with the old surface model. The test `surface_type_accessor` reads the
  constructor's value only.
- Suggested fix (small): set `surface_type_` in the setter; test the setter.
- Verified: `p04_misc.py` A: `LRadDriver(.., surface_type=1); d.surface_type = 2; d.surface_type -> 1`, and 1 again
  after a pickle round trip.

### R12 Sizes and values the drivers do not check at their public boundary
- Where and what, each from `p09_boundaries.py` or `p11_v5_constpf.py` (an abort or Fortran bounds error in this debug
  build is an access outside an array in a release build):
  - `twostream_driver.cc:575-577, 648-649`: a phase function with fewer than 3 rows: Blitz range abort.
  - `l_rad_driver.cc:171-178` (`setup_surface_params`): fewer parameters than the surface type reads:
    `Fortran runtime error: Index '3' of dimension 1 of array 'spars' above upper bound of 2` (2 parameters, Cox-Munk).
  - `lidort_rt_driver.cc:147-160`, `twostream_driver.cc:619-649`, `first_order_driver.cc:577-630`
    (`setup_linear_inputs`): a constant phase function with optical depths that have derivatives: LIDORT
    `Range(0,-1,1) is an invalid range`, first order `Incompatible shapes (4,2) (4,0)`, 2stream
    `Slice is out of range`. The atmosphere classes always give matching sizes; a direct caller gets an abort instead
    of a message.
  - `multiscatt_rt_driver.cc` `setup_optical_inputs`: `od`, `ssa`, `pf` shorter than the height grid are not compared
    with it; LIDORT's input check catches it only because the unused layers hold zeros (after a call with more layers
    they hold old values).
  - A NaN optical depth goes through LIDORT and comes back as a `nan` radiance with no error; a negative one, a solar
    zenith of 95 degrees and an increasing height grid are all refused with LIDORT's message and action text (good).
  - `spurr_rt.cc` `stokes_geometry` and `state_vector_jacobian` assume the driver returns no more Stokes components than
    `number_stokes()` (by reading).
- Severity: low
- Kind: robustness
- Suggested fix (small each): one size check with a message per entry point; `isfinite` on the optical inputs is
  cheap beside an RT call.

### R13 None for a shared pointer argument ends the Python process
- Where: the constructors dereference their arguments unchecked: `hres_wrapper.h:21`, `lsi_rt.cc:83`, `spurr_rt.cc`
  (constructor), `pca_rt.cc:43`, `example_observation_id.cc:11`, and the Lua `create` functions that pass on a failed
  `dynamic_pointer_cast` (`lsi_rt.cc:32-37`, `hres_wrapper.cc:20-23`, `chapman_boa_rt.cc:41-49`, `l_rad_rt.cc:59-66`).
- Severity: low
- Kind: robustness
- What: `rf.HresWrapper(None)`, `rf.LsiRt(None, None, 'x')`, `rf.LidortRt(None, None, ...)`,
  `rf.TwostreamRt(None, None, ...)`, `rf.PCARt(None, ...)`, `rf.ExampleLevel1b(None, 'x')` all end with
  `Assertion 'px != 0' failed` (exit status -6); a release build segfaults. From Lua, giving `LsiRt.create` an RT
  that is not a `RadiativeTransferSingleWn` does the same.
- Suggested fix (medium, one place): a null check in the SWIG typemap for `const boost::shared_ptr<T>&` arguments
  where the C++ does not document null as allowed (several here do: `Opt_prop`, `First_order_rt`), or checks in these
  constructors.
- Verified: `p04_misc.py` D1, `p08_timing_null.py` (five of five).

### R14 Python wrappers that lag the C++
- Where and what:
  - `twostream_driver.i:6`: no `%base_import(spurr_brdf_driver)`, so `TwostreamBrdfDriver` has no base class in Python
    (`p05_mro_thermal.py`: its MRO is empty, the only one of 35 RT classes): no `setup_brdf_inputs`,
    `initialize_brdf_inputs`, `print_to_string`, and it is not a `SpurrBrdfDriver` or `GenericObject` (`p02_mro.py`).
  - `spurr_rt_driver.i`: `reflectance_and_jacobian_calculate` and `copy_jacobians` return through
    `blitz::Array&` arguments that the C++ re-references or resizes; from Python the call is refused
    (`p07_python_api.py`: `Wrong number or type of arguments` with NumPy arrays for the outputs), so the driver's
    Jacobians cannot be reached from Python. Nothing in framework's Python or refractor-muses calls them.
  - `l_rad_rt.i`: the `LRadRt` and `LRadRtFixedStokesCoefficient` constructors lack `Spectrum_spacing` and `ps_mode`
    (only `LRadRtBase`'s has them).
  - `first_order_driver.i`: no `do_deltam_scaling`, no thermal interface accessors.
  - `ChapmanBoaRT` and `ChapmanBOA` have no `.i` (`p05`: "not in refractor.framework"); they are reachable from C++ and
    Lua only, though `ChapmanBoaRT` is in `serialize_all_instances_rt.cc` and the release notes.
- Severity: low
- Kind: api
- Suggested fix (small each): the `%base_import`; output typemaps or a Python-side method returning a tuple; the missing
  arguments; a `.i` for the Chapman classes or a line in the notes that they are C++ and Lua only.

### R15 SpurrBrdfDriver::setup_brdf_inputs changes the caller's array through a const reference
- Where: `spurr_brdf_driver.cc:282` ("Copy input surface parameters": the `ArrayAd` copy constructor shares the data),
  `:270-296` (Cox-Munk), the emissivity branch.
- Severity: low
- Kind: api
- What: the wind speed is replaced by `0.003 + 0.00512 w`, the refractive index by its square, an emissivity by
  `1 - e`, in the array the caller passed. Every `Ground*::surface_parameter` in framework returns a new array, so
  `SpurrRt` is unaffected; a director ground that returns a cached array, or a direct caller, sees its values change,
  twice over on the second call.
- Suggested fix (small): `surface_parameters.copy()`.
- Verified: `p07_python_api.py` (3): given `[7. 1.334 0.02 0.]`, the caller's array after the call
  `[0.03884 1.779556 0.02 0.]`, after a second call `[0.00319886 3.16681956 0.02 0.]`.

### R16 Fortran failure flags that are set and not read
- Where: `l_rad_driver_f.F90:191, 353` (`l_rad_struct%fail`, `%message`, `%trace` from `calc_geom_first_reg` and
  `calc_geom_first_enh`; no C++ accessor reads them); `raman_sioris.f90:370-376` (`errstat = 1; RETURN` with
  `problems` still false, after the loop at `:364-367` has already written `ramanwav` past `MAXNU`).
- Severity: low
- Kind: robustness
- What: `LRadDriver(4, 3, 1, False, False, REGULAR).setup_geometry(alt, 95.0, ...)` returns normally
  (`p04_misc.py` B); the enhanced mode's "Root must be bracketed for bisection" and "Too many Bisections" end the same
  way. `LRadRtBase` range-checks the angles, so only direct driver use and the bisection are exposed. The Raman
  returns cannot be reached through `compute_raman_sioris`, which sizes `maxnu` two larger and refuses narrow grids,
  except at the exact boundary: a grid `raman_edge_wavenumber` (218) wide passes the C++ test `(maxnu - 2) < 218` and
  the Fortran then reads `ramanwav(nu - 218) = ramanwav(0)` (`:420`); by reading.
- Suggested fix (small): return the l_rad flag and message through `init_l_rad` and `l_rad_first_driver` and throw;
  set `problems` on the two early returns and move the size test before the loop; `<=` in the C++ width test.

### R17 LogTiming reports user CPU nanoseconds as "Total Wall clock time ... seconds"
- Where: `lib/Heritage/log_timing.cc:77` (`wall_clock.elapsed().user` of a `boost::timer::cpu_timer`), used again for
  "Normalized wall clock time per iteration" (`:133-135`).
- Severity: low
- Kind: correctness
- Suggested fix (small): `elapsed().wall * 1e-9`. The test only checks that it does not throw.
- Verified: `p08_timing_null.py`: after 2.00 s, `Total Wall clock time: 1.8e+09 seconds`, `Total User time: 2.77308 seconds`.

### R18 LsiRt::stokes and stokes_and_jacobian return the object's own work arrays
- Where: `lsi_rt.cc:230, 254` (`return stokes_only;`, `return stokes_and_jac;`), sized at `:419-424` with `resize`,
  which keeps the memory when the shape is unchanged.
- Severity: low
- Kind: correctness
- What: a caller that keeps the array from `stokes(domain, 0)` and then calls `stokes` for a band with the same number
  of points sees the first result overwritten. `reflectance()` builds a new array, so the forward model is safe.
- Suggested fix (small): return `.copy()`, or make the arrays locals of `calc_correction`'s callers.
- Verified: suspected (by reading; a probe needs a whole LSI configuration).

### R19 Tests that do not reach the paths above, or cannot fail
- `l_rad_rt_test.cc`: every Jacobian case calls `stokes_and_jacobian` on a new object before any `stokes` (R1); no case
  has `Use_first_order_scatt_calc = false` (R6).
- 2stream thermal: no radiance or Jacobian test through `TwostreamRt` or `PCARt` (R2, R3); `thermal_jacobian_check.h`
  is used for LIDORT, VLIDORT and first order only.
- No driver test changes the surface type or the number of phase moments on one driver (R4, R5).
- `pca_rt_test.cc:112-131`: the Jacobian comparison is an absolute RMS (`rms < 0.2` per state element,
  `rms_avg < 3e-3`) with no reference to the size of the Jacobian, so it limits little (suspected: not run).
- `chapman_boa_rt_test.cc:88-95` `generate_finite_diff_jac` is a data generator that returns at once unless
  `L2_FP_RT_GEN` is set, with a message that names a `make rt_generate` that the CMake build does not have.
- 27 cases (24 in `lib/RadiativeTransfer`, 3 in `lib/Heritage`) begin `if(!have_serialize_supported()) return;` and 4 more wrap their body in the opposite test: a silent pass where the other skips use
  `REFRACTOR_SKIP_UNLESS`.
- Severity: low
- Kind: tests

### R20 Documentation and print text that contradict the code
- `lidort_rt.cc:132-134` (and the VLIDORT twin): the multiple-scattering-only flag is printed under
  "Use first order scattering calc:", followed by the pure nadir flag on a line with no label.
- `lidort_rt.cc:83`: "Number_moments ... (-1 to use full resolution": `lidort_rt_driver.cc:64` refuses anything below 2.
- `twostream_rt.h`, `twostream_driver.h`: nothing says the result is the multiple scattering field only (probe `p10`:
  2stream 3.2e-05 where LIDORT's multiple scattering is 7.5e-05 and the full radiance 1.87e-03); a reader who
  constructs `TwostreamRt` alone gets a fraction of the radiance.
- `twostream_driver.cc` `setup_height_grid`: "does not support the number of layers changing" although
  `notify_update` changes it; `vlidort_rt_driver.h` class comment says "LIDORT specific"; `lidort_rt.h` says
  "LIDORT 3.5"; `chapman_boa.h` `transmittance(extinction)` is given optical depths.
- The `zen` argument of the LIDORT and VLIDORT driver constructors and of `setup_sphericity`, and the `surface_type`
  argument of `TwostreamBrdfDriver`'s constructor, are unused.
- Severity: low
- Kind: docs

### R21 OpticalPropertiesLsi and OpticalPropertiesPca are two copies, with the same wrong derivative branch
- Where: `optical_properties_lsi.cc:140-190`, `optical_properties_pca.cc:153-203` (`compute_aerosol_scattering`), and
  the constructors and `pack` above them.
- Severity: low
- Kind: dead code
- What: the two files differ in a handful of lines. In both, the branch for an aerosol property with derivatives
  divides `t.value()` by `t2` first and then uses it in the quotient rule as if it were the numerator (a factor
  `1/ext` too many in the second term), and multiplies `v` by `t.value()` before using it as the unscaled extinction.
  The branch runs only when the property's number of variables happens to equal the number of intermediate variables
  (otherwise the exception above it is thrown, whose text says the case is not worked out), so in practice it is dead.
- Suggested fix (small to medium): one shared implementation; replace the branch by the exception.
- Verified: suspected (by reading).

### R22 DirChange (Lua): a throwing destructor and a leaked descriptor
- Where: `lib/Lua/dir_change.h:14-33`.
- Severity: low
- Kind: robustness
- What: `open(".")` is not checked; if `chdir` fails the constructor throws and the descriptor leaks; the destructor
  is `noexcept(false)` and throws when `fchdir` fails, which during the unwinding of a Lua error
  (`lua_state.cc:93-101`) ends the process. The change of directory is for the whole process.
- Verified: by reading (the debug build has no Lua).

## Themes

- State kept between calls (R1, R2, R4, R5, R6, R7, R11; 7 findings). The drivers are long-lived objects holding
  Fortran-shaped arrays, and each set-up function writes only the part its arguments cover. A pattern that would have
  found five of them: for each driver, one test that makes two different calls on one object and compares the second
  with the same call on a new object, with and without a Jacobian call in between.
- "Resize if the shape differs" (R1; 12 uses in `l_rad_driver.cc:236-330`). The test on the shape stands in for a test
  on the storage order. The six in `clear_linear_inputs` use `resize`, the six in `setup_linear_inputs` use
  `reference(... ColumnMajorArray)`.
- Blitz's debug checks as the only size check (R8b, R10, R12; 8 cases probed, 6 abort or corrupt). `LidortRtDriver`'s
  constructor shows the pattern to copy (`range_check` against the Fortran maxima).
- Copies of code (R21; also `l_rad_second_driver` and `l_rad_second_ionly_driver` in `l_rad_driver_f.F90:424-675`,
  which differ in the Stokes arguments only; `LidortRt`/`VlidortRt` print and save/load; the "Modified duplicate of ...,
  need to clean this up" comments at `l_rad_driver_f.F90:126, 279`).
- Options nobody exercises (R3, R6, R9: 2stream thermal, `Use_first_order_scatt_calc = false`, binning V5). Each is
  public, wrapped, and wrong or unsafe; each could be either tested or refused.

## Not findings

- Agreement between the codes, thin Rayleigh atmosphere over a dark Lambertian surface, three geometries
  (`p10_stokes_sign.py`): LIDORT I `1.867603e-03` = LIDORT multiple scattering `7.480161e-05` + first order code
  `1.792802e-03`; l_rad's first order I `0.0017928` is the first order code's; VLIDORT `[0.00186423 -0.00073626
  -0.00067262]` against l_rad first + second order Q, U `-0.00073583 -0.00067213` and I + LIDORT multiple scattering
  `1.864832e-03`; the signs of Q and U agree at azimuths 30, 150 and 250.
- LIDORT's thermal result is the same in `SpurrRt`'s order and the driver's (`p01`).
- Status of the Fortran masters and BRDF supplements is checked in the generated `run()` (LIDORT, VLIDORT) and in
  `TwostreamRtDriver::calculate_rt`; `spurr_failure_message` skips the "success" message 0 and trims the padding.
- `copy_from_sup`'s field by field copy matches the leading fields of the thirdparty type definitions.
- Doublet geometry: output order (solar angle slowest) agrees between the drivers and LIDORT; single geometry after
  multi-view resets the mode; the geometry cache is invalidated on `notify_update`.
- Every `Ground*::surface_parameter` returns a new array, so R15 does not reach `SpurrRt`.
- Default (not full-state) serialization of the Spurr RTs drops what was set on the driver directly; `spurr_rt.h`
  says so and names `serialize_full_state`. (R7 is the part that is wrong with it on.)
- The eigenvector normalization by the squared norm in `PCAEigenSolverGeneric` is the Fortran original's.
- `LsiRt`'s text constructor reports a short or malformed file; it and `ConnorSolver::test_do_inversion` read through
  `IfstreamCs`, so a decimal-comma locale does not change the numbers read (no locale probe was run; nothing else in
  the area parses numbers from text except `LogTiming` on `/proc`).
- `PCARt`'s Jacobian leaving out the derivative of the correction factor and `LRadRt`'s Jacobian accuracy are
  documented in the class comments with their issue numbers.
- The generated serialization's temporary file is made in the system temporary directory and removed by a guard; the
  record image is checked before the Fortran reads it.

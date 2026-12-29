# Atmosphere half of lib/Interface and lib/Implementation

Reader A, review pass 1, `develop_2_0` at 8820685f. Probe files are in
`/data2/smythdata/framework-build/review_pass1/scratch/A/` (`p1*.py` to `p8.py`, `pa.cc`, `pb.cc`); every "Verified"
line names the file and the argument that selects the case. All probes ran through `probe.sh` on the installed debug
build. Nothing in the repository was changed.

## Coverage

Read in full (header and source):

- Pressure, temperature, altitude: `pressure`, `pressure_imp_base`, `pressure_sigma`, `pressure_with_cloud_handling`,
  `temperature`, `temperature_imp_base`, `temperature_offset`, `temperature_level`, `temperature_level_offset`,
  `temperature_met`, `surface_temperature`, `surface_temperature_direct`, `altitude`, `altitude_hydrostatic`,
  `meteorology`, `relative_humidity`, `refractive_index`, `planck` (with `planck.F90`), `calculation_cache.h`,
  `generic_object_with_cloud_handling.h`.
- Absorption: `absorber`, `absorber_vmr`, `absorber_vmr_imp_base`, `absorber_vmr_scaled`, `absorber_vmr_level`,
  `absorber_vmr_level_scaled`, `absorber_vmr_met`, `gas_absorption`, `absco`, `absco_hdf`, `absco_coeff`, `absco_aer`,
  `absorber_absco`, `absorber_xsec`, `xsec_table`, `xsec_table_imp_base`, `xsec_table_simple`, `xsec_table_temp_dep`,
  `gas_vmr_apriori`, `reference_vmr_apriori`.
- Scattering and aerosol: `rayleigh`, `rayleigh_imp_base`, `rayleigh_bodhaine`, `rayleigh_young` (with the `.f90`),
  `aerosol`, `aerosol_extinction`, `aerosol_extinction_imp_base`, `aerosol_extinction_level` / `_linear` / `_log` (the
  `.cc`), `aerosol_shape_gaussian`, `aerosol_property`, `aerosol_property_imp_base`, `aerosol_property_hdf`,
  `aerosol_property_rh_hdf`, `aerosol_optical`, `scattering_moment_interpolator`.
- Optical properties and atmosphere: `optical_properties`, `optical_properties_imp_base`, `optical_properties_init_base`,
  `optical_properties_wrt_rt`, `optical_properties_wrt_input`, `rt_atmosphere`, `atmosphere_standard`.
- Ground and cloud: `ground`, `ground_imp_base`, `ground_piecewise`, `ground_lambertian`, `ground_lambertian_piecewise`,
  `ground_emissivity_piecewise`, `ground_emissivity_polynomial`, `ground_coxmunk`, `ground_coxmunk_plus_lambertian`,
  `ground_brdf`, `ground_ross_li`, `ground_with_cloud_handling`, `pcloud`, `pcloud_direct`, `scale_cloud`,
  `scale_cloud_direct`, `cloud_3d_effect`, `forward_model_with_cloud_handling`.
- Outside the area, to understand it: `sub_state_vector_array.h`, `sub_state_vector_observer`, `sub_state_vector_proxy`,
  `linear_interpolate.h`, `log_interpolate.h`, parts of `observer.h` and `array_ad.h`; the factory's
  `creator/retrieval.py`; refractor-muses' `refractor_fm_object_creator.py` and `current_state.py` (who attaches what
  to the state vector).

Skimmed: `atmosphere_legacy.cc` (lines 225 to 480; only tests, the `.i` and the Lua list use the class); the `.i` files
(about fifteen compared with their headers: the `absco*`, `aerosol_optical`, `altitude_hydrostatic`,
`atmosphere_standard`, `planck`, `pressure_sigma`, `ground_brdf`, `meteorology`, `reference_vmr_apriori`,
`aerosol_property_imp_base`, `absorber_absco`, `absorber_xsec`, `xsec_table_simple`); the tests (read:
`pressure_with_cloud_handling_test.cc`, half of `absorber_xsec_test.cc`, `temperature_met_test.cc`,
`relative_humidity_test.cc`, `aerosol_property_hdf_test.cc`; the other fifty only counted and searched for patterns).

Not opened: `atmosphere_fixture.*`, `atmosphere_legacy.h` beyond its first 60 lines, the remaining `.i` files, the
bodies of most `*_test.cc`, the Lua registration blocks (seen in passing only). `level_1b*` and `lib/StateMapping`
belong to other readers.

One note on the tool: `probe.sh` compiles C++ without `-pthread`, which this Blitz refuses (`#error ... no compiler
thread support`); my `.cc` probes start with `#define _REENTRANT 1` to get past it.

## Overall

The physics that the tests cover is in good shape: every Jacobian I compared with finite differences on the main path
agrees to 1e-9 or better (AbsorberAbsco for VMR and temperature, AbsorberXSec, Rayleigh, aerosol extinction, the
atmosphere's total optical depth and single scattering albedo), the Bodhaine and Young Rayleigh formulas match their
sources, and the code says plainly where it accepts an approximation. The weak part is what happens off that path.
Two classes come back from serialization wrong (`PressureWithCloudHandling` reversed, `AbsorberXSec` deaf to the state),
and refractor-muses builds both. Cached values are kept valid by four mechanisms (`Observer<T>`,
`CacheInvalidatedObserver`, `update_sub_state_hook`, being attached to the `StateVector`), each class uses a subset,
and I found stale results in five places; today they are hidden because `AbsorberAbsco` relays every change and the
usual configurations attach nearly everything to the state vector. The extension points that nothing built-in uses
(an `AerosolProperty` with state, `OpticalPropertiesWrtInput`, `AbscoCoeff`, mappings on `GroundBrdf`) each had a real
bug on first use. Arguments are rarely checked: fourteen probes ended in a Blitz assertion, a segfault or a SIGFPE,
which is undefined behaviour in a release build. `AtmosphereStandard`'s per-wavenumber cache costs about 60 kB a
spectral point and is probably much of the 2 to 3.6 GB the example configurations need.

## Findings

### A1 PressureWithCloudHandling comes back from serialization with the grid reversed

- Where: `lib/Implementation/pressure_with_cloud_handling.cc:13` (`FP_BASE_OBJECT_NVP(Pressure)`); the base that holds
  the data is `PressureImpBase` (`lib/Interface/pressure_imp_base.cc:23`). Test:
  `pressure_with_cloud_handling_test.cc:72`.
- Severity: high
- Kind: correctness
- What: `serialize` names `Pressure` as the base, not `PressureImpBase`, so `type_preference_` and the
  `SubStateVectorArray` part are not saved. A loaded object has the default `PREFER_INCREASING_PRESSURE`.
- Why it matters: with a clear pressure built with `PREFER_DECREASING_PRESSURE`, the loaded object returns the grid in
  the wrong order (surface pressure 100 instead of 1000 hPa), and with `do_cloud` it throws. refractor-muses builds
  exactly this pair (`rf.PressureSigma(..., rf.Pressure.PREFER_DECREASING_PRESSURE)` inside
  `rf.PressureWithCloudHandling`, `refractor_fm_object_creator.py:553` and `:607`) and supports pickling its cost
  function. The existing serialization test uses only the default order, so it can't see this.
- Suggested fix (small): serialize `PressureImpBase` as the base (with a class version for old archives); add the
  decreasing case to the test. Sibling check: every `*WithCloudHandling` and every class two levels below an `ImpBase`.
- Verified: `p1b.py`. Original `type_pref 1 inc grid [10000. 50000. 100000.] native [100000. 50000. 10000.]`; after
  `serialize_write_string` / `serialize_read_generic_string`: `type_pref 0 inc grid [100000. 50000. 10000.]`,
  `surface pressure orig 100000.0 loaded 10000.0`; with `do_cloud`: original `[10000. 50000.]`, loaded throws
  "Cloud pressure level too low: 60000 . Pressure grid would be empty."

### A2 A loaded AbsorberXSec no longer follows the state

- Where: `lib/Implementation/absorber_xsec.cc:18-23` (serialize: `cache` not saved), `:52-60` (the only place the cache
  is registered with pressure, temperature, altitude and the VMRs is the constructor).
- Severity: high
- Kind: correctness
- What: after loading, `AbsorberXSecCache` is observed by nothing. The first call fills it; later changes of VMR,
  temperature or pressure never invalidate it. `AltitudeHydrostatic` has the same structure and serializes its cache
  (`altitude_hydrostatic.cc:20`), which is why it works there.
- Why it matters: a retrieval run from a loaded forward model computes every iteration with the first iteration's gas
  densities, values and Jacobians, with no error. refractor-muses uses `AbsorberXSec` (`refractor_fm_object_creator.py:721`).
  All six tests of the class read a serialized atmosphere and none changes the state afterwards.
- Suggested fix (small): serialize `cache` (as `AltitudeHydrostatic` does) or register it again in a `load`; add a test
  that updates a VMR after loading.
- Verified: `p5.py xsec_serial`. `original od with vmr 1e-6 [0.417 0.427 0.521] with vmr 2e-6 [0.834 0.854 1.041] ratio
  [2. 2. 2.]`; `loaded ... with vmr 2e-6 [0.417 0.427 0.521] ratio [1. 1. 1.]`.

### A3 AtmosphereStandard keeps its optical properties when pressure, temperature or altitude change

- Where: `lib/Implementation/atmosphere_standard.h:203-207` (`invalidate_cache()` only calls `notify_update_do`),
  `:196-202` (`notify_update(Pressure)` clears only if the number of layers changed),
  `atmosphere_standard.cc:344-377` (`opt_prop_cache` is used whether or not `can_cache_channel` is set).
  `AtmosphereLegacy` has the same shape (one-wavenumber cache, cleared by aerosol and state vector only).
- Severity: medium
- Kind: correctness
- What: the atmosphere registers as cache observer of absorber, pressure, temperature, altitudes and aerosol, but the
  callback does not empty `opt_prop_cache`, `total_od_cache` or `column_od_cache`. They are emptied only by a state
  vector update the atmosphere itself receives, by `notify_update(Absorber)` / `(Aerosol)`, or by a change in the layer
  count. With `AbsorberAbsco` the absorber observes everything and relays; `AbsorberXSec` observes nothing and relays
  nothing.
- Why it matters: with `AbsorberXSec`, a change that is not a state vector update seen by the atmosphere leaves stale
  optical depths for wavenumbers already asked for. The header comment ("Only allow the column_od and total_od caches
  if the state vector gets attached") shows the risk was known for two of the three caches.
- Suggested fix (small): `invalidate_cache()` calls `invalidate_local_cache()` first; `notify_update(Pressure)` clears
  always.
- Verified: `p5.py xsec_stale`. A (atmosphere and VMR on the state vector, `number_layer` called once, then
  `p.surface_pressure = 900 hPa`): `total od before [0.7309 0.7406 0.8338]`, `after [0.7309 0.7406 0.8338]`,
  `fresh atmosphere, same objects [0.6548 0.6532 0.7185]`. B (only the temperature on a state vector, +30 K): `ssa
  after [0.4296 0.4233 0.3756]`, fresh `[0.3785 0.3540 0.3008]`. Without the `number_layer` call case A happens to
  work, because `nlay` is still -1.

### A4 Level temperature and VMR don't notice that their Pressure moved

- Where: `lib/Interface/temperature_imp_base.h:60-68` (`init` stores `press`, observes nothing),
  `lib/Interface/absorber_vmr_imp_base.h:26,56-58,85-87` (`cache_stale` set only by the object's own update);
  affects `TemperatureLevel`, `TemperatureLevelOffset`, `AbsorberVmrLevel`, `AbsorberVmrLevelScaled`. By reading only:
  `AerosolShapeGaussian` (`aerosol_shape_gaussian.cc:36-38`, its mapping holds the pressure;
  `aerosol_extinction_imp_base.h:134-142`).
- Severity: medium
- Kind: correctness
- What: these classes interpolate level values to the pressure grid and cache the result. The cache is refreshed only
  when the object's own coefficients are updated.
- Why it matters: the Python factory (`creator/retrieval.py:85`) and refractor-muses
  (`current_state.py:add_fm_state_vector_if_needed`) attach only retrieved components to the state vector. Retrieve
  surface pressure with a fixed temperature or VMR profile and the profile stays on the old grid; so does anything set
  through `set_surface_pressure`.
- Suggested fix (medium): the two `ImpBase` classes register their cache with the pressure
  (`add_cache_invalidated_observer`), in `init` and after load. One mechanism for all of them would be better (Themes).
- Verified: `p1c.py`. `T grid before [200. 250. 300.]`; after surface pressure 1000 to 900 hPa `[198.75 243.75 290.]`;
  a fresh object on the same pressure `[200. 250. 300.]`. VMR after `[9.750e-07 1.875e-06 2.800e-06]`, fresh
  `[1.e-06 2.e-06 3.e-06]`.

### A5 AtmosphereStandard holds every wavenumber's optical properties until the next state update

- Where: `lib/Implementation/atmosphere_standard.cc:350-373`, `atmosphere_standard.h:302`;
  `lib/Interface/optical_properties_imp_base.h:250-284` (the lazily filled members).
- Severity: medium
- Kind: performance
- What: `fill_cache` stores one `OpticalPropertiesWrtRt` per wavenumber in a `std::map` that is emptied only by a state
  update, a sensor change or an absorber/aerosol notice. Each object keeps its inputs and every derived array it was
  asked for, including three phase function arrays.
- Why it matters: memory grows with the number of spectral points of a band. In a 20-layer, one-gas, one-aerosol probe
  with 16 moments and one scattering element it is 62 kB a point; six scattering elements and more particles multiply
  that. This is likely a large part of the 2 to 3.6 GB a process the example configurations take (`AGENTS.md`).
- Suggested fix (medium): bound the cache (the last few wavenumbers serve the reuse between solvers), or keep only the
  inputs and drop the derived arrays; measure the hit rate first (the class already logs it).
- Verified: `p5.py opt_mem`. `after 5000 wavenumbers: max RSS grew by 310 MB`, `10000: 621 MB`, `20000: 1242 MB`.

### A6 AbscoCoeff returns the table's first row at the first wavenumber of every later extent

- Where: `lib/Implementation/absco_coeff.cc:280-283` (`Wn_index = 0` when the point is the extent's first).
  `AbscoAer::wn_index` (`absco_aer.cc:350-356`) does the same step correctly.
- Severity: medium
- Kind: correctness
- What: for a wavenumber equal to the first grid point of an extent, the index is set to 0 instead of the extent's
  first index.
- Why it matters: the test tables have ten extents starting at round numbers (21840.0, 23840.0, ...), which a regular
  grid hits exactly. NO2 at 21840 cm^-1 is 2.24e-19 instead of about 5.4e-19; O3 at 33840 is 1.5e-21 instead of about
  7.4e-19. Nothing but the class's test and `.i` uses `AbscoCoeff` today (searched `lib`, `python`,
  refractor-muses' `python`).
- Suggested fix (small): `Wn_index = static_cast<int>(wnptr - wnfront)` in both branches; a test at an extent start.
- Verified: `p4.py`. For each of extents 1 to 9 of the NO2 and O3 tables, "xsec at first point" equals "table row 0"
  to all digits (e.g. extent 1: `2.24010350678091e-19` both) while "just above it" is `5.425378616226066e-19`.

### A7 AerosolOptical's Jacobian is wrong when an aerosol property depends on the state

- Where: `lib/Implementation/aerosol_optical.cc:183-189` and `:238-244`.
- Severity: medium
- Kind: correctness
- What: `v *= t.value()` runs before `jac = t.value() * jac + v * t.jacobian()`, so the second term uses the value
  already multiplied by the coefficient: `od*k*dk` instead of `od*dk`.
- Why it matters: the built-in properties (`AerosolPropertyHdf`, `AerosolPropertyRhHdf`) are constant, so the branch
  never runs for them. `AerosolPropertyImpBase` is a `SubStateVectorArray` and a SWIG director so that properties can be
  retrieved; the first such class gets a wrong Jacobian silently. (`OpticalPropertiesWrtRt` then also refuses phase
  function moments with a Jacobian, `optical_properties_wrt_rt.cc:219-224`, so this path is half built.)
- Suggested fix (small): compute the Jacobian before scaling the value, or keep the unscaled value; a test with a
  state-dependent property against finite differences.
- Verified: `p5.py aer_prod`, a Python property with `k = coeff * wn/13000`. At 13000 cm^-1: extinction
  `d/d(prop coeff 0) AD [0.0147 0.0147 0.0147] FD [-1.7e-12 ...]` (the true value is 0, the coefficient cancels against
  the reference wavenumber); scattering `d/d(prop coeff 1) AD 0.02208 FD 0.01472`. The derivative with respect to the
  extinction coefficient agrees (14722.50 both).

### A8 GroundBrdf::brdf_covariance indexes the retrieval covariance with full-state indices

- Where: `lib/Implementation/ground_brdf.cc:309-337`.
- Severity: medium
- Kind: correctness
- What: the function reads `statevector_covariance()` (retrieval space) with indices of the full coefficient vector.
  `GroundLambertian` and `GroundEmissivityPolynomial` use `mapped_state_covariance()`.
- Why it matters: with any mapping that changes the size (the Lua `create` functions use `StateMappingAtIndexes` with
  flags) the result is the wrong block or an out-of-bounds read.
- Suggested fix (small): use the mapped covariance as the siblings do; test with a subset mapping.
- Verified: `p2.py brdf` (2 of 7 parameters per band retrieved, 4x4 covariance): Blitz "Array index out of range:
  (0, 4) ... Length (4,4)", abort. `p2.py brdf_full` (all retrieved): correct.

### A9 AbsorberAbsco silently accepts settings that change the answer

- Where: `lib/Implementation/absorber_absco.cc:221` (`npoint = nsub / 2`), `:695-697` (constructor, `Nsub` unchecked),
  `:712-713` (`gas_index("H2O")`, `gas_index("O2")`, exact case), `:757-759`.
- Severity: medium
- Kind: robustness
- What: (a) `Nsub` of 1, 0 or negative gives no integration points and an optical depth of exactly zero; odd values
  are rounded down (3 behaves as 2). (b) Water is found only under the name "H2O". `AbsorberVmrMet` and
  `Meteorology::vmr` upper-case the name, so "h2o" works there and is ignored here: no wet-air correction, no
  broadening.
- Why it matters: both are plausible configuration slips and neither raises anything.
- Suggested fix (small): reject `Nsub < 2` (and odd values, or document the rounding); compare gas names without case,
  or reject a name that differs from "H2O"/"O2" only in case.
- Verified: `p7.py nsub`: `Nsub 10 column CO2 od 0.016668`, `Nsub 3` and `2` both `0.016730`, `Nsub 1`, `0`, `-4`:
  `0.0`. `p7.py h2oname`: water named H2O `CO2 column od 0.01666819, dry air column 1.998293e+29`; named h2o
  `0.01694074, 2.023151e+29` (1.6% and 1.2%).

### A10 Outside its table a cross section is extrapolated, down to negative optical depths

- Where: `lib/Interface/xsec_table_imp_base.cc:59-61` (`LinearInterpolate` with its default, extrapolate), `:73`, `:93`;
  `lib/Implementation/absorber_xsec.cc:226-231` (checks only that the wavenumber is finite).
- Severity: medium
- Kind: robustness
- What: `XSecTableSimple` and `XSecTableTempDep` continue the last interval's slope beyond the table.
- Why it matters: a window slightly wider than a table gives growing or negative absorption with no message. The ABSCO
  classes return zero or throw there (`have_data`).
- Suggested fix (small): zero or an exception outside the grid (an option on the table); say which in the class
  comment.
- Verified: `p8.py xsec_extrap`, table from 300 to 340 nm: at 340 nm `[0.0556 0.0570 0.0694]`, at 360 nm
  `[-0.167 -0.171 -0.208]`, at 400 nm `[-0.611 -0.626 -0.764]`, at 250 nm `[1.25 1.28 1.56]`.

### A11 Meteorology::interpolate_to_grid: a zero in the profile gives NaN, a short profile is read past its end

- Where: `lib/Interface/meteorology.cc:101-115`.
- Severity: medium
- Kind: robustness
- What: the interpolation is log-log, so a value of zero (or below) makes the neighbouring results 0 or NaN. The
  profile's size is not compared with the pressure levels'.
- Why it matters: a species or humidity that is exactly zero at one met level becomes NaN in the a priori and
  everything after it; a profile on another grid reads beyond its memory in a release build.
- Suggested fix (small): linear in the value when any value is not positive (or throw, naming the level); check the
  sizes.
- Verified: `pa.cc met`. Profile `[1e-06 0 0.001 0.01]` on `[100 300 600 1000] hPa` to `[150 250 400 700 900] hPa`:
  `[0 0 -nan 0.0020034 0.00621935]`. Three values on four levels: "Attempted to dereference invalid iterator (past end
  of array)", abort.

### A12 OpticalProperties initialization: WrtInput needs a Rayleigh Jacobian, WrtRt leaves a row unset without gases

- Where: `lib/Implementation/optical_properties_wrt_input.cc:45,58-65`;
  `lib/Interface/optical_properties_imp_base.cc:243-262` (total optical depth sized from the Rayleigh Jacobian);
  `lib/Implementation/optical_properties_wrt_rt.cc:82,108-117` (`intermediate_jacobian_.resize` without a fill; the gas
  row is written only in a loop over `gas_od.rows()`).
- Severity: medium
- Kind: correctness
- What: (a) `OpticalPropertiesWrtInput` writes the identity only up to the Rayleigh optical depth's number of
  variables. With a constant Rayleigh term and a gas Jacobian the "identity" is all zeros and `total_optical_depth()`
  adds an (n, 4) Jacobian into an (n, 1) array. (b) `OpticalPropertiesWrtRt` with an absorber of no species
  (`optical_properties_init_base.cc:88` allows it) returns the gas row of the intermediate Jacobian uninitialized.
- Why it matters: (a) retrieving only gases is the common case, and a release build would drop the Jacobian silently.
  No production code uses the class (searched `lib`, `python`, refractor-muses; only tests, the `.i` and the
  serialization list). (b) the radiative transfer multiplies its zero weight for that variable by whatever is there:
  NaN if the memory held NaN.
- Suggested fix (small): size everything from the given or largest number of variables; `intermediate_jacobian_ = 0`
  after the resize; use one test (`< 0` or `<= 0`) for "not given" in both classes.
- Verified: `p5.py wrt_input`: `OpticalPropertiesWrtInput intermediate_jacobian shape (3, 4, 4) layer 0:` all zeros,
  then "Incompatible shapes detected: (3,1) (3,4)", abort. `pa.cc nogas` (the heap seeded with NaN):
  `[ 0 nan nan nan nan / 0.01 0.01 ... ]` for each layer.

### A13 Removing a GroundCoxmunkPlusLambertian from a state vector aborts

- Where: `lib/Support/sub_state_vector_proxy.cc:75-86` (not my area; it shows here),
  `lib/Implementation/ground_coxmunk_plus_lambertian.*`.
- Severity: medium
- Kind: robustness
- What: `SubStateVectorObserver::notify_remove` calls `update_sub_state` with empty arrays, which the proxy slices.
  By reading: the proxy never calls `Observable<Ground>::notify_update_do`, so an observer of the composite ground
  (`GroundWithCloudHandling` is the only `Observer<Ground>` in framework) is never told.
- Suggested fix (small): the proxy passes empty arrays on unsliced and notifies its own observers; test add, update,
  remove for each proxy user.
- Verified: `p2.py coxlamb`: after `sv.remove_observer(g)`: "Bad array slice: Range(0, 0, 1). Array is Range(0, -1)",
  abort.

### A14 PressureSigma: set_levels_from_grid leaves the old grid, and the uncertainty reads an empty covariance

- Where: `lib/Implementation/pressure_sigma.cc:80-94`, `lib/Implementation/pressure_sigma.h:28-31`,
  `pressure_sigma.i:33`.
- Severity: low
- Kind: correctness
- What: (a) `set_levels_from_grid` changes `a` and `b` and notifies observers but doesn't invalidate the object's own
  cache; it also accepts an empty grid. Only the constructor calls it (searched `lib`, `python`, refractor-muses), but
  it is public and in the `.i`. (b) `surface_pressure_uncertainty()` reads `cov(0,0)`; after the object is removed from
  a state vector the covariance is 0x0. The siblings check (`TemperatureOffset::temperature_offset_uncertainty`,
  `AbsorberVmrScaled::scale_uncertainty`). Before any retrieval it reports 1 Pa where the siblings report 0.
- Suggested fix (small): invalidate the cache; check `cov.rows()`.
- Verified: `p1a.py`: after setting a 4-level grid `b = [0.01 0.2 0.8 1.]` but `pressure_grid()` still
  `[10000. 50000. 100000.]`, `number_level 3`. `p1.py`: uncertainty 1.0, with covariance 4 gives 2.0, after
  `sv.remove_observer(p)`: "Array index out of range: (0, 0)", abort.

### A15 refr_index_vn: the water vapour term is 3.25 times too small in the 1.6 and 2.06 micron bands

- Where: `lib/Implementation/refractive_index.cc:263-265` (against `:201-203`, the table's conditions).
- Severity: low
- Kind: correctness
- What: the near-infrared branches take the refractivity of pure water vapour at 410 Pa, 293.16 K (Colavita) and the
  compressibility at 410 Pa, but the reference density at 1333 Pa, 293.15 K, copied from the 0.76 micron branch
  (`:180-181`), whose table is for 1333 Pa.
- Why it matters: the water term of the refractivity is 0.3076 (410/1333) of what it should be: about 1.7% of the total
  refractivity in a layer with 3% water. It reaches the result only through ray bending.
- Suggested fix (small): `calc_rho(410.e0, 1.e0, 0.018015e0, Zw, 293.16e0)` in the near-infrared branches; a test that
  pure vapour at the table's conditions gives the table's value.
- Verified: `pa.cc refr`: `wl 1.6 um: n-1 for pure water vapour at 410 Pa, 293.16 K = 2.81546e-07 table (Colavita)
  9.154e-07 ratio 0.307566`; 2.05 um the same ratio.

### A16 ReferenceVmrApriori's tropopause search reads outside the profile

- Where: `lib/Implementation/reference_vmr_apriori.cc:109-114` (the `do` loop uses `avg_idx` before testing it),
  `:125-133` (fallback index -1, then `lr_idx - 2`).
- Severity: low
- Kind: robustness
- What: a candidate level within 2 km of the model top reads `model_altitude(rows)`; a profile with no level between
  75 and 450 hPa leaves `min_temp_idx` at -1 and reads index -2. By reading: `age_of_air` recomputes the tropopause
  (and repeats its warning) for every level of every call; the header says "Make sure gas names are capatilized" while
  the tables have `CH3Cl`, `f141b`, `F142b`.
- Why it matters: full met profiles never get there; a truncated or coarse one does, and a release build reads
  garbage.
- Suggested fix (small): test the index first; throw when no tropopause can be found; compute the tropopause once.
- Verified: `p6.py top2` (12 levels to 200 hPa, top layer isothermal): "Array index out of range: 12 ... Length (12)",
  abort. `p6.py notrop` (top at 500 hPa): "Array index out of range: -2", abort. `p6.py ok`: 11.31 km.

### A17 Calls that end the process: unchecked indices, a missing aerosol, one-point tables, a zero cache size

- Where and verified (all abort in the debug build; undefined behaviour or a crash in release):
  - `lib/Implementation/pcloud_direct.cc:29`, `scale_cloud_direct.cc:25`: sensor index. `p8.py pcloud`: index 3 of 1,
    "Array index out of range: 3".
  - `lib/Implementation/aerosol_optical.cc:395-420`: particle index in `aerosol_optical_depth`. `p8.py aod_idx`:
    `std::vector::operator[]` assertion.
  - `lib/Implementation/atmosphere_standard.cc:283-287`: `set_aerosol` on an atmosphere built without aerosol
    dereferences the null pointer. `p8.py set_aerosol`: shared_ptr assertion. It also never registers the atmosphere as
    cache observer of the new aerosol nor adds the new aerosol to the state vector. Only tests call it (searched
    `lib`, `python`, refractor-muses).
  - `lib/Implementation/scattering_moment_interpolator.h:83-110`: one wavenumber builds an empty map, then
    `inter.rbegin()` is dereferenced. `pa.cc smi`: segmentation fault. By reading:
    `aerosol_property_rh_hdf.cc:184,206-207` takes `pfv[1].cols()`, so one relative humidity value reads past the
    vector.
  - `lib/Implementation/absco_hdf.cc:356` (`i / nl`), `absco_coeff.cc:344`, `absco_aer.cc:539`: `Cache_nline = 0`.
    `p3.py cache0`: "Floating point exception", process killed.
  - `lib/Implementation/absco.cc:130-134`: a table without broadener still needs one broadener value. `pa.cc absco`
    (AER CH4 table): one value gives 1.78058e-24, an empty array "Bad array slice: Range(0, -1, 1)".
- Severity: low
- Kind: robustness
- Suggested fix (small each): `range_check` on the indices, a null test, `Cache_nline >= 1`, at least two wavenumbers
  (or a constant for one), accept an empty broadener array for a table that has none.

### A18 load_file on an existing ABSCO object appends the broadeners

- Where: `lib/Implementation/absco_hdf.cc:193-202`, `absco_coeff.cc:181-186`, `absco_aer.cc:215-222`; the grids cached
  in the base (`absco.cc`, filled only `if(pgrid.empty())`) are never reset.
- Severity: low
- Kind: correctness
- What: the public `load_file(Fname, ...)` ("certain uses where changing the absco table can be useful") pushes onto
  `bname` and `bvmr` without clearing them.
- Why it matters: after a second load the object reports two broadeners; the base class's grids stay those of the first
  file (by reading; the three test tables share one grid, so I could not show a wrong number). No caller outside the
  classes (searched `lib`, `python`, refractor-muses).
- Suggested fix (small): clear the vectors and the base's cached grids in `load_file()`, or make it private.
- Verified: `p3.py reload`: `first load: nbroad 1`, `after load_file(same file): nbroad 2`. Staleness of the grids:
  suspected.

### A19 total_air_number_density_layer means three different things

- Where: `lib/Interface/absorber.h:67-72` ("including dry and water"), `lib/Implementation/absorber_absco.cc:769-797`
  (`dp / (M_dry g) N_A`; its comment says "dry air molecular density ... where there is no water vapor"),
  `lib/Implementation/absorber_xsec.cc:166-190` (from p/T, so the true total),
  `lib/RadiativeTransfer/raman_sioris.cc:294-299` and `python/refractor/framework/heritage/output/atmosphere.py:70`
  (both use it as dry air).
- Severity: low
- Kind: api
- What: for `AbsorberAbsco` the number is neither the dry column (that is times 1-q) nor dry plus water.
- Why it matters: with 2% water it is 1.2% above the dry column and 0.75% below the total; the two absorbers answer the
  same interface function differently.
- Suggested fix (small): give the helper its own name, make `total_air_number_density_layer` the wet column in both
  classes, and let the Raman code ask for dry air.
- Verified: `p7.py h2oname`, same atmosphere: dry `1.998293e+29`, wet `2.038259e+29`, and `2.023151e+29` for both when
  the water is ignored (the helper's value).

### A20 planck: zero temperature gives NaN, and the derivative version can't be called from Python

- Where: `lib/Implementation/planck.h:9`, `planck.i:12`, `planck.F90`.
- Severity: low
- Kind: robustness
- What: `planck(1000, 0)` returns NaN without an error while a negative temperature or a wavenumber of 0.2 throws
  ("Bad input--temperature or wavenums. wrong"). The overload with a gradient takes `blitz::Array<double, 1>&`
  (non-const) for an input, and SWIG has no typemap for that.
- Suggested fix (small): reject or return 0 at T = 0; take the gradient by const reference.
- Verified: `p2.py planck`: `rf.planck(1000, 300) = 0.0992388`, `T=0` gives `nan`, `T=-5` an exception;
  `rf.planck(1000., 300., g)`: "TypeError: Wrong number or type of arguments for overloaded function 'planck'".

### A21 AerosolOptical freezes its number of variables at first use

- Where: `lib/Implementation/aerosol_optical.cc:107-121` (`if(nvar < 0)`), `aerosol_optical.h:25-30`.
- Severity: low
- Kind: robustness
- What: `nvar` is worked out once, then changed only by a state vector update the `AerosolOptical` itself receives.
  Used once before any state vector, then with only its extinction attached, it throws. By reading: the cache also
  holds `1 / k_ext(reference)` from the property and isn't told when relative humidity changes
  (`AerosolPropertyRhHdf`), and the property's whole layer array is computed once per layer.
- Suggested fix (small): compute `nvar` on every refill.
- Verified: `p5.py aer_nvar`: `before state vector: nvar 0`, `ext coefficient nvar 4`, then "Size of gradient in
  AutoDerivative doesn't match value you are trying to assign. Size of destination is 0 and size of source is 4".

### A22 The surface pressure Jacobian of AbsorberAbsco is further from finite differences than its comment says

- Where: `lib/Implementation/absorber_absco.cc:572-578` ("agrees ... only to about 5e-4 of its size ... This is
  accepted, not a bug"), `derivative_all_test.cc:337-341`.
- Severity: low
- Kind: docs
- What: 5e-4 holds for the 20-level test configuration. The difference is the derivative of the quadrature error, which
  grows with layer thickness.
- Why it matters: a user with a coarse grid reads "5e-4" and gets percent-level errors in one column of the Jacobian.
- Suggested fix (small): say that it scales with layer thickness and `Nsub`; or differentiate the quadrature itself.
- Verified: `p7.py fdps`, 5 layers of 190 hPa, 6200 cm^-1, `Nsub` 10: `CO2 AD/FD-1 [-0.041 -0.046 -0.021 0.003
  -0.002]` (the finite difference is stable to 5e-3 between steps 1e-3 and 1e-5); `Nsub` 40: `[-0.007 -0.013 0.010
  -0.004 -0.001]`. `p7.py fd`: VMR and temperature columns agree to 3e-11.

### A23 State vector names follow the program's locale

- Where: `lib/Implementation/absorber_vmr_level.cc:142-143` (stream with `std::fixed`),
  `ground_lambertian_piecewise.cc:34`, `ground_emissivity_piecewise.cc:34` (`boost::lexical_cast` of a double); the
  integer casts in `temperature_level.cc:80` and `aerosol_property_imp_base.h:35` group digits from 1000 on.
- Severity: low
- Kind: robustness
- What: names are built with the global C++ locale.
- Why it matters: a program that sets the global locale gets other names; anything that matches names (output fields,
  retrieval component names) then fails to match.
- Suggested fix (small): imbue the classic locale (or one helper for numbers in names).
- Verified: `pb.cc` with `LC_ALL=de_DE.UTF-8` and `std::locale::global(std::locale(""))`: `[CO2 linear VMR at
  1.013,250 hPa]`, `[Ground Lambertian Piecewise at 13000,5 cm^-1]`; without: `1013.250`, `13000.5`.

### A24 SWIG declarations that drifted from their headers

- Where and what:
  - `lib/Implementation/absco_coeff.i:17,21` say `Cache_nline = 5000`; `absco_coeff.h:26,28` say 50000 (and the
    header's own `load_file` overloads say 5000).
  - `lib/Implementation/aerosol_optical.i:27` has no default for `Reference_wn` (the header has `1e4 / 0.755`);
    `:30` declares `pf_mom(wn, pindex)` without `nummom`, `numscat`.
  - `lib/Implementation/altitude_hydrostatic.i:14-17` has no `Num_sublayer`.
  - `lib/Implementation/planck.i:12` (A20).
  - `lib/Implementation/ground_brdf.i:33,59` declares a constructor and `desc()` for the abstract `GroundBrdf`.
- Severity: low
- Kind: api
- Why it matters: Python and C++ build the same class with different defaults, and some arguments can't be given from
  Python.
- Suggested fix (medium): a check that compares the `.i` signatures and defaults with the headers (the repository has
  such scripts for other things).
- Verified: `p5.py` first run: "TypeError: AerosolOptical.__init__() missing 1 required positional argument:
  'Reference_wn'"; the others by reading both files.

### A25 Code that nothing uses, or that can't run

- Where and what (each searched in `lib` C++ and `.i`, `python/`, the Lua registrations and refractor-muses'
  `python/`):
  - `AerosolPropertyRhHdf::*_not_used` (three public functions, `aerosol_property_rh_hdf.h:31-42`) with `rh_val` and
    the "Temporary" `rh_val_d`: only `aerosol_property_rh_hdf_test.cc:50-55` calls them.
  - `AbscoCoeff::read_float` (`absco_coeff.cc:314-319`): `throw Exception("Not implemented yet")` followed by
    unreachable code; a float-typed coefficient file fails at its first read.
  - The defaulted copy constructors `GroundImpBase(const GroundImpBase&) = default` (`ground_imp_base.h:22`),
    `GroundPiecewise(...)` (`ground_piecewise.h:38`), `GroundBrdf(...)` (`ground_brdf.h:92`): deleted by the compiler
    because the observer bases can't be copied.
  - `OpticalPropertiesWrtInput` (A12) and `AtmosphereStandard::set_aerosol` / `AtmosphereLegacy::set_aerosol` (A17):
    tests only. `AtmosphereLegacy`: tests, its `.i` and `lib/Lua/register_lua.cc:256`.
  - `if(!have_serialize_supported()) return;` 41 times in 16 test files of this area (87 in all): the macro is always
    defined (`lib/Support/refractor_config.h:17`), so the guard is dead; if it ever were false, all six
    `AbsorberXSec` tests would pass without running.
- Severity: low
- Kind: dead code
- Suggested fix: per item, for the maintainer; the copy constructors and the guards are safe to delete, the rest is a
  keep-or-drop decision.
- Verified: `pa.cc copy`: `is_copy_constructible GroundLambertian 0 GroundBrdfVeg 0 GroundLambertianPiecewise 0
  PressureSigma 0`; the rest by the searches named.

### A26 Comments that contradict the code

- Where and what:
  - `lib/Interface/pressure.h:105-108`: number of levels "same as pressure_grid.rows() - 1" (it is `rows()`).
  - `lib/Interface/pressure.h:69`: surface pressure "in Pascals"; it is returned in the grid's units.
  - `lib/Interface/optical_properties.h:112-131`: the comments of `rayleigh_phase_function_moments_portion` and
    `aerosol_phase_function_moments_portion` are swapped.
  - `lib/Implementation/scale_cloud_direct.h:9`: "direct representation of the surface temperature".
  - `lib/Interface/pcloud.h:9,26`: cloud "center" in the class comment, "top of the cloud" on the function.
  - `lib/Implementation/aerosol_property_rh_hdf.cc:74-80`: the Jacobian with respect to relative humidity is left out
    on purpose; the class comment in the header doesn't say so.
  - `lib/Implementation/relative_humidity.h`: the result is in percent, not said.
  - `lib/Implementation/absco_coeff.cc:170`: the leftover comment "This may have a "\0" in it".
  - `lib/Interface/rayleigh_imp_base.cc:80-84`: "I'm not actually sure what this number is" for `a0 = 6.02297e26`, an
    old Avogadro number per kmol (1.4e-4 from the current value).
- Severity: low
- Kind: docs
- Verified: by reading.

### A27 ForwardModelWithCloudHandling leaves the objects cloudy after an exception, and recomputes per sensor

- Where: `lib/Implementation/forward_model_with_cloud_handling.cc:56-88`, `forward_model_with_cloud_handling.h:75-82`.
- Severity: low
- Kind: robustness
- What: if the cloudy `radiance` throws, `set_do_cloud(false)` is not reached. Each sensor toggles clear, cloudy,
  clear, and every toggle invalidates everything that depends on pressure, so each band rebuilds the absorber's
  wavenumber-independent tables twice. With `skip_jacobian` the result still gets the cloud fraction's Jacobian.
  `CloudFractionFromState::cloud_fraction(Cf)` writes `coeff(0)` without notifying observers or the state vector.
- Suggested fix (small): a scope guard for the toggle; a `radiance_all` that does all clear, then all cloudy.
- Verified: suspected (by reading; not timed).

## Themes

- Serialization is tested in one configuration only. Two of the classes I probed were wrong after loading (A1, A2), in
  both cases a member or a registration that only the constructor sets. Of the four classes in the area that register
  observers in their constructor, `AbsorberXSec` loses the registration; `AtmosphereStandard`, `AerosolOptical` and
  `AltitudeHydrostatic` keep it. A generic test would catch this kind: build, serialize, load, update the state, and
  compare with the original that got the same update.
- Four ways to keep a cache valid, no rule which to use. Stale or mismatched results in A3, A4 (four classes), A14,
  A21, and by reading `AerosolShapeGaussian` and `AerosolOptical` against relative humidity. The classes that use
  `CacheInvalidatedObserver` for everything they read (`AltitudeHydrostatic`, `AbsorberXSec` before serialization) are
  the ones that were right.
- Arguments are trusted. Fourteen probes ended in a Blitz assertion, a libstdc++ or boost assertion, a segfault or a
  SIGFPE (A8, A11, A12, A13, A14, A16 twice, A17 six times, and the zero-band case below). A release build has no such
  checks. `range_check` exists and is used in about half of the accessors.
- Tables are extrapolated by default: cross sections (A10), aerosol properties in wavenumber and in relative humidity,
  the ABSCO interpolation in pressure, temperature and broadener, `GasVmrApriori::apriori_vmr(pressure)`,
  `Meteorology` (A11). Six places; only the ABSCO wavenumber axis refuses.
- Units dropped at `.value`: `TemperatureLevel::calc_temperature_grid`, `TemperatureLevel(Offset)::pressure_profile`,
  `AbsorberVmrLevel::calc_vmr` / `pressure_profile` / `state_vector_name_i`, `AbsorberAbsco::specific_humidity_layer`
  and `AerosolExtinctionImpBase::total_aod` take the pressure grid's numbers as Pascals, while `AbsorberVmr::vmr_grid`,
  `AltitudeHydrostatic` and `AerosolOptical` convert. Five classes; harmless while every pressure is in Pa.
- Near-duplicates: `GroundLambertian` and `GroundEmissivityPolynomial`; `GroundLambertianPiecewise` and
  `GroundEmissivityPiecewise`; the four `read_*` functions of `AbscoAer` (160 lines, one template would do); `AbscoHdf`,
  `AbscoCoeff` and `AbscoAer` share the loading, extent and cache code by copy (A6 and A18 are differences between the
  copies); `AtmosphereStandard`'s six constructors.
- "Number of moments" means rows minus one in `ScatteringMomentInterpolate2Point` and the aerosol properties, and rows
  in `AerosolPhaseFunctionPassThruHelper` and the Rayleigh portion.

## Not findings

- Jacobians against central differences, relative to the largest element: `AbsorberAbsco` VMR 3e-11, temperature
  1e-11 (`p7.py fd`); `AbsorberXSec` VMR 2e-10, surface pressure 1e-9, temperature 1e-10; the atmosphere's total
  optical depth and single scattering albedo with respect to the state vector 4e-10; aerosol extinction 3e-10; Rayleigh
  3e-10, 8e-8 for temperature (`p8.py fd_xsec`). The surface pressure derivative of altitude and of the single
  scattering albedo looked wrong at first (relative error 1) and is not: both are zero on a sigma grid and the
  differences were rounding (`p8.py fd_ps`).
- `Pressure::pressure_grid()` results held by a caller don't change when the pressure does (`pa.cc pgrid`), and an
  `OpticalProperties` object taken from the atmosphere keeps its values while fifty other wavenumbers are computed
  (`p5.py opt_alias`), although `OpticalPropertiesWrtRt` references its inputs.
- `RayleighBodhaine` and `RayleighYoung` match Bodhaine et al. 1999 and the constants.
- `Meteorology`'s water VMR and `RelativeHumidity::specific_humidity_grid` convert consistently both ways.
- `AltitudeHydrostatic`'s units (Rd in J/g/K giving km) are right.
- `cache_valid` is not serialized, so the `ImpBase` caches refill after loading.
- `AbscoInterpolator`'s search in a reversed pressure grid and its jagged temperature offsets are right; `tau_gas_der`
  assembles its sparse Jacobian in the right order.
- `AbscoCoeff::read_double` reading column `wi + 1`: the cache is `cache_nline + 1` wide, so it is in range.
- `AbscoHdf::load_file` with another table of the same grid gives the same numbers as a fresh object (`p3.py reload2`).
- `ScatteringMomentInterpolate2Point` holding a view of the caller's array: the block is reference counted.
- Suspected and left unverified: `GroundLambertian` / `GroundEmissivityPolynomial::number_params()` divide by
  `number_spectrometer()`, which the constructors let be zero (the probe died earlier, in the SWIG conversion of an
  empty array); `AltitudeHydrostatic` clamps a negative surface height to 0 without saying so and doesn't check
  `Num_sublayer`; `ztrop / (1 - ztrop / radius)` in `ReferenceVmrApriori` converts a height that
  `AltitudeHydrostatic` already gives as geometric (23 m at 12 km).

Worth keeping as they are: the constructor checks with full messages in `AerosolOptical`, `AbsorberXSec` and
`XSecTableImpBase`; the `isfinite(wn)` guards; `AbscoAer`'s `valid_range` handling and its comment; the "set last, so a
computation that throws isn't taken as done" pattern in the phase function caches; the thread-safety notes on the
static timers; comments that name an accepted approximation where it is made; the intermediate-variable design of
`OpticalPropertiesWrtRt`, which is easy to follow from the code.

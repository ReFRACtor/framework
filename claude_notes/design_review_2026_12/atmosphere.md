<!-- Reviewer report, 2026-12-07, for the plan review of that day. Design review: the atmosphere family of interfaces.
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# Atmosphere family design review (develop_2_0, read-only)

Nothing was built or run; all evidence is from reading code and `grep`. Paths are relative to `/data2/smythdata/refractor-framework` unless they start with `muses:` (= `/data2/smythdata/refractor-muses/python/refractor`). OCO's Lua configurations and instrument repositories are not on this machine, so "no caller" means none in framework or refractor-muses.

## 1. Verdict

The bottom layer is sound and should be left alone: `Pressure`, `Temperature`, `AbsorberVmr`, `Altitude`, `Rayleigh`, `Ground`, `XSecTable`, each a small interface plus an `ImpBase` that adds state-vector plumbing and a cache. refractor-muses leans on exactly these. The problems are in the top layer. `RtAtmosphere` and `Aerosol` each have one production implementer, and their clients cast through them to the concrete class. `OpticalProperties` is a per-wavenumber value type dressed as a 19-method abstract interface. `clone()` is a pure virtual on about 15 interfaces with no production caller and inconsistent semantics. `Absorber` carries two density methods that serve one caller. The repairs are mostly deletions.

## 2. Table

Virtual counts exclude the destructor, `add_observer`/`remove_observer` and `print`. Implementers are C++ / Python in framework / Python in muses.

| Interface | Pure/default | Implementers | Verdict | Evidence |
|---|---|---|---|---|
| `RtAtmosphere` | 11/7 | 1 (+`AtmosphereLegacy`, tests only) / 0 / 0; no director | fat, leaky | Three routes to the same numbers; four clients require `AtmosphereStandard` |
| `Absorber` | 6/3 | 2 / 0 / 2 (via `AbsorberXSec`) | slightly fat, no ImpBase | Density methods have one C++ caller; muses builds a dummy table to subclass |
| `AbsorberVmr` (+ImpBase, `AbsorberVmrScaled`) | 4/1 | 3 / 0 / 0 | sound | `state_used` has no caller; argument is bare Pa |
| `GasAbsorption` | 4/1 | 3 (all via `Absco`) / 0 / 0 | leaky | Its only consumer throws unless given an `Absco` |
| `XSecTable` (+ImpBase) | 2/0 | 2 / 0 / 0 | sound | |
| `Aerosol` | 6/1 | 1 / 0 / 0; muses never uses aerosol | leaky | Four downcasts to `AerosolOptical`; one overload used only by `AtmosphereLegacy` |
| `AerosolExtinction` (+ImpBase) | 3/0 | 4 / 0 / 0 | sound | |
| `AerosolProperty` (+ImpBase) | 4/0 | 2 / 0 / 0 | sound | State plumbing is speculative (`aerosol_property.h:12-15` says so) |
| `Pressure` (+ImpBase) | 3/1, 4 non-virtual | 2 / 1 (test) / 0 | sound | muses depends on the grid-order enum |
| `Temperature` (+ImpBase, `TemperatureOffset`) | 2/2 | 3 / 0 / 0 | sound | `important_pressure_level` has one caller (`absorber_absco.cc:134,213`) |
| `Altitude` | 3/1 | 1 / 0 / 2 | sound | |
| `Ground` (+ImpBase, `GroundPiecewise`) | 2/1 | 10 / 0 / 0 | sound | LIDORT-shaped tagged parameter vector, by design (`ground.h:17-21`) |
| `SurfaceTemperature` | 2/0 | 1 | sound | |
| `Pcloud`, `ScaleCloud` | 2/0 each | 1 each | dead in C++ | No C++ consumer |
| `Rayleigh` (+ImpBase) | 2/0 | 2 | sound | |
| `Meteorology` | 6/6 | 1 in tree (example) | sound | Real implementers are out of tree |
| `OpticalProperties` (+ImpBase, InitBase) | 19/1 | 4 leaves, 1 tests only | fat, wrong shape | 17 of 19 have one implementation; callers split into disjoint groups; 7 have no outside caller |
| `GenericObjectWithCloudHandling` | 0/1 | 2 | sound enough | Mode flag flipped inside a `const` method |
| `CalculationCache<T>` | 1/0 | 4 (+1 indexed) | sound | |

The family has 14 director classes. Only three have a Python subclass anywhere: `Altitude` (muses, 2), `AbsorberXSec` (muses, 2) and `PressureImpBase` (one framework test).

## 3. Ranked proposals

### P1. Slim `RtAtmosphere` to one route — do in 2.0, before the conversion

- **Before:** `optical_depth_wrt_rt`, `single_scattering_albedo_wrt_rt`, `phase_function_moments_wrt_rt` (pure, `rt_atmosphere.h:103-147`); three `*_wrt_state_vector` defaults (`:160-202`); `intermediate_jacobian` (`:232`); `optical_properties` (`:223`); `column_optical_depth`; static timer with `timer_info` and `reset_timer`.
- **After:** `number_layer`, `number_spectrometer`, `altitude(i)`, `optical_properties(wn, i)`, `atmosphere_blackbody`, `surface_blackbody`, `ground()`. `column_optical_depth` moves to `AtmosphereStandard`. Clients that need components take `AtmosphereStandard` by type.
- **Evidence, duplicate routes:**
  - In `AtmosphereStandard` the `_wrt_rt` methods forward to `opt_prop` (`atmosphere_standard.h:131-142`).
  - Every RT solver has `if(Opt_prop) … else atm->*_wrt_rt(…)` twice over: `spurr_rt.cc:139-150, 203-214, 395-398, 441-445`; also `l_rad_rt.cc:413-421`, `radiant_driver.cc:124-131`.
  - `single_scattering_albedo_wrt_state_vector` and `phase_function_moments_wrt_state_vector` have no non-test caller. `optical_depth_wrt_state_vector` has one (`chapman_boa_rt.cc:166,185`) plus one in muses' old wrapper. `reset_timer` has none.
- **Evidence, leak:**
  - `PCARt` (`pca_rt.h:47`), `ChapmanBoaRT` (`chapman_boa_rt.h:30`) and `RamanSiorisEffect` (`raman_sioris.h:70`) already take `AtmosphereStandard`.
  - `LsiRt` casts to it (`lsi_rt.cc:295`).
  - `FluorescenceEffect` casts only to call `column_optical_depth`, which is on the interface (`fluorescence_effect.cc:50,82`).
  - `ErrorAnalysis` casts and never uses the member (`error_analysis.h:81`, `.cc:32,49`).
- **Blast radius:** 2 implementers; about 6 caller files; 2 `.i` files; no director. Tests: `atmosphere_standard_test.cc` (about 50 references), `optical_properties_test.cc` (6). muses: one line (`muses:old_py_retrieve_wrapper/muses_py_forward_model.py:1026`).
- **Benefit:** one cache instead of three; removes the cross-sensor cache hazard in section 5; `RtAtmosphere` becomes small enough to give a trampoline later.
- **Risk:** `optical_depth_wrt_rt` has its own `total_od_cache`. The `opt_prop_cache` map and the lazy members should cover it, but time one retrieval.

### P2. Delete `clone()` across the family — do in 2.0, before the conversion

- **Evidence, no production caller:** the only callers are other `clone()` bodies, `atmosphere_fixture.cc:7` and six test files. muses calls none.
- **Evidence, inconsistent semantics** (the documented purpose is a "frozen" copy, `pressure.h:112-118`):
  - Deep: `AbsorberAbsco` (`absorber_absco.cc:696-708`), `TemperatureLevel`, `AltitudeHydrostatic`. Each clones its own `Pressure`, so sharing is lost.
  - Shallow: `AbsorberXSec` (`absorber_xsec.cc:222-225`), `RayleighBodhaine` (`rayleigh_bodhaine.cc:98-101`), `RelativeHumidity` (`relative_humidity.cc:42-45`). These still track the live originals.
  - `AtmosphereStandard::clone` drops `surface_temp` (`atmosphere_standard.cc:544-546`) and mixes frozen gas with live Rayleigh.
- **After:** one deep-copy helper built on the serialization round trip, which keeps shared structure. The fixture uses it.
- **Blast radius:** 62 headers and 59 `.i` files in the family; 6 test files. muses: three `def clone` overrides become unnecessary and are harmless if left.
- **Benefit:** about 15 pure virtuals fewer to write trampolines and director tests for; Python subclasses stop writing a method nobody calls.
- **Risk:** OCO configurations may clone the atmosphere (the comment at `atmosphere_standard.cc:500-515` describes such a use). `StateMapping`, `Ils` and `Level1b` clones have real callers and are out of scope.

### P3. Make `OpticalProperties` a concrete value class — consider; do it if P1 is taken, before the conversion

- **Evidence:**
  - `OpticalPropertiesImpBase` implements all 19 pure virtuals. Leaves override only `gas_optical_depth_per_layer`, `aerosol_phase_function_moments_per_particle`, and `gas_optical_depth_per_particle`, which `Lsi` and `Pca` stub with a throw (`optical_properties_lsi.cc:155-158`, `optical_properties_pca.cc:174-177`).
  - Callers are disjoint. RT solvers use four methods (`total_optical_depth`, `total_single_scattering_albedo`, `total_phase_function_moments`, `intermediate_jacobian`). The packers and `PCABinning` use the component arrays. Seven accessors have no outside caller.
  - `OpticalPropertiesWrtInput` is used only in tests.
  - `lsi_rt.cc:355,411` cast to `OpticalPropertiesWrtRt`.
  - The `Lsi` and `Pca` `.cc` files differ in 88 diff lines of 335.
  - Three members are never touched (`optical_properties_imp_base.h:253-257`).
- **After:** one class with factories (`from_atmosphere`, `from_components`, `from_packed`) and a Jacobian-basis enum. Add a helper for the intermediate-to-state-vector chain rule, now hand-written in `spurr_rt.cc:290-312`, `l_rad_rt.cc:425-435`, `radiant_driver.cc:220-223` and `rt_atmosphere.cc:41-99`.
- **Blast radius:** 7 classes become 1 or 2; 7 `.i` files; 3 C++ test files and `python/test/serialization_test.py:541-601`. muses: none.
- **Benefit:** removes a three-level virtual-inheritance chain from the hottest object and puts the index-order-sensitive chain rule in one place.
- **Risk:** serialization class versions; lazy-cache behaviour must be kept.

### P4. `Absorber`: move densities out, add `AbsorberImpBase`, fix the `Absco` type

- **Evidence:**
  - `total_air_number_density_layer` has one C++ caller through the interface (`raman_sioris.cc:266`, which stores it as `dry_air_density`). `gas_number_density_layer` has none; Python output and muses use it.
  - The two implementations compute it differently: hydrostatic Δp/(M_dry·g) with gas = dry column × vmr (`absorber_absco.cc:744-759, 843-859`), against ideal-gas n·Δz with vmr × total air (`absorber_xsec.cc:85-103, 160-185`).
  - muses subclasses `AbsorberXSec`, not `Absorber`, and passes a dummy `XSecTableSimple` (`muses:muses/muses_optical_depth.py:43-53`). The file variant stubs the level methods with `NotImplementedError` and overrides total air "for RamanSioris" (`muses:old_py_retrieve_wrapper/muses_optical_depth_file.py:163-211`).
  - `number_species`, `gas_name`, `number_layer`, `number_spectrometer` and `absorber_vmr` are duplicated (`absorber_absco.h:43-49` and `absorber_xsec.h:62-78`; `.cc:975-984` and `227-236`).
  - `AbsorberAbsco` takes `GasAbsorption` but throws "requires Absco" (`absorber_absco.cc:441-444`).
- **After:** `Absorber` keeps `number_species`, `gas_name`, `gas_index`, `optical_depth_each_layer`, `absorber_vmr`. A new `AbsorberImpBase` holds the vmr list and grids. Densities become concrete methods or a small helper that `RamanSiorisEffect` and output take explicitly. `AbsorberAbsco` takes `vector<shared_ptr<Absco>>`.
- **Blast radius:** 2 C++ implementers; `raman_sioris.cc`; `python/refractor/framework/output/atmosphere.py:58-71`; 3 `.i` files. muses: rebase 2 subclasses and drop the dummy tables.
- **Benefit:** a Python absorber implements one method.
- **Risk:** muses injects its dry-air density into Raman through this hook, so an explicit replacement is needed.
- **Recommendation:** the `Absco` type fix is trivial, do it in 2.0. The rest: consider, during the nanobind conversion, since the `Absorber` trampoline and the muses subclasses are touched then anyway.

### P5. `AtmosphereStandard` constructor and passengers — do in 2.0, during the conversion

- **Evidence:** six constructors for optional combinations (`atmosphere_standard.h:48-108`), mirrored by six branches in `python/refractor/framework/factory/creator/atmosphere.py:46-56`. `rh` and `constant` are stored, serialized, cloned and printed but never used in a calculation (`atmosphere_standard.cc:536` is the only use of `rh`). muses builds a `RelativeHumidity` only to satisfy the constructor (`muses:muses/refractor_fm_object_creator.py:808-810, 851`).
- **After:** one constructor with nullable aerosol, ground and surface temperature; drop `rh` and `constant`. Also delete the test-only `set_aerosol`, `attach_children_to_sv` (move to the fixture) and `rayleigh_only_atmosphere`.
- **Blast radius:** 1 `.i` file, the Python creator, the tests that build an atmosphere, one muses call.
- **Risk:** low. Old archives need a class-version bump.

### P6. `Aerosol`: stop the downcasts — consider, low priority

- **Evidence:** casts at `lsi_rt.cc:301`, `pca_rt.cc:47`, `atmosphere_standard.cc:620`, `atmosphere_legacy.cc:705`. `pf_mom(wn, frac_aer, …)` (`aerosol.h:60`) is called only by `AtmosphereLegacy`. The header itself doubts the interface (`aerosol.h:17-21`).
- **After:** drop that overload. Add one method giving per-particle single-scattering albedo per layer, which is all LSI and PCA need (`optical_properties_lsi.cc:121-135`), so they take `Aerosol`.
- **Blast radius:** 1 implementer, 4 caller files. muses: none.

### P7. Small consistency fixes — do alongside the conversion

- `Absorber::number_species` and `GasAbsorption::number_broadener` return 0 only because of a SWIG limitation (`absorber.h:44`, `gas_absorption.h:35`); make them pure.
- `Ground::spurr_brdf_type` defaults to `UNKNOWN` but all 10 implementers override it; make it pure.
- `AbsorberVmr::volume_mixing_ratio` takes a bare `AutoDerivative<double>` in Pa, while `Temperature::temperature` and `Altitude::altitude` take `AutoDerivativeWithUnit` (`absorber_absco.h:248`).
- Naming: `spec_index`/`Spec_index` appears 1,056 times in `lib`, `sensor_index` 167; muses uses `sensor_index` 369 times against 21. The hand-written nanobind argument names are the moment to pick one.

## 4. Dead or near-dead (2.0 could delete)

- **`AtmosphereLegacy`** (718 + 314 lines): used only as a test oracle in 4 test files and in the Lua registration.
- **`Pcloud`, `ScaleCloud`, `PcloudDirect`, `ScaleCloudDirect`:** no C++ consumer. Added 2026-02-28 for muses' OSS RT; `GenericStateImpBase` arrived 2026-03-02 for exactly this case. muses would change `muses:muses/muses_oss_fm_object_creator.py:123-146` and `muses_radiative_transfer_oss.py:32-33,127-128`.
- **`OpticalPropertiesWrtInput`:** tests only.
- **`state_used()`** on `AbsorberVmr` (pure, `absorber_vmr.h:62`) and `GroundImpBase` (`ground_imp_base.h:24`): no caller.
- **`RtAtmosphere::reset_timer`**, the two unused `*_wrt_state_vector` methods, `Pressure::surface_pressure_value` (tests only), and the dead `ErrorAnalysis::atm` member.
- **`AbsorberAbsco` reporting methods** (`xgas`, `average_vmr`, `pressure_weighting_function_*`, `wet_/dry_air_number_density_layer`, `gas_total_column_thickness`, the `*_sublayer` accessors, `optical_depth_each_layer_direct_integrate`): tests only here. Likewise `aerosol_parameter_uncertainty`, `scale_uncertainty`, `temperature_offset_uncertainty`, `model_short_name`. These look like OCO output hooks, so ask before deleting.
- **Unused directors:** 11 of the family's 14 have no Python subclass.

## 5. Found sound, and unverified suspicions

**Sound, leave:**
- `Pressure`, `Temperature`, `AbsorberVmr`, `Altitude` as functions of pressure with a default `*_grid`. `AbsorberAbsco` samples them at sublayers and muses uses the grid calls with `DECREASING_PRESSURE` throughout.
- The `ImpBase` pattern: state plumbing, cache, one protected `calc_*`.
- `Ground`: narrow and honest about its LIDORT shape.
- `Rayleigh`, `XSecTable`, `SurfaceTemperature`, `Meteorology`, `CalculationCache`.
- Bare `double wn` in the per-wavenumber hot path.
- Per-sensor `Altitude`: footprints differ, and this is why `spec_index` reaches `Absorber` and `Rayleigh`.
- Separate definition and RT pressure grids: muses uses this deliberately (`pressure_fm` against the cloud-truncated `pressure`).

**Looked at, not clean, but would not change now:**
- Two invalidation schemes coexist: typed `Observer<T>` with hand-rolled stale flags, and `CacheInvalidatedObserver`. `AtmosphereStandard` registers with both (`atmosphere_standard.cc:239-256`). This belongs to a Support-level review.
- Cloud handling flips `do_cloud` on shared objects inside a `const` `radiance()` (`forward_model_with_cloud_handling.cc:61-71`). If the cloudy run throws, the flag stays true; a scope guard would fix that.

**Suspicions, not reproduced:**
1. **Cross-sensor stale optical depth.** `optical_depth_wrt_rt` returns from `total_od_cache`, keyed on `wn` only, without calling `fill_cache`; that call is what clears caches on a sensor change (`atmosphere_standard.cc:428-435` against `352-358`). The first request for a new sensor at a wavenumber already cached for the previous sensor would get the old sensor's value. `column_optical_depth` (`:439-442`) has the same shape. It needs identical grid points in two sensors.
2. **LSI without aerosol.** `lsi_rt.cc:301-305` throws when the aerosol is null; `pca_rt.cc:47-51` allows it.
3. **Density definitions.** Whether the Absco/XSec difference in P4 is deliberate (matching muses-py) I could not tell.
4. **GroundWithCloudHandling.** RT drivers read `spurr_brdf_type()` at construction (`first_order_driver.cc:46`, `twostream_driver.cc:679`, `multiscatt_rt_driver.cc:101`), while `GroundWithCloudHandling` can change type when `do_cloud` flips. Nothing checks that the clear and cloud grounds have the same type.

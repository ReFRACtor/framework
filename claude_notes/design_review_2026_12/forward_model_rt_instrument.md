<!-- Reviewer report, 2026-12-07, for the plan review of that day. Design review: forward model, radiative transfer, instrument, spectrum pipeline.
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# Design review: forward-model / RT / instrument / spectrum pipeline

Paths: `FW/` = `/data2/smythdata/refractor-framework/`, `MU/` = `/data2/smythdata/refractor-muses/python/refractor/`. Everything below was read or grepped in `FW/lib`, `FW/python` and `MU`; nothing was built or run. Not checked: other instrument repos, and Lua configs beyond a `.lua` name count.

## 1. Verdict

The pipeline is sound and most interfaces are already thin. `StandardForwardModel::radiance` is a 20-line composition of RT, spectrum effects and instrument (`FW/lib/Implementation/standard_forward_model.cc:66-112`), and most interfaces have 1-3 pure virtuals. There is one fat interface with hard evidence: `RadiativeTransfer` carries a Stokes API that no caller uses through the base and that both muses implementers stub. The rest is heritage residue, not wrong abstractions: two `ForwardModel` pure virtuals that are stubbed or never called, a half-finished Dispersion→SampleGrid rename, observer plumbing that ends in no observer, a director on a class with no virtual methods, and about ten dead classes. `Level1b` is wide, but its callers are few and run at configuration time, so I would leave it. Multi-view is bolted on as parallel methods and has no pipeline consumer yet.

## 2. Interface table

Counts are pure/default, excluding `print`, `subobject_list` and destructors.

| Interface | Virtuals | Implementers (C++ / Py-framework / Py-muses) | Verdict | Evidence |
|---|---|---|---|---|
| `StackedRadianceMixin` | 3/3 | via ForwardModel, Observation / – / `ObservationCombine` | sound, misnamed | It is the interface the solvers actually use: `radiance_all` at `model_measure_standard.cc:75-155`, `stacked_pixel_range` at `error_analysis.cc:221-291`. |
| `ForwardModel` | 5/0 (3 redeclared) | 4 / `OSSForwardModel` / 5 | slightly fat | `spectral_domain_type_preference()` has zero callers; `setup_grid()` is called only by creators. |
| `Observation`, `ObservationSv`, `ObservationSvImpBase` | 3 / +1 / +0 | `ObservationLevel1b` / test only / `MusesObservation` | sound | `Observable<Observation>` has no observer. |
| `RadiativeTransfer` | 5/0 | 12 / 0 / 2 via ImpBase | **fat** | The only non-test caller uses `reflectance` (`standard_forward_model.cc:75`); muses stubs `stokes` and `stokes_and_jacobian`. |
| `RadiativeTransferRetrievable` + `RadiativeTransferImpBase` | +2 | 0 / 0 / 2 | wrong split | No C++ implementer and no framework test; the muses classes use none of the state-vector part. |
| `RadiativeTransferFixedStokesCoefficient` | implements 2, leaves 3 | LsiRt, PCARt, LRadRtFixedStokesCoefficient, SingleWn | sound | The `Observable<vector<NamedSpectrum>>` it carries has no observer anywhere. |
| `RadiativeTransferSingleWn` | +3/0 | SpurrRt, LRadRt, HresWrapper, RadiantDriver | sound | The real composition seam: `pca_rt.cc:217-430`, `l_rad_rt.cc:598,618`. |
| `SpurrRt` → Lidort/Vlidort/Twostream/FirstOrder | +1/3 | 4 | sound, internal duplication | Four near-identical input-gathering bodies at `spurr_rt.cc:132, 193, 377, 421`. |
| `SpurrRtDriver` | 9/10 | 4 concrete | sound, multi-view bolted on | 6 of the 10 defaults are multi-view parallels (`spurr_rt_driver.h:72-169`). |
| `Instrument` | 6/2 | `IlsInstrument` only | sound | Setter `high_res_extension(int, DoubleWithUnit&)` (`instrument.h:71`) has zero callers; no observer. |
| `Ils` / `IlsImpBase` | 6/2 | IlsGrating, IdentityIls, IlsFastApply / test only / – | sound, residue | Setter (`ils.h:93`) has no callers; `IlsImpBase::band_name()` returns a member that is never set (`ils_imp_base.h:49-56,82`). |
| `IlsFunction` | 2/1 | IlsTable, IlsGaussian | sound | `band_name()` is called only by the implementers' own `print`. |
| `SampleGrid` (`Dispersion`) | 2/1 | DispersionPolynomial, SampleGridSpectralDomain / `SpectralFitSampleGrid` / – | leaky naming | The pure `sample_grid()` has no callers; all 9 call `pixel_grid()`. The `Dispersion` alias is unused. |
| `InstrumentCorrection` | 2/2 | 6 | sound | – |
| `SpectrumEffect` (+ImpBase, `SolarModel`) | 3/2 | 6 / `SpectrumEffectNone` / `MusesRaman` | sound | 3 of 4 C++ implementers ignore the grid argument; only `fluorescence_effect.cc:77,92` uses it. |
| `SpectrumSampling` | 1/2 | 5 / – / `MusesSpectrumSampling` | sound | – |
| `SpectralWindow` | 3/0 | SpectralWindowRange / – / 2 | sound | – |
| `ForwardModelSpectralGrid` | concrete, 0 virtual | – / `OSSForwardModelSpectralGrid` | **leaky** | Has a director (`forward_model_spectral_grid.i:21`) but no grid method is virtual (`.h:45-70`). |
| `Level1b` (+`SampleCoefficient`) | 13/2 (+3) | 5 / – / `OmiLevel1RadianceFile` | wide, leave | See proposal 8. |
| `Level1bInfo` | 1/6 | Example only | dead | – |
| `NoiseModel` | 1/0 | 2 | dead | No caller outside its own files, tests and `register_lua.cc`. |
| `Perturbation` | 1/0 | CompositePerturbation | dead | Used only by `FdForwardModel`, which has no test and no user. |
| `StokesCoefficient`, `Solar*` | 1-2 | 2-3 each | sound | – |

## 3. Ranked proposals

**P1. Slim `RadiativeTransfer` to what the forward model uses — do in 2.0.**
- **Before:** five pure virtuals, `number_stokes`, `number_spectrometer`, `reflectance`, `stokes`, `stokes_and_jacobian` (`FW/lib/RadiativeTransfer/radiative_transfer.h:37-84`).
- **After:** `RadiativeTransfer { reflectance(SpectralDomain, int, bool skip_jacobian) }`. The other four move down to `RadiativeTransferFixedStokesCoefficient`, which every C++ class with a real Stokes vector already derives from, except the Lua-only `ChapmanBoaRT`. Collapse `RadiativeTransferRetrievable` and `RadiativeTransferImpBase` into one Python-subclassable RT base.
- **Evidence, callers:** they split into disjoint groups. The forward model calls only `reflectance` (`standard_forward_model.cc:75`, `FW/python/refractor/framework/director/oss_forward_model.py:59`, `MU/muses/irk_forward_model.py:341`). The composing RTs call `stokes_single_wn` and `number_stokes` on `RadiativeTransferSingleWn`, or `stokes` on a FixedStokes pointer (`l_rad_rt.cc:630,644`). No test calls `stokes` through the base (`config_rt->stokes`: 0 hits).
- **Evidence, implementers:** `MU/muses/muses_radiative_transfer_vlidort.py:246-260` and `MU/muses/muses_radiative_transfer_oss.py:233-245` raise `NotImplementedError` for both. Neither defines `number_stokes` or `number_spectrometer`, although both are declared abstract at `radiative_transfer_imp_base.i:26-27`. Neither touches coefficients or the state vector.
- **SWIG residue:** `reflectance_ptr` with `%rename` (`radiative_transfer_imp_base.h:28-36`, `.i:11`) exists only to get a `Spectrum` back through a director.
- **Blast radius:** 6 framework files plus `radiative_transfer.{h,i}` and `chapman_boa_rt.h`; no framework tests. Muses deletes 4 stub methods and renames one base class.
- **Benefit:** a Python RT is `reflectance` plus `clone`; the base stops promising polarisation that OSS cannot give.
- **Risk:** low. Ask the muses side whether it wants state-vector notification on its RT objects.
- **Timing:** C++ slimming before the conversion; the base-class collapse with nanobind, when the trampoline is written by hand anyway.

**P2. Drop `setup_grid()` and `spectral_domain_type_preference()` from `ForwardModel` — do in 2.0, before.**
- **Before / after:** `forward_model.h:22,42` → `ForwardModel` becomes `num_channels`, `spectral_domain`, `radiance` plus the stacking helpers.
- **Evidence, `spectral_domain_type_preference`:** grep finds only declarations and forwarders. None of the muses Python `ForwardModel` subclasses defines it.
- **Evidence, `setup_grid`:** it only allocates a holder of three pointers (`standard_forward_model.h:36-39`). Only creators call it, straight after construction (`FW/python/refractor/framework/factory/creator/forward_model.py:298,475`, 8 muses creator sites). It is stubbed with `pass` at `MU/muses_py_fm/muses_forward_model.py:167`, forwarded by 5 wrappers, and causes three "setup_grid needs to be called" throws.
- **After detail:** `StandardForwardModel` builds the grid in its constructor and keeps the `spectral_grid` setter (used at `creator/forward_model.py:500`, `creator/cloud.py:92`). `OssForwardModel` keeps a non-virtual `setup_grid` for its `setup_retrieval` ordering (`oss_forward_model.cc:181`).
- **Blast radius:** 4 C++ forward models, 5 `.i` files, 1 Lua def, 4 test/fixture hits, about 16 muses lines (all deletions) and 18 Python test hits.
- **Risk:** low. The Python `OSSForwardModel` loads training data in `setup_grid`; that moves to `__init__`.

**P3. `ForwardModelSpectralGrid`: make the five grid methods virtual, or remove the director — do in 2.0, before.**
- **Evidence:** `OSSForwardModelSpectralGrid.high_resolution_grid` (`FW/python/refractor/framework/director/oss_forward_model_spectral_grid.py`) overrides a non-virtual, so C++ callers never see it. `fluorescence_effect.cc:77` and `ObservationLevel1b` get the base grid. Muses uses this class (`MU/tropomi/tropomi_fm_object_creator.py:410`).
- **Blast radius:** 1 header, 1 `.i`. **Benefit:** fixes a latent wrong-grid bug for OSS combined with any C++ effect that reads the grid. **Risk:** none.

**P4. Finish the SampleGrid rename and remove dead instrument-side members — do in 2.0, before.**
- **Evidence:** `sample_grid()` is pure and `pixel_grid()` defaults to it (`sample_grid.h:42,50`), but `DispersionPolynomial` inverts the pair (`dispersion_polynomial.h:82-83`) and every consumer calls `pixel_grid()` (`ils_grating.cc:47-175`, `spectral_window_range.cc:132`, `empirical_orthogonal_function.cc:146`). `using Dispersion = SampleGrid` (`dispersion.h:12`) has no user.
- **Naming:** the same grid has four names: `Level1b::sample_grid(i)`, `SampleGrid::sample_grid()`/`pixel_grid()`, `Ils::pixel_grid()`, `Instrument::pixel_spectral_domain(i)`.
- **After:** keep one name; delete `dispersion.{h,cc,i}`, both `high_res_extension` setters and `IlsImpBase::band_name`/`hdf_band_name`; derive `IlsFastApply` from `IlsImpBase` (it duplicates the members at `ils_fast_apply.h:102-125`).
- **Blast radius:** about 12 C++ call sites, 2 implementers, 4 `.i` files. Muses: none found.

**P5. Remove observer plumbing with no observer — partly do, partly consider.**
- **Evidence:** the only `add_observer` calls on in-scope types are `ils_imp_base.h:24` (SampleGrid→Ils) and `ils_instrument.cc:46,50` (Ils and InstrumentCorrection→Instrument). Nothing is an `Observer<Instrument>`, so the chain ends nowhere; the grid is recomputed per call, so nothing needs invalidating.
- **Also unobserved:** `Observable<SpectrumEffect>`, `<StokesCoefficient>`, `<Observation>`, `<RadiativeTransferRetrievable>`, `<vector<shared_ptr<NamedSpectrum>>>`, and the non-pointer `Observer<NamedSpectrum>`, in C++, framework Python and muses.
- **Do in 2.0, before:** remove it from `Ils`, `Instrument`, `IlsImpBase`, `IlsInstrument` and the stokes-vector NamedSpectrum notification (`radiative_transfer_fixed_stokes_coefficient.cc:39-50`).
- **Consider:** the others are forced by `SubStateVectorArray<Base>`, which requires `Observable<Base>` (`FW/lib/Support/sub_state_vector_array.h:105,261`). That is outside this scope and needs a C++23 `requires` to make the notify optional.
- **Benefit:** about 18 fewer template classes to bind in nanobind, and 2 fewer virtuals per interface.
- **Risk:** serialization archives change; observers in other instrument repos are unverified.

**P6. Multi-view and geometry — consider, with the colleague, after his work settles.**
- **Evidence:** geometry is constructor state (`spurr_rt.h:23-25`, cached per channel at `:137`). Multi-view passes geometry per call through parallel virtuals: 2 on `SpurrRt` (`:76-93`) and 6 on the driver. It throws for thermal (`spurr_rt.cc:384,428`) and its callers are tests only, so the forward model cannot reach it.
- **A consumer exists:** muses IRK needs other view angles and gets them with a Python-only extra kwarg on `reflectance` (`MU/muses/muses_radiative_transfer_oss.py:86-112`, `MU/muses/irk_forward_model.py:338-345`).
- **After (sketch):** the driver is N-geometry natively, `get_intensity()` returns ngeom × nstokes, and single view is N=1. The six driver parallels and two of the four `SpurrRt` bodies go.
- **Independent of that:** a private input-gathering helper in `SpurrRt` removes the fourfold duplication with no API change.
- **Thermal vs solar as flags:** acceptable, since one LIDORT call can do both. The flags are stored twice, though (`spurr_rt.h:124`, `spurr_rt_driver.h:174`).

**P7. Binding-level cleanups — during nanobind.**
- **Keyword-only flags:** RT constructors take positional bools that differ between siblings. `VlidortRt` inserts `nstokes` before the bools (`vlidort_rt.h:25` vs `lidort_rt.h:23-26`).
- **Typed driver accessors:** keep them. Muses reaches into `rt.lidort.rt_driver.lidort_interface...ts_do_focorr` (`MU/muses/refractor_fm_object_creator.py:946,996`).
- **One channel-count name:** `num_channels` (ForwardModel, Observation) versus `number_spectrometer` (everything else), with `sensor_index` / `Spec_index` / `chan_index` for the argument. Muses has 78 `num_channels` uses, so this is a rename with an alias.
- **`_v_` workarounds disappear:** `_v_num_channels`, `_v_number_spectrometer`, `_v_sample_grid`.
- **Trampolines needed in scope:** `ForwardModel`, `StandardForwardModel`, `StackedRadianceMixin`, the RT base, `ObservationSvImpBase`, `SpectralWindow`, `SpectrumSampling`, `Level1bSampleCoefficient`, `RamanSiorisEffect`, `SampleGridImpBase`, `SpectrumEffectImpBase`, `ForwardModelSpectralGrid` and the NamedSpectrum-pointer observer.
- **Directors with no Python subclass in framework or muses:** `Instrument`, `InstrumentCorrection`, `IlsFunction`, `SampleGrid`, `Level1b`, `StokesCoefficientImpBase`. `Ils`/`IlsImpBase` and `Observation` are subclassed only in tests.

**P8. `Level1b` — leave.**
- It has 13 pure virtuals mixing geometry, time, radiance and grid.
- C++ consumers are four configuration-time classes: `dispersion_fit.cc`, `gas_vmr_apriori.cc`, `solar_doppler_shift_polynomial.cc`, `observation_level_1b.cc`.
- Muses' main path bypasses it: `MusesObservation` defines its own geometry and radiance methods (`MU/muses/muses_observation.py:308-382`). `OmiLevel1RadianceFile` stubs `stokes_coefficient` and `relative_velocity` (`MU/omi/level1.py:258-267`).
- The width cost is in decorators that forward 12 methods to change one (`level_1b_scale_radiance.h:20-56`); deleting the unused decorators removes most of it.
- A split would touch about 40 Python creator call sites for little gain.

## 4. Dead or near-dead (2.0 can delete)

- `ForwardModel::spectral_domain_type_preference`; `Instrument` and `Ils` `high_res_extension` setters; `IlsImpBase::band_name`/`hdf_band_name`; `SampleGrid::pixel_grid`; `Dispersion` alias and `dispersion.{h,cc,i}`.
- `RadiantDriver` (`radiant_driver.{h,cc}`, `radiant2.8_direct.F90`): compiled, but no test, no `.i`, no Lua.
- `rt_driver_compare.*`, `rt_driver_scenario.*`: not built ("unfinished WIP", `FW/lib/RadiativeTransfer/CMakeLists.txt:75`).
- `FdForwardModel`, `Perturbation`, `CompositePerturbation`: no caller, and no test for `FdForwardModel`.
- `NoiseModel`, `BadSampleNoiseModel`, `SpectrallyResolvedNoise`: tests and Lua registration only.
- `Level1bInfo` (Example only); `Level1bAverage` (test only); `Level1bCache` (tests only); `Level1bScaleRadiance` (one Lua config).
- `LRadRtFixedStokesCoefficient` (test and `.i` only); `LRadRtBase` could then fold back into `LRadRt`.
- `Observer<NamedSpectrum>` and `Observer<vector<shared_ptr<NamedSpectrum>>>`; `IdentitySpectrumSampling` (one serialization script); `HresWrapper` (valgrind helper, one creator line).
- `ChapmanBoaRT` is Lua-only with no `.i`; keep only if Lua and OCO are kept.
- C++ `OssForwardModel` builds only when `OSS_FOUND`. Muses uses the Python `OSSForwardModel` and its own `MusesRadiativeTransferOss` instead. Ask before deleting.

## 5. Found sound; unverified suspicions

**Sound:**
- `StandardForwardModel`'s composition.
- `SpectralWindow`, `SpectrumSampling`, `InstrumentCorrection`, `StokesCoefficient`, the `Solar*` family.
- `Observation` / `ObservationSv`.
- `RadiativeTransferSingleWn` as the composition seam for LSI, PCA and LRad.
- The driver hierarchy `SpurrRtDriver` → `MultiScattRtDriver` → Lidort/VLidort, with BRDF drivers parallel.
- The value/Jacobian method pairs (`stokes` vs `stokes_and_jacobian`, the two `apply_ils`): a consistent, deliberate speed choice.
- Every `dynamic_pointer_cast` in scope: either Lua glue (`lsi_rt.cc:38`, `hres_wrapper.cc:24`, `l_rad_rt.cc:75`), a typed driver accessor, or a concrete-atmosphere need (`fluorescence_effect.cc:50`, `lsi_rt.cc:295`, `pca_rt.cc:47`). None marks a hole in an in-scope interface.

**Suspicions, not verified:**
1. `RadiativeTransferFixedStokesCoefficient::reflectance` labels its result `sr^-1` unconditionally (`radiative_transfer_fixed_stokes_coefficient.cc:69`), including when thermal emission is on. Muses notes the name "reflectance" is wrong for thermal (`MU/muses/muses_radiative_transfer_oss.py:~93-106`).
2. `StandardForwardModel` checks only the size of `spec_effect` against the channel count (`standard_forward_model.cc:52-62`), not the instrument, RT or sampling counts.
3. The NamedSpectrum-pointer observable is copied into three forward models (`standard_forward_model.h:122-132`, `oss_forward_model.h:51-61`, `forward_model_with_cloud_handling.h:158`) and is not on `ForwardModel`, so wrapping forward models lose diagnostics (`FW/python/refractor/framework/executor/configuration_interface.py:191`). Lifting it into the base is a possible small follow-up.
4. `RamanSiorisEffect` takes an `AtmosphereStandard` that `MusesRaman` then bypasses by overriding `apply_effect` to feed its own temperatures and albedo (`MU/muses/muses_raman.py:63-75`). A provider argument would remove the override.
5. Each `SpectrumEffect` stores its own channel index although it already sits in `spec_effect[sensor_index]`.
6. The whole RT stack is `const` over mutable Fortran state, so it is not thread-safe. That is inherent to the wrapped codes.

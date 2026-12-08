<!-- Reviewer report, 2026-12-07, for the plan review of that day. How refractor-muses uses framework (from its source repository).
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# How refractor-muses really uses framework (source repo, branch maap_work @ 7ea4414f)

Paths: `M/` = `/data2/smythdata/refractor-muses/python/refractor/`, `F/` = `/data2/smythdata/refractor-framework/`.
Everything below was read in source unless marked *inferred*. Nothing was imported or run. The legacy `old_py_retrieve_wrapper` was only skimmed.

**Headline.** muses uses framework as a kit of forward-model parts plus one cost-function object, wired by hand. It uses none of framework's upper half: no solvers, error analysis, output, strategy executor, factory/config, Level1b, HDF or aerosol. The pain is at three seams: the StateVector attach protocol, the interfaces a Python implementer must subclass, and array/AutoDerivative ergonomics.

## 1. Python subclasses of framework classes

`grep -rnE '^\s*class \w+\(' python tests | grep 'rf\.'` gives 42 direct subclassings (34 in `python/`, 8 in `tests/`). An AST walk through intermediate muses bases gives 69 class definitions (61 in `python/`).

| Base (pure virtuals) | Subclasses | Implemented | Stubbed or missing |
|---|---|---|---|
| `ForwardModel` (5: `num_channels`, `spectral_domain`, `radiance`, `setup_grid`, `spectral_domain_type_preference`; `F/lib/Interface/forward_model.h:22-53`) | 4 direct: `CompareForwardModel` (`M/muses/compare_forward_model.py:17`), `ForwardModelCombine` (`M/muses/forward_model_combine.py:38`), `MusesForwardModelBase` and `RefractorForwardModel` (`M/muses_py_fm/muses_forward_model.py:50,206`); 8 indirect | All: `_v_num_channels`, `spectral_domain`, `radiance` | `setup_grid` is `pass` in one (`:167`) and pure delegation in three. `spectral_domain_type_preference` is implemented by 0 of 4; in framework it is only forwarded (`fd_forward_model.h:33`, `forward_model_with_cloud_handling.h:128`) |
| `StandardForwardModel` | `IrkForwardModel` (`M/muses/irk_forward_model.py:210`) + 3 | Overrides no virtual; adds IRK methods | — |
| `ObservationSvImpBase` (3) | `MusesObservation` (`M/muses/muses_observation.py:141`) + 3 legacy direct; 14 indirect | All three, plus `desc`, `notify_update` (super, then clear a cache, `:751`), `state_vector_name_i` (OMI/TROPOMI only) | No C++ virtual stubbed. AIRS/CRIS/TES have no state and construct with `np.array([])` (`:514`) |
| `StackedRadianceMixin` (3) | `ObservationCombine` (`forward_model_combine.py:12`) | All three | — |
| `RadiativeTransferImpBase` (6: `clone`, `number_stokes`, `number_spectrometer`, `reflectance`, `stokes`, `stokes_and_jacobian`) | `MusesRadiativeTransferVlidort` (`M/muses/muses_radiative_transfer_vlidort.py:17`), `MusesRadiativeTransferOss` (`M/muses/muses_radiative_transfer_oss.py:21`) | `reflectance`, `clone`, `desc` | `stokes` and `stokes_and_jacobian` raise `NotImplementedError` in both (`vlidort:246,253`; `oss:233,239`). `number_stokes` and `number_spectrometer` are defined in neither. Both call `super().__init__()` with no coefficients and ignore `skip_jacobian` |
| `StateMapping` | `StateMappingUpdateArray` (`M/muses/state_mapping_update_array.py:7`) | `clone`, `_v_name`, `mapped_state`, `retrieval_state`, `state_vector_name_index` | `jacobian_retrieval` not overridden |
| `SpectralWindow` (3) | `MusesSpectralWindow` (`M/muses/muses_spectral_window.py:26`) + `TesSpectralWindow` | All three, plus `desc` | Fits |
| `SpectrumSampling` (1) | `MusesSpectrumSampling` | `spectral_domain`, `desc` | Fits |
| `AbsorberXSec` (concrete) | `MusesOpticalDepth` (`M/muses/muses_optical_depth.py:22`); legacy `MusesOpticalDepthFile` | Live one: only `optical_depth_each_layer`, `desc` | Builds a dummy `XSecTableSimple` to satisfy the base constructor ("Dummy since we are overwriting the optical_depth function", `:41-53`). Legacy one overrides 10, two of which raise |
| `GenericStateImpBase` | `CloudExtState`, `EmisState` | `desc`, `clone`, `sub_state_identifier`, `state_vector_name_i` | Fits |
| `Altitude` (3) | `MusesAltitude` (`M/muses/muses_altitude_pge.py:17`); legacy `OldMusesAltitude` | `altitude`, `gravity`, `clone`, `desc` | Returns constants: the derivative is dropped (`:249-268`) |
| `RamanSiorisEffect` (concrete) | `MusesRaman` | `apply_effect`, `desc`; calls protected `apply_raman_effect` | — |
| `NLLSMaxAPosteriori` | `CostFunction` (`M/muses/cost_function.py:19`) | Overrides nothing; adds helpers | Inheritance used as composition |
| `LinearInterpolateAutoDerivative` | 2 (`M/muses/muses_reflectance_observation.py:106,131`) | Nothing; numpy constructor + `__reduce__` | — |
| Observers | `ObserverMaxAPosterioriSqrtConstraint` ×4, `ObserverStateVector` ×1, `CacheInvalidatedObserver` ×1, `ObserverPtrNamedSpectrum` ×1 (+5 in tests) | One method each | All four production `MaxAPosteriori` observers exist to keep the py-retrieve UIP in step |
| `Level1bSampleCoefficient` | `OmiLevel1RadianceFile` (`M/omi/level1.py:208`) | 16 methods | File header: "This code isn't currently used" |

Two things stand out beyond the table:
- **Where the width really is.** `MusesObservation` adds about 35 members of its own on top of the 3-method `rf.Observation` (`muses_observation.py:221-488`); 31 of them raise `NotImplementedError` in the abstract base. `rf.Observation` is too narrow for what a retrieval needs, not too wide.
- **Duck typing around `ForwardModel`.** `CostFunction` calls `fm.notify_cost_function(self)` if it exists (`cost_function.py:119-127`); it is monkeypatched onto an instance at `M/muses/refractor_fm_object_creator.py:269`. The OSS `reflectance` takes an extra `pointing_angle_surface=` keyword ("our function isn't a rf.RadiativeTransfer.reflectance", `muses_radiative_transfer_oss.py:107-112`).

## 2. What is called, and what is never touched

"Never" comes from a name grep of every member in the class's `.i` file over `python/`, excluding `old_py_retrieve_wrapper` and `omi/config`. A "never" is solid; a "used" can be a homonym.

- **`StateVector`**: `state`, `update_state`, `add_observer`, `add_observer_and_keep_reference`, `observer_claimed_size` (read and written), `default_state_vector_name`. Never: `state_covariance`, `state_with_derivative`, `state_vector_name`.
- **`StateMapping*`**: `mapped_state`, `retrieval_state`, `name` (compared as a string), `basis_matrix`, `inverse_basis_matrix`, `retrieval_indexes`. Never called from Python: `jacobian_retrieval`. Constructed: `Linear`, `Log`, `BasisMatrix`, `AtIndexes`, `Composite`.
- **`NLLSMaxAPosteriori`**: `parameters` (get/set), `residual`, `jacobian`, `expected_parameter_size`, `max_a_posteriori`. Never: `cost`, `cost_gradient*`, `*_x`, evaluation counters, the `assert_*` methods.
- **`MaxAPosterioriSqrtConstraint`**: `model`, `jacobian_fm`, `model_measure_diff_jacobian_fm`, `measurement`, `mapping`, `forward_model`, `observation`, `get_state`/`set_state`, the observer calls. Never: all ten `MaxAPosteriori` a-priori/a-posteriori accessors and all `ModelMeasure` `*_eval`/`*_computed` methods.
- **`Pressure`**: `pressure_grid`, `surface_pressure`, `number_layer`, `number_level`, `add_cache_invalidated_observer`. **`Temperature`**: `temperature_grid`. **`AbsorberVmr`**: `vmr_grid`, `gas_name`, `state_mapping`. **`Absorber`**: `absorber_vmr`, `gas_number_density_layer`, `optical_depth_each_layer`. **`Ground`**: `surface_parameter`.
- **`AtmosphereStandard`**: constructed (8 positional), `fm_sv.add_observer(atm)`, component getters. Never: any optical-property method. `RtAtmosphere` is a black box to muses.
- **`Spectrum` / `SpectralDomain` / `SpectralRange`**: `data`, `data_ad`, `uncertainty`, `units`, `convert_wave`, `sample_index`, `rows`. Never: `add_padding`, `photon_to_radiance_factor`, `type_preference`.
- **Units**: `DoubleWithUnit` (165 mentions), `Unit` (111), `ArrayWithUnit*`; `.value`, `.convert`, `.convert_wave`, `rf.conversion`. `.value.value` appears 15 times.
- **`ArrayAd` / `AutoDerivative`**: constructor from value or value+jacobian, `value`, `jacobian`, `is_constant`, `number_variable`, element get/set, `gradient`. `rf.vector_auto_derivative` is filled one element at a time.
- **`ForwardModel` family**: `StandardForwardModel(inst, swin, rt, sampling, effects)`, `setup_grid`, `radiance`, `radiance_all`, `spectral_domain(_all)`, `num_channels`; `ForwardModelWithCloudHandling` and `add_cloud_handling_object`. Never: `spectral_grid`, `apply_spectrum_corrections`, `subobject_list`.
- **RT**: `LidortRt`, `PCARt`, `LRadRt` constructed, then `rt.lidort.rt_driver.lidort_interface.lidort_modin.mbool().ts_do_*()` (7 flags each, `refractor_fm_object_creator.py:946-952`, `:996-1002`).
- **ILS / instrument**: `IlsInstrument`, `IlsFastApply`, `IlsGrating`, `IlsTableLinear`, `IdentityIls`, `SampleGridSpectralDomain` are constructed only. The ISRF tables come from about 400 lines of ported code (`M/tropomi/tropomi_fm_object_creator.py:472-930`).
- **Not used in live code**: every solver and convergence class, framework error analysis, `HdfFile`, `Level1b*`, aerosols, `InitialGuess*`, output classes, `Dispersion*` (it has its own `MusesDispersion`). Shelves: `read_shelve` in one legacy config; `write_shelve` in one test.

## 3. Framework's Python layer

Live code builds everything by direct construction. The exceptions:
- `rf.director.OSSForwardModel` (`M/tropomi/tropomi_fm_object_creator.py:410`, `M/tropomi/tropomi_swir_fm_object_creator.py:116`). This Python class lives in framework (`F/python/refractor/framework/director/oss_forward_model.py`), has two `__init__` definitions and `print` calls. The plan does not mention it.
- `rf.PythonFpLogger`, `rf.conversion`, `rf.cross_section_filenames`, `rf.cross_section_file_conversion_factors`, the `rf.ArrayWithUnit` factory.
- `M/omi/config/*.py` (14 files, 980 lines) is the only user of `factory.creator`, `param`, `refractor_config`, `strategy_list`, `read_shelve`, `MusesUipSimConfig`. It is excluded from mypy (`pyproject.toml:101`) and nothing in muses imports it. Its only test is `tests/unit/config_test.py`; `tests/unit/raman_effect_test.py:38` uses `rf.process_config`.

**Assembly for TROPOMI:**
1. `CreatorDict[rf.ForwardModel]` → `ForwardModelHandleSet` → `TropomiForwardModelHandle.forward_model(instrument_name, current_state, obs, fm_sv, **kw)` (`tropomi_fm_object_creator.py:932-962`).
2. That builds `TropomiFmObjectCreator(RefractorFmObjectCreator)`. Its `@cached_property` pull graph (docstring `refractor_fm_object_creator.py:36-133`) replaces framework's creators.
3. `CostFunctionCreator._forward_model` (`M/muses/cost_function_creator.py:108-165`) → `CostFunction` → `rf.MaxAPosterioriSqrtConstraint(fm_list, obs_list, fm_sv, xa, sqrt_constraint, mapping)` (`cost_function.py:110-118`).

Each stateful part repeats three steps: `coeff, mp = current_state.object_state([ids])`; construct `rf.X(coeff, ..., mp)`; `current_state.add_fm_state_vector_if_needed(fm_sv, ids, [obj])`. There are about 20 such blocks.

Positional argument counts: `PCARt` 15 (`:927-943`), `LidortRt` 12 with six bare booleans (`:980-993`), `LRadRt` 10 and 8, `RamanSiorisEffect` 9, `AtmosphereStandard` 8, `IlsFastApply` 8, `StandardForwardModel` 5. No keyword arguments in any `rf.` constructor call I read; a single-line grep for them has 0 hits.

## 4. Workarounds, friction, duplication

1. **StateVector offsets are implicit and order-dependent.** `SubStateVectorObserver` claims `pstart = Sv.observer_claimed_size()` on attach (`F/lib/Support/sub_state_vector_observer.h:63`). muses needs each object at a known offset, so it saves `observer_claimed_size`, sets it to the wanted `pstart`, calls `add_observer`, then restores it (`M/muses/current_state.py:639-672`). This is the clearest misfit.
2. **Derivatives are not seeded on attach.** `fm_sv.update_state(fm_sv.state)` appears 5 times with the comment "Initialize jacobians" (`cost_function_creator.py:156`, `refractor_fm_object_creator.py:1064`, `M/muses/muses_oss_fm_object_creator.py:482,650,743`). `fm_sv.add_observer(atm)` is also needed by hand (`refractor_fm_object_creator.py:856-859`).
3. **Two states kept in step.** muses's `CurrentState`/`StateElement`/`RetrievalMapping` hold the truth on three grids (retrieval, forward-model, full); `rf.StateVector` is rebuilt per step from it (`current_state.py:680-705`). The reason (docstring `current_state.py:95-131`) is that framework has no notion of named state elements, of retrieved versus held-fixed subsets, or of systematic-Jacobian state. Objects are rebuilt every step; observations are re-created from `existing_obs`.
4. **`StateMapping` only takes `ArrayAd`.** The comment "rf.StateMapping only works with ArrayAd_double_1" is repeated 9 times in `M/muses/retrieval_array.py:55-131`; each call wraps numpy and unwraps `.value`. Mapping type is tested by `mp.name == "linear"` or `isinstance`. There is no parallel composite: "Don't currently handle mixing state elements" (`current_state.py:618-630`). `StateMappingUpdateArray` is stateful: `retrieval_state` stores what `mapped_state` later needs.
5. **Monkeypatching a framework class.** `rf.StateMappingBasisMatrix.make_maps`, `from_x_subset` and `from_x_subset_exclude_gap` are assigned as classmethods at import (`retrieval_array.py:186,207,234`), and declared in the stubs to match.
6. **`SpectralWindow` has one notion of "in".** muses needs three views: windowed, windowed with bad samples, and full band or Raman-extended. `MusesSpectralWindow` wraps two or three `SpectralWindowRange` deep copies and switches by mutable flags under a context manager (`muses_spectral_window.py:160-175`, `muses_observation.py:456`). There is a chicken-and-egg with the observation (`add_bad_sample_mask`, `:199`).
7. **"reflectance" is radiance** for OSS (`muses_radiative_transfer_oss.py:93-106`: "we just use this incorrect name"). Mixing OSS and LIDORT models needs `rf.Unit("mixed_units")` (`forward_model_combine.py:24-35`).
8. **No vectorised AD in Python.** There are per-element loops building `AutoDerivativeDouble(float(x))` (`muses_reflectance_observation.py:116-125`, `:520-552`). This is why `MusesAltitude` drops derivatives.
9. **Interface too heavy to implement.** `VmrModify` is not an `AbsorberVmr`: "Turns out this was a bit involved, with no real advantage" (`M/muses/vmr_modify.py:6-9`). `MusesOpticalDepth` has the dummy cross-section table. OSS bypasses `RtAtmosphere` with its own `MusesOssAtmosphere`.
10. **Obscure C++ errors** are pre-checked in Python: `cost_function.py:60-108` (48 lines of shape checks), `M/muses/muses_raman.py:68`, and a negative cloud pressure that "later shows as bad_alloc errors" (`refractor_fm_object_creator.py:564-567`).
11. **Optional arguments.** `if in_map is None: super().__init__(coeff) else: super().__init__(coeff, in_map)` (`muses_observation.py:212-218`); `SolarReferenceSpectrum(sol_rad, None)`.
12. **Re-implemented because it is a py-retrieve heritage port that must match old results**: Levenberg-Marquardt (`M/muses/muses_levmar_solver.py`, 2055 lines, IDL lineage, uses only `parameters`/`residual`/`jacobian`), error analysis, output, strategy, altitude, ILS tables, optical depth, Raman inputs, observation readers. None says framework's version was inadequate. One open TODO says `mw_frequency_needed` duplicates `rf.SpectralWindow` (`retrieval_array.py:483`).
13. **Cloud level versus layer semantics** are converted by hand (`refractor_fm_object_creator.py:569-606`).

## 5. Lifetime, ownership, pickling

- **Strong versus weak observers** is a deliberate choice, explained at `M/muses_py_fm/muses_forward_model.py:189-201`: UIP updaters must survive a pickle of the cost function, so they use `add_observer_and_keep_reference` (4 sites); state elements must not be dragged along, so they use `add_observer`.
- **Deep copies of Python subclasses of C++ classes**: `SimulatedObservation` (`muses_observation.py:837,844`), `MusesObservationHandleExisting` (`:1041`), `SpectralWindowRange` (`muses_spectral_window.py:171`), `MusesRadiativeTransferOss.clone` (`:84`), whole handle sets (`M/muses/creator_handle.py:105`). All depend on director pickling.
- **Pickles**: the whole retrieval (`M/muses/refractor_retrieve_class.py:342`); observation caches (`muses_observation.py:1135-1160`, `muses_reflectance_observation.py:700-725`); tests pickle a forward model, cost function and observation (`tests/unit/muses_oss_fm_object_creator_test.py:74`, `tests/end_to_end/retrieval_swir_test.py:102,250,268`).
- **`LinearInterpolateAutoDerivative` "is not something that can be pickled"**, hence `__reduce__` (`muses_reflectance_observation.py:106-128`). `RefractorCache.__deepcopy__` returns an empty cache because "some of the object can't be pickled" (`M/muses_py_fm/refractor_uip.py:127-144`).
- **`CostFunction.get_state`/`set_state`** (`cost_function.py:152-212`) is a hand-made JSON snapshot for replay; its TODO notes that `Se` is not restored.
- **`PythonFpLogger` segfault at exit**, "presumably some lifetime issue"; worked around by turning it off after each target (`M/muses/refractor_retrieve.py:178-188`).
- **Each sounding runs in a `Process`** "to avoid accumulation of memory from small memory leaks" (`refractor_retrieve.py:232-236`). The source of the leak is not identified.
- **Identity matters**: shared `Pressure` and the like must be the same object, enforced by `cached_property` (docstring `refractor_fm_object_creator.py:55-62`).

## 6. Typing

- `stubs/refractor-framework-type-stubs/` is not hand-written. It is `mypy stubgen` output on the compiled modules: 347 `.pyi`, 21,375 lines, 3,025 `Incomplete`.
- Hand fixes are three files (commit `d7d2807b`): static re-exports where `__init__` uses `exec`; `ArrayWithUnit.__new__` returning a union of `ArrayWithUnit_double_1..4`; and the monkeypatched `StateMappingBasisMatrix` classmethods.
- What it revealed (`claude_notes/type_stubs_implementation_summary.md`):
  - A partial stub is worse than none.
  - The `refractor` namespace package forces the stubs to be an installed, non-editable distribution.
  - Overloads show as `*args`; every module repeats `SwigPyIterator` and `thisown`.
  - Turning the stubs on produced 306 mypy errors, most of them muses's own narrowing gaps (`rf.Observation` versus `MusesObservation`) and 10 `[override]`.
- muses would want from framework: `py.typed`, real parameter and return types with numpy shapes, typed overloads, the `_v_` override hooks visible, and enums as types.

## 7. Conclusions

**(a) Too wide for Python implementers, and the minimum muses needs**
- `RadiativeTransfer`: `radiance_or_reflectance(sd, sensor_index, skip_jacobian) -> Spectrum`, plus `clone` only if something calls it. Move `stokes*` and `number_stokes` to a polarised sub-interface; do not force the `SubStateVectorArray` base.
- `ForwardModel`: `num_channels`, `spectral_domain(i)`, `radiance(i, skip_jacobian)`. Give `setup_grid` a no-op default; drop or default `spectral_domain_type_preference`.
- `Absorber` / `AbsorberVmr`: a small protocol (`optical_depth_each_layer`; `vmr_grid` + `gas_name`), so a wrapper need not inherit a concrete class.
- `NLLSProblem`: muses needs only `parameters`, `residual`, `jacobian`.
- Earning their keep as they are: `SpectralWindow`, `SpectrumSampling`, `GenericStateImpBase`, `StateMapping`, `Altitude`, `Observation`, the unit types, `Spectrum`, `ArrayAd`.

**(b) Unused by muses (check other users before slimming)**
- Solver and convergence classes, framework `ErrorAnalysis`, output classes, `strategy_executor`, `factory`/`creator`/`config` (legacy `omi/config` only), `Level1b*`, `HdfFile`, aerosol, `InitialGuess*`, `Dispersion*`, shelves.
- Most of `MaxAPosteriori` and `ModelMeasure`'s accessors, the `*_x` NLLS variants, `RtAtmosphere`'s optical-property API from Python, `subobject_list`, `stacked_pixel_range`, `jacobian_retrieval` from Python.
- MUSES-specific code inside framework that belongs downstream or needs an owner: `config/muses_simulation.py`, `muses_osp.py`, `director/oss_forward_model.py`, `RadianceScalingSvMusesFit`.

**(c) Wish list for 2.0**
1. Explicit state-vector placement: `sv.add_observer(obj, start=...)` or named slices. No writing `observer_claimed_size`; derivatives seeded on attach.
2. Keyword arguments and `None` defaults everywhere; option objects for the RT constructors and the LIDORT flags instead of 12-15 positionals.
3. Real enums.
4. `StateMapping` accepting numpy; a `kind` enum instead of name strings; a parallel composite; the `from_x_subset` constructors in framework.
5. Vectorised `ArrayAd` arithmetic and numpy-to-vector conversion; `interp` on arrays.
6. A light `Observation` base without `SubStateVectorArray`, and a first-class notion of bad samples and "full versus windowed" in `SpectralWindow`/`Observation`.
7. A neutral name for what an RT returns.
8. A cost-function hook for forward models, replacing `notify_cost_function` duck typing.
9. Everything picklable and deep-copyable, including interpolators; a documented strong/weak observer API.
10. Shape and range errors raised with readable messages at the binding.
11. `PythonFpLogger` safe at interpreter exit.
12. Shipped typed stubs and `py.typed`.

**(d) Corrections to plan §3.3 and §9**
- Size: 186 files, 79.0k lines (plan: 180, 77k). `import refractor.framework as rf` in 80 files (plan 73); 93 files mention framework at all. 116 distinct `rf.` names (plan 119).
- `ObserverMaxAPosterioriSqrtConstraint` has 4 subclasses, not 3; one is nested (`refractor_fm_object_creator.py:253`) and a `^class` grep misses it. Direct subclassings in `python/` are 34.
- `MusesUipSimConfig` is a framework Python class, not a C++ base. `rf.director.OSSForwardModel` is a second framework Python class that muses depends on in live code.
- The metaclass line is `muses_observation.py:141` (plan: 135). The `Process` call is `refractor_retrieve.py:234` (plan: 213); its arguments include the whole retrieval object.
- "No `serialize_*`/shelve use" holds for live code, but `tests/unit/tropomi_fm_object_creator_test.py:122` calls `rf.write_shelve("fm.xml", fm)`.
- `setup_fp_env.sh` and `REFRACTOR_*` paths: no hits in the source repo either.
- Not in the plan and should be recorded as breaks or contract tests:
  - the monkeypatch of `rf.StateMappingBasisMatrix` (needs a writable class; contract test);
  - writes to `StateVector.observer_claimed_size`;
  - `types.MethodType` assigned onto a forward-model instance (needs an instance `__dict__`);
  - `copy.deepcopy` of Python subclasses of `ObservationSvImpBase`, `SpectralWindowRange` and `RadiativeTransferImpBase`;
  - Python subclasses that leave pure virtuals undefined (must stay constructible);
  - the `ArrayWithUnit(...)` factory returning `ArrayWithUnit_double_N`;
  - the protected `apply_raman_effect` and `init(coeff, map)` called from Python;
  - the `lidort_modin.mbool().ts_*` chain;
  - `rf.PythonFpLogger.turn_on_logger(loguru_logger)`;
  - class-level enum constants such as `rf.Pressure.DECREASING_PRESSURE` (25 uses) and `rf.PCABinning.UVVSWIR_V4`.
- The stubs in muses import `refractor.framework_swig.*` module paths, so they go stale when that package disappears.

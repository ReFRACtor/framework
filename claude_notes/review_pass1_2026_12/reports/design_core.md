# Design review: core abstractions (lib/Interface, lib/Support, lib/StateMapping)

Reviewer prefix DC. Tree: `develop_2_0` at HEAD (8820685f). Probes are in
`/data2/smythdata/framework-build/review_pass1/scratch/DC/` (`dc1.cc`, `dc2.cc`, `dc5.cc`, `dc3.py`, `dc4.py`; outputs in the `.out` files, except dc4, whose output was not saved);
"verified (dcN)" below means the probe was run against the installed debug build and printed what is quoted. "Read" means
checked in the source only. Counts come from greps of `lib/` (non-test, non-generated files unless said) and of
`/data2/smythdata/refractor-muses/python` ("muses").

## Coverage

**Read in full**
- Support: `observer.h`, `state_vector.{h,cc}`, `state_vector_observer.h`, `sub_state_vector_observer.{h,cc}`,
  `sub_state_vector_array.h`, `sub_state_vector_proxy.{h,cc}`, `array_ad.h`, `auto_derivative.h` (lines 1-420),
  `array_ad_with_unit.h`, `array_ad_cache.h`, `generic_object.h`, `printable.h`, `fp_serialize_support.h`,
  `observer_serialize_support.h`, `fp_exception.h` (lines 1-300), `unit.h`, `double_with_unit.h`, `spectrum.h`,
  `spectral_domain.h`, `spectral_range.h`, `stacked_radiance_mixin.h`, `named_spectrum.h`, `deep_copy.h`,
  `generic_object_map.h`; `swig_rules/lib/serialize_function.h`, `weak_ptr_serialize_support.h`.
- StateMapping: all eleven headers, `state_mapping.cc`, `state_mapping_at_indexes.cc`.
- Interface: `calculation_cache.h`, `pressure.h`, `pressure_imp_base.h`, `absorber_vmr.h`, `absorber_vmr_imp_base.h`,
  `temperature_imp_base.h`, `ground.h`, `ground_imp_base.h`, `aerosol_extinction_imp_base.h`,
  `stokes_coefficient_imp_base.h`, `rayleigh_imp_base.h`, `rt_atmosphere.h`, `absorber.h`, `forward_model.h`,
  `observation.h`, `observation_sv.h`, `observation_sv_imp_base.h`, `instrument.h`, `spectrum_effect.h`,
  `surface_temperature.h`, `generic_state.h`, `level_1b.h`, `level_1b_sample_coefficient.h`, `problem_state.{h,cc}`,
  `cost_func.h`, `cost_func_diff.h`, `nlls_problem.h`, the four `*_state.h`, `model_measure.h`, `max_a_posteriori.h`,
  `max_likelihood.h`, `iterative_solver.h`, `iterative_solver_der.h`, `nlls_solver.h`, `cost_minimizer.h`.
- As real uses: Implementation's `pressure_sigma.{h,cc}`, `absorber_vmr_level.cc`, `surface_temperature_direct.*`,
  `model_measure_standard.h`, `max_a_posteriori_sqrt_constraint.h`, `nlls_max_a_posteriori.{h,cc}`,
  `nlls_solver_gsl.cc`, `gsl_lsp.cc`, `model_measure_test_double.h`, `serialize_all_instances.h`; the Python
  factory's `creator/retrieval.py`; muses' `state_mapping_update_array.py`, `cost_function.py`, `emis_state.py`, parts
  of `current_state.py`, `cost_function_creator.py`, `muses_altitude_pge.py`.

**Skimmed** (declarations, not bodies): the other `*_imp_base.h`, `optical_properties.h`, `aerosol.h`, `altitude.h`,
`temperature.h`, `ils.h`, `sample_grid.h`, `spectral_window.h`, `spectrum_sampling.h`, `instrument_correction.h`,
`gas_absorption.h`, `output.h`, `logger.h`, `constant.h`, `array_with_unit.h`, the second half of `auto_derivative.h`,
`atmosphere_standard.{h,cc}` (observer parts), `raman_sioris.{h,cc}` (observer parts).

**Not opened**: `hdf_file.*`, `fp_time.h`, the interpolation headers, `linear_algebra.h`, `fp_gsl_*.h`,
`polynomial_eval.h`, `accumulated_timer.h`, the test support headers, `meteorology.h`, `convergence_check.h`, most
`.cc` files of Interface, all `.i` files except two samples, `lib/Lua`, `lib/Heritage`.

## The big picture

The core is five ideas, and they are the right five.

1. **Small abstract interfaces for physical things** (`Pressure`, `Temperature`, `AbsorberVmr`, `Ground`, `Instrument`,
   `ForwardModel`, `Observation`, …), each with an optional `…ImpBase` that supplies the usual machinery. A downstream
   project implements the interface (in C++ or as a Python director) and everything else works with it.
2. **A state vector that pushes to observers.** `StateVector` holds x (and a covariance). A component claims a slice
   by being added as an observer; `SubStateVectorArray<X>` keeps the slice as `coeff` and offers
   `mapped_state()`, the forward-model view of it through a `StateMapping` (log, subset, basis matrix, …).
3. **Forward-mode automatic differentiation** as a value type: `AutoDerivative<T>` (a number and its gradient) and
   `ArrayAd<T,D>` (an array and one Jacobian block). Every interface function that depends on the state returns one,
   so Jacobians come out of ordinary code, mappings included.
4. **Run-time units** (`Unit`, `DoubleWithUnit`, `ArrayWithUnit`, `SpectralDomain`).
5. **Observers for change** (`Observable<T>`, `Observer<T>`, `CacheInvalidatedObserver`) and **serialization of the whole
   object graph** (Boost, behind framework's macros), which also gives `deep_copy` and Python pickling.

The interfaces are mostly minimal, the layering is nearly clean (three wrong-way includes outside Lua), the exception
class is good, and serialization is applied almost uniformly and checked by a table of instances. This part of the
design carries the load and should stay.

The weak part is not any one class but **what is left to convention between them**:

- *Who tells whom that something changed.* There are three cache mechanisms and no rule that a cache registers with
  what it reads. The level classes for temperature, VMR and aerosol extinction cache a function of a `Pressure` they
  never observe; they are right only because, in a normal retrieval, every object is attached to the same state
  vector and gets a (possibly empty) update whenever anything changes. An object left out of the state vector gives
  stale values and no derivative (verified, DC1).
- *Where a component sits in the state vector.* Position is the order of `add_observer` calls. muses needs explicit
  positions and gets them by writing the public cursor `observer_claimed_size`; it also re-sends the state to itself
  (`fm_sv.update_state(fm_sv.state)`, five places) because attaching does not synchronize (DC2).
- *What a `StateMapping` is.* `retrieval_state()` has four different meanings in eight classes, and one mapping keeps
  the component's full state inside itself, so a mapping given to two components silently corrupts the first
  (verified, DC3).
- *What a copy is.* The value types copy in five different ways; a copied `Spectrum` shares its range but not its
  domain (verified, DC9).
- *What happens after a failure.* One exception type for everything; the solver/problem hierarchy has an error
  channel that nothing ever sets; a forward-model exception leaves the solver in `CONTINUE` and the state at a trial
  point (verified, DC4).

The solver/cost-function/problem hierarchy is the one place that is over-built: a four-level virtual-inheritance
lattice with 73 virtual functions of which 56 have no overrider, four copies of "the current x", and caches keyed on the
problem's own copy of x that a direct change to the state vector does not invalidate (verified, DC5).

My judgement: keep the architecture; spend the 2.0 API break on making the three contracts explicit (change
notification, state vector layout, state mapping), and fix the small traps that have no design cost. None of the
recommendations needs a rewrite. The largest ones (DC1 step 2, DC3 full version, DC5 b) are a week or two each.

## Strengths

- **Minimal interfaces with an `ImpBase` beside them.** `Pressure` has 2 pure virtuals, `AbsorberVmr` 2, `Temperature`
  1, `Ground` 1, `Instrument` 4, `ForwardModel` 4. That the split works is shown by muses: 33 classes derive from
  framework classes in Python, among them `ForwardModel`, `Altitude`, `SpectralWindow`, `SpectrumSampling`,
  `StateMapping`, `ObservationSvImpBase`, `GenericStateImpBase`; `EmisState` (a new retrievable quantity with a mapping)
  is a 55-line file.
- **Mappings through AD.** `SubStateVectorArray::mapped_state()` applies the mapping to an `ArrayAd`, so the Jacobian
  with respect to the retrieval vector is right for any mapping without code in the component
  (`mapped_state_covariance()` reuses the same trick). `StateMapping::jacobian_retrieval` is 30 lines for the same
  reason.
- **`ArrayAd`**: one value block and one Jacobian block instead of an array of dual numbers, with an explicit
  "constant" state. The right trade for this problem, and the assignment checks ("Trying to assign Jacobian with n
  variables to size m", `AutoDerivativeRef::operator=`) catch the common mistake before anything is written.
- **Observer lifetimes.** Observers are held by `weak_ptr`, lists are copied before a notification walk, an observer
  that throws in `notify_add` is not added, dead entries are cleaned. Copying an `Observer`/`Observable` is deleted
  with the reason written down (`observer.h:33-44`, `:196-205`).
- **Rollback where it was thought about.** `StateVector::check_finite` refuses a non-finite state before anything is
  stored; `SubStateVectorArray::update_sub_state` restores `coeff` and `cov` when the hook rejects the values;
  `StateMappingAtIndexes::retrieval_state` keeps its state until every index is checked.
- **`Exception`**: `std::format` constructor checked at compile time, source location, lazy stack trace, non-throwing
  copy; `range_check` and friends are functions with a defaulted `source_location`, not macros.
- **Serialization behind macros** (`FP_SERIALIZABLE`, `FP_NVP`, `FP_IMPLEMENT`; class code doesn't name Boost), the
  "weak pointers only to objects in the same archive" rule with scoped marks, and the instance table
  (`serialize_all_instances*.cc`, 149 `add_object` entries) that round-trips each class. 336 export keys; the classes
  without one are value templates, utilities, the test problems and six real ones (`NLLSSolverLM`, `OssForwardModel`,
  `AtmosphereLegacy`, `ErrorAnalysis`, `PCABinning`, `SolverIterationLog`), and writing one of those fails loudly.
- **Units at the boundaries**: `SpectralDomain` hides wavenumber/wavelength; `DoubleWithUnit` comparisons convert.
  muses uses `DoubleWithUnit` 169 times and `Unit` 111 times.
- **Layering.** Interface includes Support headers 274 times, Implementation twice and RadiativeTransfer once; Support
  includes Interface once (outside Lua). See DC12 for the exceptions.
- **Python cannot write through the const accessors** that C++ can (the arrays come back read-only: verified dc3,
  `sv.state[0] = 7` raises "assignment destination is read-only").

## Assessment

### 1. The abstractions

**State vector and observers.** One clear idea each, but the contract between them is thin.

- Position is attach order; `pstart` is taken from a cursor on the `StateVector` (`sub_state_vector_observer.h:65`)
  that has a public setter (`state_vector.h:132`). Removing an observer leaves a hole: three observers at 0,1,2, remove
  the first and add it again gives starts 3,1,2, claimed size 4, slot 0 named "State vector 1" (verified dc1 §7).
  `clear_observers()` does not reset the cursor: after it, the next observer starts at the old size (verified dc2 §a),
  so a cleared `StateVector` cannot be reused.
- Attaching does not synchronize. An observer added after `update_state` keeps its own values, and the state vector
  keeps its old size (verified dc1 §7b). muses: `fm_sv.update_state(fm_sv.state)` with the comment "Initialize
  jacobians" in `cost_function_creator.py:156`, `refractor_fm_object_creator.py:1068`,
  `muses_oss_fm_object_creator.py:501, 671, 764`.
- `update_state` is not atomic for sizes. A vector shorter than the claimed size throws from the second observer's
  `notify_update`, after the `StateVector` and the first observer have the new values (verified dc1 §7b: sv and p1 at
  1234, p2 at 2000). The check for non-finite values is done up front; the size check could be too.
- The keep-state option is passed through a `mutable` member of the `StateVector` (`state_vector.h:31, 59, 145`), and
  the one-argument `remove_observer` does not reset it: after one `remove_observer(a, true)` every later
  `remove_observer(b)` keeps state too (verified dc1 §1). No caller of the option exists outside
  `state_vector_test.cc` (searched lib C++, `.i` beyond the declaration, the Python package, Lua, muses' source).
- `SubStateVectorObserver` keeps references to the whole state vector, its Jacobian and the covariance (`sv_full`,
  `sv_cov_full`, "saved for reference by derived class"). No derived class reads them (searched C++, `.i`, Python,
  muses), and they are serialized with every object: a one-coefficient `PressureSigma` is 458 bytes on its own,
  162 kB attached to a state vector of 100 and 2.57 MB at 400, per object (verified dc4). `deep_copy` and pickling
  pay this.
- The covariance rides on every state push and is copied into each component on each update. The only non-test
  caller that supplies one is `heritage/strategy_executor.py:127` (after the solve, so that `*_uncertainty()`
  accessors of 11 classes have something to report). Without one the state vector makes an identity matrix, so a
  fresh `PressureSigma` reports an uncertainty of exactly 1.0, and after a covariance was given once a later
  `update_state(x)` keeps the old one (verified dc4: 5.0 after x changed).

**Observers: three jobs, one mechanism.** `Observable<T>` is used (a) for "I changed" (`Pressure`, `Absorber`, …),
(b) through `CacheInvalidatedObserver` for "something I depend on changed", (c) as an event stream
(`Observable<boost::shared_ptr<NamedSpectrum>>` on three forward models, `Observable<IterativeSolver>` for iteration
logs). Of 27 `Observable<X>` bases, each repeats the same two-line `add_observer`/`remove_observer` (27 copies of
`add_observer_do(Obs, *this)`), 10 have no typed observer in the C++ library at all, and most typed observers only
set a flag (they are cache observers written the long way). The no-argument `notify_add()`/`notify_remove()` exist "to
support CacheInvalidatedObserver" (`observer.h:57-66`), which is not an `Observer<T>`; they have no overrider outside
`observer_test.cc`.

**Caches.** Five idioms: `CalculationCache<T>` (4 classes, plus `CalculationCacheIndexed`, 1 class, whose valid flag
ignores the index), a `cache_stale` bool with a private `fill_cache()` (4 `ImpBase` classes), typed
`notify_update` overrides that reset ad-hoc members (`AtmosphereStandard`, `AbsorberAbsco`, `AerosolOptical`,
`SpurrRt`, …), `ArrayAdCache` keyed by wavenumber, and "the array is empty" in the problem classes. What matters is
that only the first and third register with their dependencies. Of the 31 headers that hold a
`boost::shared_ptr<Pressure>`, 8 observe it; the other 23 include `temperature_imp_base.h`, `temperature_level.h`,
`absorber_vmr_imp_base.h`, `absorber_vmr_level.h`, the three `aerosol_extinction_*` and both pressure-dependent
mappings. See DC1.

**Auto-derivatives.** Clear and well used. Three things the types do not say:
- *What the gradient is with respect to.* `RtAtmosphere` has `…_wrt_rt` and `…_wrt_state_vector` variants returning
  the same type. Arithmetic between gradients of different lengths is not checked by `AutoDerivative`: in the debug
  build it is a Blitz shape check and `abort()`, not an exception (verified dc5); in a release build nothing checks
  (suspected: Blitz evaluates over the destination's extent).
- `ArrayAd<double,1>()` reports `number_variable() == 1` and `is_constant() == false`; `ArrayAd(3, 0).jacobian()` has
  shape (3,1) on a non-const object and (0,0) on a const one (verified dc1 §2).
- `AutoDerivative<double>` is 72 bytes with a vtable and a heap gradient (it derives from `Printable`, for SWIG); an
  `ArrayAd<double,1>` handle is 144 (verified dc5). Named only; see "Not worth changing".

**Value and reference types, constness.** The big objects are identity types (not copyable; `deep_copy` goes through
serialization), held by `boost::shared_ptr` (3271 occurrences against 2 of `std::shared_ptr`). That is consistent.
The value types are not:

| type | copy constructor | assignment |
|---|---|---|
| `blitz::Array` | alias | element copy into existing storage |
| `ArrayAd` | alias | element copy; rebinding deep copy if the target is empty |
| `ArrayAdWithUnit` | alias | rebinding alias |
| `ArrayWithUnit` | deep | rebinding deep copy |
| `SpectralDomain` | deep | rebinding deep copy |
| `SpectralRange` | alias (defaulted) | rebinding deep copy |
| `Spectrum` | domain deep, range alias | rebinding deep copy |
| `AutoDerivative` | deep | deep |

(Verified dc1 §4 for `ArrayAd`, `ArrayWithUnit`, `SpectralDomain`, `SpectralRange`, `Spectrum`; the others read.)
`Spectrum s2(s1); s2.spectral_range().data()(0) = 99;` changes `s1`; `s3 = s1` does not. Since
`SpectrumEffect::apply_effect(Spectrum&)` and `InstrumentCorrection` work in place, this is where a user gets hurt.

Const accessors return references to Blitz arrays, and a copy of a const Blitz array is a writable alias:
`ArrayAd<double,1> c(p->coefficient()); c.value()(0) = 5;` changes the object's coefficient with no notification while
the cached grid still shows the old value; the same through `sv.state()` (verified dc1 §3). This is Blitz, not
framework, and Python is protected; see "Not worth changing".

**Interfaces wide or minimal.** Minimal on the physics side. Wide in two places: `RtAtmosphere` (11 pure virtuals and
8 more, among them the `…_wrt_state_vector` conveniences) and the problem hierarchy
(below). `subobject_list()` is an empty-default virtual in 7 Interface headers and appears in 22 headers of
the other directories; it is a second, hand-kept description of the object graph beside serialization, used by one Python helper
and the serialization test table.

### 2. Consistency

- **The band index** is `spec_index`/`Spec_index` (215 declarations), `sensor_index` (38), `i` (`Level1b`), and its
  count is `number_spectrometer()` (29 headers) or `num_channels()` (10). `Level1b` uses `i` and `Spec_index`,
  its subclass `Level1bSampleCoefficient` `sensor_index`.
- **Units**: wavenumbers are bare `double wn` in 30 signatures of 11 Interface headers; a pressure argument is bare
  Pascals in `AbsorberVmr::volume_mixing_ratio(const AutoDerivative<double>&)` and carries its unit in
  `Temperature::temperature` and `Altitude::altitude`.
- **`ImpBase`** means "`SubStateVectorArray<X>` plus a cache" for 9 classes, "an `Observer<Pressure>` with a cache"
  for `RayleighImpBase`, "a holder of a sample grid" for `IlsImpBase`, and a 300-line implementation for
  `OpticalPropertiesImpBase`.
- **Construction**: because the state bases are virtual, the rule is "default-construct, then `init()`" (explained
  in `sub_state_vector_array.h:19-37`). 174 virtual bases in the five directories. Two classes initialize a virtual
  `ImpBase` with arguments in the member-initializer list (`fluorescence_effect.cc:42`, `ils_grating.cc:33`), which
  is right only while nothing derives from them.
- **Mapping support is per class**: of the 30 Implementation headers whose class derives from an `ImpBase` or a
  `SubStateVectorArray`, 16 name a `StateMapping`; the others use `coeff` directly. I found none that takes a mapping and then ignores it (the raw uses are in `print`).
- **`print`**: of 435 `print` functions in headers, about 120-150 write only the class name.
- **Errors**: one type; see §4.
- **`StateMapping::retrieval_state`**: four meanings; see DC3.

### 3. Composition and layering

Mostly as the directory names say. The exceptions, all small:
- `StateMapping/state_mapping.h:3` includes `pressure.h` (only the Gaussian and interpolating mappings need it), which
  makes Support → StateMapping → Interface → Support through `sub_state_vector_array.h`.
- `Support/state_vector.cc:3` includes `spectrum_effect.h` unconditionally and needs nothing from it.
- `Interface/aerosol.h` and `aerosol_property.h` include Implementation's `relative_humidity.h`;
  `Interface/ground.h` includes RadiativeTransfer's `spurr_brdf_types.h` (the comment in `ground.h` owns up to it).
- The serialization core that the C++ library needs (`serialize_function.{h,cc}`, `weak_ptr_serialize_support.*`,
  `serialize_shared_ptr.h`, about 1000 lines) lives in `swig_rules/lib`. It has to move before SWIG goes.
- Lua registration is written into 147 of 335 `.cc` files under `#ifdef HAVE_LUA`; `state_vector.cc` then includes
  eight more Interface headers and one Implementation header. Named only.
- Interface holds concrete classes (`IdentityIls`, `IdentitySpectrumSampling`, `GroundPiecewise`,
  `AbsorberVmrScaled`, `TemperatureOffset`, `OpticalPropertiesImpBase`, the `Output` family).

**What a downstream project writes to add a retrievable quantity** (counted on `SurfaceTemperature` +
`SurfaceTemperatureDirect`, the smallest complete family): the interface with `Printable<X>`,
`virtual StateVectorObserver`, `Observable<X>`, the two observer forwarding functions, `FP_SERIALIZABLE`,
`FP_EXPORT_KEY`, `FP_EXPORT_OBSERVER_KEY`; in its `.cc` `serialize`, `FP_IMPLEMENT`, `FP_OBSERVER_SERIALIZE`; the
implementation with the `SubStateVectorArray<X>` base, a `using SubStateVectorArrayX`, two more export keys,
`SUB_STATE_VECTOR_ARRAY_SERIALIZE` (once per X in the whole program, in whichever `.cc` got there first: for a family
without an `ImpBase` it sits in the concrete class's file), `serialize`, `FP_IMPLEMENT`, a private default
constructor, `init()`, `sub_state_identifier()`, `state_vector_name_i()`; then the `.i` file, the CMake list and
an entry in the serialization table. About twelve concepts before any physics. In Python the same thing is one
class deriving from `GenericStateImpBase`. What a class that forgets gets: no `init()` gives an empty state with no
error; no serialization gives a loud "unregistered class" at write; a member left out of `serialize` is silently
missing from copies and pickles (the table compares archives, so it cannot see it); a cache not registered with a
dependency is silently stale.

### 4. The failure model

- Exceptions, almost all `FullPhysics::Exception` (263 `throw Exception`, 240 more through a local variable).
  `TypeError`, `IndexException`, `ValueException`, `FileException` (`fp_exception.h:262-292`) are thrown nowhere in
  `lib/` (0 uses outside the header and one test each) and are not visible in Python (`hasattr(rf, …)` false for all
  five, verified dc3). Python sees `RuntimeError` for a unit mismatch, a missing file, a short state and a NaN state
  alike (verified dc3).
- State after a failure is defined where someone thought about it (see Strengths) and undefined elsewhere: a too
  short state (above); a forward-model exception inside `solve()` propagates through GSL's C frames for the two GSL
  solvers (it does arrive, as the original Python exception: verified dc3) with the solver status left at
  `CONTINUE`, the problem and the state vector at the trial point that failed, not at the last accepted one, and
  the GSL workspace not freed (`nlls_solver_gsl.cc:75-151`, allocation to free with no guard: read).
- A second channel that is not connected: `CostFunc::message()` (`NONE`/`SOLVED`/`ERROR`) is read 39 times in the
  library (mostly by the solvers), and `mssg` is assigned nowhere (searched all C++ including tests, `.i`, Python, Lua, muses; no Python
  class overrides `message`).
- Silent fallbacks: the identity covariance and the uncertainty of 1.0 (above); `init()` not called; the stale
  covariance after `update_state(x)`; `Absorber::number_species()` returning 0 by default "because SWIG 2.0.9".
- Hard stops instead of exceptions: gradients of different lengths in the debug build (above).

### 5. Cross-cutting mechanisms

| mechanism | uniform? | what a class writes | one that forgets |
|---|---|---|---|
| serialization | yes, 336 keys; 6 real classes without | macro in class, key, `serialize`, `FP_IMPLEMENT`, table entry | loud at write; a missing member is silent |
| auto-derivatives | yes | return `ArrayAd`/`AutoDerivative` | a constant: the Jacobian column is zero, no error |
| state vector | yes through `SubStateVectorArray` | `init()`, use `mapped_state()` | empty state, no error |
| mappings | about half of the components | take a mapping, call `mapping->mapped_state(coeff)` | not retrievable in log/subset form |
| change notification | **no**, three mechanisms, 8 of 31 for `Pressure` | register with each dependency | stale values, no error |
| caching | five idioms | | |
| units | at most boundaries; not for wavenumber, partly for pressure | | wrong by a factor, no error |
| printing | yes (`Printable`) | `print` | prints the base class's name |

### 6. The API as a user meets it

**Task A, a small retrieval** (written and run as `dc3.py`, 25 lines without the toy classes):

```python
press = rf.PressureSigma(a, b, 1000.0)
sv = rf.StateVector(); sv.add_observer(press)
mp = rf.MaxAPosterioriStandard(fm, obs, sv, xa, sa)
nlls = rf.NLLSMaxAPosteriori(mp)
nlls.parameters = x0                      # the first guess is a property of the problem
s = rf.NLLSSolverGSLLMSDER(nlls, 30); s.solve()
x = nlls.parameters; ok = s.status_str    # the answer is read from the problem
```

Seven objects, six concepts (component, state vector, MAP problem, NLLS adaptor, solver, status). Surprises: the
answer and the first guess live in the problem, the solver has no result accessor; `status == CONTINUE` means "ran
out of calls"; after an exception the state is at the failed trial point; x exists in four places
(`NLLSProblemState::X`, the MAP's `ProblemState::X`, `StateVector`, each component's `coeff`) and only the path
through `nlls.parameters` keeps them equal. Changing the state vector directly leaves the problem returning its
cached residual for the old x, and setting the old x again is then a no-op, so the two stay apart (verified dc2 §c).

**Task B, a new retrievable quantity**: §3 above. Fine in Python, heavy in C++.

**Task C, change one input and look again** (a sensitivity run): there is no general setter. `PressureSigma` has
`set_surface_pressure`, which notifies `Observer<Pressure>` but not the temperature and VMR objects built on that
pressure (verified dc1 §6: T(800 Pa) stays 275 where a fresh object gives 216.7, VMR 2.5 against 1.33). The route
that works is a full `sv.update_state(x)` with every object attached.

Exposed that should not be: `StateVector::observer_claimed_size(int)`, `SubStateVectorArray::update_sub_state` (public,
needed by the proxy), `ModelMeasure`'s `M`, `K`, `msrmnt` through `get_state`/`set_state` of
`MaxAPosterioriSqrtConstraint` (six arrays by reference; muses uses it to replay a cost function in tests and notes
itself that `Se` is not covered). Names: `coefficient()` is the retrieval view and `mapped_state()` the forward-model
view, while `init(Coeff)` takes the forward-model view for some mappings and the retrieval view for others (DC3).

### 7. Size and shape

- `SubStateVectorArray2<Base, ObservableBase>` is a copy of `SubStateVectorArray<Base>`: 188 lines, 3 differ (the
  two names and `Observable<ObservableBase>`), one user (`ObservationSvImpBase`).
- The problem hierarchy: 11 classes in Interface (`ProblemState`, `CostFuncState`, `CostFuncDiffState`,
  `NLLSProblemState`, `ModelState`, `CostFunc`, `CostFuncDiff`, `NLLSProblem`, `ModelMeasure`, `MaxAPosteriori`,
  `MaxLikelihood`), 2400 lines of header of which most is comment, and 4 solver bases (500 lines). The 15 headers
  declare 73 virtual function names (`print` left out). For 56 of them I found no overrider: no line with the name
  and `override` or `virtual` in a non-test header of Implementation, RadiativeTransfer, Support, StateMapping,
  Heritage or Example, none in the hierarchy's own headers, no `def <name>(self` in the Python package or muses.
  They are the `_x` variants, the counters and their setters, the four asserts, the weighted-difference helpers,
  `message`, `status`, the a-priori accessors and the accepted-point accessors. Six of the 56 are overridden in
  framework's Python tests.
- `Output`, `OutputHdf` (387-line `Interface/output.h`): users are `lib/Lua/l2_fp_configuration_lua.cc`, two Heritage
  headers and tests; none in the Python package or muses.
- `Support` is two things, the kernel (state vector, observers, AD, units, spectrum types, serialization support)
  and utilities (HDF, logging, interpolation, GSL wrappers). Not worth moving files for, but worth saying in
  `AGENTS.md`.

## Recommendations

### DC1 Caches register with what they read; one cache helper
- **What and where.** `TemperatureImpBase`, `AbsorberVmrImpBase`, `AerosolExtinctionImpBase` (and so
  `TemperatureLevel`, `TemperatureMet`, `TemperatureLevelOffset`, `AbsorberVmrLevel`, `AbsorberVmrLevelScaled`,
  `AbsorberVmrMet`, the three `AerosolExtinction*`, `AerosolShapeGaussian`) cache a function of a `Pressure` and
  invalidate only in `update_sub_state_hook()` (`temperature_imp_base.h:43`, `absorber_vmr_imp_base.h:26`,
  `aerosol_extinction_imp_base.h:23`). `SubStateVectorObserver::notify_update` calls `update_sub_state` even for an
  empty slice "so that anything registered … gets notified" (`sub_state_vector_observer.cc:57-60`): the state
  vector doubles as a global "something changed" signal.
- **Why.** An object that is not attached is silently wrong. Verified dc2 §b: pressure in the state vector,
  `TemperatureLevel` not; after `sv.update_state([2000])`, T(800 Pa) is 275 with an empty gradient where a fresh
  object gives 216.667 with d/dx = -0.0333. The Python factory does not attach a component that is excluded from the
  retrieval or has no retrieved element (`creator/retrieval.py:85` and `:166`: read, not run), and muses'
  `add_fm_state_vector_if_needed` is "a noop if none of the state elements are being retrieved". So "retrieve
  surface pressure, hold temperature" is a configuration that reaches it. The same holds for any change made
  outside the state vector (`set_surface_pressure`, verified dc1 §6).
- **Proposal.** Step 1 (small, no API change): give the three `ImpBase` classes a `CalculationCache` (two already
  have one) and register it with the pressure in `init()`, as `AbsorberXSec` and `AltitudeHydrostatic` do; the same
  for classes that hold a second pressure or a temperature. Objects read from old archives were written without
  these registrations: add them in `load()`. Add a test per family: change the dependency, compare with a fresh
  object. Step 2 (medium): one helper (`CalculationCache` with `depends_on(Observable&)`), used by every class that
  caches; retire the `cache_stale` bools and the typed observers that only set a flag; drop
  `CalculationCacheIndexed` (one user, one cache per index anyway).
- **muses**: nothing to change; its own classes already use `add_cache_invalidated_observer`
  (`muses_altitude_pge.py:59-61`, `muses_refractive_index.py:22-25`). Results change only where they were stale.
- **When**: step 1 before 2.0; step 2 later.

### DC2 An explicit state vector contract: placement, attach, update, detach
- **What and where.** `state_vector.h`, `sub_state_vector_observer.h`; see Assessment §1.
- **Why.** muses writes the cursor to place observers (`current_state.py:664-670` and `:700`,
  `current_state_uip.py:561, 610-616`) and re-sends the state after attaching (5 places). Holes after a removal, a
  cursor that survives `clear_observers()`, a sticky keep-state flag and a non-atomic size failure are all verified
  (dc1 §1, §7, §7b; dc2 §a).
- **Proposal** (small to medium, breaks the API a little):
  1. `add_observer(obs)` appends as now; add `add_observer(obs, start_index)` for explicit placement and make the
     setter `observer_claimed_size(int)` private (or keep it deprecated for one release).
  2. On attach, if the state vector already covers the slice, send the observer its slice (or throw if the
     observer's values differ: the maintainer's choice; muses' idiom suggests "send").
  3. `update_state` checks `X.rows() >= observer_claimed_size()` before storing anything, as it does for finiteness.
  4. `clear_observers()` resets the cursor; `remove_observer` of an observer that is not the last one either
     compacts or is documented as leaving a hole.
  5. The keep-state choice becomes an argument of the notification (or of `remove_observer` only, reset each call).
     If nobody uses it (I found no caller outside the test), ask whether it is still wanted.
- **muses**: the two `observer_claimed_size = pstart … finally` blocks become one call; the `update_state(state)`
  lines can go but need not.
- **When**: before 2.0.

### DC3 `StateMapping`: one meaning for `retrieval_state`, no state inside the mapping
- **What and where.** `retrieval_state(initial_values)` is: the inverse of `mapped_state` (`Linear`, `Log`,
  `BasisMatrix`); the identity, because the caller already passes retrieval values (`Interpolate`, `Gaussian`); a
  stored constant, ignoring the argument (`Scale`, `Offset`); a subset that also stores the full vector in a
  `mutable` member for later `mapped_state` calls (`AtIndexes`, `state_mapping_at_indexes.h:82`, `.cc:56, 84`).
  `SubStateVectorArray::init(Coeff, map)` calls it, so what `Coeff` must be depends on the mapping.
- **Why.** Verified dc1 §5: one `StateMappingAtIndexes` given to two `AbsorberVmrLevel` objects (profiles 1 2 3 and
  10 20 30, index 1 retrieved) makes the first report 10 2 30. `mapped_state` also returns an alias of the member, so
  an earlier result changes at the next call. The factory's creators take `mapping` as an instance parameter and are
  called once per gas or aerosol (`creator/absorber.py:105-129`, `creator/aerosol.py:67-81`), so sharing is one
  configuration line away (read, not run). muses had to copy the pattern and add `clone()` to it
  (`state_mapping_update_array.py`).
- **Proposal.** Full version (medium, breaks the `StateMapping` virtuals): the component owns the full
  forward-model vector; the mapping is a pure function, `mapped_state(retrieval, reference)` and
  `initial_retrieval_state(forward_model_values)`; `Scale`/`Offset` keep their constants but no longer overload the
  meaning; `init()` documents that `Coeff` is always the forward-model view. Smaller version (small, no API change):
  `StateMappingAtIndexes::mapped_state` returns a copy; `SubStateVectorArray::init` refuses a mapping that already
  holds another object's state (a "bound" flag, reset by a `clone()` added to the base class); document the four
  cases in `state_mapping.h`.
- **muses**: full version touches `StateMappingUpdateArray` (one class) and anything calling `retrieval_state`
  directly; `rf.StateMapping` is named 62 times but mostly as a type.
- **When**: the smaller version before 2.0; the full one before 2.0 only if the break is wanted now, otherwise not at
  all (it is not worth a second break later).

### DC4 The solver and problem classes: connect or remove the error channel, define the state after a failure
- **What and where.** `cost_func.h:115, 145`; `nlls_solver_gsl.cc`, `nlls_solver_gsl_sm.cc`, `cost_minimizer_gsl.cc`,
  `gsl_lsp.cc` and the two like it; `nlls_solver_lm.cc:242, 529, 569, 624`.
- **Why.** Assessment §4: `mssg` is never set, so every `P->message() == ERROR/SOLVED` branch is dead; exceptions
  cross GSL's C code; the workspace leaks; status stays `CONTINUE`; state at the failed trial point (verified dc3).
- **Proposal** (small): delete `message_t` and its 39 uses, or give `CostFunc` a protected setter and use it. In the
  GSL callbacks catch, keep the `std::exception_ptr`, return `GSL_EBADFUNC`, and rethrow after the workspace is freed
  (an RAII holder); set `stat = ERROR` before rethrowing; say in `IterativeSolver` what the problem's parameters are
  after a failure (my suggestion: the last accepted point, restored). Give `IterativeSolver` a `solution()` so the
  answer is not "whatever the problem was last asked".
- **muses**: none found (`CostFunction` derives from `NLLSMaxAPosteriori`; no use of `message` or solver status in
  its source).
- **When**: before 2.0 (removing `message_t` is an API change).

### DC5 The problem's caches see a state changed behind them
- **What and where.** `ModelMeasureStandard::parameters` (`model_measure_standard.cc:216-225`),
  `MaxAPosterioriSqrtConstraint::parameters`, `NLLSMaxAPosteriori::parameters`; `ProblemState::parameters_different`.
- **Why.** Verified dc2 §c: after `sv->update_state(1500)` the NLLS problem still says 1100 and returns the cached
  residual with no forward-model call; `nlls->parameters(1100)` is then a no-op and the state vector stays at 1500.
- **Proposal.** (a) small: `ModelMeasureStandard` observes its `StateVector` and clears M, K (and its X, or marks
  them unknown) on an update it did not make; `NLLSMaxAPosteriori` clears R, J when its MAP clears. (b) later,
  medium: flatten the lattice. The `_x` variants, counters and asserts become non-virtual functions of one base; the
  `…State` classes become plain members; one problem object owns x. 56 of 73 virtual functions lose nothing. This also
  removes most of the virtual inheritance in this corner.
- **muses**: (a) none. (b) `CostFunction` and `get_state`/`set_state` (one class); the director test in framework.
- **When**: (a) before 2.0; (b) later, or with the nanobind phase, where every virtual costs a trampoline.

### DC6 Stop storing and serializing the whole state vector in every component; move the covariance out of the push
- **What and where.** `sub_state_vector_observer.h:151-157`, `.cc:14-15`; `StateVector::update_state` overloads;
  `SubStateVectorArray::cov`.
- **Why.** 16·N² bytes per attached object in every archive, deep copy and pickle (verified dc4), for members nothing
  reads. The dummy identity covariance gives an uncertainty of 1.0 and a stale one after a plain update (verified
  dc4).
- **Proposal.** Step 1 (small): drop `sv_full` and `sv_cov_full` (keep reading them from old archives, class version
  bump); keep `sv_cov_sub`, which `AerosolExtinctionImpBase` uses. Step 2 (medium, API): the covariance is set by its
  own call (`StateVector::set_covariance`), an empty one means "none", and the `*_uncertainty()` accessors return
  an empty array or throw instead of 1.0.
- **muses**: none (it never passes a covariance; its pickles get smaller).
- **When**: step 1 before 2.0; step 2 before 2.0 if the 1.0 is judged wrong, else later.

### DC7 Check gradient lengths in `AutoDerivative` arithmetic; fix the two `ArrayAd` oddities
- **What and where.** `auto_derivative.h` `operator+=, -=, *=, /=` (from line 339); `array_ad.h:137` and `:325`.
- **Why.** Mixing "with respect to the state vector" and "with respect to the RT variables" (both exist in
  `RtAtmosphere`) or values from two state vectors aborts the process in a debug build (verified dc5) and is
  unchecked in a release build (suspected). The `ArrayAd` assignment already throws a clear message for the same
  mistake.
- **Proposal** (small, no API change): one comparison in the four compound operators, throwing `Exception` with both
  lengths; `ArrayAd()` starts constant (`is_const(true)`); the const and non-const `jacobian()` agree for a
  constant.
- **muses**: none.
- **When**: before 2.0.

### DC8 Decide what the exception subclasses are for
- **What and where.** `fp_exception.h:262-292`; the binding's exception translation.
- **Why.** Four classes that are never thrown and that Python cannot see; a caller cannot tell bad input from a
  missing file from a numerical failure.
- **Proposal** (small): either delete the four, or use them at the natural points (`range_check*` →
  `IndexException`, file opening → `FileException`, unit conversion and argument checks → `ValueException`) and map
  them to `IndexError`/`OSError`/`ValueError` in the binding. The mapping is one line each in nanobind.
- **muses**: none if added (they still derive from `Exception`/`RuntimeError` unless the Python base changes;
  changing the Python base class is the breaking part).
- **When**: decide before 2.0; the Python mapping with nanobind.

### DC9 One documented copy rule for the value types; make `Spectrum`'s copy all of a kind
- **What and where.** The table in Assessment §1.
- **Why.** A copied `Spectrum` shares half its data (verified dc1 §4).
- **Proposal.** Small: put the table in the documentation of `ArrayAd` and state the rule "copy construction aliases
  (as Blitz), `clone()`/`copy()` copies"; make `SpectralDomain`'s copy constructor alias like `SpectralRange`'s, or
  both deep with an aliasing move constructor. The first is cheaper and costs nothing at run time; the second is
  safer but every `Spectrum(domain, range)` construction then copies a Jacobian unless the constructor also takes
  rvalues. I would take the first before 2.0 and revisit with nanobind, which has to settle array ownership anyway.
- **muses**: none from Python (arrays are copied or read-only at the boundary).
- **When**: before 2.0 (small version).

### DC10 Remove the duplicated state-component boilerplate
- **Proposal** (small each):
  - `template<class Base, class ObservableBase = Base> class SubStateVectorArray`, with `SubStateVectorArray2` a
    deprecated alias. Check the export key of `SubStateVectorArrayObservationSv` so archives keep reading.
  - Implement `add_observer`/`remove_observer` once in `Observable<T>` for the 27 classes where T is the class
    itself (a `dynamic_cast<T&>(*this)`, or a CRTP layer); keep the pure virtual only for the event-stream uses.
  - Remove the no-argument `notify_add()`/`notify_remove()` (no overrider outside the test).
  - `remove_observer`/`clear_observers` release the reference taken by `add_observer_and_keep_reference` (today the
    observer stays alive until the `Observable` dies: verified dc5).
  - `FluorescenceEffect` and `IlsGrating` use `init()` like their siblings.
- **Breaks the API**: only the removed overloads. **muses**: none found.
- **When**: only if cheap; the first and fourth before 2.0.

### DC11 Names and units the types don't carry
- **Proposal.** In the break window, pick one name for the band index and its count (the newer code says
  `sensor_index`; `num_channels()` is the odd one beside `number_spectrometer()`, `number_layer()`,
  `number_species()`), and make `AbsorberVmr::volume_mixing_ratio` take a pressure with its unit like `Temperature`
  and `Altitude`. Leave `double wn` (30 signatures in the hot path) but say "cm^-1" in one place that the
  signatures point to. Medium, mechanical; breaks every director that overrides these.
- **muses**: its `ForwardModel`, `Observation`, `SpectralWindow`, `SpectrumSampling` subclasses override the
  renamed virtuals (about ten classes).
- **When**: before 2.0 or never.

### DC12 Layering clean-ups
- Remove `#include "pressure.h"` from `state_mapping.h` and `#include "spectrum_effect.h"` from `state_vector.cc`;
  forward-declare `RelativeHumidity` in the two aerosol interfaces (or move it to Interface); move the non-SWIG
  serialization core out of `swig_rules/lib` into `lib/Support` before the nanobind phase starts.
- Small, no API change. **When**: before 2.0 for the includes; the move at the start of the nanobind phase.

### DC13 Shape
- `Output`/`OutputHdf` are used only from Lua and Heritage (searched C++, `.i`, the Python package, Lua, tests,
  muses): candidates for `Heritage`, the maintainer to name. For keeping: the Lua configuration still builds its
  output with them. For moving: nothing in the active code or downstream registers an output.
- `subobject_list()`: either put it on one base (`GenericObject` or a small `HasSubobjects`) and derive it from the
  serialization walk, or keep it and say in `AGENTS.md` that a class holding sub-objects must list them. Later.
- **When**: only if cheap.

## Not worth changing

- **Blitz aliasing through const references.** Wrong, in that `const` means little, but it is Blitz's rule, the code
  base is written to it, and Python is already protected. Returning copies would cost in the hot path.
- **`boost::shared_ptr` (3271 uses), `boost::function`/`bind`/`optional`.** Tied to Boost.Serialization and SWIG;
  the nanobind phase decides.
- **Virtual inheritance and two-phase `init()`.** It exists because every interface is at once `Printable`,
  `StateVectorObserver` and `Observable`, and it is explained where it bites. Removing it is a redesign with no user
  benefit; DC5 b and DC10 remove the avoidable part.
- **`AutoDerivative` and the unit types deriving from `Printable`/`GenericObject`** (72 and 152 bytes, vtables): for
  SWIG; revisit with nanobind, measure first.
- **Run-time rather than compile-time units**, and `Unit` constants as namespace-scope `const` objects in a header
  (one set per translation unit): correct, and the cost is at load time only.
- **`print` that writes only the class name** in about a third of the classes: harmless; improve when a class is
  touched.
- **The self-`shared_ptr` with a null deleter** in `Observer` to get weak pointers: unusual, right, and documented.
- **Static timers and the logger singleton**: documented as not thread safe; nothing in the design needs threads.
- **`SpectralDomain`/`SpectralRange` as names**: the headers explain them; a rename buys nothing.
- **`ProblemState::parameters_different` with a relative tolerance of 1e-17**: in effect exact equality, which is
  what a cache key should be.
- **`RtAtmosphere`'s width**: the `…_wrt_state_vector` conveniences could be free functions, but the atmosphere
  classes and the RT code use them as they are.

## Bugs noticed in passing

1. Temperature, VMR and aerosol-extinction level classes return stale values and no derivative when their `Pressure`
   changes and they are not in the state vector (dc1 §6, dc2 §b). See DC1.
2. `StateVector::remove_observer(Obs)` uses the keep-state value of the previous call (dc1 §1).
3. `StateVector::clear_observers()` leaves `observer_claimed_size()` unchanged; an observer removed and added again
   lands past the end and leaves a hole (dc2 §a, dc1 §7).
4. `StateVector::update_state` with a vector shorter than the claimed size throws after the state vector and the
   earlier observers are updated (dc1 §7b).
5. One `StateMappingAtIndexes` in two components overwrites the first one's full state; `mapped_state` returns an
   alias of the member (dc1 §5).
6. `AutoDerivative` arithmetic on gradients of different lengths aborts in the debug build (dc5); unchecked in a
   release build (suspected).
7. `ArrayAd<double,1>()` has `number_variable() == 1`, `is_constant() == false` (dc1 §2).
8. `CostFunc::mssg` is never assigned; the solvers' `message()` branches are dead (search).
9. `NLLSSolverGSL::solve` and its siblings leak the GSL workspace and leave `status()` at `CONTINUE` when the problem
   throws (read; status verified dc3).
10. A `PressureSigma` with no covariance reports an uncertainty of 1.0; `update_state(x)` keeps an earlier
    covariance (dc4).
11. Each attached `SubStateVectorObserver` serializes the full state vector, Jacobian and covariance: 16·N² bytes
    (dc4).
12. `remove_observer` does not release an observer added with `add_observer_and_keep_reference` (dc5).
13. `GroundImpBase(const GroundImpBase&) = default` and the same in `ObservationSvImpBase` and `SampleGridImpBase`
    are deleted in effect
    (the virtual base `Observer` is not copyable; `is_copy_constructible<GroundLambertian>` is false, dc5):
    misleading, not harmful.
14. `pressure.h`: the comment of `number_level()` says "pressure_grid.rows() - 1". `sub_state_vector_array.h`:
    `init(double)` has an unused `used_t`. `sub_state_vector_proxy.cc`: the second `values_len +=` does nothing.
15. Suspected, not run: after a GSL solve that ends `STALLED`, the problem's parameters (which
    `record_accepted_point` stores) may be a rejected trial point rather than GSL's `s->x`
    (`nlls_solver_gsl.cc:93-143`).

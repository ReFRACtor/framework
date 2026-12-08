# ReFRACtor framework: architecture and API review for 2.0 (2026-12-07)

Asked by the maintainer on 2026-12-07: review the modernization plan; look at what geocal missed at first and
found later; "going to 2.0, we can break the existing API and want to take full advantage of that"; is the
architecture sound, are the abstractions right, are there fat interfaces and how should they be broken up; how
did geocal change its API; how does refractor-muses use framework; update the plan.

This note holds the evidence and **the list of decisions for the maintainer (§4)**. The plan
(`modernization_plan.md`) holds the steps: Phase FD, the FT and F5 additions, §3.3, §9, §12 (Q34 to Q41), §13.10.
**Nothing here is decided except where the last column of §4 says so.** Each row of §4 is a proposal with a
recommendation; the plan's steps that carry them out say "if the maintainer agrees". Ruled on so far: DR1
(2026-12-07: `clone()` is removed).

## 1. Verdict

**The architecture is sound and the 2026-11-10 evaluation's "nothing calls for a redesign" stands.** Small
interfaces with an `ImpBase` that adds the state plumbing, a state vector that pushes to observers, auto
derivatives and units used throughout: eight reviewers found this consistently applied, and refractor-muses
leans on exactly these parts. Most interfaces are thin (one to three pure virtuals).

**But the plan as written carries all of the 1.x API through the conversion unchanged, and that is where it
falls short of what a 2.0 allows.** Four things should change, in this order of value:

1. **Don't convert what nobody uses.** Beyond FT2's list: the component `clone()` family (40 pure virtual
   declarations, about 120 implementations, no production caller, and wrong in at least seven places), two
   dead layers of the solver hierarchy, a second solver stack, observer plumbing that ends in no observer,
   about ten dead classes, the executor half of the Python package. Every one of these is otherwise
   formatted, linted, given `override`, converted to `std::shared_ptr`, bound by hand and tested.
2. **Narrow the few interfaces that are wider than any user.** `RadiativeTransfer` (both Python
   implementations in refractor-muses stub two of its five pure virtuals, and the forward model calls one),
   `RtAtmosphere` (three routes to the same numbers), `OpticalProperties` (19 pure virtuals with one
   implementation), `ForwardModel` (one pure virtual with no caller, one that exists for two-phase
   construction), `ModelMeasure` (25 virtuals, 5 overridden).
3. **Make explicit the protocols a caller now has to get right by hand.** The layout of the state vector is a
   side effect of the order of `add_observer` calls; refractor-muses writes the vector's internal counter to
   place an object. A component that was never attached is silently constant. A `StateMapping` keeps state
   between two calls. Derivatives exist only after an `update_state(state)` that changes nothing.
4. **Fix the value types at the Python boundary before their behaviour becomes the 2.0 contract**: copies
   that lose data, indexing that reads outside the array, no equality, enums as bare integers, 877 names in
   the package of which 110 are leaks.

**One structural question is left open on purpose (§3.7):** whether the state held by a component should be a
member (a parameter block) instead of a base class (the `SubStateVectorArray<Base>` mixin). It would remove the
virtual-inheritance diamonds, the two-phase `init()` and the hardest binding shapes, and it is the only change
here that touches every state-holding class. Recommended: try both forms on a throwaway branch at the start
of Phase FD (its step FD0, a slice of the F5 rehearsal brought forward) and decide there.

**What geocal's experience adds:** its largest API change (results returned, not written through arguments)
was not planned, was found by a review after its last phase, and cost a second pass over bindings and tests.
Its second fresh review, with design reviewers and verifiers, found 188 more items three days after the first
found 60. So the design decisions belong before the conversion, and a review needs a verifier.

## 2. How this was made, and how far to trust it

Eight read-only reviewers (sub-agents on the stronger model), each with a written brief and one area, none
building anything. Their reports are saved unedited in `design_review_2026_12/`:

| Report | Area |
|---|---|
| `geocal_late_findings.md` | What geocal's phases missed and its later reviews found, checked against this plan |
| `geocal_api_changes.md` | How geocal changed its API for 2.0, what it rejected, how it recorded the changes |
| `atmosphere.md` | `RtAtmosphere`, `Absorber`, `Aerosol`, `Pressure`, `Temperature`, `Ground`, `OpticalProperties` and their implementations |
| `forward_model_rt_instrument.md` | `ForwardModel`, the `RadiativeTransfer` hierarchy, `Instrument`, `Ils`, `SampleGrid`, `Level1b`, `Observation`, spectrum effects |
| `state_observer_solver.md` | `StateVector`, observers, the `SubStateVectorArray` mixin, `StateMapping`, the solver and cost function hierarchy |
| `support_and_conventions.md` | Units, spectra, auto derivatives, and the conventions across `lib/` (output arguments, enums, constructors, names, errors) |
| `python_package.md` | `python/refractor/framework`: who uses what, the factory design, the namespace |
| `muses_usage.md` | refractor-muses from its source repository (`../refractor-muses`, branch `maap_work`, `7ea4414f`) |

**There was no separate verifier pass**, and geocal's review shows what that is worth: of ten findings its
reviewers rated high, two stayed high after verification, and about thirty claims were wrong, four of them the
key fact of a recommendation. So the lead session checked the key fact of each recommendation below. In §4,
**R** means the lead ran it, **G** that the lead read the code or repeated the grep, **—** that it is the
reviewer's claim only. Where a report and this note differ, this note wins. Each step of Phase FD begins with
its own "Before starting" check (plan §4), which is where the unchecked claims get checked.

Run by the lead (`script/bug_hunt/matrix_close_probe.cc`, `value_type_probe.py`): the test comparison macro on
NaN, empty and mismatched arrays; the value type probes of §5. Read or grepped by the lead: the five pure
virtuals of `RadiativeTransfer` and their callers; the refractor-muses stubs; every non-test `clone()` call;
the seven `clone()` defects; `observer_claimed_size`; `StateMappingAtIndexes`; the dead solver layers;
`ForwardModelSpectralGrid`; the atmosphere's unused members and cache order; which refractor-muses files use
the factory layer; the `FORCE_COPY` files.

**Not looked at:** today's OCO code and the refractor instrument repositories (not on this machine), so "no
caller" means none in framework, its Python, the Lua files under `input/`, or refractor-muses; performance;
anything that needs a build. (Corrected the same day: an old checkout of OCO's `level_2` *is* on this machine,
`../Level2`, at 2015-06-09. It was read for `clone()` only, §3.2a.)

## 3. What the reviews found

### 3.1 Sound: leave alone

* The bottom layer of the atmosphere: `Pressure`, `Temperature`, `AbsorberVmr`, `Altitude`, `Rayleigh`,
  `Ground`, `XSecTable`, each a small interface with an `ImpBase` (state plumbing, a cache, one protected
  `calc_*`). refractor-muses uses these as they are.
* `StandardForwardModel` as a twenty-line composition of RT, spectrum effects and instrument;
  `SpectralWindow`, `SpectrumSampling`, `InstrumentCorrection`, `StokesCoefficient`, the solar classes,
  `Observation`; `RadiativeTransferSingleWn` as the seam LSI, PCA and LRad compose on; the driver hierarchy.
* The observer lifetime model (weak references, registration in constructors), the slice bookkeeping of
  `SubStateVectorObserver`, `StateMappingComposite` and `StateMappingBasisMatrix`.
* `MaxAPosteriori`, `ModelMeasureStandard`, `NLLSMaxAPosteriori` as the retrieval core ("evaluate at x, then
  ask"), `IterativeSolver` as an observable with its accepted points, `NLLSSolverLM`.
* `Unit`'s run-time dimensional analysis, `ArrayAd`'s value and Jacobian layout, the
  `SpectralDomain`/`SpectralRange`/`Spectrum` trio, and their Python names.
* Conventions that needed no change: 4 base defaults that throw in the whole library (geocal's problem is
  small here), no `delete`, no `getenv`, one namespace, little global state, size checks with good messages in
  the Implementation constructors (9 of 9 sampled), `dynamic_pointer_cast` used for Lua glue and typed driver
  access with a few exceptions (§3.3).
* `Level1b`: 13 pure virtuals, but its consumers are four configuration-time classes and refractor-muses goes
  around it. A split would touch about 40 creator call sites for little. Leave.

### 3.2 Code that 2.0 need not carry

FT2's triage table already has the dead Fortran, `RadiantDriver`, `atmosphere_legacy`, the OCO-era solver
families as a question, the `bin/` programs. The reviewers add (§4, group A):

* **`clone()` on components.** 40 pure virtual declarations and about 120 implementations. Every non-test
  call in `lib/` is inside another `clone()` body; framework's Python has one call, in a test; refractor-muses
  writes nine `def clone` because the base is pure virtual and calls none; no Lua file under `input/` calls
  it. The copies are not the same kind (deep in `AbsorberAbsco`, shallow in `AbsorberXSec`,
  `RayleighBodhaine`, `RelativeHumidity`), lose the sharing of the original (a cloned `AtmosphereStandard`
  has five or more `Pressure` objects where the original has one), and are wrong in seven places (bug 21).
  refractor-muses copies objects with `copy.deepcopy`, which goes through serialization and keeps sharing.
  (The value types' `clone()`, on `SpectralDomain`, `SpectralRange` and `Spectrum`, has callers and stays.)
  §3.2a has where it came from and what removing it takes.
* **Solver hierarchy.** `CostFuncState` and `CostFuncDiffState` have no deriver; `message_t` is never set and
  five solver branches test it; about a dozen methods of `CostFunc`, `NLLSProblem` and `ModelMeasure` have no
  caller outside their class; `MaxLikelihood` and `NLLSMaxLikelihood` serve test problems only.
* **The Connor chain** (`ConnorSolver`, `ConnorSolverState`, `CostFunction`, `ConnorCostFunction`,
  `ConnorIterationLog`) is a second solver stack beside `IterativeSolver`; `ConnorSolverMAP` is the same
  algorithm on the newer one; `ErrorAnalysis` has five `if (solver) ... else` branches to serve both; the
  Python creator for the old one cannot work (`retrieval.py:332-350`). FT2's D2 asks the same question; this
  is the evidence.
* **Forward model, RT, instrument:** `ForwardModel::spectral_domain_type_preference` (pure, no caller, no
  Python subclass defines it); the `Dispersion` alias and its files; two `high_res_extension` setters;
  `IlsImpBase::band_name`; `NoiseModel` and its two classes; `Level1bInfo`; `LRadRtFixedStokesCoefficient`;
  `rt_driver_compare`, `rt_driver_scenario` (not built).
* **Observer plumbing that ends in no observer:** nothing is an `Observer<Instrument>`, so the chain
  `SampleGrid` → `Ils` → `Instrument` notifies nobody; the `NamedSpectrum` vector notification of
  `RadiativeTransferFixedStokesCoefficient` likewise. About 18 fewer template instances to bind.
* **Atmosphere:** `OpticalPropertiesWrtInput` (tests only), `state_used()` (pure, no caller), two of the
  three `*_wrt_state_vector` functions, `AtmosphereStandard`'s `rh` and `constant` (stored, serialized,
  cloned and printed, used in no calculation; refractor-muses builds a `RelativeHumidity` only to pass it).
* **Support:** `fp_type_index.h`, `fstream_compress`, `closest_point.h`, `ascii_table_file` (no user outside
  tests: the plan's F6 Tier C and review pass 1 both name it), `generic_object_map`, the `float` unit types
  (OSS only).
* **Python package:** `executor/strategy_executor.py`, `configuration_interface.py`, `testing.py`, all of
  `output/`, `plot.py`, `safe_matplotlib_import.py` (about 1,350 lines; reached only by `bin/run_rf_config.py`
  or by nothing). **refractor-muses' live code uses none of the factory, creator, config or executor layer**:
  every use is in its `omi/config/` (13 files, 980 lines, excluded from its mypy, imported by nothing, two
  tests). FT2's row A15 ("the configuration layer downstream code is written against") is wrong in that
  sense. What the layer cannot lose: the generator scripts of the eight `.bin.gz` fixtures that 30 C++ test
  files load. 47 of the 139 creators are referenced by neither (a candidate list, by grep).
* **MUSES code inside framework:** `muses_osp.py`, `config/muses_simulation.py`, `creator/muses.py`,
  `creator/gmao.py`, `input/gmao.py` (about 1,400 lines) serve only `omi/config`. The plan already deletes
  the GMAO part.

### 3.2a `clone()`: where it came from, who uses it, what removing it takes

Asked by the maintainer the same day ("I believe this was from way back with the OCO-3 lua configuration
files ... Are there any consumers of clone? Should this just go away?"). Checked by the lead, on the tree and
on the old OCO checkout `../Level2` (`level_2` at 2015-06-09), not taken from a reviewer.

**Where it came from.** It is older than this repository's history (it is in the first commit, `807d312e`,
the 2015 import from RtRetrievalFramework). In OCO's tree of 2015 no `.lua` file calls it and luabind doesn't
export it. Its consumer was the output registration classes the Lua configuration created,
`lib/RegisterOutput/*_output.cc` (about twenty): each `register_output_apriori` cloned its object to keep a
copy frozen at the a priori state, so those values could be written to the output file after the retrieval
had moved the state vector (`boost::shared_ptr<Pressure> pfreeze = p->clone();` in `pressure_output.cc`).
That is the "frozen" object the comment in `pressure.h` still describes. The clones took arguments then
(`clone(pressure_clone)`, `clone(pressure_clone, temperature_clone, alt_clone)`), which is how a cloned
atmosphere kept one shared pressure. **The `RegisterOutput` classes left framework on 2019-05-20** (`31c2c55b`,
`f0636cae`), and the argument-taking overloads are gone. Since then the function has had no consumer here and
has been written for every new class anyway, because the bases declare it pure virtual (`PcloudDirect` in
2026-02, `GroundRossLi` in 2026-11).

**Who calls it today.**

| Where | Calls | What for |
|---|---|---|
| `lib/`, not tests | 44, every one inside another `clone()` body | A clone cloning its children. (Four more `.clone()` calls are the value types', `SpectralRange` and `SpectralDomain`.) |
| C++ tests | 47 in 7 files: `atmosphere_standard_test.cc` 29, `pca_rt_test.cc` 7, `first_order_rt_test.cc` 7, and one each in `ground_ross_li_test.cc`, `fluorescence_effect_test.cc`, `altitude_hydrostatic_test.cc`, `atmosphere_fixture.cc` | A test's own copy of the fixture's atmosphere, and variants of it (no aerosol, zero extinction) |
| Lua | None: no registration block exports `clone`, and none of the 13 `.lua` files names it | — |
| framework's Python | One call (`python/test/ground_ross_li_test.py:63`). Three `def clone` (two directors, one test), one of them wrong since it was written (`director/spectral_fit.py:58`: three arguments to a four-argument constructor) | — |
| refractor-muses | No call. Nine `def clone` (eight under `python/`, one in `tests/`), written because the base is pure virtual; one of them is `return copy.deepcopy(self)`. It copies with `copy.deepcopy` (126 uses) | — |
| SWIG | 106 lines in 101 `.i` files | — |

**What it costs to keep.** 40 pure virtual declarations and 123 implementations (52 in `.cc` files, 71 inline)
go through every phase; every trampoline gets an entry and every Python subclass a method nobody calls. And it
does not do what its comment says: three implementations are shallow (the "frozen" `AbsorberXSec` and
`RayleighBodhaine` hold the live pressure and temperature), five apply the state mapping twice, the
atmosphere's drops the surface temperature and un-shares the pressure (bug 21).

**What removing it takes.**

1. The 47 test calls. The configuration fixture reads its whole configuration from the archive for each test
   case (`serialized_configuration_fixture.cc:23`), so `AtmosphereFixture`'s clone of `config_atmosphere` is a
   copy of a copy and can go. The variants are built from a serialization copy
   (`serialize_read_binary<T>(serialize_write_binary(obj))`, which 35 test files use already); that copy
   keeps one shared `Pressure`, which the cloned parts the tests assemble today do not.
2. **One trap.** `SubStateVectorObserver` serializes `pstart`, and `notify_add` throws when it isn't -1 ("can
   only be attached to one state vector"). So a serialization copy of an attached object is not the detached
   object `clone()` promised: it can't be attached to a second state vector as the tests do now. Copy the
   object together with its state vector (the copy is then attached to the copied vector, which is what the
   tests want), or give the copy helper a release step. DR21's explicit attach and release is the clean form.
3. The value types' `clone()` stays. `StateMapping::clone` goes with the rest: its only callers are the
   component clones.
4. If OCO's code is ever brought onto framework 2.0, its output classes need their frozen a priori copy
   again. A serialization copy made at registration is that copy, with the sharing kept.
5. New classes keep arriving from JPL's `master` with a `clone()`. Until F1 puts `override` everywhere, one
   that arrives after the base lost its declaration compiles as dead code; say so to James McDuffie.

**Recommendation: remove it (DR1).** Decide now, so FT3 writes no "a clone equals the original" test; delete in
F1 step 2b as the plan has it, or earlier as its own step, since nothing in F0 is needed for it and no
archive changes.

**Decided by the maintainer, 2026-12-07: remove it** (plan §0). When was offered both ways and not chosen, so
it is done in F1 step 2b, which has the order of the work.

### 3.3 Interfaces wider than their users

* **`RadiativeTransfer`** has five pure virtuals: `number_stokes`, `number_spectrometer`, `reflectance`,
  `stokes`, `stokes_and_jacobian`. The forward model calls `reflectance` and nothing else
  (`standard_forward_model.cc:75`); `stokes` is called only by the RTs that compose other RTs, through a
  `RadiativeTransferFixedStokesCoefficient` pointer (`l_rad_rt.cc:630,644`). Both Python RTs in refractor-muses
  raise `NotImplementedError` for `stokes` and `stokes_and_jacobian`, define neither count, and use none of
  the state plumbing of `RadiativeTransferImpBase`, which has no C++ deriver. `reflectance_ptr` exists only
  to get a `Spectrum` back through a SWIG director. And what `reflectance` returns for a thermal or OSS model
  is a radiance: refractor-muses says so in a comment and invents `Unit("mixed_units")` to combine the two.
* **`ForwardModel`**: `setup_grid()` only allocates a holder of three pointers and must be called after the
  constructor (three "setup_grid needs to be called" throws; `pass` in one refractor-muses class).
* **`RtAtmosphere`**: 11 pure and 7 defaulted virtuals, one production implementation. The solvers reach the
  same numbers by three routes (`optical_properties()`, the three `*_wrt_rt` functions which forward to it,
  the `*_wrt_state_vector` ones), each with its own cache; every solver has
  `if (Opt_prop) ... else atm->*_wrt_rt(...)` twice (`spurr_rt.cc:140, 202, 389, 434`). Four clients need the
  concrete class anyway: `PCARt`, `ChapmanBoaRT` and `RamanSiorisEffect` take `AtmosphereStandard`, `LsiRt`
  casts to it; `FluorescenceEffect` casts for a function that is on the interface, `ErrorAnalysis` for a
  member it never uses.
* **`OpticalProperties`**: 19 pure virtuals, all implemented once, in `OpticalPropertiesImpBase`; the leaves
  override three; callers fall in disjoint groups; seven accessors have no outside caller; the chain rule
  from intermediate to state-vector Jacobians is written by hand in four places.
* **`Absorber`**: two density functions that serve one C++ caller, and which the two implementations compute
  by different formulas; refractor-muses subclasses the concrete `AbsorberXSec` with a dummy cross-section
  table to implement one function.
* **`ModelMeasure`** (25 virtuals; implementers override five `_eval` functions and `parameters`),
  `CostFunc`/`CostFuncDiff` (11 each), `IterativeSolverDer` (a layer with one deriver).
* **`Aerosol`**: four downcasts to `AerosolOptical`, for one number LSI and PCA need. Low priority:
  refractor-muses uses no aerosol.
* **`ForwardModelSpectralGrid`**: a director with no virtual grid function (bug 22).

Not too wide but too narrow, for the record: refractor-muses' `MusesObservation` adds about 35 members to the
three of `Observation`. That is its own design (py-retrieve's observation), not a gap to fill here.

### 3.4 Protocols a caller has to get right by hand

* **Where an object sits in the state vector** is decided by when `add_observer` was called
  (`sub_state_vector_observer.h:59-65`). `AtmosphereStandard::attach_children_to_sv` reproduces "the historic
  order" by hand; Lua needed 13 overloads. refractor-muses knows each element's offset, so it saves
  `observer_claimed_size`, sets it to the offset it wants, attaches, and restores it
  (`muses/current_state.py:663-670`, from about 20 creator blocks). The counter is never reduced on remove.
* **An object that was never attached** stays constant with a zero Jacobian, and nothing checks.
  refractor-muses needs `fm_sv.add_observer(atm)` by hand.
* **Derivatives exist only after an update**: `fm_sv.update_state(fm_sv.state)` with the comment "Initialize
  jacobians", five times in refractor-muses.
* **`StateMapping` keeps state between calls.** `mapped_state(z)` isn't given the full values, so
  `StateMappingAtIndexes` captures them in a `mutable` member during `retrieval_state()`, and
  refractor-muses' own mapping does the same. So a mapping can't be shared between components, and
  `MaxAPosterioriSqrtConstraint` calls `retrieval_state(zeros)` to learn a size, which resets that state.
  framework's Python says "maps have side effects" (`retrieval.py:270`). From Python a mapping takes only an
  `ArrayAd` (a comment repeated eight times in refractor-muses' `retrieval_array.py`), and its kind is tested
  by `mp.name == "linear"`.
* **Two invalidation channels** (typed `Observer<T>` and `CacheInvalidatedObserver`): `AtmosphereStandard`
  registers on its absorber and aerosol through both; four `ImpBase` classes hand-roll a `cache_stale` flag
  beside `CalculationCache`; 23 of about 40 `notify_update` handlers ignore their argument.
* **The current point is held four times** (`NLLSProblemScaled`, `NLLSProblemState`, `ModelState`,
  `StateVector`); `ModelMeasureStandard` skips the state vector update when x equals its cached copy, and
  nothing clears that copy when the state vector is updated directly.
* **Two-phase construction**: `init()` in place of constructors in every state-holding class (forced by the
  virtual bases, `sub_state_vector_array.h:19-37`), and `ForwardModel::setup_grid()`.
* **Long positional constructors**: 37 with eight or more parameters, `PCARt` 15, `LidortRt` 12 with four
  `bool` in a row, `VlidortRt` with `nstokes` inserted before them. SWIG has no keyword arguments, so
  refractor-muses passes all of them by position; no `rf.` call there uses a keyword.

### 3.5 Value types and the Python surface

Run on the installed SWIG build (`value_type_probe.py`):

* `ArrayAd`: `a[-1]` and `a2[5, 5]` on a 2x2 read outside the array; a value of 3 with a 5x2 Jacobian is
  accepted (bugs 16, 17).
* `SpectralRange.copy()` loses the uncertainty; a wrong-size uncertainty is accepted (bugs 18, 19). The
  C++ copy rule differs per type and between copy construction and assignment on the same type
  (`SpectralDomain`: deep data, shallow sample index; `SpectralRange`: shallow copy, deep assignment;
  `ArrayWithUnit` deep, `ArrayAdWithUnit` a reference).
* `DoubleWithUnit(1, "m") == DoubleWithUnit(1, "m")` is `False`; `d * 2` is a `TypeError`;
  `str(DoubleWithUnit(1, "m"))` is `'1 mh'` (the `"blah"` seed, already in F0 step 9).
* Enums are `int` (`pressure_grid(7)` is accepted); `int surface_type` in 18 signatures beside an existing
  `SpurrBrdfType`; no `enum class`.
* One exception type for 449 throw sites, with the backtrace inside the message.
* The same index has three parameter names: `spec_index` 220 declarations, `sensor_index` 36,
  `chan_index`; and the same count two (`num_channels`, `number_spectrometer`). refractor-muses says
  `sensor_index` (about 400 times).
* A third of the parameters are capitalized (`Spec_index`, `Value_units`) and two thirds not, mixed inside
  one constructor. Under nanobind these become keyword names (plan §6.9).
* 635 `%python_attribute` properties against about 183 zero-argument const functions left as methods, with
  no rule.

### 3.6 The Python package

* `refractor.framework` has **877 names**: 717 from the bindings, 50 defined in Python, and 110 leaks
  (`rf.np`, `rf.os`, `rf.plt`, `rf.netCDF4`, `rf.rf`, `rf.str`, submodules under bare names). No `__all__`, no
  `__version__`. A warm import takes 0.8 s, half of it matplotlib, scipy and netCDF4, and with `DISPLAY`
  unset it sets the caller's matplotlib backend.
* The factory layer works but has hidden global state (module-level `subscribed_observers`, singleton
  stores), says itself that creation order matters, takes a missing key silently from whatever an earlier
  creator left, raises a `ParamError` that derives from `BaseException`, and tests types by a regular
  expression over `str(type(value))`, which depends on SWIG's names. refractor-muses replaced it with typed
  `@cached_property` creators and gives its reasons in a docstring.
* refractor-muses keeps its own stub package for framework (`stubs/refractor-framework-type-stubs`, 21,375
  lines of `mypy stubgen` output importing `refractor.framework_swig.*`). By PEP 561 a stub-only package is
  found before the stubs framework will ship, so it has to go when framework ships stubs.
* What refractor-muses' live code takes from the Python layer: `rf.director.OSSForwardModel` (tropomi),
  `rf.cross_section_filenames`, `rf.cross_section_file_conversion_factors`, `rf.PythonFpLogger`,
  `rf.conversion`, the `rf.ArrayWithUnit` factory.

### 3.7 The one structural question: the state mixin

`SubStateVectorArray<Base>` gives a class its coefficients, mapping and covariance by being its base, with
`virtual public Base, virtual public SubStateVectorObserver`. It works, and the skeleton has a binding sample
for it. Its costs:

* the "most derived class calls the virtual base's constructor" rule, hence `init()` and no real constructors
  in about 40 classes;
* 23 interfaces are `StateVectorObserver`s whether or not an implementation holds state;
* `GenericState`, `SubStateVectorArray2` (a 155-line copy differing in one line) and `SubStateVectorProxy`
  each exist to get round a limit of the mixin;
* the three hardest binding shapes in §6.4 of the plan (a class template with virtuals as a director, a
  director deep in a virtual diamond, the `%sub_state_virtual_func` expansion in 15 files);
* under nanobind a class whose bound base is reached only through a virtual base is not an instance of it:
  `isinstance(PressureSigma(...), rf.Pressure)` would be `False` (plan §6.3; the stubs record the base);
* refractor-muses found two interfaces too heavy to implement because of it ("a bit involved, with no real
  advantage", `muses/vmr_modify.py:6-9`) and constructs stateless observations with an empty array.

The alternative is a held `ParameterBlock` (coefficients, mapping, covariance, a name function, an update
callback) that is itself the observer; an `ImpBase` owns one, or two. Interfaces lose their virtual bases
except `GenericObject`; a Python class holds a block.

It touches every state-holding class and every archive (so the `.bin.gz` fixtures are regenerated, which only
works while the old bindings do), and six refractor-muses subclasses. **Recommended: not decided on paper.**
The F5 rehearsal runs on a throwaway branch and has to bind these shapes anyway; bring a slice of it forward
to the start of Phase FD (plan step FD0): `Pressure` with `PressureSigma`, `GenericState` and one Python
subclass, written and bound in both forms, with the lines and the binding hand work counted, and bring the
two to the maintainer (Q36). The lean: keep the mixin unless the prototype shows the change is contained;
but look, because after 2.0 the next chance is a 3.0. If it is taken it is the first step of Phase FD,
before the pointer conversion. Independent of that, merge `SubStateVectorArray2` into `SubStateVectorArray`
(DR23).

## 4. Decisions for the maintainer

"When": **FT2** means decided at the FT2 sitting and carried out in F1 step 2b (so FT3 to FT7 write no test for
it); **FD** is the new phase after review pass 1, C++ changes with the SWIG bindings and every Python test
still working; **F5** means in the binding files as they are written; **F5.12** is F5 step 12.
"Rec.": do, consider (worth doing, needs the maintainer's knowledge or a measurement), leave.
"muses": what refractor-muses changes. "Chk": R run by the lead, G read or grepped by the lead, — the
reviewer's claim.

### A. Delete, so it is never converted

| # | Item | Rec. | When | Size here | muses | Chk | Maintainer |
|---|---|---|---|---|---|---|---|
| DR1 | Component `clone()` (40 pure declarations, about 120 implementations); one `deep_copy()` through serialization in its place. The value types' `clone()` stays | do | FT2 | 40 headers, about 60 `.cc`, 40 `.i`, 7 test files | 9 `def clone` become unneeded (harmless if left) | G (§3.2a) | **Do** (2026-12-07): removed, in F1 step 2b |
| DR2 | Dead solver layers: `CostFuncState`, `CostFuncDiffState`, `message_t` and the five branches on it, the uncalled methods (`state_observer_solver.md` §5), `MaxLikelihood`/`NLLSMaxLikelihood` out of the library with the test problems (FT2 C4) | do | FT2 | about 12 files | none | G (the two classes), — (the methods) | **Leave** (2026-12-07): "we want the entire solver framework included, this is for future solvers we may want to explore. It isn't used now, but we want the structure in place." The layers, `MaxLikelihood` and the test problems stay where they are; the GSL solvers stay ("very useful for testing") |
| DR3 | The Connor chain: keep `ConnorSolverMAP`, delete `ConnorSolver`, `ConnorSolverState`, `CostFunction`, `ConnorCostFunction`, `ConnorIterationLog`, `ErrorAnalysis`'s first constructor, the `LegacyConnorSolver` creator. Same question as FT2 D2 | consider (OCO) | FT2 | about 15 files; the Lua full test's expected values are tied to it | none | — | **Leave: keep the Connor solver, maintained** (2026-12-07): it is the solver OCO used and is wanted for backwards compatibility with OCO. It may be moved to a directory for old code (which one is asked). So A10 of the triage table applies: it gets tests. **Its Python creator (`LegacyConnorSolver`) is fixed, tested and moves to the `heritage` subpackage with it** (maintainer, the same day) |
| DR4 | Forward model and instrument: `spectral_domain_type_preference`, the `Dispersion` alias and files, both `high_res_extension` setters, `IlsImpBase::band_name`, `NoiseModel` and its classes, `Level1bInfo`, `LRadRtFixedStokesCoefficient`, `rt_driver_compare`/`_scenario` | do | FT2 | about 20 files | **one line** (corrected at the sitting, 2026-12-07, by grep): `tests/refwrapper_lite/simulation.py:396` calls the `Ils` setter on an `IdentityIls`, to give the extension its units; the reviewer had none. No muses class defines the first | G (the first; the muses grep for the rest of the row, which found the one line), — | **Ruled item by item, 2026-12-07** (each item described and its users checked by grep, a sonnet sub-agent: `spectral_domain_type_preference`, the `Dispersion` alias, `IlsImpBase::band_name` and `rt_driver_compare`/`_scenario` have no user; `NoiseModel`, `Level1bInfo` and `LRadRtFixedStokesCoefficient` have their own tests only; the `Ils` setter has the one muses line). **`spectral_domain_type_preference`: delete, with a fix**: the native type is on every `SpectralDomain` (`type_preference()`), and a forward model gives one out (`spectral_domain(i)`, the result of `radiance()`), but for a band with no sample in the window `ForwardModelSpectralGrid::low_resolution_grid` returns an empty domain in the default unit (wavenumber) whatever the instrument's is; the empty domain gets the instrument's unit in the same step, with a test. **The `Dispersion` alias: delete.** **Both `high_res_extension` setters: delete**, with `IdentityIls` given a units argument first (it hard-codes 0 nm, which is why the one muses line calls the setter); the muses line becomes the constructor call (§9). **`IlsImpBase::band_name` and `hdf_band_name`: delete** (the members have no way to be set; left behind by `59b8de34`, 2018, which took the names off `Ils`); the serialized members go, so `omi_underlying_forward_model.xml` is regenerated in F1 step 2b. **`NoiseModel`, `BadSampleNoiseModel`, `SpectrallyResolvedNoise`: keep all** (so the third, which no CMake list has and whose test includes a header that doesn't exist, is brought into the build with a working test: triage B1 is not a delete). **`Level1bInfo`: to `Heritage`**, with `ExampleLevel1bInfo` and their tests (written 2019-01-30 to 02-06 by Sebastian Val, "sval"; no second implementer since; probably dead, but small, and kept in case he returns to it). **`LRadRtFixedStokesCoefficient`: keep** (written on purpose in 2022, with tests; the way to put the LRad correction on a fixed-Stokes RT). **`rt_driver_compare`, `rt_driver_scenario`: delete** (ruled in round 6, 2026-12-07): they would not compile as written (four errors by reading) and his `thermal_jacobian_check.h`, the VLIDORT against LIDORT consistency test and the multi-view tests do the job; James McDuffie is told. **DR4 is ruled.** |
| DR5 | Atmosphere: `OpticalPropertiesWrtInput`, `state_used()`, `reset_timer`, two unused `*_wrt_state_vector`, `AtmosphereStandard`'s `rh` and `constant`. `AbsorberAbsco`'s reporting methods (`xgas`, `average_vmr`, the pressure weighting functions): ask, they look like OCO output | do; the last: ask | FT2 | about 10 files; the fixtures' archives change | one constructor call loses an argument | G (`rh`, `constant`), — | The last part ruled 2026-12-07: **keep** `AbsorberAbsco`'s reporting methods. **`AtmosphereStandard`'s `rh` and `constant`: keep** (2026-12-07): relative humidity isn't used now, but some ABSCO tables depend on it; `constant` is there to support other planets (a small amount of Venus work was done for OCO). DR18's single constructor, if taken, keeps both arguments. **`state_used()`: delete** (on `AbsorberVmr`, and the same-named functions of `GroundImpBase` and `ObservationSvImpBase`; no caller). **`reset_timer`: delete** (no caller; `timer_info` stays). **The two `*_wrt_state_vector` functions: deferred to DR15** (round 3): they have no caller outside tests, but two long finite-difference tests (`ssa_jac`, `phase_function_moments_jac`) check exactly them, and DR15 would move the family off the interface onto `AtmosphereStandard`, which removes most of the reason to delete. **`OpticalPropertiesWrtInput`: deferred to DR16** (round 3): it is the plain form (no change of variables), its one test is the cross-check of `OpticalPropertiesWrtRt` against `AtmosphereLegacy`, and under DR16 it would be one value of the Jacobian-basis setting; in no case before `AtmosphereLegacy` goes (end of FD). **DR5 is ruled.** |
| DR6 | Support: `fp_type_index.h`, `fstream_compress`, `closest_point.h`, `ascii_table_file`, `generic_object_map`, the `float` unit types with OSS (FT2 D1), `np_to_array_ad`, python 2 and Ruby leftovers in the `.i` files | do | FT2 | about 12 files | none | G (`ascii_table_file`), — | **The `float` unit types stay** (2026-12-07): the C++ OSS classes are kept (triage D1). **The rest ruled 2026-12-07** (checked by a sonnet sub-agent). **Delete:** `fp_type_index.h` (an identical copy in `swig_rules/lib/swig_type_mapper_base.h` is the one used); `fstream_compress` (serialization has its own copies in `swig_rules/lib/serialize_function.cc`); `closest_point.i` (it binds nothing); the python 2 and Ruby leftovers in the `.i` files. **Keep:** `closest_point.h` (40 lines, used by `nonuniform_lsi_rt_test.cc`, which triage A11 adds to the build); **`ascii_table_file` as test support, out of the library and without a `.i`** (three xsec tests read their expected data with it); **`generic_object_map`, which should not have been listed**: the eight `.bin.gz` fixtures are `GenericObjectMap` archives. **`np_to_array_ad`: decided with DR31** (round 5; bug 26 is its broken caller). Bug 25 (reverse division) goes with DR31 too. **All of Ruby goes** (the maintainer, the same day; the whole tree searched, `git grep -i ruby` outside `thirdparty/`, which has none): the two scripts `support/utils/compare_hdf` and `timing_summary` (already deleted by ruling); the two `#ifdef SWIGRUBY` blocks of `lib/Support/fp_time.i` (lines 12-46 and 217-231); `find_program(RUBY_BIN ruby)` in `test/CMakeLists.txt:11` and `export RUBY=@RUBY_BIN@` in `test/ctest_wrap.sh.in:6`, which nothing reads; the comments in `printable.h` (lines 14-16, 29, 36), `fp_exception.h:28`, `swig_rules/lib/printable.h.sample` and `swig_rules/include/swig_array_inc.i:5`. The two "double free when printing in Ruby" comments sit on a workaround in `Printable` and `Exception`: F1 step 6, which rewrites both, says whether the workaround still has a reason. **DR6 is ruled.** |
| DR7 | Python package: delete `executor/strategy_executor.py`, `configuration_interface.py`, `testing.py`, `output/`, `plot.py`, `safe_matplotlib_import.py` and the `bin/` programs that drive them (FT2 D6, E). Shrink `factory/` to what the fixture generators need (about 63 creators of 139) and fix its listed defects; if `omi/config` goes, move it under `test/` and stop installing it | do (the first); consider (the second) | FT2 | about 1,350 lines, then about half the creators | none in live code | G (who uses it) | **The first half ruled 2026-12-07, not as recommended here** (checked the same day by a sonnet sub-agent: no user, but all of it loads at package import through the star-imports, and `from refractor.framework import creator` works only through `configuration_interface.py`). **Keep, in `refractor.framework.heritage`, with one end-to-end test:** `executor/strategy_executor.py`, `configuration_interface.py`, `output/`, `bin/run_rf_config.py`: the solver framework is kept (DR2, DR19), and this is the only thing in framework that drives a solver through a whole retrieval from Python; the test is also a check on F4 and F5. It needs bug 23 fixed first. **Delete:** `executor/testing.py`, `plot.py`, `safe_matplotlib_import.py`, `bin/construct_config_diagram.py`. **`bin/write_optical_properties.py`: delete**, with `input/template/optical_properties_template.nc` and `REFRACTOR_TEMPLATE_PATH`, which only it uses (the search is repeated on the day, §1 rule 14). **None of it loads at package import any more** (with DR34): the creator import gets an explicit line. `executor/config.py` is live and stays where it is. **The second half, ruled 2026-12-07 (round 6): no trimming, one rule.** A creator stays if its C++ class stays, is fixed if broken, and gets a test that it builds its object. Recounted by an opus sub-agent: 145 creators, 82 used by framework's configurations and tests, 44 referenced by nothing, **each of the 44 wrapping a C++ class that exists and was kept**; six need a fix (the four misspelt mapping names of bug 20, `LsiRt` of bug 23, `AtmosphereDictCreator` of bug 26), two set attributes on C++ objects and are fixed at F5 (bug 28), `OssForwardModel`'s is tested only in the OSS build. The 9 MUSES and GMAO creators go with DR8; the 7 others that only `omi/config` used stay under the rule |
| DR8 | MUSES code out of framework: `muses_osp.py`, `config/muses_simulation.py`, `creator/muses.py`, with the GMAO files the plan already deletes. They go to refractor-muses with `omi/config`, or are deleted with it | consider (ask James: is `omi/config` wanted?) | FT2 | 5 files, about 1,400 lines | `omi/config` (13 files, 2 tests) | G | **Delete, and `omi/config` in refractor-muses with it** (2026-12-07). The five files go from framework (`muses_osp.py`, `config/muses_simulation.py`, `creator/muses.py`, `creator/gmao.py`, `input/gmao.py`; about 1,400 lines, no user and no test here). refractor-muses has its own maintained OSP and GMAO readers. **What goes with `omi/config` there** (13 files nothing imports; a line in §9 and in the step after the framework work): its two tests, `tests/unit/config_test.py` and `tests/unit/raman_effect_test.py`; the second is a real check of `RamanSiorisEffect` against MUSES Ring output, so it is rewritten on refractor-muses' own object creator or the check is lost. With it gone, nothing outside framework uses the factory layer, the package's `test/test_support.py` loses its one user (triage C11), and DR34's re-exports for `omi/config` (`creator`, `refractor_config`, `strategy_list`, `MusesUipSimConfig`) aren't needed for refractor-muses |
| DR9 | Observer plumbing with no observer: `Ils`, `Instrument`, `IlsImpBase`, `IlsInstrument`; the `NamedSpectrum` vector notification | do | FD | 6 files, about 18 template instances; archives change | none found | — | **Ruled in parts, 2026-12-07** (both checked by grep, a sonnet sub-agent: nothing receives either notification, and nothing is stale when the dispersion changes, since no class caches the grid). **The `NamedSpectrum` vector notification: keep, with a test.** It is a "this is ready" notification: `reflectance()` pushes the I, Q, U, V spectra it has just computed, with their Jacobians, before they are combined with the Stokes coefficients and dropped; pulling `stokes()` afterwards runs the RT again. The same pattern as `StandardForwardModel`'s live single-spectrum channel. The test (FT): an observer attached, a run, the four spectra against `stokes()`. So the vector observer keeps its director. **The `SampleGrid` to `Ils` to `Instrument` chain: kept, with a test** (ruled with DR24, round 4: the row there has the reason). **DR9 is ruled: nothing of it is deleted.** |
| DR10 | Directors nobody subclasses (11 of the atmosphere's 14; `Instrument`, `InstrumentCorrection`, `IlsFunction`, `SampleGrid`, `Level1b`, `StokesCoefficientImpBase`): a rule for which classes get a trampoline. Proposed: every interface in `lib/Interface` meant to be implemented by a user, and each implementation class refractor-muses subclasses; nothing else | consider (Q37) | F5 | sizes FT3(e) and F5 step 4 | none | — | **Ruled 2026-12-07 (Q37), not as proposed here** (checked by an opus sub-agent with an AST scan of every Python subclass: 51 directors today, 19 used by refractor-muses, 4 by framework's Python, 5 by framework's tests only, 23 by nobody; `StokesCoefficientImpBase` is not a director, `Absco` is subclassed). **The rule: a trampoline for** (1) every class a Python class subclasses today; (2) **every `ImpBase`**, the base most objects were meant to use: the directors of today (`AbsorberVmrImpBase`, `AerosolExtinctionImpBase`, `AerosolPropertyImpBase`, `PressureImpBase`, `TemperatureImpBase`, `XSecTableImpBase`, `IlsImpBase`, `SampleGridImpBase`, `SpectrumEffectImpBase`, `ObservationSvImpBase`, `GenericStateImpBase`, the merged RT base) with `SubStateVectorArray<InstrumentCorrection>`, **and three new ones: `GroundImpBase`, `StokesCoefficientImpBase`, `RayleighImpBase`** (the last is called per wavenumber, so a Python one is slow: said in its documentation); not `OpticalPropertiesImpBase`, which becomes the concrete class of DR16; (3) the named extension points `StateVectorObserver` (the one base that lets an observer name its state elements), `InstrumentCorrection`, `IlsFunction`, `GasAbsorption` with `Absco`; (4) the Stokes vector observer (DR9). For `Temperature`, `AerosolExtinction` and `AerosolProperty` the `ImpBase` is the only director there is, so the usage rule alone would have made them impossible from Python. **No trampoline (13; the count was first given as 12, a miscount of the same list):** `Pressure`, `XSecTable`, `Ils`, `SampleGrid` (their `ImpBase` is the extension point; a stateless Python class uses it with an empty coefficient array), `Absorber`, `Instrument`, `Level1b` (covered by `Level1bSampleCoefficient`), `GenericObjectWithCloudHandling`, `OutputDouble`, `OutputBlitz1d`, `OutputBlitz2d`, `DirectorExample` (the rules library's sample in its place), `LuaCallback`. **Deleted:** `Observer<NamedSpectrum>` and `Observable<NamedSpectrum>` (the form by reference: no class notifies through it; the pointer form and the vector form are the live ones) |

### B. Narrow the interfaces

| # | Item | Rec. | When | Size here | muses | Chk | Maintainer |
|---|---|---|---|---|---|---|---|
| DR11 | `RadiativeTransfer` keeps `reflectance` only; `number_stokes`, `number_spectrometer`, `stokes`, `stokes_and_jacobian` move to `RadiativeTransferFixedStokesCoefficient`; `RadiativeTransferRetrievable` and `RadiativeTransferImpBase` become one base a Python class can derive from without state plumbing; `reflectance_ptr` goes. And a name for what an RT returns when it is not a reflectance (Q38) | do | FD (the base class in F5) | 6 files, 2 `.i` | 4 stub methods deleted, one base renamed | G | **Do, in two steps** (2026-12-07; checked by an opus sub-agent). **FD4:** `number_stokes`, `number_spectrometer`, `stokes`, `stokes_and_jacobian` move down to `RadiativeTransferFixedStokesCoefficient` (nothing calls them through the base; refractor-muses' two Python RTs raise in them). About 12 files and 5 `.i`, not 6 and 2. **F5:** `RadiativeTransferRetrievable` and `RadiativeTransferImpBase` become one Python-facing base and `reflectance_ptr` goes; not before, since SWIG can't return a `Spectrum` by value from a director. **Q38: the name `reflectance` stays**, its documentation says what each kind of RT returns (a reflectance for the solar RTs, a radiance for thermal and OSS, a transmittance from `ChapmanBoaRT`), and the unit labels are fixed (bug 27) |
| DR12 | `ForwardModelSpectralGrid`: the five grid functions virtual (bug 22) | do | F0 step 9 | 1 header, 1 `.i` | none (it fixes tropomi's OSS grid) | G | **Do** (2026-12-07). Bug 22 is latent, not live: no C++ code receives the Python grid today, so "it fixes tropomi's OSS grid" doesn't hold. The test checks the functions that call each other (`high_resolution_grid` calls `low_resolution_grid`, `interpolate_spectrum` calls `high_resolution_interpolated_grid`) |
| DR13 | `ForwardModel` without `setup_grid()`: `StandardForwardModel` builds its grid in the constructor; `OssForwardModel` keeps a non-virtual one | do | FD | 4 forward models, 5 `.i`, 4 tests | about 16 lines deleted | — | **Do, with a no-op kept for one release** (2026-12-07). The grid is built in the constructor (since `637b1cb8`, 2015, it is recomputed on every call, so the separate step has no reason left); the three pointer setters of `StandardForwardModel` rebuild it; `ForwardModel::setup_grid()` stays as a non-pure function that does nothing, marked deprecated, so refractor-muses' 8 calls and `config_common.lua:327` keep working, and goes in the release after; `OssForwardModel` keeps its own; the Python `OSSForwardModel` loads its training data in `__init__` |
| DR14 | `SampleGrid`: one name for the pixel grid (`sample_grid()` is pure and has no caller; all nine callers use `pixel_grid()`); `IlsFastApply` derives from `IlsImpBase` | do | FD | 12 call sites, 4 `.i` | none found | — | **Do the name only** (2026-12-07): `pixel_grid()` becomes the pure function the implementers override (`SampleGridSpectralDomain`, the Python `SpectralFitSampleGrid`), `sample_grid()` goes; no call site changes. **`IlsFastApply` is not derived from `IlsImpBase`** (four trivial members saved, and it would add the observer edge DR24 looks at) |
| DR15 | `RtAtmosphere` with one route: `number_layer`, `number_spectrometer`, `altitude`, `optical_properties`, the two blackbody functions, `ground`. The `*_wrt_rt` and `*_wrt_state_vector` functions and `column_optical_depth` leave the interface; clients that need the parts take `AtmosphereStandard` by type | do | FD | 2 implementers, about 6 caller files, 2 `.i`, two test files; time one retrieval | one line in the old wrapper | G (the branches) | **Do, moving and not deleting** (2026-12-07; checked by an opus sub-agent). The interface keeps `number_layer`, `number_spectrometer`, `altitude`, `ground`, the two blackbody functions, `optical_properties`, `timer_info`; `spurr_rt.cc`, `l_rad_rt.cc` and `radiant_driver.cc` call `optical_properties()`. **The `*_wrt_rt`, `*_wrt_state_vector` functions and `column_optical_depth` become methods of `AtmosphereStandard`** (and stay `AtmosphereLegacy`'s own until it goes), so refractor-muses changes nothing and the two finite-difference tests deferred from DR5 keep their subject. `FluorescenceEffect` takes `AtmosphereStandard`. One LIDORT band and one retrieval are timed before and after (by reading the change removes three lookups and a copy per wavenumber). **The stale `total_od_cache` and `column_od_cache` are a bug fix of their own**, probed first (the review's §5) |
| DR16 | `OpticalProperties` as one concrete class with named constructors and a Jacobian-basis enum, and one helper for the chain rule now written four times | consider (if DR15) | FD | 7 classes become 1 or 2, 7 `.i`, 4 test files; archives change | none | — | **Do the smaller version** (2026-12-07): `ImpBase` and `InitBase` become one concrete `OpticalProperties` class with a Jacobian-basis setting (`OpticalPropertiesWrtInput`, deferred from DR5, is the `Input` value of it and stays as the cross-check when `AtmosphereLegacy` goes); the LSI and PCA forms stay as thin subclasses; helpers for the chain rule, with a layout argument since the four copies index three ways. No stored archive holds an `OpticalProperties`. Timed with DR15 |
| DR17 | `Absorber`: the two density functions off the interface (an explicit provider for `RamanSiorisEffect` and the output); an `AbsorberImpBase` for what `AbsorberAbsco` and `AbsorberXSec` duplicate; `AbsorberAbsco` takes `Absco`, not `GasAbsorption` (it throws otherwise); `number_species`, `number_broadener`, `Ground::spurr_brdf_type` pure | consider; the last two: do | FD | 2 implementers, `raman_sioris.cc`, 3 `.i` | 2 subclasses rebased, the dummy tables go; its dry-air density hook needs the replacement | — | **Two parts now, two at F5** (2026-12-07). **Do in FD:** `number_species`, `number_broadener` and `Ground::spurr_brdf_type` pure; `AbsorberAbsco` takes `Absco` (a new vector template and Lua registration). **At the nanobind step, not before:** the two density functions off the interface and an `AbsorberImpBase`, since refractor-muses overrides `total_air_number_density_layer` for the Raman effect and uses `gas_number_density_layer` |
| DR18 | `AtmosphereStandard`: one constructor with optional aerosol, ground and surface temperature (six today, mirrored by six branches in the creator) | do | FD | 1 `.i`, the creator, the tests that build one | one call | — | **Do** (2026-12-07): one constructor with optional aerosol, ground and surface temperature, **keeping `rh` and `constant`** (DR5). The full constructor already accepts nulls. refractor-muses' two 8-positional calls: the argument order is kept, or they change to keywords with a line in §9 |
| DR19 | Problem and solver classes: derived quantities of `ModelMeasure` and `MaxAPosteriori` non-virtual (6 real virtuals left); `IterativeSolverDer` folded into `NLLSSolver`; `get_state`/`set_state` with seven arguments become one struct; `ModelMeasureStandard` observes its `StateVector` and drops its cached point on an outside update | do | FD | about 10 files; tests that count evaluations | none (it uses `parameters`, `residual`, `jacobian` and five accessors) | — | **Leave** (2026-12-07, with DR2: the solver framework is kept as it is, the structure for solvers to be explored later) |
| DR20 | `Aerosol`: one function for the per-particle single-scattering albedo, so LSI and PCA take `Aerosol`; the overload only `AtmosphereLegacy` calls goes | consider (low) | FD | 1 implementer, 4 callers | none | — | **Leave** (2026-12-07): the function would remove only two of the four casts (the other two are in `attach_children_to_sv` and need other accessors), and the ratio it gives is already available from the interface. The `pf_mom` overload goes with `AtmosphereLegacy` at the end of FD |

### C. The state machinery

| # | Item | Rec. | When | Size here | muses | Chk | Maintainer |
|---|---|---|---|---|---|---|---|
| DR21 | Explicit layout: `StateVector::attach(obs, start = append)` records a named block (id, start, length); `remove` releases it; `blocks()` can be asked; the `observer_claimed_size` setter goes; derivatives are seeded on attach. Then a check, at the cost function, that every state holder reachable from the forward models is attached or deliberately fixed | do | FD | `state_vector.{h,i}`, `sub_state_vector_observer.h`, `retrieval.py` | `current_state.py` gets simpler; five `update_state(state)` lines go | G | **Do the smaller version** (2026-12-07; checked by an opus sub-agent). `StateVector::attach(obs, start)` does what refractor-muses does by hand today (save the counter, write the start, attach, restore: `current_state.py:664-670`, a second copy in `current_state_uip.py`, 27 call sites); `blocks()` reports name, start and length, **computed from the observers** (no registry, no archive change), with a check for overlaps and gaps; derivatives are seeded on attach when the vector already holds a state that long; **the explicit total size stays** (refractor-muses' vector can hold elements no object consumes); the `observer_claimed_size` setter stays one release, deprecated; `add_observer` stays as the append form (framework's creators, the Lua configuration and its expected layout depend on attach order). **The "every holder is attached or fixed" check is an opt-in diagnostic, not enforced**: refractor-muses leaves holders unattached on purpose in every step, framework's creators leave excluded components unattached, `subobject_list()` doesn't reach the ILS, the dispersion, refractor-muses' Python forward models or the observations |
| DR22 | `StateMapping` without state: `mapped_state(z, x0)` with `x0` owned by the component, `retrieval_state(x0)` pure, `retrieval_size(n)`; in Python it takes numpy arrays and has a kind enum; `StateMappingBasisMatrix`'s `from_x_subset` constructors come from refractor-muses' monkeypatch into framework | do | FD (the Python side in F5) | 9 mappings, 29 + 4 call sites; one archive | 1 subclass; the wrapping in `retrieval_array.py` goes | G (the member) | **Do the smaller version** (2026-12-07): `retrieval_size(n)` (used by `MaxAPosterioriSqrtConstraint`'s constructor in place of `retrieval_state(zeros)`); `StateMappingAtIndexes::mapped_state` returns a copy (it is the one mapping of nine that keeps state between calls: a hazard, no live bug); numpy arrays accepted from Python (the eight wrappings in refractor-muses' `retrieval_array.py` become unneeded); the three `from_x_subset` classmethods refractor-muses patches onto `StateMappingBasisMatrix` move into framework. **The stateless signature `mapped_state(z, x0)` only if DR25 rewrites the mixin**: it puts an `x0` member into every state-holding class's archive, not one. `StateMapping::clone` goes with DR1 |
| DR23 | `SubStateVectorArray2` merged into `SubStateVectorArray` by a default template argument | do | FD | 2 files | none | G | **Do** (2026-12-07): mechanical; 5 files, not 2; the Python name and the archive key stay |
| DR24 | One invalidation channel: typed observers only where the argument is used; dependency edges through `CacheInvalidatedObserver`; the four hand-rolled `cache_stale` flags become `CalculationCache`; eager handlers that read the atmosphere mid-notification move to first use | do (the duplicates); consider (the rest) | FD | `AtmosphereStandard`, `AbsorberAbsco`, 4 `ImpBase`, 3 drivers | none | — | **Do, three steps in this order** (2026-12-07; checked by an opus sub-agent). (1) The four eager reads move to first use (`twostream_driver.cc:673`, `first_order_driver.cc:43`, the multi-scatter driver, `pca_rt.cc:83`: they read the atmosphere inside a notification, before the pressure has its new values). (2) Bug 29 fixed (`RamanSiorisEffect` refreshes its layer temperatures only on a pressure notification), and bug 30 looked at. (3) The three duplicate registrations in `AtmosphereStandard` dropped (absorber, aerosol and pressure are each registered through both channels); **not before (1)**: with `AbsorberXSec` the duplicate edge is what repairs the half-updated read today. With a test that changes one input and checks a value downstream (none exists). **Left alone:** the hand-written stale flags (seven, not four; cosmetic); folding the typed component observables into one channel (tied to DR25: the mixin calls `Observable<Base>`). **The `SampleGrid` to `Ils` to `Instrument` chain (from DR9): kept, with a test** (a dispersion coefficient changed through the state vector, an observer on the `Instrument` notified). It only forwards, has no hazard, and is the hook for a class that wants to know the instrument changed; deleting it would save a handful of template instances, not the 18 the review counted, since `Observable<SampleGrid>` and `Observable<InstrumentCorrection>` stay with the mixin |
| DR25 | State as a held parameter block instead of the mixin (§3.7) | decide on the prototype of FD0 (Q36) | FD, first, if taken | every state-holding class, every archive | 6 subclasses | — | **Look, cheaply first** (2026-12-07, Q36; checked by an opus sub-agent). First a sample in the skeleton with framework's real shape (`virtual public Base, virtual public SubStateVectorObserver`, a Python subclass), about a day: the rules library says never to declare a virtual base as a nanobind base, so a class virtual at every level would get no Python base (`isinstance(PressureSigma(...), rf.Pressure)` false), and the skeleton's existing sample has a non-virtual base and doesn't show it. If it binds and the loss of `isinstance` is acceptable or can be repaired, **the mixin stays** and FD0 isn't run. If not, FD0 (both forms of `Pressure`, `PressureSigma`, `GenericState` and a Python subclass) at the start of Phase FD, and the decision then. Corrected counts: 53 C++ classes derive from the mixin, refractor-muses has 9 direct Python subclasses (not 6), `init()` is in 33 files |

### D. Value types, names, and the Python surface

| # | Item | Rec. | When | Size here | muses | Chk | Maintainer |
|---|---|---|---|---|---|---|---|
| DR26 | One copy rule for the value types (a copy is deep, for construction and assignment alike), and Python `copy()` is the C++ `clone()` (bug 18) | do | FD | 5 headers, 3 `.i` | none found | R | **Do, scoped** (2026-12-07; checked by an opus sub-agent). Deep copies, for construction and assignment alike, for `SpectralDomain` (its `sindex_` too), `SpectralRange`, `Spectrum` and `NamedSpectrum`, with defaulted moves; the Python `copy()` of the four fixed (bugs 18 and 32). **`ArrayAd` and the Blitz arrays stay shallow**, documented, with a test: three `apply_effect` bodies write into the spectrum through a by-value `ArrayAd` copy and the caches return one per wavenumber. `ArrayAdWithUnit` only after a retrieval is timed. 4 `.i` files, not 3 |
| DR27 | Shapes and indexes checked where data comes in: `ArrayAd`'s constructor and element access, `SpectralRange`'s uncertainty (bugs 16, 17, 19) | do | F0 step 9 | 3 files | none (its calls are consistent) | R | **Do** (2026-12-07). The index check is in the binding (`read`, `write` and `__getitem__` are `%extend` functions of `array_ad.i`, not C++), so the C++ hot path pays nothing; the constructor checks the Jacobian's shape and still allows an empty one; `SpectralRange` checks its uncertainty's size, in the setter `data_ad` too |
| DR28 | `enum class` for the 19 enums, `SpurrBrdfType` in the 18 signatures that take `int surface_type`; bound as enums with the values also on the class, so `rf.Pressure.DECREASING_PRESSURE` still works | do | FD (C++), F5 (binding) | 19 enums, 18 signatures | 25 uses unchanged | R (they are `int` today) | **Do the smaller version** (2026-12-07). Every enum is bound as a real enum at F5, with the values also on the class (`rf.Pressure.DECREASING_PRESSURE` keeps working). In C++ `enum class` only for `SpurrBrdfType` and `log_level`, whose plain names collide, with `using enum` so the old spellings compile; `ParamIndex` and `number_base_unit` become constants. **Three of the "18 signatures" take LRad's own `BrdfType`** (COXMUNK is 2 there and 9 in `SpurrBrdfType`: `LRadDriver`'s constructor and `surface_type()`, `LRadRtBase::surface_type()`), so each signature gets its own type. Whether nanobind accepts a plain integer for an enum argument is checked in the F5 rehearsal |
| DR29 | One name per thing before names are keywords: `spec_index` → `sensor_index` in C++ by script (220 declarations against 36); binding keyword names in lower snake case by a converter rule, C++ parameter case left alone (Q39: geocal kept the C++ names); `num_channels` and `number_spectrometer` (Q39) | do | FD (the rename), F5 (keywords) | about 250 declarations by script | none (it uses no keyword today) | G (counts) | **Ruled in parts** (2026-12-07, Q39). **(a) `spec_index` to `sensor_index`: do**, by a script committed to the repository and run right after a merge of `jpl_master`, so James McDuffie can run the same script on his branch; the two serialized member names (`empirical_orthogonal_function.cc:14`, `fluorescence_effect.cc:16`) are pinned so archives don't change; 217 declarations in 53 headers, none in Lua, `thirdparty/` or the generated interface files. **(b) Python keyword names in lower snake case: do, as one decision for both libraries** (geocal's review of 2026-12-07 recommends the same; the rule is in the shared rules library's README and converter). SWIG already exposes keyword names for functions that aren't overloaded, and no caller in framework or refractor-muses uses one, so they are free to change. **(c) `num_channels` and `number_spectrometer`: both left** (refractor-muses has 12 `_v_num_channels` overrides, and an alias can't redirect a virtual call) |
| DR30 | Exception classes that map to `ValueError`, `IndexError`, `OSError`, all still `RuntimeError`s; the backtrace an attribute, not part of the message (Q40: geocal decided against and marked it the decision most likely to be reopened; the code is in the shared rules library) | consider | F1 step 6, F5 | `fp_exception.h`, the throw sites as touched | one `except RuntimeError` | — | **Do, as a joint decision with geocal** (2026-12-07, Q40). The backtrace out of the message is already planned (F1 step 6 takes the skeleton's `Exception`). The subclasses (index, value, file) each derive from `RuntimeError` and from the matching Python class, registered through `register_exceptions` in the shared rules library; throw sites are changed as they are touched, not in one sweep of 463. refractor-muses catches no framework exception today, so nothing breaks. geocal's review recommends reopening its "`RuntimeError` as before" before either library freezes its API: that is with the maintainer for geocal |
| DR31 | Operators and equality on the value types in Python: `DoubleWithUnit`, `Unit`, `ArrayWithUnit`, `AutoDerivativeDouble` (`__eq__` by value, `__repr__`, arithmetic with scalars, `__hash__` for `Unit`, pickling for `AutoDerivative`); an `rf.ArrayAd(value, jacobian)` factory beside `rf.ArrayWithUnit(...)`. The per-rank class names stay | do | F5 | binding files only | none (additive, except `==`) | R (what fails today) | **Do, at F5, with one fix now** (2026-12-07). At the nanobind step: the scalar and unary operators and comparisons that fail today, with a written rule for `==` and hashing (`DoubleWithUnit` is mutable, so a value `__eq__` removes its hash; `AutoDerivativeDouble ==` compares the value only today). **Now (F0 step 9): reverse division** (bug 25: `__rtruediv__` in the `.i` files that define `__rdiv__`; the Python 2 names themselves go in F1 step 2b, DR6). **`np_to_array_ad` is folded into the new `ArrayAd` factory** (which also accepts a sequence of `AutoDerivative`) and the separate name goes; bug 26's caller is fixed or goes with its creator |
| DR32 | Constructors: keyword arguments and `None` for optional arguments in every binding; one options struct for the solar and thermal source flags of the six RT classes | do (keywords); consider (the struct) | F5 | converter; 6 RT classes | 5 call sites if the struct is taken | — | **Do the keywords and the `None` rule; no options struct** (2026-12-07; checked by an opus sub-agent, probes run). Every bound function and constructor takes keyword arguments, in lower snake case (Q39), positional calls unchanged; today an overloaded constructor takes none (`rf.DoubleWithUnit(V=1.0, U="m")` is a `TypeError`). **`None` only where C++ accepts a null**, a `TypeError` naming the argument elsewhere: this is bug 33's fix (SWIG takes `None` for any pointer and C++ aborts or crashes). **The options struct for the RT source flags is not taken** (it would change six constructors and break 3 refractor-muses call sites, not 5); instead each flag has one name across the six RT classes in the bindings (`do_solar_sources` and `do_solar` are one meaning), which changes no C++ |
| DR33 | Properties: a written rule for property against method, applied as bindings are written, each change listed in §6.9. `_v_<name>` stays, with a check that raises when a Python subclass defines `name` where the base binds `_v_name` (today the override is silently never called, `spectral_fit.py:13-14`) | do | F5 | rules library (shared) | 21 `_v_` overrides unchanged | — | **Do both parts** (2026-12-07; checked by an opus sub-agent, probes run). (1) A written rule for property against method, applied as each binding is written, each changed name in §6.9; an existing name is converted only where refractor-muses doesn't use it. (2) **The check, in the shared rules library, at class definition:** a Python subclass that defines `name` where the base dispatches `_v_name` to Python raises, saying to define `_v_name`. **Only for names a trampoline dispatches** (`director/oss_forward_model.py:50` defines a non-virtual property `spectral_grid` under the plain name, rightly, and tropomi uses that class). **`sub_state_identifier` stays undispatched**, as under SWIG, so refractor-muses' two classes that define it under the plain name need no change (nothing in C++ calls it). **Bug 34 fixed now** (F0 step 9), with a test: it is the live instance, not `spectral_fit.py:13-14`, which is a correct comment. 1,364 `%python_attribute*` uses in 178 `.i` files; geocal's review takes the same check |
| DR34 | The package namespace: the bound classes and the few Python names users need, no third-party module imported at package import, the Python layer's subpackages imported by name, `__all__`, `__version__`. The target list is decided before FT6 fixes its names and before F7's `mkinit` (which would otherwise keep the leaks) | do | FT2 (the list), F1 (the code: it is pure Python) | `__init__.py`, about 10 imports | `from refractor.framework import creator` (5 files in `omi/config`); the six names of §3.6 stay | R (877 names) | **Do, geocal's way with `mkinit`, and one addition** (2026-12-07; geocal's setup read the same day by a sonnet sub-agent, the progress log has it). (1) **Every module gets a plain `__all__` at its end** (2 of 58 have one; `[]` for a module that only extends bound classes). (2) Each `__init__.py` is a hand-written head (`__private__`, `__ignore__`, the bindings' star import first), the block `mkinit` generates from the modules' `__all__` (`mkinit . --nomods --relative --noall -w`, then the formatter), and a hand-written tail for what `mkinit` can't see; **no package `__all__`, as geocal** (the bindings come by a star import beside the block). Each subpackage has its own generated `__init__`. (3) `make update-init`, an `init-check` in the check script, and geocal's six tests of `init_test.py` ported; the generated file is committed; `mkinit` is a PyPI dependency in `env/`. (4) **The addition, which geocal doesn't have: nothing heavy is imported by the top-level package.** The `heritage` subpackage and whatever needs matplotlib, netCDF4 or scipy are in the top level's `__private__` and imported by name; a test asserts that `import refractor.framework` leaves those three unloaded. (5) The namespace compared before and after (name, type, defining module) against the names refractor-muses reaches (`cross_section_filenames`, `cross_section_file_conversion_factors`, `director`, `write_shelve`, `read_shelve`, `load_config_module`, `find_config_function`, `process_config`, `refractor_config`, `creator`, `strategy_list`, `refractor.framework.test`), each with a test. **After DR8** (ruled later the same day: `omi/config` and its tests removed) the contract names are the four reached from refractor-muses' live code and remaining tests (`cross_section_filenames`, `cross_section_file_conversion_factors`, `director`, `write_shelve`); the others stay names of framework's own Python layer. `__version__` added. Today: 887 names, 0.76 s and 1,318 modules at import |
| DR35 | Stubs: framework ships `py.typed` and stubs with the C++ bases; refractor-muses deletes its own stub package | do | F5 step 7 | — | one directory | G | **Do** (2026-12-07; checked by an opus sub-agent). Framework generates its stubs at build time as geocal does (`nanobind.stubgen` and the rules library's `stub_postprocess.py`), with the C++ bases named, and ships `py.typed`; refractor-muses deletes `stubs/refractor-framework-type-stubs` and its path dependency (§9). That package (347 files, made by `stubgen` and fixed by hand on 2026-10-01) is already stale: 14 modules missing, 2 that no longer exist, 3,652 `Incomplete`, no `_v_` methods. refractor-muses' mypy run then checks against true signatures and may report mismatches the old stubs hid. Not tested: which a type checker prefers when both are installed |
| DR36 | Shelves: `read_shelve` and `write_shelve` for `.xml` and `.bin` (and `.gz`) only; the sqlite and json paths, the `exec` of an `extra_python_init.py` found beside the data, and the `chdir` go | do | F1 (`exec`), F5 step 8 | `swig_shelve.py` | none (3 lines keep working) | — | **Ruled 2026-12-07, as geocal did it, item by item** ("framework should do pretty much what it found out"; geocal's shelve code and notes read the same day by an opus sub-agent, the progress log has it). (1) **`extra_python_init.py`: kept, opt-in** (off unless the caller asks, e.g. `read_shelve(f, run_init=True)`): it is an extension route, not used today but wanted for the day a downstream package such as refractor-muses adds a C++ class of its own; written with geocal's open defect fixed (the `exec` inside a function uses the wrong namespace and runs on every read). (2) **json shelves: dropped**; a `.json` name raises a `ValueError` naming `.xml` and `.bin`. (3) **sqlite: dropped now**, no deprecation release; a `file:key` name raises. (4) **The serialization code comes from geocal's copy**, which is ahead of the skeleton (the write directory, the truncated-XML check, a padding fix); the skeleton is brought up to it later. With it: the per-thread archive base directory in place of `os.chdir` and the C++ `DirChange`, writes through a temporary file and a rename, one message for a missing or damaged file, strict extensions (`.xml`, `.bin`, `.gz` of each). (5) **A framework copy of geocal's path class (`ArchivePath`)** for the classes that reopen a file on load (`HdfFile`, `AbscoHdf`, `AbscoAer`, `SolarAbsorptionTable`; the list checked by running the tests with the `chdir` gone); it should go into the skeleton. (6) **`shelve_time_after`: dropped.** (7) **Archives are trusted input**, as ruled for geocal: no checks in `load`, only cheap fixes. (8) **Old pickles that name `refractor.framework_swig` fail**, with a line in the upgrade guide; no shim |
| DR37 | Multi-view as the driver's native form (N geometries, single view is N = 1) in place of six parallel driver virtuals and two `SpurrRt` bodies; refractor-muses' IRK already needs other view angles and gets them with a Python-only keyword | consider, with James, when his RT work has landed (Q41) | after FD | the four drivers, `SpurrRt` | its OSS RT's extra keyword could go | — | **Leave** (2026-12-07; checked by an opus sub-agent). The reason given here is wrong: refractor-muses never calls multi-view, and its IRK runs on its own Python OSS RT, which is thermal, while a multi-view call with thermal emission throws (doublet mode). James McDuffie's multi-view work (2026-11-30 to 12-03) is finished for its scope, tested and documented, and stays as it is, two parallel sets of driver functions included; he is asked whether he wants one set, and it is his to shape if so |

**From refractor-muses' wish list, not placed above** (features, not API repair; listed so they are not lost):
vectorised `ArrayAd` arithmetic and interpolation from Python (it loops per element, and drops derivatives in
`MusesAltitude` for it); bad samples and "full against windowed" as first-class in `SpectralWindow` (it wraps
two or three `SpectralWindowRange` copies switched by flags); a cost-function hook on `ForwardModel` in place
of its duck-typed `notify_cost_function`; `LinearInterpolateAutoDerivative` picklable; `PythonFpLogger` safe
at interpreter exit (it turns the logger off after each target to avoid a segmentation fault).

## 5. Bugs found on the way, and suspicions to probe

In the bug list (progress log) as rows 15 to 22:

| Row | Bug | How shown |
|---|---|---|
| 15 | The test macro `BOOST_CHECK_MATRIX_CLOSE` (942 uses) passes on NaN, on two empty arrays, and without `BZ_DEBUG` on mismatched shapes | run |
| 16, 17 | `ArrayAd` indexing reads outside the array; its constructor takes a mismatched Jacobian | run |
| 18, 19 | `SpectralRange.copy()` loses the uncertainty; a wrong-size uncertainty is accepted | run |
| 20 | Four mapping creators call classes that don't exist (`StateMappingInerpolate*`) | run (`hasattr`) |
| 21 | Seven `clone()` bodies give a wrong copy | read |
| 22 | `ForwardModelSpectralGrid`: a director with no virtual grid function | read |

Seen, not confirmed (each to be probed in FB's cheap steps, or sooner where a step touches the code):

1. **A stale optical depth across sensors.** `AtmosphereStandard::optical_depth_wrt_rt` returns from
   `total_od_cache`, keyed on the wavenumber alone, before calling `fill_cache`, which is what clears the
   caches when the sensor index changes (`atmosphere_standard.cc:428-435` against `352-358`);
   `column_optical_depth` has the same shape. Two sensors with a grid point in common would give the second
   the first one's value. The lead read the code: the order is as described; no case was run.
2. Eager `notify_update` handlers read the atmosphere before its children have been updated
   (`twostream_driver.cc:673-684`, `first_order_driver.cc:43-50`, `pca_rt.cc:83-94`).
3. `RadiativeTransferFixedStokesCoefficient::reflectance` labels its result `sr^-1` also when thermal
   emission is on.
4. `GroundWithCloudHandling` can change BRDF type when the cloud flag flips; the drivers read the type at
   construction. And `do_cloud` is flipped inside a `const` `radiance()` with no scope guard.
5. LSI throws without an aerosol; PCA allows it.
6. `Time::time_pgs` uses a constant offset; if "PGS time" is TAI93 it is off by the leap seconds since 1993.
7. An exception thrown by the forward model through GSL's C frames may leak the workspace.
8. Other framework Python: `SpectralFitSampleGrid.clone()` passes three arguments to a four-argument
   constructor (`spectral_fit.py:58`); `retrieval.py:340`; `base.py:126` (`attr_name` undefined);
   `OSSForwardModel` has two `__init__` definitions and prints on every call.

## 6. geocal

### 6.1 How its API changed for 2.0

Its plan's "library" is third-party libraries (GSL to Eigen and so on); it stayed one `libgeocal`. **No
interface was split and no class hierarchy was changed.** What changed was the signatures of virtuals:

* results returned instead of output arguments (about 45 functions; `bool& Success` became `std::optional`;
  three named structs that unpack like the old tuples), and the virtuals that had been split in two for SWIG
  directors removed: found by a review after its last phase, done in five stages after nanobind and after the
  bug hunt. Cost of doing it late: 88 binding lambdas and the split-virtual trampolines written and deleted,
  its downstream C++ ported twice, the bug hunt's tests edited;
* one base default that threw made pure virtual; three enums bound (which showed a code two matchers had
  shared since 2015);
* planned from the start: `std::shared_ptr`, `std::optional` and `std::array`, the error types, one
  `mdspan` virtual with the old name kept as a non-virtual wrapper, the binding semantics listed before its
  nanobind phase (`isinstance`, keyword names, no `.this`);
* forced by threading: scratch members out of `const` functions, explicit ownership of global state.

Its fresh design review (2026-12-06) made 36 design recommendations, among them the one fat interface it found
(`ImageGroundConnection`, 39 virtuals, 11 never overridden, three jobs) and a forwarding base for its
wrappers. **Only the bug group is approved; the design groups have no answer yet.** Decided against there, so
not proposed again here unless framework differs: non-virtual bases (serialization needs them), value types
off `GenericObject` without a benchmark, array getters that copy, `std::expected`, replacing Blitz or
Boost.Serialization. Decided against there and proposed here with the reason: lower-case keyword names (DR29:
framework's parameters are mixed inside one constructor) and Python exception classes (DR30).

How it recorded the changes: a list of intended changes written before the binding phase, checked three ways
(a per-test comparison with an expected-differences file, a names-only API snapshot, a release note per
row); a porting table (function, old, new, effect in Python) and a grep checklist. Its own review calls its
release notes hard for an upgrader (3,600 lines mixing user changes with phase and finding numbers): **keep
the upgrade guide apart from the record from the start.**

### 6.2 What it found after this plan's last sync (2026-12-06, midday)

geocal's lessons note gained a §8 ("From the fresh review") that afternoon; none of it was in this plan.
`geocal_late_findings.md` has the table; what changes this plan is in its §13.10. In short:

* a second, unanchored review (ten reviewers, three of them on design, told not to read the notes; then four
  verifiers) found 188 items three days after the first found 60; ten were regressions of the 2.0 work
  itself, three of those in library code (two from fix steps, one from the threading phase), so "the new bugs
  are all in the bindings and the build" no longer holds;
* **the converter drops `FORCE_COPY` on constructors**: framework has five `.i` files that use it
  (`spectral_range.i`, `spectral_domain.i`, `array_with_unit.i`, `auto_derivative.i`, `array_ad.i`). geocal
  fixed its copy of the converter and of the rules library (value objects passed to Python overrides by
  copy); neither fix is in the skeleton yet;
* **the comparison macro** (bug 15 here), tests with no assertion (94 there; a rough scan here found 13 of 84
  Python test functions), guards that pass on an empty tree;
* process-wide state left by one test for the next (found by a random-order run);
* the commonest bug of all: a fix applied to some overloads or one sibling and not the others;
* wrappers: one forwarding base and one test over every virtual, not a sweep per release.

## 7. refractor-muses, from its source

`muses_usage.md` has the detail. What matters for the plan:

* It uses framework as **a kit of forward-model parts plus one cost-function object, wired by hand**. It uses
  none of the upper half: no solver, error analysis, output, strategy executor, factory or config in live
  code, no `Level1b`, `HdfFile` or aerosol. Its Levenberg-Marquardt, error analysis and output are ports of
  py-retrieve that must match old results; nothing says framework's were inadequate.
* The pain is at three seams: attaching to the state vector (DR21, DR22), the interfaces a Python class must
  subclass (DR11, DR17, DR25), and arrays and derivatives from Python (DR31, the wish list).
* Corrections to plan §3.3 and new rows for §9 are applied in the plan. The ones that matter most for the
  conversion: it monkeypatches three classmethods onto `rf.StateMappingBasisMatrix`, assigns a method onto a
  forward model instance, writes `StateVector.observer_claimed_size`, deep-copies Python subclasses of three
  bases, leaves pure virtuals undefined in subclasses it constructs, and calls a protected member
  (`apply_raman_effect`) and `init(coeff, map)` from Python.

## 8. Where this is in the plan

| Plan | What |
|---|---|
| Header, "Current state" | This review; the design sitting joins FT2 |
| §0, §1 | The direction ("take full advantage" of the break); the goal names the API; the non-goal "a hand rewrite" is kept and the design changes are bounded by §4 here; rules 14 to 17 |
| §3.3, §9 | refractor-muses from its source; new breaks |
| §4, Phase FD (new) | The design changes under the old bindings, after review pass 1 |
| FT | The comparison macro first; a `FORCE_COPY` test; tests with no assertion; state left between tests; FT2's sitting takes §4; FT3(e) and FT6 follow its decisions |
| F0 step 9 | Bugs 16 to 19, 22 |
| F1 step 2b | The deletions decided at FT2 |
| Review passes, FR | Design reviewers, a verifier pass, reviewers who don't read the notes, a reviewer for the tests as tests |
| F5 | The converter's `FORCE_COPY` fix; the binding-side items of §4 group D; the upgrade guide apart from the record |
| F6 | Tier C's list after the deletions |
| §10, §12 | Risks; Q34 to Q41 |
| §13.10 | The sync with geocal |

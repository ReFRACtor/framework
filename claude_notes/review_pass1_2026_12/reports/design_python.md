# Design review: the Python API and its downstream use

Reviewer prefix DP. Tree: `refractor-framework` `develop_2_0` at 8820685f; `refractor-muses` branch `maap_work` at
6dbd6146 (source, not the installed copy). Experiments are `p1.py` to `p12.py` in
`/data2/smythdata/framework-build/review_pass1/scratch/DP/`, run with `probe.sh` against the installed debug build;
"verified (pN)" below names the one that shows a claim.

## Coverage

Read in full
- `python/refractor/framework`: every `__init__.py`; `factory/param.py`, `process_config.py`; `factory/creator/`
  `base.py`, `modifier.py`, `value.py`, `util.py`, `types.py`, `common.py`, `mapping.py`, `met.py`, `scenario.py`,
  `l1b.py`, `retrieval.py`, `atmosphere.py`; `executor/config.py`; `config/config_decorators.py`; the four `director/`
  classes; `input/paths.py`; `swig_shelve.py`; `generic_object_extend.py`; `heritage/__init__.py`,
  `configuration_interface.py`, `strategy_executor.py`, `run_rf_config.py`.
- `test/unit/config/example_base_config.py`, `rayleigh_only_example_config.py`, `uv_atmosphere.py`;
  `test/unit/serialization/serialize_config_fixtures.py`; `RELEASE_NOTES_2.0.md`; `README.md`; `AGENTS.md`;
  `doc/doxygen.h`, `doc/doxygen_python.h`.
- refractor-muses: `muses/refractor_fm_object_creator.py` (lines 1 to 1180), `state_mapping_update_array.py`,
  `emis_state.py`, `muses_spectrum_sampling.py`, the two `stubs/` READMEs.

Skimmed
- `factory/creator/forward_model.py` (330 of 532 lines), `rt.py` (110 of 242); `version_util.py`.
- About 25 `.i` files for the shape of the classes (`pressure`, `level_1b`, `level_1b_cache`, `forward_model`,
  `atmosphere_standard`, `double_with_unit`, `fp_time`, `array_with_unit`, `array_ad`, `temperature_imp_base`,
  `ground_imp_base`, `sub_state_vector_array`, `spectrum_effect*`, `observation*`, `max_a_posteriori*`,
  `nlls_solver_lm`, `iterative_solver`, `logger`, `fp_logger`, `generic_object_map`, `fp_exception`), and
  `swig_exception.i`, `swig_python_attribute.i`.
- `python/tests`: `downstream_contract_test.py` (head and outline), `swig_director_test.py` (parts),
  `test_support/`, `state_vector_test.py`, `solver_test.py`, `lidort_rt_test.py`.
- refractor-muses: `muses_optical_depth.py`, `muses_radiative_transfer_oss.py`, `cost_function.py`,
  `muses_reflectance_observation.py`, `tropomi/tropomi_fm_object_creator.py` (parts), and greps over all of
  `python/` and `tests/`.

Not opened
- The creators `absorber.py`, `aerosol.py`, `ground.py`, `instrument.py`, `solar_model.py`, `cloud.py`,
  `rayleigh.py` (only counted and grepped); `heritage/output/`; `programs/`; Lua; most of `python/tests`.
- The C++ headers and implementations (other reviewers), the generated RT interface files beyond a grep.
- refractor-muses' `muses_py*`, `old_py_retrieve_wrapper`, the contents of `omi/config`.
- Other instrument repositories (OCO-2, CrIS, OMPS named in the README) are outside what I may read. Where I say
  "no user", it means: framework's C++, `.i`, Python, Lua, tests, and refractor-muses' `python/` and `tests/`.

## The big picture

The Python side has three layers.

1. **The class layer**: `import refractor.framework as rf` gives 768 names in one flat namespace, 687 of them
   classes. About 308 are the real classes of the library; the rest are template instances and generated types
   (72 `BlitzArray_*`, 39 `vector_*`/`Vector_*`, 50 `Observer*`/`Observable*`, about 140 LIDORT/VLIDORT/2stream/first
   order types, 12 `SubStateVectorArray*`) (p1, p8). Objects are built by positional constructors, connected by
   passing one to the next, and attached to a `StateVector` by hand. C++ interfaces can be implemented in Python for
   about 40 classes.
2. **The configuration layer**: `factory` (129 creators, 4,732 lines, plus 3,777 lines of tests), `config` (two
   decorators), `executor` (finds the decorated function in a file). A nested dictionary names a creator per
   node; creators find missing parameters by name in a shared "common store" and find each other's products through
   a module-level registry keyed by type.
3. **`heritage`**: `StrategyExecutor`, `ConfigurationCreator`, the output classes and the program `run_rf_config`.
   This is the only code that runs a configuration (a retrieval, a simulation, several steps).

My judgement: **the class layer carries the load and is in better shape than its surface suggests; the
configuration layer is where the design is unsettled.** refractor-muses, the main user, uses layer 1 heavily
(1,200 `rf.` references, 20 framework classes subclassed in Python) and, outside `omi/config` (which framework's own
release notes say is to be removed), uses nothing of layers 2 and 3: no creator, no `process_config`, no solver, no
error analysis, no output class (greps in "Assessment" below). It wrote its own assembly class
(`RefractorFmObjectCreator`, 1,333 lines) that solves the same problem as the creators with lazily evaluated
properties. Inside framework, the configuration layer's remaining jobs are to write the eight configuration
fixtures the C++ tests read and to feed the heritage executor. So the active package ships 4,700 lines whose only
runner is in the part "kept for history or compatibility", while the way the real user assembles a system has no
support in framework and has silent traps (DP2).

Two properties make the class layer good to build on: the whole object graph pickles and deep-copies with sharing
kept, Python subclasses included; and a Python subclass is called from C++ with exceptions coming back as
themselves. Its weaknesses are of three kinds: conventions the types don't express (what must be added to the state
vector, bare degrees, `_v_` names), value types that are poorer in Python than in C++ (no `==` on
`DoubleWithUnit`, no arithmetic on `ArrayAd`), and inconsistency between siblings (the number of bands has two
names and is a property in some classes and a method in others).

Much of what a user trips on at the surface (no keyword arguments, `repr`, every error a `RuntimeError`, numpy
integers refused) exists because of SWIG and should go with it; I list it once, as requirements for the nanobind
phase (DP7), and don't treat each as a finding.

## Strengths

- **Pickle and deepcopy of the object graph.** A forward model built by hand (20 objects) pickles to 9 kB and gives
  the same radiance after loading; `copy.deepcopy` keeps the pressure shared between the atmosphere and the
  forward model (p4). This carries the test fixtures (`read_shelve` of a `.bin.gz`) and lets refractor-muses hand
  work to other processes. Keep it as a requirement of the nanobind phase.
- **Python subclasses work from C++.** A Python `SpectrumEffect` in a forward model is called by C++, kept alive by
  the C++ owner after Python drops it, and a `KeyError` raised inside it arrives as a `KeyError` (p5). A missing
  pure virtual says which one ("SWIG director pure virtual method called
  FullPhysics::TemperatureImpBase::calc_temperature_grid").
- **Array conversion.** Lists, integer arrays, `float32`, non-contiguous slices and Fortran-order arrays are
  accepted and copied; arrays come back as read-only numpy arrays, so nothing aliases by accident (p6).
- **Error messages of the checks that exist** are specific: a range check gives file, line, value and bounds;
  `radiance` before `setup_grid` says so; a cost asked before the parameters are set gives both sizes (p4, p7).
  `str(obj)` prints a full description (106 lines for a forward model).
- **Class docstrings** come from the C++ comments (`rf.PressureSigma.__doc__`).
- **`downstream_contract_test.py`** (1,636 lines) records, pattern by pattern with file and line, what
  refractor-muses relies on. It is the right instrument for the binding change.
- **The 2.0 import clean-up**: `import refractor.framework` takes 0.43 s and loads numpy and jsonpickle only;
  subpackages are imported by name; `__init__` files are generated from `__all__` (p1).
- **`subobject()` / `find_subobject_of_type()`** (`generic_object_extend.py`): find the pressure inside a forward
  model without knowing its structure.
- In the creators: typed parameter declarations, and an error that carries the path through the nesting ("The
  parameter named a requested by creator SaveToCommon fails with error: The parameter named l1b requested by
  creator ValueFromLevel1b fails with error: ...", p9). `create_direct(**kw)` is a good idea.
- refractor-muses' `RefractorFmObjectCreator`: one `cached_property` per object, so creation order resolves itself,
  shared objects are shared by construction, and a subclass replaces one piece. It is the best assembly design
  among the three.

## Assessment

### 1. The abstractions of the Python side

**Three ways to assemble a system, and the supported ones aren't the one in use.**

| Way | Where | Who uses it |
|---|---|---|
| creators and `process_config` | `factory` (active) | the example configurations in `test/unit/config`, the fixture writer, heritage's executor, refractor-muses' `omi/config` (to be removed) |
| run a configuration | `heritage` only | `run_rf_config`, its tests |
| by hand, class by class | nothing in framework | refractor-muses' production path |

Search for the last column: `grep -rnE "creator\.[a-z_]+\.[A-Z]|process_config|refractor_config|load_config_module|find_config_function|framework\.(factory|config|executor|heritage)"`
over refractor-muses' `python` and `tests`, leaving out `python/refractor/omi/config/`, finds one commented-out
line (`refractor_fm_object_creator.py:355`) and two tests of `omi/config` (`tests/unit/raman_effect_test.py`,
`tests/unit/config_test.py`). `grep -rnE "NLLSSolver|ConnorSolver|IterativeSolver|\.solve\(\)"` finds nothing:
refractor-muses has its own solver (`muses_levmar_solver.py`, 2,055 lines) and error analysis (1,030 lines) and
uses `MaxAPosterioriSqrtConstraint` with `NLLSMaxAPosteriori` only as the cost function.

The split leaves odd edges. The active `config.strategy_list` and `executor.find_strategy_function` serve only
heritage's `StrategyExecutor`; the active creator `CovarianceByComponent` has a parameter `interstep_storage` that
only that executor fills. The multi-step retrieval that `README.md` and `AGENTS.md` list as a core design principle
exists only in `heritage/strategy_executor.py`.

**The creator design has one clear idea and two mechanisms that work against it.** The idea: a creator declares
typed parameters and a `create()`. The mechanisms:

- *Implicit lookup by name.* A parameter missing from a creator's own block is taken from the common store
  (`base.py:49-54`), which earlier creators fill as a side effect (26 `self.common_store[...] =` in the creators).
  So order matters ("The order these are accessed matters", `retrieval.py`; the `'order'` list at the top of each
  configuration), and a misspelt or unknown key is never an error: `{'creator': Offset, 'ofset': 5.0, ...}` builds
  a mapping with the default offset, and `'nonsense': 3` is accepted (p3).
- *A process-wide registry.* `subscribed_observers` (`base.py:11`) is a module global. A creator that registers
  and then fails stays registered: after a configuration raised, the dead creator received the pressure of the
  next, unrelated configuration; an `ObjectCapture` made for configuration A captured the pressure made by
  configuration B (both p3). `modifier.singleton` adds three more module-level stores.

Other facts of the layer (all p3): 63 of the 129 creators have the name of the `rf` class they make
(`creator.retrieval.StateVector`, `creator.forward_model.ForwardModel`), others have a `Creator` suffix
(`AtmosphereCreator`, `AbscoCreator`) and one a plural (`DefaultConstants` makes a `DefaultConstant`);
`factory.ArrayWithUnit` is a creator while `factory.DoubleWithUnit` is a parameter type; a missing parameter is a
`KeyError`, a wrong one a `ParamError`, some checks raise bare `Exception`; `Scalar(float)` refuses the integer
`100000` and `Array` refuses a list; any callable value is called (`param.py:26`), so an `rf.Time` given as a value
becomes a `datetime` (`Time` defines `__call__`, as do `Poly1d` and `LinearInterpolateAutoDerivative`). 21 of 117
`create()` functions only pass their parameters to one constructor; the median `create()` is 9 lines.

What the creators do that the constructors don't says what is missing below them: they convert
`ArrayWithUnit` angles to degrees for the RTs (`rt.py`, every RT creator), pick one of `AtmosphereStandard`'s six
constructors by which optional parts are present (`atmosphere.py`), repeat a scalar per band, and collect the
objects the state vector needs.

**Writing a class in Python.** The pattern is: derive from `XImpBase` where there is one (it brings the
coefficients, the mapping and the state vector bookkeeping), implement one or two functions. That is a clear idea
and refractor-muses subclasses 20 framework classes. What is unclear is *which* interfaces offer it. From the `.i` files, a
Python class can be a `ForwardModel`, `Observation`, `RadiativeTransfer`, `Pressure`, `Temperature`,
`AbsorberVmr`, `AerosolExtinction`, `AerosolProperty`, `Altitude`, `Ils`, `IlsFunction`, `InstrumentCorrection`,
`SampleGrid`, `SpectralWindow`, `SpectrumSampling`, `SpectrumEffect`, `StateMapping`, `XSecTable`, `Absco`; it
cannot be a `Ground`, `Rayleigh`, `Aerosol`, `SurfaceTemperature`, `Meteorology`, `NoiseModel`,
`StokesCoefficient`, `SolarDopplerShift`, `SolarAbsorptionSpectrum`, `SolarContinuumSpectrum`, `ConvergenceCheck`,
`NLLSSolver`, `Pcloud`, `ScaleCloud` (no `%feature("director")` on the interface or its `ImpBase`). The list
follows which `.i` file someone needed, not a rule. `python/tests/test_support/swig_director_table.py` shows a
decision exists for which classes lose their trampoline; I found no statement of which should gain one.

### 2. Consistency

- **The number of bands** is `number_spectrometer` in 23 `.i` files (a property in 13, a method in 10) and
  `num_channels` in 10 (property in 7, method in 3). `Instrument.number_spectrometer()` and
  `Level1b.number_spectrometer()` are methods; `SpectralWindow.number_spectrometer`,
  `RtAtmosphere.number_spectrometer`, `ForwardModel.num_channels`, `Observation.num_channels` are properties (one
  line of p4 prints all six). The index argument is `spec_index`/`Spec_index` (184 declarations), `sensor_index`
  (42), `Band`, `Channel_index`; the creators say `num_channels`, `chan_idx`, `desc_band_name`. Four words
  (spectrometer, channel, sensor, band) for one concept.
- **Property or method**: 622 `%python_attribute` against about 146 plain zero-argument const functions in the
  hand-written `.i` files, so the rule "a getter is a property" mostly holds. But 39 names are a property in some
  classes and a method in others (p8). Some are different things; some are siblings: `temperature_profile`
  (property of `TemperatureMet`, method of `TemperatureLevel`), `windspeed` (`Meteorology` / `GroundCoxmunk`),
  `num_channels` (method on `ErrorAnalysis`). One breaks substitution: `Level1bCache.number_spectrometer` is a
  property (`level_1b_cache.i:26`) where the base and the other three `Level1b` classes have a method, so the creator
  `ValueFromLevel1b` given a `Level1bCache` fails with "'int' object is not callable" (p8).
- **Argument order of siblings**: `TemperatureLevel(values, pressure)`, `AbsorberVmrLevel(pressure, values, name)`,
  `TemperatureLevelOffset(pressure, values, offset)`; `RelativeHumidity(absorber, temperature, pressure)` against
  `AltitudeHydrostatic(pressure, temperature, ...)` and `AbsorberXSec(vmr, pressure, temperature, ...)`.
- **Units**: `AltitudeHydrostatic` takes latitude as a `DoubleWithUnit` and `RamanSiorisEffect` its angles as
  `DoubleWithUnit`, but `LidortRt` (and the other RTs) take zenith and azimuth as bare arrays, degrees by
  convention; radians are accepted without complaint and an `ArrayWithUnit` is a `TypeError` (p4).
  refractor-muses writes `rf.DoubleWithUnit(self.observation.solar_zenith[i], "deg")` for the Raman effect and
  passes the same numpy array bare to `rf.LidortRt` a few lines on. `Level1bCache` takes eight bare arrays and
  returns `DoubleWithUnit` ("1 deg" for a latitude given as `1.0`, p8). A unit as a string is accepted by
  `DoubleWithUnit`, `ArrayWithUnit`, `convert`, but not by `SpectralDomain(array, "nm")` (p2): refractor-muses
  writes `rf.Unit(...)` 110 times.
- **Output arguments** have two conventions: `residual_jacobian()` returns a tuple (p6), but
  `IlsFunction.ils(center, wn, out)` needs an `ArrayAd` passed in to be filled, both when called and when
  implemented in Python (where a returned value is ignored); `SpectrumEffect.apply_effect(spec, grid)` changes its
  argument in place.
- **Overriding a property** in a Python subclass uses the wrapper's internal name (`_v_name`, `_v_num_channels`),
  because of how `%python_attribute` renames. `director/spectral_fit.py` and `spectrum_effect_none.py` carry
  comments explaining it; refractor-muses has 18 such overrides. The natural spellings fail badly: a `@property
  name`, a method `name`, or no override at all each end in `RecursionError` when C++ asks (p6).
- **Value types.** In C++ `DoubleWithUnit` has the ordered-field operators. In Python
  `DoubleWithUnit(5, "m") == DoubleWithUnit(5, "m")` is `False` (identity), `<` is a `TypeError`, `d * 2.0` is a
  `TypeError`, and `d.vlaue = 7` is accepted (p2). `Time` compares through `__cmp__` (`fp_time.i:179`), which
  Python 3 ignores: `<` raises, `==` of the same instant is `False`, `sorted` fails (p6). `Unit` has `==` but is
  unhashable (p9). `ArrayWithUnit` has no arithmetic and no `shape`, only `rows`/`cols`/`depth`. `rf.ArrayWithUnit`
  is a factory whose results are not instances of it, so `param.ArrayWithUnit` recognises the type by a regular
  expression on its name.

### 3. Composition and layering; what a downstream project writes

Dependencies go the right way: `heritage` imports `factory` and `executor`, never the reverse; the directors
import only `rf`.

What refractor-muses wrote because framework had no piece that fits (each is evidence of a gap, not a request):

| refractor-muses | What it stands in for |
|---|---|
| `RefractorFmObjectCreator` (1,333 lines) and two subclasses | assembling a forward model and its state vector |
| five subclasses of `ObservationSvImpBase` | there is no concrete `Observation` from arrays; the only one is `ObservationLevel1b` (needs a `Level1b`, an `Instrument` and a grid) |
| `MusesOpticalDepth(rf.AbsorberXSec)`, built with a dummy two-point cross section table "since we are overwriting the optical_depth function" | no base that keeps the VMR and number density bookkeeping with a replaceable optical depth |
| `EmisState`, `CloudExtState` (`GenericStateImpBase`) | "We don't have a Emissivity class at the C++ level" |
| `LinearInterpolate(rf.LinearInterpolateAutoDerivative)`: fills two `vector_auto_derivative` element by element from numpy arrays and adds `__reduce__` | the C++ class takes vectors of `AutoDerivative`, not arrays, and can't be pickled |
| `MusesSpectrumSampling` | a `SpectrumSampling` that returns a given grid |
| `rt.rt_driver.lidort_interface.lidort_modin.mbool().ts_do_focorr(False)`, seven lines, twice | `LidortRt` has no options object; the chain mixes properties (`lidort_modin`) with getter/setter overloads (`mbool()`, `ts_do_focorr(False)`) |
| sanity checks before `MaxAPosterioriSqrtConstraint` "caught at the C++ level, but the error messages tend to be more cryptic" (`cost_function.py`) | size checks with names in the message |
| `stubs/refractor-framework-type-stubs` (347 `.pyi` files from stubgen, hand-fixed) | framework ships no stubs and no `py.typed`; the stub tree still has `plot.pyi`, `muses_osp.pyi`, `output/`, which 2.0 removed |
| `rf.PythonFpLogger.turn_on_logger` / `turn_off_logger` around each target, with a comment about a segmentation fault at exit | see DP9 |

**Auto-derivatives stop at the Python boundary.** `AutoDerivativeDouble` has arithmetic; `ArrayAd_double_N` has
none (no `+`, `*`, `len`, `shape`, negative index; `np.sin` fails; p2, p5). A Python class that must return a
Jacobian either loops over elements (`director/spectral_fit.py`: "Compute at each wavelength to ensure correct auto
derivative handling"; refractor-muses' `pixel_grid` builds a list of `rf.AutoDerivativeDouble(...) - offset` per
pixel) or writes the chain rule in numpy by hand (`muses_radiative_transfer_oss.py`: six
`jac = self._add_jac(jac, drad_dX.T @ X.jacobian)` lines, each guarded by `is_constant`). The loop costs 48 ms for
2,000 points and 50 variables against 2.4 ms for the numpy form (p10). The design principle "auto-derivatives
remove hand-coded Jacobians" therefore doesn't hold for code written in Python, which is where the downstream
project writes its physics glue.

### 4. The failure model seen from Python

- Every C++ exception becomes `RuntimeError` (`swig_exception.i`). The C++ classes `TypeError`, `IndexException`,
  `ValueException` and `FileException` exist (`fp_exception.h:262-292`) but nothing throws them: 279
  `throw Exception`, 0 of the four (grep over `lib`). A missing file, an index out of range and a failed
  convergence can't be told apart except by the text.
- A wrong argument type is a `TypeError` listing the C++ prototypes: accurate, long, and in C++ terms.
- **Silent cases** (each verified):
  - A state vector that has the retrieved components but not the atmosphere: state changes don't reach the
    radiance (DP2; p11, p12).
  - A Python observer added as a temporary (`sv.add_observer(Obs())`) is never called; nothing says it was dropped
    (p5). `add_observer_and_keep_reference` exists for this and refractor-muses uses it 5 times.
  - `pressure.pressure_grid(17)` (not a value of the enum) returns the decreasing grid (p2).
  - `GenericObjectMap()["nothing"]` returns `None`; as an attribute the same miss is an `AttributeError` with an
    empty message (p9).
  - Unknown keys in a configuration (above).
- A crash: `rf.ArrayAd_double_1(2, 3, 4)` aborts the process (`array_ad.i:73-77` declares the size constructors of
  every rank on every rank; p10).

### 5. Cross-cutting mechanisms from Python

- **State vector.** What a class must do to take part is small (derive from the `ImpBase`, call `init` or the
  base constructor with the coefficients). What the *assembler* must do is not written anywhere and not checked:
  add every retrieved component in the wanted order, add the atmosphere too, gather the initial state from the
  components (`sv.state` is empty until the first `update_state`, though each component holds its values), call
  `update_state` after the last `add_observer` (adding the pressure afterwards gave 9 names and a state of 8, p4).
  The creator `retrieval.StateVector` does the second step by receiving every `StateVectorObserver` any creator
  made; refractor-muses does it by hand with a comment.
- **Observers** hold their observers weakly, constructor arguments are held strongly. Correct for C++, and a trap
  in Python, where a temporary is the natural way to write an observer.
- **Identity.** Each access makes a new proxy: `atm.pressure is pressure` and `atm.pressure == pressure` are both
  `False`; only `is_same_ptr` answers (p4). An attribute set on one proxy isn't seen through another (p5).
- **Logging.** Importing the package installs `FpLogger` (`fp_logger.i:112`), which prints INFO lines to stdout:
  three per `radiance` call ("RT elapsed time"), p4. The bridge to Python's `logging` is opt-in and must be turned
  off before exit or the process may crash (the comment at `fp_logger.i:89-100`).
- **Serialization** from Python is uniform for C++ objects; `write_shelve("x.xml", ...)` of a dict or a numpy
  array is a `TypeError` about `GenericObject` (p9), which is fair but should say "only framework objects".

### 6. The API as a user meets it: two tasks

**Task A, a forward model for one UV band (O3, Rayleigh, Lambertian ground, LIDORT), by hand** (p4, 45 lines): 20
framework classes (`PressureSigma`, `TemperatureLevel`, `AbsorberVmrLevel`, `AltitudeHydrostatic`,
`XSecTableSimple`, `AbsorberXSec`, `DefaultConstant`, `RayleighBodhaine`, `RelativeHumidity`, `GroundLambertian`,
`AtmosphereStandard`, `StokesCoefficientConstant`, `LidortRt`, `SpectralDomain`, `SampleGridSpectralDomain`,
`IdentityIls`, `IlsInstrument`, `SpectralWindowRange`, `SpectrumSamplingFixedSpacing`, `StandardForwardModel`),
three value types, then `setup_grid()` and `radiance(0)`. It worked on the second run; the first failed with
LIDORT's own message about the number of moments, which was clear. Twenty classes is a lot for "hello world", but
each is one idea and the constructors take what one expects. What I had to know without being told: pressures in
Pa from the top down; angles in bare degrees; `RelativeHumidity` is required even without water; `setup_grid()`.

**Task B, retrieve from a synthetic measurement** (p7, 25 more lines): a `StateVector`, an `Observation` (I had to
write a Python class; there is none that takes arrays), `MaxAPosterioriStandard`, `NLLSMaxAPosteriori`,
`problem.parameters = x`, `NLLSSolverLM`, `solve()`. It converged (`status_str == 'SUCCESS'`, 10 steps).
Surprises: the atmosphere must be an observer of the state vector (I knew only from refractor-muses' comment);
`mstand.averaging_kernel` doesn't exist in Python though the C++ class has it (`max_a_posteriori.h:359`) and the
release notes describe it; pickling the solver fails with "unregistered class" because it holds a Python
observation (the test suite knows this as an expected failure).

**The same through the configuration layer**: `example_base_config.py` is 480 lines with 98 `'creator':` entries.
It is not shorter than the hand-built form per object; what it buys is the state vector assembly and variants by
editing a dictionary (the other example files are 11 to 37 lines each). The example uses the creator
`creator.value.ArrayWithUnit` three times, which warns that it is deprecated (p3).

**Exposed that shouldn't be**, at the top of `rf`: `cout`, `cin`, `cerr`, `clog`, `endl`, `ios`, `SwigPyIterator`,
`SHARED_PTR_DISOWN`, `SWIG_MODULE_ALREADY_DONE`, `cvar`; `sin`, `cos`, `exp`, `log`, `sqrt` (the `AutoDerivative`
overloads; a star import shadows `math`'s); the BRDF kernel numbers as bare `LAMBERTIAN`, `UNKNOWN`, ...; the test
problems `BardNLLSProblem`, `MeyerMLProblem`, `ModelMeasureBard`, `DirectorExample*` (14 names, p8).

**Documentation.** There is no Python introduction in the repository. `README.md` points to two pages on
`github.jpl.nasa.gov`. The Doxygen main page (`doc/doxygen.h`) calls the project "the Level 2 Full Physics code"
and points to an OCO DocuShare library, an svn wiki and `design/Full_Physics_Software_Architecture_UML.uml`
(there is no `design/`). `doc/doxygen_python.h` is one page about `SWIG_TYPE_TABLE`. The only examples of use are
the configurations under `test/unit/config`, which aren't installed and read test data. Properties have no
docstring (`rf.PressureSigma.surface_pressure.__doc__` is `None`, p6) while methods do.

### 7. Size and shape

- `director/oss_forward_model.py` and `oss_forward_model_spectral_grid.py` are experiment-grade code in the
  top-level namespace: three `print()` calls in constructors and `setup_grid`, a commented-out half of the
  algorithm, and the name `rf.OSSForwardModel` beside the unrelated C++ `rf.OssForwardModel` (AER OSS) and the
  creator `creator.forward_model.OssForwardModel`. refractor-muses uses it in two places
  (`tropomi_fm_object_creator.py:410`, `tropomi_swir_fm_object_creator.py:116`).
- `director/spectrum_effect_none.py` exists because the creator `SpectrumEffectList` collects effects by effect and
  then by band and needs a placeholder; `StandardForwardModel` takes a list per band that may have any length
  (refractor-muses passes such lists). The fixture writer already works around the placeholder
  (`SpectrumEffectListWithNull`). No user outside the creator and its tests (grep over both repositories).
- `version_util.py` (svn and git version of a source tree) is a build tool, run by `CMakeLists.txt:329`, installed
  in the package.
- `python/test.sh` runs pytest on `python/test`, which doesn't exist (the directory is `tests`).

## Recommendations

### DP1 Decide which way of assembling a system framework supports, and say it
- What and where: `python/refractor/framework/factory`, `config`, `executor`, `heritage`; refractor-muses'
  `muses/refractor_fm_object_creator.py`.
- Why: three ways exist (table in Assessment 1). The one in the active package has no runner outside `heritage`
  and, once `omi/config` goes, no user in refractor-muses; the one in production has no support and silent traps.
  A new user can't tell which to learn, and 8,500 lines of creators and their tests are maintained for the test
  fixtures and the example.
- Proposal, in a smaller and a larger form.
  - Smaller (small, no API break): state the status in the package docstring and the release notes. Either "the
    creators are the supported configuration route and `StrategyExecutor` runs them" (then the executor is not
    heritage), or "framework's API is its classes; the creators are kept to build the examples and fixtures" (then
    `factory`, `config` and `executor` belong beside `heritage`, by the maintainer's own rule for kept code). The
    evidence I can see supports the second; instrument repositories I can't read may use the first, so this is the
    maintainer's call.
  - Larger (medium, additive): move the generic part of refractor-muses' builder into framework as the supported
    by-hand route: a base class with one cached property per object (pressure, temperature, absorber, ...,
    forward model, state vector), which a project subclasses. refractor-muses' class would derive from it and lose
    roughly the 400 lines that aren't MUSES-specific. It makes DP2's rules a property of one tested class instead
    of knowledge.
- When: the decision before 2.0; the builder later.

### DP2 Assembling the state vector by hand is unchecked, and one omission gives a wrong radiance
- What and where: `StateVector`, `AtmosphereStandard`, `AbsorberXSec` as used from Python; refractor-muses
  `refractor_fm_object_creator.py` ("Atmosphere doesn't directly use state vector elements, but it needs to know
  when this changes ...", then `self.fm_sv.add_observer(atm)`).
- Why: with `sv.add_observer(o3); sv.add_observer(ground); sv.update_state(x)` and no `sv.add_observer(atm)`,
  tripling the O3 profile changes `o3.vmr_profile` (1e-6 to 3e-6) but `atm.optical_depth_wrt_rt` stays 5.75
  (15.45 with the atmosphere added) and the radiance stays 0.00415852 where 0.00136893 is right (p12). If a
  radiance was computed before the state vector was attached, the Jacobian also comes back with shape (0, 0)
  (p4, p11). No error in either case. The cause is in the C++ core's area and I didn't trace it; suspected: the
  atmosphere's optical property cache is cleared by its own `notify_update(StateVector)` and nothing forwards a
  change of an `AbsorberVmr` to it. Not tested with `AbsorberAbsco` (suspected the same).
- Proposal: (a) fix the invalidation so that a changed component reaches every cache that depends on it without
  the user's help (C++ core; size unknown to me). (b) Whatever (a) does, add one function that attaches a state
  vector to a forward model: the retrieved components in the order given, then every other `StateVectorObserver`
  found through `subobject()`, then `update_state` with the initial values gathered from the components. Small in
  Python (`generic_object_extend.py` has the search; 12 `.i` files declare `subobject_list`, so coverage needs a
  check). Not a break. refractor-muses could use it in place of its hand-written `add_observer` calls.
- When: before 2.0 (a wrong result).

### DP3 If the creators stay active, close their silent paths
- What and where: `factory/creator/base.py`, `factory/param.py`, `creator/modifier.py`.
- Why: verified in p3: unknown and misspelt keys accepted; the registry leaks after a failure and across
  configurations in one process; callable values are called (`rf.Time` becomes a `datetime`); `KeyError`,
  `ParamError` and bare `Exception` for one kind of error; the items of a dict result are dispatched as
  `(key, value)` tuples (`base.py:222`), so no listener ever matches them.
- Proposal (small; a configuration with a stray key starts to fail, which is the point): a creator rejects keys
  that are neither its parameters nor `creator`, except the creators that iterate over their keys; the registry
  lives in the common store of one configuration, not in the module, and is cleaned in a `finally`; only functions
  and creators are called, not anything with `__call__`; one exception class, derived from `ParamError`; iterate
  `result.values()`. In refractor-muses only `omi/config` is touched.
- When: before 2.0 if DP1 keeps the layer active; otherwise only if cheap.

### DP4 One name and one kind for the number of bands, and no name that is a property here and a method there
- What and where: `number_spectrometer` / `num_channels` (33 `.i` files), `spec_index` / `sensor_index`; the 39
  mixed names listed by p8.
- Why: a user learns each class separately; `Level1bCache` can't stand in for a `Level1b` (p8).
- Proposal: pick one name (refractor-muses and the newer classes say `num_channels` and `sensor_index`) and make it
  a property everywhere; make the sibling pairs agree (`temperature_profile`, `windspeed`, `num_channels` of
  `ErrorAnalysis`). Medium, mechanical, breaks the API in C++ and Python. refractor-muses: its 12
  `_v_num_channels` overrides are already the chosen name; calls of `number_spectrometer` on RT and atmosphere
  objects change. The `Level1bCache` case alone is a one-line fix and should be made at once.
- When: before 2.0, since this is the release that may rename; the `Level1bCache` line now.

### DP5 Give the value types in Python what they have in C++
- What and where: `double_with_unit.i`, `fp_time.i`, `unit.i`, `array_with_unit.i`, `array_ad.i`.
- Why: `==` on two equal `DoubleWithUnit` is `False` and on two equal `Time` is `False`; ordering raises; a
  quantity can't be multiplied by a number; `Unit` can't be a dictionary key (p2, p6, p9). These are the types a
  user touches first (refractor-muses: `DoubleWithUnit` 169 times).
- Proposal (small): `__eq__`, `__lt__` and the rest for `DoubleWithUnit` and `Time` from the C++ operators (replace
  `__cmp__`), `__hash__` for `Unit`, `__mul__`/`__rmul__`/`__truediv__` with a number, `float()` where the unit is
  dimensionless. `==` changes from identity to value: a behaviour change, in the direction anyone expects. For
  `ArrayAd`: `shape`, `len`, and array arithmetic done in C++ (medium); and one helper that builds an `ArrayAd` from
  a value and a list of (partial derivative, input `ArrayAd`) pairs, which is what
  `muses_radiative_transfer_oss.py` writes by hand (small).
- When: the comparisons before 2.0 (they are wrong today); `ArrayAd` arithmetic with the nanobind bindings.

### DP6 Units at the constructors that take angles and positions
- What and where: `LidortRt`, `VlidortRt`, `TwostreamRt`, `FirstOrderRt`, `LRadRt`, `PCARt` (bare arrays of
  degrees); `Level1bCache` (eight bare arrays); `SpectralDomain(array, unit)` and others that take a `Unit` but not
  its name.
- Why: the unit system is the project's own answer to this class of error and is absent exactly where an
  instrument's geometry enters; the creators have to add `.convert("deg").value` in every RT creator.
- Proposal: accept `ArrayWithUnit` for the angles (keeping the bare form for a release, or not: the maintainer's
  choice) and a string wherever a `Unit` is taken. Medium; additive if the bare form stays. refractor-muses passes
  bare arrays to `LidortRt`, `LRadRt`, `PCARt` and `FirstOrderRt` at four constructor calls.
- When: the string form before 2.0 (small); the angles with the binding change.

### DP7 Requirements for the nanobind phase (named, not argued)
Each exists because of SWIG; the point is that the new bindings are written to a list, not that each is fixed now.
1. Keyword arguments with Python names: today constructors take none (`PressureSigma(pressure_grid=...)` is a
   `TypeError`) and methods take the C++ spelling (`radiance(0, Skip_jacobian=True)`; p2, p4). `LidortRt` has 12
   positional arguments, `PCARt` 15; refractor-muses names local variables to document the positions.
2. One documented way to override a virtual property, and a clear error for the natural spelling and for a
   missing one (today `_v_name`, and `RecursionError`; p6).
3. Exceptions by kind (`IndexError`, `ValueError`, `FileNotFoundError`, ...), which first needs the C++ throw sites
   to use the four classes that exist.
4. `np.int64`, `np.int32`, `np.float32` scalars and `pathlib.Path` accepted where an int, a double or a file name
   is (all `TypeError` today; p6, p7).
5. Stubs and `py.typed` shipped, so refractor-muses can delete `stubs/refractor-framework-type-stubs`.
6. Object identity kept (`atm.pressure is pressure`), a useful `repr`, real enums in place of class-level ints
   (`rf.Pressure.DECREASING_PRESSURE` is `1`, and `True` passes for it).
7. A decision on instance attributes: refractor-muses assigns methods onto instances
   (`fm.notify_cost_function = types.MethodType(...)`), and today a misspelt attribute is accepted on every object.
8. One convention for output arguments (return them).
9. Submodules for what isn't the library's own vocabulary (generated RT types, array and vector instances, test
   problems), keeping the real classes flat under `rf`, which 1,200 references in refractor-muses rely on.
10. A check that the bindings cover the public C++ functions (`MaxAPosteriori::averaging_kernel` is missing today;
    the `.i` files are hand copies of the headers and nothing compares them).
11. Size constructors only for the class's own rank (`ArrayAd_double_1(2, 3, 4)` aborts; p10).

### DP8 Decide which interfaces can be implemented in Python
- What and where: the `%feature("director")` lines (list in Assessment 1).
- Why: an instrument project will want a `Meteorology`, a `NoiseModel`, a `Ground` or a `SurfaceTemperature` in
  Python before it wants an `XSecTable`; today the first group is impossible and nothing says why.
- Proposal: a table of interfaces with yes/no and the reason, kept beside `swig_director_table.py`, and bindings
  written from it. Small as a decision; the work is part of the nanobind phase. No break.
- When: later, with DP7.

### DP9 Logging: Python's `logging` by default, nothing on stdout
- What and where: `lib/Implementation/fp_logger.i`.
- Why: a library that prints three lines per forward model call; the bridge that avoids it is opt-in and has a
  documented crash at exit that refractor-muses works around by turning it on and off around each target. Each
  message also leaks references: `PyUnicode_FromString` for the method name and the text, and the call's result,
  are never released (`fp_logger.i:30-47`, read, not measured).
- Proposal (small): on import, install the bridge to `logging.getLogger("refractor.framework")` and register its
  removal with `atexit`; fix the references. A user who wants stdout configures `logging`. The default output
  changes (release note); refractor-muses can drop its on/off calls.
- When: before 2.0.

### DP10 Take the experiments and leftovers out of the top-level namespace
- What and where: `director/oss_forward_model*.py`, `director/spectrum_effect_none.py`, `version_util.py`,
  `python/test.sh`; the names listed under "Exposed that shouldn't be".
- Proposal (small): remove the `print()` calls and rename `OSSForwardModel` so that it doesn't differ from the C++
  class by case alone (touches two lines of refractor-muses); let `SpectrumEffectList` skip empty entries and
  delete `SpectrumEffectNone`; move `version_util.py` to `script/`; delete `python/test.sh`; `del` the stream and
  SWIG names in `__init__.py` as it already does for `np`, `os`.
- When: before 2.0; the rename is an API break for refractor-muses' TROPOMI code.

### DP11 A first page and one runnable example
- What and where: `README.md`, `doc/doxygen.h`, a new `examples/`.
- Proposal (small): a Python example that builds a forward model and runs a retrieval on data shipped in the
  package (p4 and p7 together are about 70 lines and need no file), run as a test; a README section that says how
  to assemble a system (after DP1) and lists the conventions the types don't carry (pressure order and unit,
  degrees, `setup_grid`, the state vector rules, keeping observers alive); replace the OCO-era main page; stop
  using the deprecated creator in `example_base_config.py`; give properties their docstring.
- When: before the 2.0 release.

### DP12 Small concrete classes the downstream project had to write
- What: an `Observation` from spectra; an interpolator that takes arrays and pickles; a `SpectrumSampling` with a
  given grid; an options object for the LIDORT flags; a base for "absorber with my own optical depth" (table in
  Assessment 3).
- Proposal: take them up one at a time when refractor-muses is ported; each is small and removes a subclass there.
  None is needed for 2.0.
- When: later / only if cheap.

## Not worth changing

- **The flat `rf.` namespace for the real classes.** 308 names is large but searchable, and everything downstream is
  written against it. Move the noise (DP7.9), not the classes.
- **Arrays returned as read-only copies.** It costs a copy and prevents a class of aliasing bugs; the README's
  "eliminates copying" is no longer what happens, and that is fine.
- **Creators named like the class they make.** Confusing only through `from .creator import *` in
  `factory/__init__.py`; under `creator.<module>.` the names read well. Not worth a rename unless DP1 keeps the
  layer as the main route.
- **`is_same_ptr`.** Needed today, gone with DP7.6.
- **`GenericObjectMap` and `read_shelve`/`write_shelve` as the fixture format.** Odd names (a "shelve" that is an
  XML file), but simple and used everywhere in the tests.
- **Twenty classes for a forward model.** Each is one idea; a builder (DP1) is the answer, not fewer classes.
- **jsonpickle** is a hard dependency in `pyproject.toml.in` and optional in `swig_shelve.py`; harmless.

## Bugs noticed in passing

1. Without the atmosphere as a state vector observer, a state change doesn't reach the radiance (factor 3 in the
   test), no error. Verified p11, p12; see DP2.
2. `rf.ArrayAd_double_1(2, 3, 4)` aborts the process (Debug; an optimized build would read or write out of range,
   suspected). `array_ad.i:73-77`, and `resize` at 83-87 the same (suspected, not run). Verified p10.
3. `Time`: `<` raises `TypeError`, `==` of equal times is `False`, `sorted` fails; `__cmp__` is Python 2.
   `fp_time.i:179`. Verified p6.
4. `DoubleWithUnit`: `==` of equal values is `False`, `x in [y]` likewise. Verified p2, p9.
5. `Level1bCache.number_spectrometer` is a property, a method in the base: the creators' `l1b.number_spectrometer()`
   fails with a `Level1bCache`. Verified p8.
6. A Python subclass that overrides a `%python_attribute` under its natural name, or not at all, ends in
   `RecursionError` when C++ asks (`SpectrumEffectImpBase.name`). Verified p6.
7. `read_shelve("missing.db:key")` creates `missing.db` (12 kB, an empty table) and raises `KeyError('key')`:
   `SQLiteShelf.__init__` runs `CREATE TABLE IF NOT EXISTS` in read mode too (`swig_shelve.py:227`). Verified p9.
8. `SQLiteShelf` is a `MutableMapping` whose `__len__` and `__iter__` raise "Not implemented yet", so `len`, `list`
   and `items()` fail while `dict(shelf)` and `keys()` work. Verified p9.
9. `Creator.__call__` dispatches the items of a dict result as `(key, value)` tuples (`base.py:222`). Verified p3.
10. `subscribed_observers` keeps a creator whose configuration failed. Verified p3.
11. `GenericObjectMap.__getitem__` returns `None` for a missing key; `__getattr__` raises `AttributeError()` with
    no text. Verified p9.
12. `pressure_grid(17)` and `pressure_grid(-3)` return the decreasing grid. Verified p2, p10.
13. `MaxAPosteriori::averaging_kernel` is not in `max_a_posteriori.i`. Verified p7.
14. `PythonFpLogger::flush` doesn't release the objects it makes per message. Read only (`fp_logger.i:30-47`).
15. With the atmosphere added and `update_state` never called, the Jacobian has one column (shape (5, 1)).
    Observed p5; not understood.
16. `ValueFromLevel1b`'s docstring says it "Extracts the surface pressure value from the attached meterological
    file" (copied from `ValueFromMet`); `python/test.sh` names a directory that doesn't exist.

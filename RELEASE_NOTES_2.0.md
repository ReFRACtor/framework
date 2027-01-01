# ReFRACtor framework 2.0: release notes

2.0 is under development on `develop_2_0` (`claude_notes/modernization_plan.md`). Each change a user of the
library may notice is listed here as it is made; the "Porting refractor-muses" section (plan §9) is filled in
from the plan's table when the bindings change.

## Build

* C++23 is required (C++14 before), and Boost's `regex` library is no longer used.
* CMake 3.27 or newer is required (3.13 before).
* CMake refuses Boost older than 1.92 and, for the bindings, python older than 3.13 (1.72 and 3.7 before): the oldest
  versions that are tested.
* Boost.Serialization is required: framework's code no longer has `#ifdef FP_HAVE_BOOST_SERIALIZATION` guards
  (there was no way to build without it already: `fp_config.h` always defined the macro). `refractor_config.h` still
  defines it, for code outside framework that tests it.
* **The CMake package is new.** `find_package(Refractor)` gives the target `refractor::refractor`; link it, and it brings
  its include directories, C++23, `-pthread` and the libraries framework's headers use (Blitz, Boost, Eigen, GSL, HDF5).
  It is in `lib/cmake/Refractor` (before, `cmake/`), names no path of the machine it was built on, and replaces the
  variables `REFRACTOR_INCLUDE_DIRS`, `REFRACTOR_LIBRARIES` and `REFRACTOR_PYTHON_LIBRARIES`, the `python` component and
  the installed `cmake/Modules`. The SWIG module is no longer one of its targets.
  * C++ code that uses framework **includes its headers as `#include "refractor/x.h"`**, not `"x.h"`. framework's own
    headers go on including each other by bare name.
  * Headers only framework's unit tests use (`derivative_test_support.h`, `serialize_all_instances.h` and others) are not
    installed, nor Lua's in a build without Lua.
  * Installing over an older framework leaves its files: delete `cmake/`, `include/refractor/` and
    `share/refractor/swig/` in the prefix first (CMake can find the old package before the new one).
  * `-DREFRACTOR_INSTALL_SDK=OFF` leaves out the headers, `.i` files and CMake package (install component `sdk`).
* Release builds have `_FORTIFY_SOURCE=2`, glibc's checks of buffer sizes.
* Macros for a serialized class: `FP_SERIALIZABLE()`, `FP_SERIALIZABLE_SPLIT()`, `FP_SERIALIZABLE_WITH_SPLIT()`,
  `FP_BASE_OBJECT_NVP`, `FP_SPLIT_SAVE_LOAD` and `register_serialized_base`, in place of Boost's names. The archives are
  the same; code outside framework that uses Boost's names still works.
* `refractor_config.h` is the one configuration header; `fp_config.h`, the same file under another name, is gone. It now defines
  `SWIG_MAPPER_NAMESPACE` too, so code that uses framework's installed headers doesn't have to (a definition as
  `FullPhysics` is harmless).
* `FeDisableException` works in code built outside framework: it did nothing there, because its header tested a macro only
  framework's own build defines.
* framework's own C++ is compiled with `-Wall -Wextra` in every build type (before, only conda's Debug flags had
  them); `-DREFRACTOR_WERROR=ON` makes these warnings errors. Every build type defines `_GLIBCXX_ASSERTIONS`
  (libstdc++'s precondition checks, e.g. an index out of range in `std::vector::operator[]` aborts); measured in
  Release, the cost is within the run-to-run noise. `-DREFRACTOR_GLIBCXX_ASSERTIONS=OFF` turns them off.
* **The `ReleaseFast` build type is gone.** It was added in 2022 (`-Ofast -march=native` for the C++, C and
  Fortran, LIDORT, VLIDORT and 2stream included) as a performance experiment and has had no user since. In 2026 it
  no longer worked: with gcc 16 and the current RT code twelve LIDORT/VLIDORT test suites never finished; with the
  RT libraries at the normal flags, `-ffast-math` removed framework's NaN checks (seven python tests), tripped the
  tests' floating-point traps (seven C++ suites), put one BRDF kernel 1.3e-6 off its reference and made LIDORT
  reject one test configuration, and it was not measurably faster than `Release`. It is treated as an unmaintained
  experiment and removed; `Release` is the optimized build. `CMAKE_BUILD_TYPE=ReleaseFast` now gets no flags of its
  own.
* **The AER OSS classes are built only with `-DREFRACTOR_OSS=ON`** (`OssMasters` and its inputs and outputs,
  `OssForwardModel`, `OssRetrievalFlags`, their SWIG wrappers and tests). Before, they were built when CMake found
  `liboss`, `libfoss` and `libcoss`; the `muses-oss` conda package has only `liboss.so`, so they were never built.
  `FindOSS.cmake` now needs only `liboss` and `oss_ir_module.mod` (under `OSS_DIR`). `OSS_DATA_DIR` names the
  directory of the OSS data files the tests read (`refractor_test_data/OSP/OSS_FM`). `env/oss` and
  `make -C env configure VARIANT=oss` give a build with them.
* The LIDORT, VLIDORT, 2stream and first order interface files (`lib/RadiativeTransfer/*_interface*`) are written by
  `script/rt_interface_generation`, which was a repository of its own. Don't edit them: change the templates and run
  `script/check_rt_interface.sh --write` (or `ninja rt_interface`). A build doesn't need the generator.
* The Python packages are described by `pyproject.toml` files, which CMake writes with the release number in them;
  `setup.py` is gone, so `pip install .` at the top of the source no longer works. Install with CMake.
  `refractor.framework.__version__` is new. Python 3.13 or later is required.
* The program `run_rf_config.py` is now `run_rf_config`, an entry point of the package. Delete a `bin/run_rf_config.py` left
  from an earlier install.
* New program `create_solar_tables`: writes the solar absorption and continuum of given bands to a file like
  `l2_solar_model.h5`. It replaces `support/utils/create_solar_tables.py`, which no longer ran, and takes the bands on
  the command line, not from a configuration.
* The library is `librefractor.so.2` (`librefractor.so` is a link to it): code linked with 1.x has to be linked again.
* The data files are in the Python package, `refractor/framework/data`, and found there: `REFRACTOR_INPUT_PATH` is needed no
  longer, and still overrides the directory if it is set. **Remove a setting of it to `<prefix>/etc/refractor/input`** (an
  old conda activation script has one), which no longer exists. The Lua configuration stays in `etc/refractor/config`; a
  Lua configuration that takes data from `../input` beside it has to name the package's directory.
* The licences are installed, in `share/licenses/refractor-framework`.

## API changes

* `IfstreamCs(Fname, Comment_start)`: `Comment_start` is plain text, no longer a regular expression. Each line is
  cut at the first occurrence of it. A comment start that was meant as a pattern (none is known: framework passes
  only the default `"#"`) must be replaced by the literal text.

* A simulation of a configuration that has a solver writes its spectra under `Simulation/Step_N/Spectrum`, beside
  its atmosphere and state vector, no longer under `Retrieval/Step_N/Initial/Spectrum`. The values are the same; a
  reader of the old path must use the new one.
* `.json` shelves (`write_shelve`/`read_shelve` with jsonpickle) keep dictionary keys that aren't strings
  (`{3: "x"}` used to read back as `{"3": "x"}`). Existing `.json` files still read.
* Writing an archive (`serialize_write`, `serialize_write_binary`, `write_shelve` to `.xml`/`.bin` and their `.gz`
  forms) raises a `RuntimeError` naming the file and the reason when the file can't be opened (a directory that
  doesn't exist, no permission, a directory of that name) or a write fails (a full disk). These used to return
  without an error and without writing the file, or for a large `.gz` file hang at 100% CPU.
* `FmNLLSProblem` is a subclass of `NLLSProblem` in Python, as it is in C++ (its `.i` declared it with no base), so
  it has `NLLSProblem`'s functions and properties (`cost`, `residual_x`, ...) and can be pickled; pickling used to
  raise a `TypeError`.
* Reading an archive file that isn't one, or is damaged (`serialize_read_generic`, `serialize_read_binary_generic`,
  `read_shelve`), raises a `RuntimeError` that names the file ("Trouble reading file ..."), in place of Boost's
  "input stream error" (followed by an unrelated system error text) or `std::bad_alloc`. A file that can't be opened
  says "Trouble opening file ... for reading: <reason>".
* Saving, loading or pickling an object that holds a LIDORT or VLIDORT master makes its temporary file in the system's
  temporary directory (`TMPDIR`). It was made in the current directory, or the archive's for a load, and ended the
  process when that wasn't writable.
* `read_shelve` and `write_shelve` check the name first: a name that isn't a str or a path is a `TypeError`, one
  that is neither an archive file (`.xml`, `.bin`, optionally `.gz`, `.json`) nor `file.db:key` a `ValueError`
  saying so (these were `AttributeError`, `IndexError` or "not enough values to unpack"). `read_shelve`,
  `write_shelve` and `shelve_time_after` all accept a `pathlib.Path` (`shelve_time_after` raised a `TypeError` for
  one).
* `refractor.framework.factory.param.ParamError` derives from `Exception`, no longer from `BaseException`, so
  `except Exception` catches a configuration parameter error. Code that relied on it passing through an
  `except Exception` (none is known) must catch it first; a type stub that declares it a `BaseException`
  (refractor-muses' `param.pyi`) is still valid, only less exact.
* **Code kept for history or compatibility moved to `Heritage`** (`lib/Heritage/README` lists it). In C++ and under
  `rf.` nothing changes: the headers are installed where they were, and `rf.ConnorSolver` and the others keep their
  names. In Python these moved to `refractor.framework.heritage`, which is not imported with the package:
  `StrategyExecutor`, `ConfigurationInterface` and `ConfigurationCreator` (`from refractor.framework.heritage import
  StrategyExecutor`; the modules are `heritage.strategy_executor` and `heritage.configuration_interface`), the output
  classes (`refractor.framework.output` is `refractor.framework.heritage.output`), and the creator
  `creator.retrieval.LegacyConnorSolver` (`heritage.LegacyConnorSolver`). `load_config_module` and the rest of
  `executor/config.py` stay in `refractor.framework.executor`.
* **`import refractor.framework` gives the C++ classes, the Python classes of `director`, the shelve functions and the data
  file names, and nothing else.** The configuration layer is imported from its subpackages:
  `from refractor.framework.factory import creator, param, process_config`,
  `from refractor.framework.config import refractor_config, strategy_list`,
  `from refractor.framework.executor import load_config_module, find_config_function`. These were also `rf.creator`,
  `rf.process_config` and so on, or `from refractor.framework import creator`. Modules that leaked in are gone too
  (`rf.np`, `rf.os`, `rf.re`, ...), and from a star import: import `numpy` yourself. netCDF4 is imported only by what
  uses it.
* **`read_shelve` no longer runs an `extra_python_init.py` it finds beside the file** (or the code under the key
  `_extra_python_init` of a sqlite shelve): pass `run_init=True` for that. The file then runs once in a process until it
  changes, not at every read, and with its own globals, so its functions see its imports.
* The executor's `ConfigurationCreator` (what `StrategyExecutor` and `run_rf_config.py` make from a configuration
  function) raises a `TypeError` naming `ConnorSolverMAP` when the configuration's solver is a `ConnorSolver`
  (made by `LegacyConnorSolver`). Such a solver isn't an `IterativeSolver`, so it was never
  captured (`config.solver` was `None` and a retrieval stopped with "Solver object was not defined in
  configuration"). A configuration for the executor uses `creator.retrieval.ConnorSolverMAP` (the same Connor
  steps on the MAP problem, with one more parameter, `max_cost_function_calls`). The example configurations
  (`test/unit/config/*_example_config.py`) now use it; `LegacyConnorSolver` itself is unchanged.
* The configuration fixtures (`test/unit/data/in/configuration_fixture/*.bin.gz`) hold no `solver` any more, and
  `initial_guess`, `a_priori` and `covariance` as `ArrayWithUnit` (`["initial_guess"].value` is the numpy array)
  in place of a `CompositeInitialGuess`. A test that needs a `ConnorSolver` makes one from the fixture's
  `state_vector`, `forward_model` and `observation`.
* `ErrorAnalysis` takes a `MaxAPosteriori` only. The error analysis of a `ConnorSolver` is the new
  `ConnorErrorAnalysis` (same arguments as before, derived from `ErrorAnalysis`), in C++, Python and Lua.
  `config_common.lua` makes the right one; its other branch (a configuration with an `iter_solver`) called
  `ErrorAnalysis` without the observation, which no constructor accepts, and now passes it.
* `Observer<T>`, `CacheInvalidatedObserver` and `Observable<T>` can't be copied or moved (a copy registered the
  original, or notified observers that never registered with it), so neither can a class derived from them unless
  it writes its own copy constructor (which then decides whether the copy registers). In Python, the `cache`
  attribute of `PressureImpBase` and `TemperatureImpBase` subclasses is read-only.
* Blitz array serialization (`blitz_array_serialize_support.h`) is one template for every rank: the typedefs
  `blitz_double_array_1d` ... `blitz_short_array_5d` are gone, and the header no longer includes
  `auto_derivative.h`. float, unsigned int, short and unsigned short arrays and rank 5 `AutoDerivative<double>`
  arrays can now be serialized; a loaded array is always row-major (loading into a column-major array scrambled
  it). The archive format is unchanged. A project adds its own element types in `fp_blitz_serialize_types.h`.
  Saving an array whose base isn't 0 (e.g. one made with `blitz::fortranArray`, base 1) now throws, with the
  rank and the base in the message: the archive doesn't record the base, so such an array was read back with
  base 0. No framework class saves one; a class that does reindexes the array (or copies it) before saving.
* `ApplyInstrumentUnits`, `SpectrallyResolvedNoise`, `BadSampleNoiseModel`, `Level1bAverage`,
  `Level1bScaleRadiance`, `IlsFastApply`, `AerosolPropertyRhHdf` and `ChisqConvergence` can be serialized
  (`serialize_write`, `write_shelve`) and pickled; an object holding one (an instrument, a forward model, a
  `ConnorSolver`) used to fail with "unregistered class". In Python, `Level1bAverage` (from a list of `Level1b`)
  and `Level1bScaleRadiance` can now be constructed: the wrapper had taken them for abstract ("No constructor
  defined").
* Archive format: an `Observable`'s observer lists now hold only the observers written in the same archive. An
  observer outside the archive (e.g. the caches of the objects that use a pressure, when the pressure is written
  alone), or one that no longer exists, used to be written as a null entry, read back as one and kept, so an
  object read and written again could grow (a `ChapmanBoaRT` gained 3 entries per round trip). Archives written
  before still read: their null entries are dropped when read, so writing such an object again gives what a fresh
  write gives (smaller than the old file). Archives from 2.0 hold no null entries, so their bytes differ from the
  ones the earlier code wrote for the same object.
* An observer may now remove itself (or another observer) from an `Observable` in its `notify_update` or
  `invalidate_cache`; this crashed. An observer whose `notify_add` throws is no longer left registered.
* `ModelMeasure.uncert_weighted_jac_inner_product` and `MaxAPosteriori.averaging_kernel`: with a measurement that
  depends on the state, both now use the residual's Jacobian (model Jacobian less the measurement Jacobian), as
  `a_posteriori_covariance` does; they used the model Jacobian alone. Unchanged for a constant measurement.
* `MaxAPosteriori`'s functions that use the current parameters (`parameter_a_priori_diff`,
  `cov_weighted_parameter_a_priori_diff`, `model_measure_diff_aug`, `weighted_model_measure_diff_aug`,
  `weighted_jacobian_aug`, `a_posteriori_covariance`, `averaging_kernel`, `param_a_posteriori_uncertainty`) raise an
  exception (`RuntimeError` in Python) when called before the parameters are set, instead of aborting (Debug) or
  reading past an empty array.
* State elements that take a `StateMapping` now give the physical value with any mapping, not the retrieval (state
  vector) value: `CloudFractionFromState.cloud_fraction` (and its setter), `FluorescenceEffect`
  (`fluorescence_at_reference`, `fluorescence_slope` and the effect), `GroundCoxmunk.windspeed` (and the surface
  parameter given to the RT), `RamanSiorisEffect`'s scale factor, `Cloud3dEffect.offset` and `slope`. Results differ
  only with a nonlinear mapping (e.g. `StateMappingLog`); with the default linear mapping they are the same.
* `MerraAerosol.add_aerosol` raises once `aerosol()` has been called: the aerosol is made once, and an aerosol added
  later went into the state vector but not into the aerosol. Add every aerosol first.
* Reading an archive that holds a LIDORT or VLIDORT interface class (`*_Masters`, the drivers and RTs that hold
  one) in a build whose LIDORT or VLIDORT maxima differ from those of the build that wrote it raises an exception
  naming the class and the two record sizes; it used to end the process ("Fortran runtime error: I/O past end of
  record"). Such archives can still be read only by a build with the same maxima.
* `TwostreamRtDriver` and `FirstOrderDriver` refuse a number of layers outside 1 to the maximum LIDORT was built
  with (`Lidort_Pars.maxlayers()`), and the `setup_height_grid` of the LIDORT, VLIDORT and first order drivers a
  height grid with no layers or more than that maximum, with a `RuntimeError` naming the number. These used to be
  taken, and the first use aborted (Debug) or wrote past the RT's arrays (an optimized build).
* An index out of range raises a `RuntimeError` in `state_vector_name_i` of the ground classes and `AbsorberVmrLevel`,
  `GroundCoxmunk.refractive_index` and `surface_parameter`, the `stokes` functions of `LsiRt` and
  `LRadRtFixedStokesCoefficient`, `AbsorberAbsco.integrand` and `gravity_sublayer`, the 2stream BRDF driver's
  `do_kparams_derivs`, and `StandardForwardModel`'s `speceff_size2` and `speceff_val`. It ended Python or read beyond the end of an array.
* `AtmosphereStandard.column_optical_depth` and `AtmosphereLegacy.column_optical_depth` raise a `RuntimeError` for
  a gas the absorber doesn't have ("Gas named XX is not in the absorber") and for a spectrometer index out of range;
  both crashed (a Debug build aborted, an optimized one read outside the array).
* `AbsorberAbsco` and `AbsorberXSec` range-check the spectrometer index of `optical_depth_each_layer` (and
  `_nder`), `total_air_number_density_layer`, `gas_number_density_layer` and the functions built on them (`xgas`,
  the column thicknesses, the pressure weighting function): an index out of range raises a `RuntimeError`; it
  crashed (a segmentation fault or an abort).
* `NLLSSolverLM.solve()` stops with the status `ERROR` when the residual or the Jacobian isn't finite (NaN or
  infinite parameters, or a model that gives NaN), as it does when the problem reports an error. It used to loop
  forever.
* `PressureSigma` raises a `RuntimeError` when a level's pressure isn't finite (a NaN or infinite surface
  pressure, from the constructor or the state vector, or a NaN coefficient), naming the level; the grid used to be
  NaN. `PressureWithCloudHandling` refuses a NaN cloud pressure level (constructor and setter), which used to keep
  every level as if there were no cloud.
* Range checks that refused a valid end of their range now take it: the layer interpolation value 1 of
  `SimpleRefractiveIndex` and `OcoRefractiveIndex.at_layer` (the level above the layer; 0, the level below, was
  already taken); a latitude of +-90, a solar zenith of 90 and a solar azimuth of 360 degrees in
  `SolarDopplerShiftPolynomial`; a drop factor of 1 in `ChisqConvergence` (gamma not reduced; a boost factor of 1
  was already taken); a relative azimuth of 360 degrees in the LIDORT, VLIDORT and 2stream RTs (`SpurrRt`) and
  `LRadRt` (LIDORT and VLIDORT take [0, 360]). The solar zenith (LIDORT refuses 90) and viewing zenith checks of
  the RTs are unchanged. A NaN is still refused by each. New: `range_check_inclusive` in `fp_exception.h`.
* `AbsorberAbsco.optical_depth_each_layer` (and `_nder`) and `AbsorberXSec.optical_depth_each_layer` raise a
  `RuntimeError` for a wavenumber that isn't finite, and so does everything that asks the absorber, e.g.
  `AtmosphereStandard.optical_depth_wrt_rt` and the RTs. `AbsorberAbsco` gave an optical depth of 0 for NaN (no
  table has data there, which reads as no absorption), the atmosphere NaN, `AbsorberXSec` NaN, or a finite value
  extrapolated from its tables for an infinity.
* A Python function passed to Lua (`LuaCallbackWrap`, a Lua build) failed with `AttributeError` from Python 3.11
  on (`inspect.getargspec`); it works again, including functions of 6 and 10 arguments, which had typos. More than
  10 arguments raise `ValueError` (it raised a `TypeError` about raising a string).
* `print_parent()` (Python and C++) returned "blah" whatever the object printed; it now returns the object's print,
  indented by four spaces. A print (`print_to_string()`, `str()` in Python) or an exception message shorter than 4
  characters came out with the rest of "blah" after it ("x" as "xlah", an empty message as "blah"); it is now what
  was written.
* `Level1bInfo` and `ExampleLevel1bInfo` can be printed (`<<` in C++, `print_to_string()` in Python); neither
  compiled before.
* `RamanSiorisEffect.apply_raman_effect` (used by a Python subclass, e.g. refractor-muses' `MusesRaman`) raises a
  `RuntimeError` when the temperatures aren't one per atmosphere layer; it aborted (Debug) or read outside the
  array (an optimized build).
* `InstrumentDoppler`, `FluorescenceEffect`, `RamanSiorisEffect`, `Cloud3dEffect`, `SolarAbsorptionAndContinuum` and
  `SolarReferenceSpectrum` print their own description (`<<`, `print_to_string()`, `str()` in Python), which
  includes their parameters; they printed "SpectrumEffectImpBase" or "SpectrumEffect". So does a `StandardForwardModel`
  holding them. Their `print` takes the base class's optional `Short_form` argument.
* `ForwardModelWithCloudHandling` prints "ForwardModelWithCloudHandling" (it was misspelt "Foward...").
* `ArrayAd(value, jacobian)` (C++, and `ArrayAd_double_N(value, jacobian)` in Python) raises a `RuntimeError` when
  the jacobian's first extents aren't the value's shape (an empty jacobian, no variables, is still taken). It was
  accepted, and the object read or wrote outside the jacobian later.
* An empty `ArrayAd()` (C++) is a constant: `is_constant()` is true, `number_variable()` is 0 (it was 1, with a
  Jacobian of no rows) and the `const` `jacobian()` is empty. An archive written before keeps what it holds. Code
  that fills one by setting `value()` and `jacobian()` directly has to assign or `reference` an
  `ArrayAd(value, jacobian)` instead, or the Jacobian is ignored. `>>` always makes the array read not a constant.
* `np.asarray(a)` of an `ArrayAd_double_1` to `_3` gives the object array of `AutoDerivativeDouble` again; it raised
  `AttributeError` (`np.object` is gone from numpy).
* `ArrayAd_double_N` (and `ArrayAdWithUnit_double_N`) element access from Python, `a[i, j]`, `a[i, j] = x`, `read`
  and `write`, raises `IndexError` for an index outside the array, negative ones included, or the wrong number of
  indexes; it read or wrote outside the array (a Debug build aborted). A negative index isn't counted from the end.
* `SpectralRange(data, units, uncertainty)` raises a `RuntimeError` when the uncertainty is neither empty nor as long
  as the data, and so does setting `data_ad` to data of another length when there is an uncertainty. Both were
  taken.
* `copy()` of `SpectralRange`, `SpectralDomain`, `Spectrum` and `NamedSpectrum` in Python keeps the uncertainty and
  the sample index (it dropped both). It returns the C++ class, not a Python subclass of it.
* A number divided by a `Unit` or an `AutoDerivativeDouble` in Python (`2.0 / rf.Unit("m")`, `1 / x`) works; it
  raised `TypeError`.
* `rf.ObserverNamedSpectrumVector` exists (it was only in `refractor.framework_swig.named_spectrum`).
* `ForwardModelSpectralGrid`'s grid functions (`low_resolution_grid`, `high_resolution_grid`,
  `high_resolution_interpolated_grid`, `interpolate_spectrum`, `pixel_list`) and `number_spectrometer` are virtual,
  so a Python subclass's version is used by C++ (the forward model, the spectrum effects, and the base class's own
  functions that call each other). Before, C++ always used the base class's. `OSSForwardModelSpectralGrid`'s
  `high_resolution_grid` now reaches C++ code given that grid; no C++ code in framework is given it today.
* `SolarAbsorptionGfitFile.solar_absorption_spectrum` raises a `RuntimeError` naming the line list and the reason
  when the file is missing, its size isn't a multiple of the record length, the record length in its name isn't
  108 (or isn't a number), or fewer than two spectral points are asked for. The Fortran reader used to end the
  whole process (with status 0, after printing a line) in each of these cases.
* C++ constructors that take one argument are `explicit`, except those of the types used as numbers (`ArrayAd`,
  `AutoDerivative`, `DoubleWithUnit`, their variants with units, `GslMatrix`, `GslVector`), `Time`, `Unit`
  and `SpectralDomain`: name the type where a value was converted silently. Python isn't affected.
* `GroundLambertian`, `GroundEmissivityPolynomial`, `GroundRossLi` and the `GroundBrdf` classes take the right
  coefficients from a table in Fortran order, a slice or a reversed one. They read it as if it were in C order, with no
  error. `NonuniformSpectrumSampling` and `ErrorAnalysis.signal_level` no longer write outside of a reversed array.
* An `Exception`'s message (`what()`, and the message of the Python exception) no longer ends in a stack trace. The trace
  is `Exception::stacktrace()`, with function names, files and lines where the build has debug information;
  `Exception::capture_stacktrace(false)` turns it off. `boost/backtrace.hpp`, `boost::trace` and the base class
  `boost::backtrace` are gone.
* New classes derived from `Exception`: `TypeError`, `IndexException`, `ValueException` and `FileException`. The library
  still throws `Exception` nearly everywhere; code moves to them as it is changed.
* An `Exception` can be made from a format string, `Exception("Line {} out of range", ln)`, and anything `Printable`
  works with `std::format`.
* `range_check`, `range_check_inclusive`, `range_min_check`, `range_max_check` and `gsl_check` are functions in
  `FullPhysics`, not macros: code outside that namespace has to name it.
* `Printable<T>` can only be a base of `T` itself.
* C++ classes that clean up a resource (`IlsFastApply`, `HdfFileGenerating`, `OutputHdfIteration`, `GlobalFixture` and
  others) can't be copied, and the `*ImpBase` and problem state classes can't be assigned: a copy freed the resource a
  second time.
* `NamedSpectrum` and `ExampleMetFile` print their own text through a pointer to their base class too.
* `HdfFileGenerating`'s destructor logs an error when it can't close or rename the file; the exception it threw ended the
  process. `close()` still throws.
* A LIDORT or VLIDORT failure (`LidortRt`, `VlidortRt`, their drivers, and the `*_Masters` classes' `run`) raises
  an exception with the reason: the input check's messages and actions, or the calculation's message and traces. The
  message had only the file and line, and the reason was printed to stderr; it no longer is. The status codes are in
  the master object (`lidort_out().status()`).
* A Python subclass of `AbsorberVmrImpBase` can be used by C++ code that calls `vmr_grid` (`AbsorberXSec`), and can
  override `vmr_grid`. It ended in `RecursionError`.
* `IlsGrating(sample_grid, ils_function, half_width)` takes the half width as a `DoubleWithUnit` only; a plain number
  raises `TypeError`. The wrapper had a constructor for a number that the C++ class doesn't have: the number became
  a half width without a unit and `apply_ils` failed converting it.
* `SpeciesOSP`: a missing covariance or constraint directory raises its message (it raised `NameError`), and a
  missing climatology directory's message names the species.
* `plot_microwindows(..., meas_uncert=..., show_residual=True)` plots the residual divided by the uncertainty (it
  raised `NameError`).
* The AER OSS classes (built with `REFRACTOR_OSS`, above): `OssForwardModel` takes the absorbers as a `const`
  vector (a python list can now be passed); its `num_channels` is the number of channel domains given (one if
  none), and `spectral_domain(i)` is sensor `i`'s channels (it was every OSS channel, while `radiance(i)` returned
  only the sensor's). `OssMasters::run_fwd_model` returns `xk_em` and `xk_rf` with a column per point of the
  surface grid passed to it (it used the initialization's `num_surf_points`, while liboss writes one per grid
  point), and raises an exception when an input array's size doesn't match the number of levels, gases, surface
  or cloud grid points it passes to liboss. `OssFixedOutputs::sensor_spectral_point` is filled in (one entry per
  channel domain).

* The public enums (`HdfFile::Mode`, `LogImp::log_level`, `Pressure::TypePreference` and `PressureGridType`,
  `SpectralDomain::TypePreference`, `IterativeSolver::status_t`, `CostFunc::message_t`, `FitStatistic::OUTCOME`,
  `AbscoHdf` and `AbscoAer`'s `InterpolationType`, `LinearInterpolate`'s `BehaviorOutOfRange`,
  `PCABinning::Method`, `LRadDriver::PsMode`, `LRadRtBase::BrdfType`, `SpurrBrdfType`) have the fixed underlying
  type `int`. Their values and size are unchanged; an int that is none of an enum's values (from Python, or a cast)
  is now a defined value, which the classes that check for one report as before (an exception, "NONE",
  "UNKNOWN", or `DETECT` for `LRadDriver`), where it used to be undefined behavior. `HdfFile` with an unknown mode
  says "Unknown HdfFile mode N" (it said "This shouldn't happen").
* `Lidort_Pars` and `VLidort_Pars` have `rossthick_scaled_idx` and `lisparse_scaled_idx`, and the VLIDORT masters have
  `print_parent` in Python, as the LIDORT ones.
* The array setters of the LIDORT, VLIDORT, 2stream and first order interface classes raise a `RuntimeError` when
  the array given hasn't the shape of the one it is copied into. A Debug build ended the process, another build
  read or wrote past the end of the smaller array. A one-dimensional logical array of LIDORT or VLIDORT may still be shorter.
* `Lidort_Brdf_Sup_Accessories` and `VLidort_Vbrdf_Sup_Accessories` can be read back from an archive (it ended the process).
* `StateVector.update_state` refuses a value or a variance that isn't a finite number, naming the element, before it
  changes anything. A NaN went to the components, and one that raised left the others with it.
* `StateVector.attach(obs, start)` attaches an object at a given index, in place of writing `observer_claimed_size` before
  `add_observer` and restoring it after. If the state vector already has a state that long, the object is updated with it, so it has
  its derivatives without an `update_state(sv.state)`; a state of another layout must be replaced with `update_state` before use. `StateVector.blocks` lists the name, start and length of what each attached
  object uses; `check_blocks()` raises for elements used twice or by nothing. `GenericObject.find_unattached_state()` lists the
  subobjects that have state vector elements but aren't attached. Setting `observer_claimed_size` to place an object is deprecated
  and goes in the release after 2.0; setting it to the total size stays.
* `StateVector.update_state` refuses a state too short for an attached object before it changes anything.
* `RadianceScalingSvFit` and `RadianceScalingSvMusesFit` removed from a state vector lose its derivatives. They kept scaling the radiance with
  them, which a later state then mixed with its own.
* `StateVector.remove_observer(obs)` no longer keeps the object's state because an earlier call asked to.
* Archives and pickles of an object that is part of the state (a pressure, a gas, a ground, ...) have its own part of the state and
  covariance, not all of them. Old ones can be read. C++: `SubStateVectorObserver` has no `sv_full` and `sv_cov_full` any more.
* `FirstOrderRt`: changing the driver's sphericity (`set_plane_parallel` and the two others) after a calculation takes effect at once. The old
  geometry was used until the angles or heights changed.
* A Gaussian aerosol that isn't retrieved, with a surface pressure that is, raised an exception about the number of variables; its extinction
  now has the pressure's derivatives.
* An object removed from a state vector with `Keep_state_when_removed` keeps its values and covariance, but no longer the derivatives
  with respect to that state vector. They were left at its size, and mixed with the ones of a smaller state in the next retrieval step.
* `StateVector.default_state_vector_name` and `StateVectorObserver.sv_name` are saved in archives (and pickles); they came back empty.
* C++: `SubStateVectorArray2<Base, ObservableBase>` is now `SubStateVectorArray<Base, ObservableBase>`, whose second argument is `Base`
  when left out, and `SUB_STATE_VECTOR_ARRAY2_SERIALIZE` is gone. The Python names and the archives don't change.
* C++: the classes on `SubStateVectorArray` (the `*ImpBase` classes and everything derived from them: `PressureSigma`,
  `TemperatureMet`, `GroundLambertian`, ...) derive from what is above them with plain, not virtual, inheritance, and `ObservationSv`
  so from `Observation`; only `StateVectorObserver` is still a virtual base. A constructor passes arguments to its own base class and
  can no longer name one further up. A class derived from two of these classes would have the interface twice: derive from one
  of them, and hold the other as a member. Python code and archives aren't affected, but for the next item.
* `RadianceScalingSvFit` and `RadianceScalingSvMusesFit` derive from the new `SubStateVectorArrayRadianceScaling`
  (`SubStateVectorArray<RadianceScaling, InstrumentCorrection>`), no longer from `SubStateVectorArrayInstrumentCorrection`. An archive
  of one of these two from an earlier version can't be read, and says so.
  In Python they have no `coeff`, `cov` and `mapping`, which are protected in C++: read `coefficient`, `statevector_covariance` and
  `state_mapping`.
* `StateMapping.retrieval_size(n)` is the number of retrieval values for a state of `n` values. `MaxAPosterioriSqrtConstraint` uses it
  in place of `retrieval_state` of zeros, which replaced the values a `StateMappingAtIndexes` keeps. A mapping written in Python that
  keeps something of the state it is given should have its own `retrieval_size`.
* `StateMappingAtIndexes.mapped_state` returns a copy (the next call changed an earlier result). An object that takes a
  `StateMappingAtIndexes`, or a `StateMappingComposite` with one in it, keeps its own copy, so one mapping can be given to several
  objects; the values the first one doesn't retrieve became the second one's. Its `state_mapping` isn't the object passed in then.
* `StateMappingBasisMatrix.from_x_subset`, `from_x_subset_exclude_gap` and `make_maps`, the class methods refractor-muses added to
  the class, are in framework. A retrieval grid with fewer than two points, out of order or with duplicates raises a `ValueError`.
* `TemperatureLevel`, `TemperatureLevelOffset`, `AbsorberVmrLevel`, `AerosolShapeGaussian` and the other classes on `TemperatureImpBase`,
  `AbsorberVmrImpBase` and `AerosolExtinctionImpBase` follow a change of the pressure they were made with. When only the pressure
  changed (in a retrieval of the surface pressure without the temperature, for example) they kept the values and derivatives for the
  old levels. A profile made with a `PressureWithCloudHandling` now fails when the cloud is switched on, since its levels are then
  fewer: make it with the clear pressure, as the creators do.
* The RT classes read the number of layers and the surface type at the start of a calculation, not when told of a change, when some
  parts of the atmosphere may not have been updated. `AtmosphereStandard` tells its observers of a change of the absorber or of the
  aerosol once, not twice.
* Two `AutoDerivative` whose gradients have different sizes raise an exception when combined. A Release build gave a wrong result,
  with values from outside of the shorter gradient.
* `ConnorSolverMAP` leaves the problem, the state vector and the fit statistic at the last good point when it gives up after too many
  diverging steps, or when the model gives a value that isn't finite. They stayed at the point that was refused.
  The heritage `ConnorSolver` too, for its solution and statistic after too many diverging steps.
* Copies of `SpectralDomain`, `SpectralRange`, `Spectrum` and `NamedSpectrum` in C++ have their own data, however they are made. Copy
  construction shared it for a `SpectralRange`, and for the sample index of a `SpectralDomain`, while assignment copied. They can be
  moved. `ArrayAd` and `blitz::Array` still share their data when copied, so a spectrum made from an array shares it with that array.
  In Python `spectrum.spectral_range` is still the spectrum's own data, so a `SpectrumEffect` can change it, an element at a time:
  `spectrum.spectral_range.data_ad[i] = value`.
  What `Level1b.radiance(i)` returns is a copy, also for a `Level1bCache`.
* C++: `SpurrBrdfType` is an `enum class`: write `SpurrBrdfType::LAMBERTIAN`, not `LAMBERTIAN`. The Spurr drivers, their BRDF drivers and
  `SpurrRt::surface_type` take and return it in place of `int`, so a class that overrides `surface_type`, `initialize_brdf_inputs`,
  `setup_brdf_inputs`, `initialize_brdf_kernel`, `initialize_kernel_parameters` or one of the `reflectance_` functions changes its signature.
  A driver without a surface type returns `SpurrBrdfType::NOT_SET` (still -1). `LRadDriver` and `LRadRtBase::surface_type` have L-Rad's
  own type, `LRadDriver::BrdfType` (also `LRadRtBase::BrdfType`), where Cox-Munk is 2 and not 9. `LogImp::log_level` is an `enum class`
  too; `LogImp::DEBUG` still works. Use `std::to_underlying` where the number is needed. The indexes of `GroundBrdf` and `GroundRossLi`
  and `Unit::number_base_unit` are `int` constants, so the type `ParamIndex` is gone. Python and archives don't change.
* **A forward model is ready to use once constructed.** `ForwardModel.setup_grid()` does nothing, is deprecated and will be removed in the
  release after 2.0; `OssForwardModel` still needs it. A forward model written in Python doesn't have to define it. The setters of
  `StandardForwardModel` for the instrument, the spectral window and the sampling make a new spectral grid, which replaces one set
  through `spectral_grid`: set that last. The Python `OSSForwardModel` reads its training file in the constructor.
* `RadiativeTransfer` has only `reflectance`. `number_stokes`, `number_spectrometer`, `stokes` and `stokes_and_jacobian` are in
  `RadiativeTransferFixedStokesCoefficient`, the base of LIDORT, VLIDORT, 2stream, L-Rad, LSI and PCA. A radiative transfer written in
  Python on `RadiativeTransferImpBase` needs to define only `reflectance`.
* The units of what an RT returns are right when thermal emission is the only source, W / m^2 / sr / cm^-1, and for `ChapmanBoaRT`, a
  transmittance without units; both were labelled sr^-1. The numbers are the same. With a
  solar model `ChapmanBoaRT`'s radiance has the solar spectrum's units, without sr^-1, so a measurement per steradian to compare it
  with needs `ApplyInstrumentUnits`. `RadiativeTransferFixedStokesCoefficient` has
  `reflectance_units`. A solar model accepts a spectrum without units, and now refuses one of thermal emission, which it multiplied
  by the solar spectrum before.
* The Python `OSSForwardModel` keeps the grid of the instrument, window and sampling it was made with: make a new one to replace a part.
* `StandardForwardModel.radiance(i, True)` returns no Jacobian. Before, the instrument and the spectrum effects still calculated the
  one of their own parameters. `Instrument.apply_instrument_model` has a fourth argument `Skip_jacobian`, false by default; an
  instrument written in Python has to accept it.
* An archive or pickle of `LidortRt`, `VlidortRt`, `FirstOrderRt`, and of what contains one, has what the driver's functions set
  (`set_plane_parallel`, `set_downwelling`, ...). Before, the object that was read had the constructor's settings, without a message.
  Settings written directly into the Fortran types are still not saved unless `SpurrRt.serialize_full_state` is set; saving gives a warning.
* `AbsorberAbsco` takes `Absco` objects, not any `GasAbsorption`; another kind was refused at the first calculation before. In C++ the
  argument is a `std::vector<boost::shared_ptr<Absco>>`, in Python a list or `vector_absco` (`vector_gas_absorption` isn't accepted), in
  Lua `VectorAbsco` in place of `VectorGasAbsorption`. A class written on `Absorber`, `GasAbsorption` or `Ground` has to define
  `number_species`, `number_broadener` or `spurr_brdf_type`, which had a default nobody could use.
* `OpticalProperties` is one class, not an interface: `OpticalProperties()` has Jacobians with respect to the variables of the RT
  (`OpticalPropertiesWrtRt` before) and `OpticalProperties(OpticalProperties.WRT_INPUT)` with respect to the inputs' variables
  (`OpticalPropertiesWrtInput`). These two names, `OpticalPropertiesImpBase` and `OpticalPropertiesInitBase` are gone, and pickles of
  such objects can't be read. `OpticalPropertiesLsi` and `OpticalPropertiesPca` stay. An object initialized a second time no longer
  keeps the totals of the first, and `WRT_INPUT` has the whole identity as `intermediate_jacobian` when the Rayleigh optical depth is constant,
  and totals with the derivatives of the other inputs. `WRT_INPUT` refuses optical depths with different numbers of variables,
  and takes a `num_jacobians` of 0 as not given. The LSI and PCA
  classes refuse aerosol moments with derivatives, which they combined wrongly.
* `AtmosphereStandard` has one constructor, with all ten arguments: the absorber, pressure, temperature, Rayleigh, aerosol, relative
  humidity, ground, surface temperature, altitudes and constants. `None` (`nullptr` in C++) leaves out the aerosol, the ground or the surface
  temperature. Python also has the form with eight arguments (no aerosol and no surface temperature), as before. In Lua it is
  made with `AtmosphereStandard.create`, with the arguments it had.
* `RtAtmosphere` has what an RT needs: the numbers of layers and spectrometers, the altitude, the ground, the two blackbody functions
  and `optical_properties`. `optical_depth_wrt_rt`, `single_scattering_albedo_wrt_rt`, `phase_function_moments_wrt_rt`, the three
  `*_wrt_state_vector` functions, `column_optical_depth` and `intermediate_jacobian` are functions of `AtmosphereStandard`, with the same
  arguments and results. `FluorescenceEffect` takes an `AtmosphereStandard`; in Lua it is made with `FluorescenceEffect.create`.
* `SampleGrid.sample_grid` is removed, use `pixel_grid`, which had the same value. A sample grid written in Python defines
  `_v_pixel_grid` in place of `_v_sample_grid`. `IlsImpBase.sample_grid()`, which gives the `SampleGrid` object, is unchanged.
* `LinearInterpolate` keeps its points in arrays, not in an object for each interval. The results are the same; a table of a million
  points takes 24 MB in place of 160 MB and is interpolated two to six times faster. Archives from earlier versions can still be read.
* A Python class derived from `TemperatureImpBase` no longer needs its own `temperature_grid` and
  `important_pressure_level`, nor one from `SubStateVectorArrayInstrumentCorrection` its own `notify_update`,
  `notify_add`, `notify_remove` and `state_vector_name`: calling the C++ version from C++ ended in a `RecursionError`.
* `ConnorSolverMAP` ends with the status `ERROR` when the model's residual or Jacobian isn't finite, as `NLLSSolverLM` does.
* A viewing zenith angle of 90 degrees or more is refused with a message that gives the reason.
* A BRDF supplement (LIDORT's, VLIDORT's, 2stream's) that refuses its input now throws, with the supplement's message.
  Before, `run()` returned and the calculation went on with whatever the outputs held.
* C++: `print` of `Spectrum`, `NamedSpectrum`, `RelativeHumidity`, `Logger` and `LogImp` is `const`; `set` of the
  problem state classes (`ProblemState`, `ModelState`, `CostFuncState`, ...) isn't virtual; the LIDORT and VLIDORT
  type classes (`Lidort_Fixed_Boolean`, ...) can't be copied, take a reference (in Python, `Brdf_Sup_Inputs(other)`
  is a `TypeError`; it ended the process with a double free); the macros `UNUSED` and
  `UNUSED_FUNCTION` are gone, use `[[maybe_unused]]`.
* C++: `AbscoHdf`, `AbscoAer` and `AbscoCoeff`'s `wn_extent(wn)` returns `std::pair<const double*, const double*>` (it was
  `const std::pair<double*, double*>`), and `AbscoInterpolator` takes a `shared_ptr<const Absco>`. A `GenericObject` can be
  copied only as part of a derived class. The results of `serialize_read` and its variants are `[[nodiscard]]`. Python is
  unaffected.
* An unknown key in a configuration block is an error (`ParamError`); it was ignored. A creator of your own that reads keys it has no parameter for must set `open_keys = True` in its class.
* The messages of the C++ code go to Python's `logging`, logger `refractor.framework`, not to stdout. Use `logging.basicConfig(level=logging.INFO)` to see the progress messages, or
  `rf.FpLogger.turn_on_logger()` for the old output. The radiative transfer's progress bar isn't shown with Python's logging. The loggers `factory.creator.*` are now `refractor.framework.factory.creator.*`.
* `SVObserverComponents`: a component's full name in `include`, `exclude` or `order` means that component only ("CO" no longer selects "CO2"), and `order` accepts the short names too.
* `OSSForwardModel` raises an error if a Jacobian is asked for without `jacobian_ids`; it returned uninitialized numbers. It prints nothing.
* The `IlsGaussian` creator's `hwhm` is now `two_sigma`, which is what it always was: twice the standard deviation of the
  Gaussian, not its half width at half maximum (1.177 standard deviations). Rename the key and keep the number to get the same
  results. If your number is a true half width at half maximum, multiply it by 1.699. The creator converts it to the unit of the
  pixel grid and refuses a unit it can't convert; the unit was ignored.
* The `IlsTable` creator takes a combined two-dimensional `wavenumber` array.
* `RelativeAzimuthFromLevel1b` is right for a Level 1B whose azimuth isn't in degrees. `BrdfWeightFromContinuum` converts its angles and leaves its input unchanged.
* `singleton` keeps its objects by module and class name, so two creators of the same name don't share one; code that looks in the storage by name must use the new key or pass `key`.
* Creators given lists of different lengths, a file without data or a missing name raise a `ParamError` that says so; some silently used the shorter list.
* `ErrorAnalysis` and `ConnorErrorAnalysis` are constructed without the atmosphere, which they never used: leave out that argument (C++,
  Python and Lua).
* `AtmosphereLegacy`, an older separate calculation of `AtmosphereStandard`'s values kept to compare with, is gone (the values are
  stored with the tests), and with it `Aerosol::pf_mom` for all aerosols with their fractions as an `ArrayAd`: use
  `OpticalProperties::aerosol_phase_function_moments_portion`. `Aerosol.pf_mom(wn, pindex, nummom, numscat)` is in Python for every
  `Aerosol`.
* Deleted, with no user found: `AtmosphereStandard::set_aerosol` and `AtmosphereLegacy::set_aerosol`, and the C++ functions
  `AerosolPropertyRhHdf::*_not_used` (archives of `AerosolPropertyRhHdf` written before still load).
* `ScalarWithUnit::convert_wave` with a pixel grid is in the library (using it was a link error), and a default constructed
  `ScalarWithUnit` is 0. `ArrayWithUnit` can be subset by one index and two ranges.
* `Output` and `OutputHdf` moved to `lib/Heritage`. Their names and the installed headers (`refractor/output.h`) are the same.
* The heritage `StrategyExecutor` closes its output file after `execute_retrieval` and `execute_simulation` (it stayed open, and
  unreadable for others, until the executor was deleted), so a call of `executor.output.close()` after them is an error now. A later
  run adds to the file. The steps passed in are no longer changed.
* `version_util.source_version` returns a string (it was `bytes`), and `None` for a directory that is no clone. The version compiled in
  from such a directory is "unknown"; it was empty.
* `state_mapping.h` no longer includes `pressure.h`, and `aerosol.h` and `aerosol_property.h` no longer include
  `relative_humidity.h` (none of them used it); `state_mapping.i`, `aerosol.i` and `aerosol_property.i` no longer
  import those either. C++ code or an `.i` file that got `Pressure`, `Temperature`, `Absorber`, `RelativeHumidity`
  or `ArrayWithUnit` that way includes (or imports) the one it uses.
* The SDK no longer installs headers whose code isn't in the library: `golden_archive.h`, and `oss_*.h` unless built with `REFRACTOR_OSS`.
* `Time.parse_time` refuses, with an error that shows the string, what it used to misread without one: a time zone
  offset (`...T04:13:57-01:00` was read as 57.01 seconds), a negative hour, and an hour, minute or second out of range
  (`T25:61:61` was a time on the next day). Month names (`1996-Jul-03`) and separators other than `-` or `/` in the
  date and `:` in the time are refused also. The documented form (`1996-07-03T04:13:57.987654Z`) and its usual variants
  (a blank for the `T`, no `Z`, single digits, no seconds or minutes, `24:00:00`, second 60) read as before. The error
  is framework's exception (a `RuntimeError` in Python).
* C++: Boost is replaced by the standard library where it isn't serialized or in the Python interface. `Time` converts
  to and from `std::chrono::sys_time<std::chrono::microseconds>` in place of `boost::posix_time::ptime`; `Output`,
  `GslIntegrate` and the `ImpBase` classes of `Temperature` and `AbsorberVmr` take a `std::function` in place of a
  `boost::function`; `RadiativeTransfer::progress_display` returns framework's `ProgressDisplay`. Timers
  (`AccumulatedTimer`) are finer than the 10 ms steps they had. Code that got a Boost header through one of framework's
  includes it itself.
* The SDK's CMake package asks only for Boost's `iostreams` and `serialization` libraries. A project that used
  `Boost::filesystem`, `Boost::date_time`, `Boost::system` or `Boost::timer` through `find_package(Refractor)` finds
  them itself.
* C++: `stacked_pixel_range` and the message of `RadiativeTransfer::progress_display` are a `std::optional` (was `boost::optional`);
  `Unit::base_unit_powers` and `Constant::solar_distance_param` return a `std::array` (was `boost::array`). A class that overrides one
  of them changes its signature. Archives don't change.
* `Unit.base_unit_powers` can be used from Python: a tuple of `fractions.Fraction` (it was an opaque pointer).
* `rf.Time` can be compared, sorted and hashed by value. `GenericObjectMap[key]` raises `KeyError` for a missing key; it returned `None`. `Level1bCache.number_spectrometer()` is a method, as in the other
  `Level1b` classes. `MaxAPosteriori.averaging_kernel` is available in Python.

* The parameter that says which sensor (band, channel) is meant is `sensor_index` everywhere; many functions had `spec_index` or
  `Spec_index`. Only a call that passes it by keyword changes. A branch from before this is renamed with `script/rename_spec_index.py` before it is merged. Archives keep the
  old name inside, so they still read.

### Removed

Nothing in framework or refractor-muses used these, unless noted.

* C++ `RadiantDriver` and the RADIANT 2.8 Fortran (it was never in the Python interface). Use `LidortRt` or `VlidortRt`.
* `HdfConstant`, a stub that read nothing from its file. Use `DefaultConstant`.
* `Perturbation`, `CompositePerturbation` and `PerturbationBuilder`. `FdForwardModel` takes its perturbations as an array.
* The Python 2 operator names `__div__` and `__rdiv__` (`Unit`, `DoubleWithUnit`, `ScalarWithUnit`, `AutoDerivative`). `/` works as before.
* `AsciiTableFile`, which only the C++ unit tests use (it is now built with them). Use `numpy.loadtxt`.
* `refractor.framework.plot` (`plot_microwindows`, `plot_absorbers`, `plot_fm`), `safe_matplotlib_import`, `executor.testing` (`CaptureRadiance`, `ComparisonExecutor`) and the program `construct_config_diagram.py`. The package no longer needs matplotlib.
* The program `write_optical_properties.py`, its template file and the environment variable `REFRACTOR_TEMPLATE_PATH`.
* The old MUSES and GMAO support: `muses_osp`, `MusesSimConfig` and its subclasses, `GMAOFinder`, `GMAOReader`, `GMAOSupplier`, and the creators `PressureGridMUSES`, `TemperatureMUSES`, `SurfaceTemperatureMUSES`, `AbsorberVmrMUSES`, `CovarianceMUSES`, `PressureGMAO` and `TemperatureProfileGMAO`. Only refractor-muses' `omi/config` and its tests use any of it; they are to be removed with it.
* `refractor.framework.test` (`check_config_loading`, `dummy_env_var`). Its one user is refractor-muses' test of `omi/config`.
* The programs `l2_fp.py`, `l2_fp_fm_errors.py`, `offline_ils.py`, `compare_hdf`, `timing_summary` and `h5diff_git_wrap`. The package no longer needs scipy either.
* `state_used` of `AbsorberVmr`, `GroundImpBase` and `ObservationSvImpBase` (it aborted, or wrote before an array, for an object not attached to a state vector). `state_vector_start_index` and `sub_vector_size` say which elements an object uses.
* `RtAtmosphere.reset_timer`. `timer_info` stays; it counts from the start of the process.
* The C++ alias `Dispersion` and `dispersion.h`. Use `SampleGrid`.
* `ForwardModel.spectral_domain_type_preference`. Every `SpectralDomain` has `type_preference`. A band with no sample in the spectral window now gives an empty domain in the unit of the instrument (it was cm^-1 whatever the instrument used).
* The setters `Ils.high_res_extension(extension)` and `Instrument.high_res_extension(i, extension)`; the getters stay. `IdentityIls` takes the unit of its (zero) extension as a second argument: `IdentityIls(sample_grid, Unit("cm^-1"))`, nm by default. The other `Ils` classes take the extension in their constructor.
* C++: `DispersionPolynomial`'s `dispersion_offset`, `dispersion_spacing` and their `_uncertainty` functions. Use
  `coefficient()` and `statevector_covariance()`.
* `clone()` on the components (`Pressure`, `Temperature`, `Absorber`, `Ground`, `Ils`, `RadiativeTransfer`, `StateMapping` and the rest). Use `copy.deepcopy` in Python, or `deep_copy` and `detached_copy` (`deep_copy.h`) in C++; these keep parts that are shared shared, which `clone()` did not. A `clone` your own Python class defines is no longer needed, and does no harm. `Spectrum`, `SpectralRange` and `SpectralDomain` keep theirs.
* `hdf_band_name`, the second name of a band: the member of `IlsFunction`, `IlsTableLinear`, `IlsTableLog`, `IlsGaussian`, `IlsFastApply` and `IlsImpBase`, the constructor argument of the four that took it, and the parameter of the creators `IlsTable` and `IlsGaussian`. `IlsImpBase.band_name`, always empty, goes too. Remove the argument after the band name. Most old calls fail with a `TypeError`, but look for `IlsTableLinear(file, index, band, hdf_band)` (or `IlsTableLog`): the last string is now taken as the HDF group, and the group is then not found. In C++, two string literals given to the constructor from arrays compile, the second as `Interpolate_wavenumber`. Archives written by 1.x still read. refractor-muses passes the argument in `refractor_fm_object_creator.py` lines 420 (`IlsFastApply`) and 481 (`IlsTableLinear`), and `omi/config/base_config.py` sets it.

## Changed results

* Lua: `ConnorSolverMAP.create` uses its initial gamma. It was taken as the `vrbs` argument, and the solver started from
  a gamma of 0.
* `StateMappingGaussian` (the Gaussian aerosol shape) raised "Size of gradient in AutoDerivative doesn't match"
  when the pressure carried derivatives (attached to a state vector) and the shape's coefficients did not (the
  shape not retrieved). It now returns the profile with the pressure's derivatives.
* `SolarAbsorptionGfitFile`: each value was the solar absorption of the next grid point (one grid step higher in
  wavenumber; up to 1e-3 different near a solar line). It is now the value at the wavenumber asked for.
* `ScatteringMomentInterpolate` and `ScatteringMomentInterpolate2Point`: asking for as many moments as the table
  holds, or one more, read past the table (a Debug build aborted); the moments past the table are now zero, as
  they already were from two more on.
* `AtmosphereStandard.optical_depth_wrt_rt` and `column_optical_depth`, with a state vector attached: asked for one
  sensor right after another at the same wavenumber, they returned the first sensor's values (and an RT using
  them, e.g. `LidortRt`, was off by about 4e-8 relative in the test configuration). Only configurations whose bands
  share wavenumbers can see a difference. `AtmosphereLegacy.column_optical_depth` the same, when its cache is set.
* `TemperatureLevel` and `TemperatureLevelOffset`: the Jacobian of the temperature with respect to the surface
  pressure (and anything else that moves the pressure levels) was wrong: each level's temperature had a derivative
  of the profile's slope times the level's movement, where its value doesn't change. Now 0, as the value. Only a
  retrieval of the surface pressure together with one of these temperatures sees it.
* `VlidortRt` (and the VLIDORT driver) with a single layer: the Jacobian with respect to the second and later surface
  parameters was wrong, by more than 100% at an optical depth of 1 and by less than 0.01% at 0.01. Two or more layers
  were right.
* `TwostreamRt` (and `LsiRt` and `LRadRt` over it): the Jacobian was meaningless at a wavenumber where a layer's
  eigenvalue almost equals the secant of the solar zenith angle. 2stream now uses its Taylor series there
  (`taylor_order` 3, closer than `taylor_small` 1e-4; both were 0). Radiances change by about 1e-10. An archive
  written before gets the new limits when it is read.
* `OutputHdfIteration`: when an array grows from one iteration to the next, the elements the earlier iterations didn't
  have are 0 in the file (an empty string for text). They were whatever was in memory.
* Text data files (`IfstreamCs`) are read, and `ConnorSolver`'s test data is written, with a decimal point in every
  C++ global locale. With a decimal comma the numbers were misread. Python's `locale.setlocale` never mattered.
* `VlidortRt` (and the VLIDORT driver) with nstokes 4 and an aerosol: the element b2 of the scattering matrix had the
  wrong sign in one of its two places, (3,4), against VLIDORT's convention. V changes, and through it slightly I, Q and U.
  nstokes 1 and 3, and Rayleigh scattering alone, don't use b2.
* `VlidortRt` (and the VLIDORT driver) with nstokes 3 or 4: the Jacobian with respect to the aerosol was wrong
  (Q and U by up to a factor of 100 and of the wrong sign, I by 0.6 to 2%): the derivative of the b1 element was
  given VLIDORT with the wrong sign. Radiances are unchanged.
* `VlidortRt` (and the VLIDORT driver) with nstokes 3 or 4: the Jacobian was slightly off when a layer has two nearly
  equal eigenvalues (closer than 1e-4), whose derivatives VLIDORT took as 0: for the aerosol in the example
  configuration up to 2.6e-4 relative for I and about 1% for the smallest derivatives of Q. The limit is 1e-8 now.
  Radiances are unchanged.
* `VlidortRt` (and the VLIDORT driver) with a surface albedo of exactly 0: the Jacobian with respect to the albedo
  lacked the light scattered in the atmosphere before or after the surface. Radiances are unchanged.
* `LRadRt` and `LRadDriver` with one Stokes element (e.g. wrapping a scalar RT) on a Cox-Munk or land BRDF surface:
  the first order wrote one element past its arrays (a bounds error in a Debug build, memory overwritten in an
  optimized one). Any result that depended on the overwritten memory may change.
* `AbscoAer` with `INTERPOLATE_WN`: a wavenumber between the last line of a cache block and the next (every 5000
  lines with the default cache) read one line past the cache (a Debug build aborted; an optimized one used whatever
  was there). It now interpolates between the right lines.
* `PCABinning` and `PCARt` with the binning method `UVVSWIR_V3` work when bins of fewer than 30 points are merged: that was an
  abort or an error about the number of bin points, and with fewer than 30 points in all it wrote outside its arrays.
* `PCARt`: the per-point RT calculations used the wavenumber truncated to an integer, so whatever depends on the
  wavenumber outside the optical properties (a surface albedo slope, its Jacobian) was taken at the wrong
  wavenumber, up to 1 cm^-1 off. In the test configuration the Jacobian with respect to the albedo slope changed by
  up to 0.3% of its largest value.
* `RamanSiorisEffect` uses the current temperature. When the temperature is retrieved it was one update behind, or
  never updated if the pressure isn't in the state vector: 0.5% at 752 nm for 20 K. refractor-muses' `MusesRaman`
  has its own temperatures and doesn't change.
* `RamanSiorisEffect` and `InstrumentDoppler` applied to a spectrum without a Jacobian (in `InstrumentDoppler`'s
  case, a spectral domain without one) changed the values but returned no Jacobian, dropping the derivative with
  respect to their own parameters (the Raman scale factor, the relative velocity). The Jacobian is now there.
* `IlsGrating.apply_ils` (the `ArrayAd` form) with no variables at all (a dispersion without a state vector and a
  radiance without a Jacobian), and `AerosolOptical.pf_mom` with fractions that have no Jacobian, aborted in a Debug
  build; they now give the values of the plain array forms.
* `OpticalProperties` (the `OpticalPropertiesImpBase` classes): calling `aerosol_phase_function_moments_per_particle`
  with a number of moments or scattering elements, and then `aerosol_phase_function_moments_portion` or
  `total_phase_function_moments` with the same numbers, returned the portion or total computed earlier for other
  numbers. Each cache now keeps the sizes it was computed for. The RT classes ask only for the total, with fixed
  sizes, so their results are unchanged.
* `OutputHdfIteration`: an iteration whose array was smaller than an earlier one's in some dimension aborted (Debug)
  or was written over the wrong elements; it is now stored in the corner of the iteration's slot, the rest zero.
* `DispersionPolynomial` constructed with a `Unit` and a state mapping used no mapping (every coefficient retrieved);
  it now uses the one given, as the other two constructors did. No caller in framework passes one. `print` of a
  `DispersionPolynomial` whose mapping retrieves fewer coefficients than the polynomial has showed a wrong last
  coefficient.
* `GroundLambertianPiecewise` and `GroundEmissivityPiecewise` with a state mapping that retrieves fewer values than
  there are spectral points (`StateMappingAtIndexes`) interpolated over the first points only (as many as were
  retrieved), with the wrong values; they now interpolate over every point. A mapping that gives a number of values
  other than the number of points raises a `RuntimeError` (it read past an array). No configuration in framework
  uses such a mapping.
* The AER OSS classes (built with `REFRACTOR_OSS`; none could be built before, so no user has seen these): the
  first `OssMasters::init` of a process now initializes liboss twice, as refractor-muses' `MusesOssHandle` does
  (MUSESCI-1240), so the results agree with refractor-muses' (one initialization put the radiance 1e-5 and the
  cloud pressure Jacobian 1e-2 off). `OssForwardModel` passed the VMR profiles to OSS from the top of the atmosphere
  down while the pressure and temperature went from the surface up (the radiance was far off), and took the
  Jacobian columns of the retrieved levels at OSS's level index, not framework's. The creator
  `OssForwardModel` gave each retrieved level the index of the level below it, and a retrieved ground the index 1
  for every point. `OssForwardModel`'s Jacobian is by the state vector, through each object's state mapping: the
  gases' columns were by the logarithm of the VMR whatever the state was, and the emissivity's left out that the
  reflectivity changes with it. A `GroundLambertianPiecewise`'s reflectivity was given to OSS as the emissivity.
* `GroundLambertian.albedo_covariance` and `GroundEmissivityPolynomial.emiss_covariance` with a state mapping: the
  covariance is that of the coefficients `albedo_coefficients` and `emiss_coefficients` give, 0 for one that isn't
  retrieved. It was the retrieved state's (with a logarithm, that of the logarithm; with a subset, of the wrong
  coefficients). Unchanged without a mapping.
* `HdfFile` no longer leaks memory reading variable length strings (`read_field` of strings, every rank, and
  `read_attribute` of a vector of strings): each string HDF5 allocated was left behind, e.g. by every `LsiRt`
  constructed. A variable length string element that was never written reads as an empty string (it was undefined
  behavior). `read_attribute` of a vector of strings now reads a fixed length string attribute (it took the
  characters as pointers: a crash or garbage); each string ends at its first NUL, without trailing spaces.
* `Level1bAverage.radiance` added the other `Level1b`s' radiances into the first one's array. When the first
  `Level1b` hands out its own storage (a `Level1bCache`), each call changed that `Level1b`'s radiance, and the
  average drifted call by call (the first call was right). It now leaves the first `Level1b` alone and gives the
  same average every call.
* `AbsorberXSec` tells what depends on it when the pressure, temperature, altitude or a VMR changes, as `AbsorberAbsco`
  does, and `AtmosphereStandard` drops its cached optical properties when one of its parts says it changed. Before, an
  atmosphere with cross sections kept its old optical depths after such a change unless the atmosphere itself was
  attached to the state vector, and always after a change made without a state vector.
* An `AbsorberXSec` read from an archive (pickled, copied with `copy.deepcopy`) follows its pressure, temperature,
  altitudes and VMRs again. It kept the densities of its first calculation, also for the cloudy half of a
  `ForwardModelWithCloudHandling`. Archives written before are read right too.
* A `PressureWithCloudHandling` read from an archive has the order (`type_preference`) of its clear pressure. With a
  decreasing grid it came back as increasing, so `pressure_grid()` was reversed and a forward model raised "X needs to be
  sorted". Archives written before are read right too.
* `FirstOrderDriver` keeps `do_deltam_scaling` in an archive (class version 1). It came back switched off, which changed
  the radiance by some percent. An archive written before reads as switched on, the default.
* An `HdfFile` opened with `CREATE` and read from an archive opens its file with `READ`. It created the file again,
  which emptied it.
* `LRadRt`: the surface Jacobian is right when the object's first call was without Jacobians (`skip_jacobian`, `stokes`).
  Every Jacobian of such an object had its surface part transposed. Without l_rad's first order calculation, Q and U no longer
  add up over the calls.
* An RT object can be used with a surface that changes its type between calls (a Cox-Munk ground with a Lambertian cloud).
  LIDORT, VLIDORT, 2stream, the first order code and l_rad kept the kernels, or the type, of the first call.
* `TwostreamRt` with thermal emission uses the emissivity of its own spectral point (it was that of the point before, zero for
  the first) and has Jacobians by the surface temperature and the atmosphere's temperatures. Its surface Jacobian was NaN for a
  surface with a zero albedo or an emissivity of 1.
* A driver used directly forgets the phase function moments of an earlier call that had more of them.
* `LsiRt.stokes` and `stokes_and_jacobian` return arrays of their own; a later call changed an earlier result.
* The cloud creators work: `ForwardModelWithCloudHandling` switches the pressure and the ground to the cloud. It calculated the
  clear scene twice, so the cloud fraction, pressure and albedo had no effect. **Every configuration made with these creators
  gives another radiance.** The temperature, VMR and aerosol creators give the profiles the clear pressure. The creator raises an
  error if the forward model has nothing to switch.
* The creators `NLLSSolverGSLLMSDER`, `NLLSSolverGSLLMDER`, `NLLSSolverLM` and `ConnorSolverMAP` start at the initial guess. They
  started at the a priori whenever the two differed.
* `LogTiming` prints seconds of wall clock time.
* The RT drivers, l_rad, the Raman code and the PCA classes refuse input they can't use (sizes that don't match, NaN, too many
  moments or bins, too few surface parameters, a geometry that fails, zeros in PCA data) with an error that names it. They went on
  with wrong numbers, wrote past an array or never returned.
* The refractive index of moist air (`refr_index_vn`, `OcoRefractiveIndex`, and with them `ChapmanBoaRT`): the water vapor's
  part was 3.25 times too small in the 1.6 and 2.06 micron bands, and in the 0.76 micron band the water was added to dry air of
  the full density. n - 1 changes by about the mole fraction of the water, up to 1.2% in the test's atmosphere, and
  `ChapmanBoaRT`'s reflectance there by 5e-5 of its value.
* `Time.frac_year` divided by one day too few. It is smaller now, by up to one day at the end of the year. The a priori VMRs of
  `ReferenceVmrApriori` change by up to 2.3e-4 of their value (CO2 in the unit test's profile).
* A cross section (`XSecTable`, used by `AbsorberXSec`) asked for outside of its table is an error that names the gas, the range and
  the point. It was extrapolated, down to negative optical depths.
* File names given to `HdfFile`, `HdfFile.is_hdf` and `HdfFileGenerating`: only a leading `~`, `$VAR` and `${VAR}` are expanded,
  once. They went through the shell, which cut a name at a blank, refused parentheses and ran commands. A variable that isn't
  set is an error (it was an empty string).
* `HdfFileGenerating` keeps an existing file until the new one is complete, and drops the new one when an exception ends it.
* `SpectralDomain.add_padding` extends both ends by at least the padding. On an uneven grid the end with the finer spacing got too little.
* `AbsorberAbsco` finds water and oxygen also when they are named "h2o" and "o2": the dry air column and the broadening change for
  a configuration that did so.
* `AerosolOptical`'s Jacobian for an aerosol property that depends on the state (no class in framework), `GroundBrdf`'s covariance
  when only some of the parameters are retrieved, `AbscoCoeff` at the first wavenumber of every extent but the first (it gave
  the table's first row), `scattering_angle` at exact backscatter (NaN), `PressureSigma.set_levels_from_grid` (it kept the old grid)
  and a second `load_file` of an ABSCO object (it added to the first table) are right now.
* Removing a `GroundCoxmunkPlusLambertian` from its state vector no longer reads out of bounds, a state update tells its observers,
  and it works when the wind speed isn't retrieved. `remove_observer` leaves an observer of another object alone.
* `ExampleLevel1b`'s default units are m for the altitude and m/s for the relative velocity.
* Names of state vector elements, `Time.to_string` and XML archives no longer depend on the program's locale. Unchanged in the default one.
* Errors where there was a wrong number, memory read out of bounds or an abort: a scalar `HdfFile.read_field` of a dataset with
  several elements, `StateMappingGaussian` with an even number of coefficients or fewer than 3, `AbsorberAbsco` with `nsub` below
  2, an ABSCO cache of less than one line, `planck` at 0 K, a `Meteorology` profile of the wrong size or with a value that isn't
  positive, an ASCII table with rows of different lengths, a tropopause outside of the profile, a sensor or particle index out
  of range.
* `Unit` can be used in a set and as a dictionary's key, and `planck` with a gradient can be called from Python.
* `IlsTable` gives no response beyond its table. It extrapolated from the last two points. Results change where the ILS half width
  is larger than the table: about 1e-5 of the radiance and up to 2e-4 of the dispersion's Jacobian in the example configuration. A center
  below the first or above the last wavenumber of the table uses that row.
* `IlsTable` without interpolation in wavenumber uses the row nearest to the pixel's center (319). It used the last one below it, so with a
  row at each pixel's center, as the creator makes by default, a pixel had the row of the pixel before, and changed to its own when
  rounding moved the center up. In the example configurations radiances change by up to 2e-4 and the Jacobian by up to 1% of its
  largest value. Interpolating tables aren't affected.
* The Jacobian by the dispersion, an EOF or a radiance scaling is no longer lost when the high resolution radiance has no Jacobian (a
  step that retrieves only instrument parameters).
* `SolarAbsorptionTable`, `SolarContinuumTable` and `SolarReferenceSpectrum` raise an error outside of their range (they extrapolated),
  and `SolarAbsorptionGfitFile` for a grid with a gap.
* `UniformSpectrumSampling`'s edge extension and an ILS half width have to be in units of the grid's kind, wavenumber or wavelength. They were converted as if they
  were a position. `SolarContinuumPolynomial` checks its units.
* Solvers. A NaN at a point that is tried rejects the step in `NLLSSolverLM` (it never returned) and `NLLSSolverGSLSM` (it reported
  `SUCCESS`). A solver that can't take any step reports `STALLED`, not `SUCCESS`, unless the gradient is small. The GSL solvers
  and `CostMinimizerGSL` leave the problem at the best point, not at the one tried last, and need as many residuals as parameters.
  `ConnorSolverMAP` records only accepted points and can be used after a load.
* `ConnorSolverMAP`'s last constructor argument, `Fname_test_data`, is gone.
* `SpectralWindowRange` applies the bad sample mask by the sample index (it was by position), and `spectral_bound` leaves out the
  microwindows of 0 to 0.
* `Level1bAverage` averages angles across 360 degrees right, `Level1bCache.set_radiance` for some pixels converts the units and keeps the
  uncertainty, `InstrumentDoppler` converts its velocity to m/s, and `IdentityIls` keeps the order of descending pixels.
* `FdForwardModel` takes negative steps and restores the state after an error. `FmNLLSProblem`'s a priori residual was one number.
* `OutputHdf.write` can be called once: a second call destroyed the first one's file.
* The state vector name of a radiance scaling slope ends in "Ref: 0.77 micron" (the number had trailing zeros).

## Porting refractor-muses

* Optional in 2.0: `add_fm_state_vector_if_needed` (`muses/current_state.py`, `muses_py_fm/current_state_uip.py`) can call
  `fm_sv.attach(obj, pstart)`, adding `obj.sub_vector_size` to `pstart` after each object, in place of setting and restoring
  `observer_claimed_size`. The `fm_sv.update_state(fm_sv.state)` calls after attaching ("Initialize jacobians") aren't needed then.
* Optional in 2.0: `muses/retrieval_array.py` can drop `_make_maps`, `_from_x_subset` and `_from_x_subset_exclude_gap` and their
  assignments to `rf.StateMappingBasisMatrix`: framework has them, with the same results for a grid that is in order. Until then its own replace framework's.

# Python package, build and tooling (reviewer P)

Probe files are in `/data2/smythdata/framework-build/review_pass1/scratch/P/` (`p01_creators.py` … `p06_version_util.py`),
run with `probe.sh` against the installed Debug build (`pixi-env-debug`, Python 3.14). "By reading" means the code was
read and not run. Paths are relative to the top of `refractor-framework`; `fw/` stands for `python/refractor/framework/`.

## Coverage

**Read in full**

- `fw/`: `__init__.py`, `generic_object_extend.py`, `swig_shelve.py`, `version_util.py`; `factory/` (`__init__`,
  `process_config.py`, `param.py`, and every module of `factory/creator/`); `config/`, `executor/`, `input/`,
  `director/`, `heritage/` and `heritage/output/`, `programs/`.
- Build: top `CMakeLists.txt`, `lib/CMakeLists.txt`, `bindings/python/` (`CMakeLists.txt`, `pyproject.toml.in`,
  `version.py.in`), `pyproject.toml.in`, `test/CMakeLists.txt`, `test/ctest_wrap.sh.in`, `test/pytest_wrap.sh.in`,
  `test/run_suite.sh.in`, `test/skip_check.sh.in`, `test/check_build_id.sh`, `test/unit_tests.cmake.in`,
  `test/check_test_files.cmake`, `test/editable_install.sh`, `test/sdk_consumer/*`,
  `cmake/Config/RefractorConfig.cmake.in`, `cmake/Modules/FindBlitz.cmake`, `FindLidort.cmake`, `input/CMakeLists.txt`,
  `doc/CMakeLists.txt`, `swig_rules/all.py`, `swig_rules/__init__.py`, `swig_rules/create_python_init.py`.
- Tooling: `env/Makefile`, `env/README.md`, `script/check_all.sh`, `ci_local.sh`, `test_build.sh`, `build_area.sh`,
  `update_init.sh`, `format.sh`, `lint.sh`, `run_clang_tidy.sh`, `check_engine_names.py`, `check_heritage_includes.py`,
  `check_rt_interface.sh`, `compare_findings.py`, `test_suites.py`, `watch_jobs.py`, `list_creators.py`,
  `make_compile_commands.py`, `usercustomize.py`, `setup_fp_env.sh.in`, `python/test.sh`, `pytest.ini`,
  `link-absco.sh`, `cmake-variants.json`, `.github/workflows/trigger-downstream.yml`, `.vscode/*`, `README.md`.

**Skimmed**: `python/tests/` (the list, the xfail markers, `factory_creator_retrieval_test.py`,
`factory_creator_atmosphere_test.py`, `oss_forward_model_test.py`, `swig_vector_test.py`, `swig_director_test.py`,
`test_support/creator_support.py`); `thirdparty/CMakeLists.txt` (options, `find_package` lines, install prefix);
`RELEASE_NOTES_2.0.md` (the Build section in full, the rest by search); `script/director_virtual_check.py` (first 80
lines); `env/linux/pixi.toml` (by search); `swig_rules/README.md`; the C++ the findings depend on
(`model_measure_standard.cc`, `max_a_posteriori_standard.cc`, `level_1b.cc`, `ils_gaussian.h`,
`nonuniform_spectrum_sampling.h`, `ground_brdf.{h,cc}`); refractor-muses by search for users.

**Not opened**: `script/coverage.sh`, `coverage_summary.py`, `api_snapshot.py`, `compare_pytest.py`,
`merge_boost_junit.py`, `numerical_baseline.py`, `timing_baseline.py`, `serialize_macros.py`,
`remove_serialization_guards.py`, `hdf5_summary.py`, `golden_numeric_diff.py`, `make_oss_reference.py`,
`script/flag_cost/`, `script/no_optional_packages/`, the `.supp` files, `script/bug_hunt/`,
`cmake/Modules/FindLuabind.cmake`, `FindOSS.cmake`, `FindTwostream.cmake`, `FindVlidort.cmake`, the `pixi.lock` files and
the manifests other than `linux/`, `swig_rules/doxy2swig.py`, `python/tests/packaging_test.py` and `init_test.py`, the
`doc/*.md` files. There are no conda recipe files in this repository.

## Overall

The build and tooling side is in good shape and more careful than the Python package it builds. The test harness
refuses the usual silent passes: `unit_tests.cmake.in` turns an unreadable test list into a failing test,
`run_suite.sh` wants Boost's "No errors detected" line and reports an all-skipped suite as skipped,
`check_build_id.sh` and `pytest_wrap.sh` stop a run against the wrong `librefractor.so`, `test_suites.py` refuses logs
from another configuration, `check_test_files.cmake` finds a test file nobody compiles, and `test/sdk_consumer` builds
against the installed package with every installed header. Those should be kept as they are. What is left there is
smaller: one check that `ci_local.sh` says it runs and doesn't (clang-tidy), a target that can't work without the
bindings, an install step that ignores `DESTDIR`, shell quoting, and documentation that describes an earlier state.

The Python package is older code with a different level of care. The factory's design (class-level parameters,
`config_def` before the common store, a global observer registry, nested creators run on every access) makes several
kinds of mistake easy, and each was found more than once: a nested creator is run again where the first object was
meant; the registry keeps creators that were never called or that raised; a parameter's declared type doesn't match
what the creator reads; a caller's array or dictionary is changed in place. Most of the creator tests build the usual
configuration and compare with the C++ fixture, so creators given something unusual (a wavenumber array, radians, two
channels, a dictionary result, an initial guess that differs from the a priori) are untested, and that is where the
findings are. The most important is P1: every maximum a posteriori solver creator starts the solver with the model
evaluated at the a priori, not at the initial guess the problem was given. `swig_shelve.py`, `version_util.py` and
the OSS director still carry Python 2 and debugging leftovers.

## Findings

### P1 The MAP solver creators evaluate the first iteration at the a priori, not at the initial guess
- Where: `fw/factory/creator/retrieval.py:315-317` (`init_state_vector`), `:336` (`opt_problem.parameters =
  self.initial_guess()`), `:356`, `:377`, `:397`, `:436` (the four solver creators that call `init_state_vector()`
  after making the problem); C++ `lib/Implementation/model_measure_standard.cc:216-225`.
- Severity: medium (high where the iteration limit is small or the problem is far from linear)
- Kind: correctness
- What: `MaxAPosterioriBase.opt_problem` sets the problem's parameters to the initial guess, which pushes it into
  the state vector. Each solver creator then calls `init_state_vector()`, which is
  `state_vector().update_state(a_priori, covariance)`: the state vector goes back to the a priori. The problem doesn't
  observe the state vector, and `ModelMeasureStandard::parameters(x)` returns early when `x` is what it already has,
  so the solver's first residual and Jacobian are those of the a priori while the solver believes it is at the
  initial guess.
- Why it matters: the first step is calculated from the wrong linearization point, so a retrieval whose initial
  guess differs from its a priori (a multi-step retrieval, a first guess from a previous sounding) takes extra
  iterations or, when stopped early, ends elsewhere. Nothing shows when the initial guess is the a priori
  (`AprioriFromIG`), which is what the example configurations do.
- Suggested fix (small): `update_state(self.initial_guess(), self.covariance())` in `init_state_vector`, or set the
  covariance without touching the state. A test with initial guess ≠ a priori that checks the first cost.
- Verified: `p03_map_init.py`. Creator order: "state vector: [1. 1.] problem parameters: [2.9 5.2]", the model equals
  `A @ xa`; cost at the accepted points [6.2e5, 1.7e5, 0.1], 2 steps, 4 forward model runs. With
  `update_state(initial_guess, cov)`: cost [750.1, 0.1], 1 step, 2 forward model runs.

### P2 `include`/`exclude` of `SVObserverComponents` match by substring: `CO` also selects `CO2`
- Where: `fw/factory/creator/retrieval.py:89-102` (`in_component_list`), `:126`
- Severity: medium
- Kind: correctness
- What: names are used as regular expressions with `re.search`. A name without "/" that is a known last path
  component gets a "/" in front, which anchors its start but not its end.
- Why it matters: `include=['CO']` puts `absorber_levels/linear/CO`, `.../CO2` and `ground/CO_thing` into the state
  vector; `exclude=['O3']`-style lists take out more than asked. The state vector is then larger or smaller than the
  configuration says, with nothing reported. The existing test only tells "O3" from "HNO3" (the start anchor).
- Suggested fix (small): compare path components (`iden.split("/")[-1] == name`) or anchor both ends; keep an
  explicit regular expression form if one is wanted.
- Verified: `p01_creators.py` (the three names above selected by `include=['CO']`).

### P3 The `singleton` modifier: keyword arguments break it, and a failed create leaves it capturing every later object
- Where: `fw/factory/creator/modifier.py:15-80` (`:52-55` `get_param()`, `:57`, `:64-75`, `:21`)
- Severity: medium
- Kind: correctness, robustness
- What: (a) parameters are handed to the wrapped creator as `get_param()` functions that take no arguments, so any
  wrapped creator that passes keyword arguments to a parameter (`AbsorberVmrLevel`, `CrossSectionTableAscii`,
  `InstrumentCorrectionList`, …) fails with `TypeError: ...get_param() got an unexpected keyword argument 'gas_name'`.
  (b) `register_to_receive(object)` and `deregister_to_receive(object)` have no `try`/`finally` between them: after an
  exception in the wrapped creator the `SingletonCreator` stays registered for every type for the life of the
  process, `clear_singleton_objects()` doesn't remove it, and objects made by unrelated creators afterwards are put in
  its capture list, to be replayed later. (c) `if singleton_value is None` runs a creator that returns `None` again
  each time; the default key is the class's bare `__name__`, so two creators of the same name in different modules
  share one instance.
- Why it matters: refractor-muses uses `singleton(AtmosphereCreator)`, `singleton(LidortRt)` and
  `singleton(OmiReflectanceCreator)` (no keyword arguments there today). (b) turns one failed configuration in a
  long-lived process (a test session, a notebook) into wrong observers for the next.
- Suggested fix (small): `get_param(**kwargs)`; `try`/`finally` around the create; a sentinel in place of `None`;
  key on `__module__` and `__qualname__`.
- Verified: `p01_creators.py`: the `TypeError` above; "captured after an unrelated creator ran: {'NeedsKw': ['tuple',
  'dict']}".

### P4 `Creator.__call__` dispatches a dictionary result's `(key, value)` tuples, never the values
- Where: `fw/factory/creator/base.py:222-223`
- Severity: medium
- Kind: correctness
- What: `for result_item in result.items(): self._dispatch(result_item)` dispatches tuples; observers registered
  for an `rf` type never match one. The list branch above it dispatches the items.
- Why it matters: an object returned inside a dictionary by a nested creator doesn't reach `StateVector`,
  `SVObserverComponents` or `ObjectCapture`. It is hidden today because `ParamPassThru` and `SaveToCommon` dispatch each
  value themselves; a new dictionary-returning creator loses its objects silently.
- Suggested fix (small): `.values()`.
- Verified: `p01_creators.py`: "received types: ['tuple', 'dict']".

### P5 The OSS director forward model returns uninitialized memory as the Jacobian when `jacobian_ids` is empty
- Where: `fw/director/oss_forward_model.py:13` (default `jacobian_ids=[]`), `:66-69`, `:99`; also `:14`, `:22`,
  `director/oss_forward_model_spectral_grid.py:9` (`print` calls), `:48` (`spectral_grid`), `:96`
- Severity: medium (only in a build with the OSS classes)
- Kind: correctness
- What: `oss_jacobs = np.empty(...)` is filled only `if number_variable > 0 and len(self.jacobian_ids)`. With the
  default empty list and a state vector, the array stays as allocated and is interpolated into the result's Jacobian.
  The tests always give 47 ids. In the same class: three `print("OSS ...")` debugging lines in library code; the
  mutable default `[]` is stored as `self.jacobian_ids`; `spectral_grid` is a method here and a property in
  `StandardForwardModel`, so `MaxAPosterioriBase.opt_problem` (`fm.spectral_grid`) and the heritage radiance output
  can't use this class; `highres_range.data` hands a memoryview to `np.interp`; most of `apply_spectrum_corrections` is
  commented out.
- Why it matters: garbage Jacobians with no error, in the configuration a first-time user writes.
- Suggested fix (small): `np.zeros`, or raise when the state vector has variables and no ids; delete the prints; make
  `spectral_grid` a property.
- Verified: by reading (the default build has no OSS; `p02_misc.py` confirms `StandardForwardModel.spectral_grid` is
  a property).

### P6 `SQLiteShelf` and the shelve functions: `bytes` values break the shelf, reading creates files, the mapping is half implemented
- Where: `fw/swig_shelve.py:33-56` (`to_db_type`, `from_db_type`), `:156-180` (`shelve_time_after`), `:232`
  (`__del__`), `:266` (`touch`), `:288` (`close`), `:296-300` (`__len__`, `__iter__`)
- Severity: medium
- Kind: correctness, robustness
- What and verified (`p02_misc.py`):
  - A `bytes` value is stored as it is, and every `bytes` read back is unpickled: `s["b"] = b"hello"`, then
    `s["b"]` → `UnpicklingError: Memo value not found at index 101`, and even `"b" in s` raises. A `bool` comes back
    as `1`. The Python 2 branches (`buffer`, `sys.version_info > (3,)`) are still there.
  - `__len__` and `__iter__` raise `RuntimeError("Not implemented yet")` although the class is a `MutableMapping`:
    `len(s)`, `bool(s)`, `list(s)`, `s.items()` all fail. After `close()`, any use gives `AttributeError: 'NoneType'
    object has no attribute 'execute'`. A failed open prints "Exception ignored … `__del__` … no attribute
    '_database'". `touch` of a missing key does nothing, silently. `_open` is unused. No context manager.
  - Reading creates files: `shelve_time_after("missing.db:key", …)` returns False and leaves an empty `missing.db`;
    `read_shelve("missing2.db:key")` raises `KeyError: 'key'` and leaves `missing2.db` (the `.xml` path gives a proper
    "Trouble opening file … No such file").
  - `shelve_time_after` splits with `f.split(':')` ("a.db:b:c" → "too many values to unpack"), unlike
    `_shelve_name`, and decides by `':' in f` before looking at the extension; `write_shelve("di:r/x.db:k", 1)`
    silently wrote a database named `di`.
  - `read_shelve` leaves the JSON file object and the shelf to the garbage collector.
- Why it matters: a shelf is where results are kept; a read that creates a database hides a wrong path, and one
  `bytes` value makes a key unreadable.
- Suggested fix (medium): pickle `bytes` like everything else (a type tag in the row, or always pickle); open
  read-only (`file:...?mode=ro`) when reading; implement `__len__`/`__iter__` with two queries; one name parser.

### P7 `IlsTable` can't be given `wavenumber` as an array
- Where: `fw/factory/creator/instrument.py:151`, `:165`, `:188`
- Severity: medium
- Kind: correctness
- What: `(wavenumber and type(wavenumber) != type(delta_lambda))` takes the truth value of the array. The parameter
  is also declared `Array(dims=3)` though it is used as `wavenumber[chan_idx, :]`, one row per channel.
- Why it matters: the documented array form of the parameter always fails; only the list-of-arrays form or `None`
  works.
- Suggested fix (small): `wavenumber is not None`; `dims=2`; a test with each form.
- Verified: `p01_creators.py`: "The truth value of an array with more than one element is ambiguous" for 3-D and 2-D
  arrays.

### P8 `BrdfWeightFromContinuum` changes the caller's array and takes angles without converting them to degrees
- Where: `fw/factory/creator/ground.py:344`, `:364`, `:368` (the sibling `BrdfWeightFromSignalBase`: `:72`, `:75-77`)
- Severity: medium
- Kind: correctness
- What: `params = self.brdf_parameters()` is the configuration's array, and `params[chan_idx, weight_offset_index] =
  weight` writes into it; the sibling copies first and says why. The angles go to `kernel_value_at_params` as
  `.value` without `.convert("deg")`, which the sibling does.
- Why it matters: creating the configuration twice from the same values gives a different second result, and
  angles in radians give a wrong weight with no error.
- Suggested fix (small): `.copy()` and `.convert("deg")`, as in the sibling.
- Verified: `p04_creators2.py`: weight 34.51 with degrees, 26.86 with the same angles in radians; the input array
  changed after `create()`.

### P9 Every parameter access runs a nested creator again; `AtmosphereDictCreator.alt_grid` and `AltitudeHydrostatic` build on objects other than the ones returned
- Where: `fw/factory/creator/atmosphere.py:232-248` (`alt_grid`), `:187` (`AltitudeHydrostatic`); the same pattern at
  `absorber.py:133-140` (`self.mapping()` twice), `forward_model.py:237`, `:292`, `:511` (`self.spec_win()`),
  `solar_model.py` (`self.time()[i]` in a loop), `rt.py` (`self.atmosphere()` several times in `LsiRt`)
- Severity: medium
- Kind: correctness, performance
- What: a parameter whose value is a creator dictionary in `config_def` is created at each `self.name()` call, and
  each run dispatches its objects again. `alt_grid` calls `self.pressure()` and `self.altitude()` inside the closure,
  per level, in place of the locals created three lines above; `AltitudeHydrostatic` calls `self.pressure()` and
  `self.temperature()` once per channel.
- Why it matters: the altitude grid comes from a pressure object that is not the one in the returned atmosphere or
  attached to the state vector, so it doesn't follow a retrieved surface pressure; the cache in `alt_grid` is never
  invalidated either; the comment "TODO: Why is this so slow?" is this. Each channel's altitude has its own Pressure
  and Temperature, all registered with the state vector.
- Suggested fix: small for these two (use the locals; create once before the loop). Medium for the cause: have
  `ParameterAccessor` create a nested creator once per `create()` of its owner.
- Verified: `p04_creators2.py`: "after create: {'pressure': 1, 'altitude': 1, 'temperature': 1}; after alt_grid(0):
  {'pressure': 2, 'altitude': 7, 'temperature': 1}" (5 levels); `AltitudeHydrostatic` with nested creators and 3
  channels made 6 pressures and 3 temperatures.

### P10 The global observer registry keeps creators that were never called, and the `OssForwardModel` creator is never removed
- Where: `fw/factory/creator/base.py:11`, `:161-187`; `retrieval.py` (`StateVector`, `SVObserverComponents`,
  `ObjectCapture` register in `__init__`); `forward_model.py:345`, `:353-365`
- Severity: medium
- Kind: robustness, api
- What: `subscribed_observers` is module-level. A creator registers in its constructor and leaves the registry only
  after its own `create()`. One that is constructed and not called, or whose create raises, stays and receives the
  objects of every later configuration in the process. The `OssForwardModel` creator registers for
  `RetrievalComponents` with `deregister_after_create=False` and nothing removes it; its `receive` uses `self.fm`,
  which is `None` before create.
- Why it matters: two configurations in one process are not independent. The python tests need an autouse fixture
  (`clean_creator_registry`) to clear the registry between tests, which is the symptom.
- Suggested fix (medium): a registry per `process_config` call (passed down like `common_store`), or registration at
  the start of `create()` with `try`/`finally`.
- Verified: by reading; P3 (b) is one observed case (`p01_creators.py`).

### P11 `ci_local.sh` never runs clang-tidy, though its list says the debug check does
- Where: `script/ci_local.sh:109-115` (`config_check_args`), `:135`; `script/check_all.sh:107-108`, `:314`, `:384`
- Severity: medium
- Kind: tests (a check that checks nothing)
- What: in `check_all.sh` the clang-tidy step is inside `if [ "$style" = yes ]`, and `--style-only` sets `lint=no`.
  `ci_local.sh` gives `--no-style` to every build configuration and `--style-only` to `style`, so neither path runs
  it. `--list` says of `style`: "(clang-tidy is in the debug check)". The same line leaves out the engine-names and
  init checks, which do run.
- Why it matters: a full `ci_local.sh` passes with clang-tidy findings in the tree; it is only seen by someone who
  runs `check_all.sh debug` by hand.
- Suggested fix (small): `style) echo "--style-only --lint"`, or run lint in `default`; say which in `--list`.
- Verified: by reading, and in the logs of the last full run,
  `framework-build/logs/ci_local-20261227-092439/{default,style}.log`: `grep -c clang-tidy` gives 0 for both
  (`build-debug/check_all_lint.log` exists from a separate `check_all.sh` run).

### P12 The Python packages are installed by `pip` inside `install(CODE)`: `DESTDIR` and `cmake --install --prefix` are ignored, and paths with spaces break
- Where: `bindings/python/CMakeLists.txt:161`, `:170`, `:187`, `:198`, `:201`, `:234-238`; top `CMakeLists.txt`
  (`install(FILES ... setup_fp_env.sh DESTINATION "${CMAKE_INSTALL_PREFIX}")`)
- Severity: medium (packaging; nothing wrong in the developer install)
- Kind: robustness
- What: `--prefix ${CMAKE_INSTALL_PREFIX}` is fixed at configure time, so `DESTDIR=… ninja install` (what a conda
  or distribution recipe does) and `cmake --install . --prefix …` put the C++ library in one place and the two Python
  packages in another. `_pip_args` is one string expanded unquoted into `execute_process(COMMAND …)`, and `${_data}`
  and `${_pip_src_dir}` are unquoted in the generated code: a build or source path with a space fails.
  `lib_swig_wrap.so` is linked in the staging directory but the package data is `"*" = ["_swig_wrap.so"]`, so it is
  never installed (not in the installed `framework_swig/`): the step and its comment about older CMake can go.
- Suggested fix (medium): pass `--prefix "\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}"` (evaluated at install time) and
  give the arguments as a list; or build wheels at build time and install them with `install(DIRECTORY)`.
- Verified: by reading; the installed `site-packages/refractor/framework_swig` has `_swig_wrap.so` only.

### P13 `ninja all_test` has no way to work in a build without the Python bindings
- Where: `test/CMakeLists.txt:144-145` (`DEPENDS test_all python_install`), `:170-172` (`python_install` only inside
  `if(BUILD_PYTHON_BINDING)`); `script/test_build.sh:46`
- Severity: low
- Kind: correctness (build)
- What: with `-DBUILD_PYTHON_BINDING=OFF` there is no `python_install` target, so CMake takes the name as a file.
  `script/test_build.sh debug-nobindings` then reports "python: ok" because `ctest -R python_pytest` with no matching
  test exits 0 (`check_all.sh` asks the CMake cache first and says "skipped", which is the right behaviour).
  `RUN_TESTS=<a pattern that matches nothing> ninja all_test` passes the same way.
- Suggested fix (small): make the dependency conditional; `--no-tests=error` in `ctest_wrap.sh` when `-R` is given.
- Verified: `framework-build/build-debug-nobindings/build.ninja:8006`: `all_test` depends on the file
  `test/python_install`, which no rule makes.

### P14 `version_util.py`: configure hangs on a clone with many modified files; outside a git clone the version is silently empty
- Where: `fw/version_util.py:36-37`, `:86-121`, `:123-143`, `:145-149`; top `CMakeLists.txt:329-331`
- Severity: low
- Kind: robustness
- What: every `Popen(..., stdout=PIPE)` is followed by `.wait()` before the output is read, so `git status
  --porcelain` output larger than the pipe buffer (64 kB, about 1,700 modified files: a formatting run, a merge)
  never finishes, and the top `CMakeLists.txt` runs this at configure time. `source_version` returns `bytes`. In a
  source tree that is no clone (a release tarball) it falls to Subversion and raises `VersionError`; CMake's
  `execute_process` has no `RESULT_VARIABLE`, uses bare `python` (not `Python3_EXECUTABLE`), and writes an empty
  `CM_VERSION` into `version.py` and `version.lua`. `os.chdir` isn't in a `try`/`finally`; `git_ver = None` after an
  `OSError` is concatenated two lines later; `binary_version` asks the L2 binary that no longer exists. The value is
  taken at configure time, so an installed package names the commit of the last CMake run (the Debug build here says
  `GIT-develop_2_0-b5882e0bM`, ten commits behind `HEAD`).
- Suggested fix (small): `subprocess.run(..., capture_output=True)` with `git -C`; return `str`; "unknown" when
  there is no clone; check the result in CMake.
- Verified: `p06_version_util.py`: "50 modified files (git status prints 3400 bytes) -> version:
  b'GIT-master-e744058M'"; "2500 modified files (git status prints 170000 bytes) -> HANGS (killed after 20 s)";
  no clone → "VersionError: svn command not found".

### P15 `RelativeAzimuthFromLevel1b` returns degrees labelled with the Level 1B's unit
- Where: `fw/factory/creator/l1b.py:98-134`; `scenario.py:63`; C++ `lib/Interface/level_1b.cc:225-237`
- Severity: low (the comment above the class says it is deprecated)
- Kind: correctness
- What: the creator calculates in degrees and builds the result with the input's original unit, where
  `Level1b::relative_azimuth` converts back. Its one user, `ScenarioFromL1b`, stores this relative azimuth as
  `observation_azimuth`, a name no framework creator reads (refractor-muses' base configuration sets it to `None`),
  beside `relative_azimuth` from the C++ method.
- Suggested fix (small): delete the class and the `observation_azimuth` entry, or use the C++ method.
- Verified: `p04_creators2.py`: "creator: [20.] rad  C++ Level1b.relative_azimuth: 0.349… rad".

### P16 `AtmosphereWithCloudHandling` rewrites the caller's configuration dictionary
- Where: `fw/factory/creator/cloud.py:50-80`
- Severity: low
- Kind: robustness
- What: `__init__` replaces `config_def['pressure']` and `config_def['ground']` in the dictionary it was given. A
  second creator made from the same dictionary wraps the wrapper; a missing key is a bare `KeyError`; the two values
  can't come from the common store.
- Suggested fix (small): work on a copy.
- Verified: `p01_creators.py`: "after 2: pressure_clear is dict with keys ['creator', 'pressure_clear',
  'cloud_pressure_level']".

### P17 Parameter declarations that don't match what the creators read
- Where: `fw/factory/creator/absorber.py:360-363`, `:395-398` (declared `vmr_profile`), `:356`, `:387`, `:420` (read
  `gas_def['vmr']`), `:47`/`:68`/`:75` (`reference_atm_file` declared more than once); `instrument.py:204-215`
  (`IlsGaussian`); `solar_model.py:30`, `:41`; `param.py:87-104`, `:240-251`, `:26`
- Severity: low
- Kind: api, robustness
- What and verified:
  - `AbsorberGasDefinition` and `CrossSectionGasDefinition` declare `vmr_profile = InstanceOf(rf.AbsorberVmr)`, the
    absorber creators read the key `vmr`, and `ParamPassThru` checks only that keys exist: `{"vmr": "not an
    AbsorberVmr at all"}` is accepted (`p04_creators2.py`).
  - The `IlsGaussian` creator takes `hwhm` as an `ArrayWithUnit` and passes `hwhm.value[chan_idx]` to a C++
    constructor that takes a bare number: the unit is dropped (by reading).
  - `SolarReferenceSpectrumAsciiFile`: `zip_longest(doppler_shifts, filenames, fillvalue=filenames[0])` fills a
    missing *doppler* with a file name, which ends as a SWIG overload `TypeError`; its required `num_channels` is not
    used (`p04_creators2.py`).
  - `param.Scalar(float)` refuses `1` and `np.float32`; `Scalar(int)` refuses `np.int64(3)` and accepts `True`;
    `Scalar(bool)` refuses `np.True_`; `Scalar.__str__` calls `self.dtype()` and fails for a tuple of types;
    `ObjectVector.check_type` accepts any type whose name contains "list" and matches `vector_<type>` as a prefix;
    `evaluate` calls any callable value, so an `rf` object with `__call__` (`Poly1d`, `Time`,
    `LinearInterpolateAutoDerivative`) is called, not passed; defaults are returned by reference
    (`SVObserverComponents.order = Iterable(default=[])`) (`p01_creators.py`).
- Suggested fix (small each): one name for the key and a type check in the pass-through; `numbers.Real`/`Integral`
  in `Scalar`; a length check in place of `zip_longest`; convert `hwhm` to the unit the class wants.

### P18 `load_config_module`: wrong file named in errors, modules never removed, a bare `AttributeError` for a file that isn't `.py`
- Where: `fw/executor/config.py:20-50`, `:77`
- Severity: low
- Kind: robustness
- What and verified (`p02_misc.py`): a file without the `.py` suffix → `AttributeError: 'NoneType' object has no
  attribute 'loader'`; a missing file → `FileNotFoundError`, with a `config_xxxxx` entry left in `sys.modules`
  (entries are never removed; the name is five random letters). For a file beside an `__init__.py` the module is made
  from the `__init__.py` spec but only the file is executed (an `__init__.py` that raises did not run), and
  `module.__file__` is `pkg/__init__.py`, so `NoConfigFoundError` names `__init__.py`, not the configuration file.
- Suggested fix (small): check the spec; remove the module on failure; name the file that was asked for.

### P19 Test entry points that test nothing or can't run
- Where: `python/test.sh`; `test/full/sample/run_test`, `test/full/README`, `test/CMakeLists.txt:162-165`;
  `test/ctest_wrap.sh.in` (the exports)
- Severity: low
- Kind: tests, dead code
- What: `python/test.sh` runs pytest on `$(dirname $0)/test`; the directory is `python/tests`. The only full test,
  `test/full/sample/run_test`, is `echo; exit 0`, and the README describes a `test.list` and `make update_tests` that
  don't exist, so `ninja full_test` (documented in `AGENTS.md`) passes having checked nothing. `ctest_wrap.sh` exports
  `L2_FP=@L2_FP_BIN@` (defined nowhere, empty in the configured file), `MAKE`, `HDF5_BIN` and `PYTHON`, which nothing
  under `test/` or `input/` reads.
- Suggested fix (small): delete `python/test.sh`, the `full` targets and directory, and the unused exports, or give
  `full` a real test.
- Verified: by reading and `ls python` (`refractor tests test.sh`); search of `test/` and `input/` for the variables.

### P20 Shell and make code that breaks on a path with a space, and `update-lock` can empty a committed manifest
- Where: `test/ctest_wrap.sh.in` (`export srcdir=@…@`, `-R $RUN_TESTS`); `script/setup_fp_env.sh.in`;
  `script/check_all.sh:122` (`compare="python3 $srcdir/…"`), `:146`; `env/Makefile:115-119`, `:164-167`, `:179-181`,
  `:210-212`, `:228`, `:233-243`
- Severity: low
- Kind: robustness
- What: the configured wrappers assign unquoted paths; `-R $RUN_TESTS` is split and globbed; `check_all.sh` builds a
  command string from the source path; `env/Makefile` passes every path unquoted. `update-lock` is `sed … $(ENV_DIR)/
  pixi.toml > $(PIXI_LOCK_DIR)/pixi.toml`: the shell empties the committed file before `sed` finds that the
  environment (a mistyped `BUILD_TYPE` or `VARIANT`) doesn't exist; and with `ENV_NAME=newest` it writes a
  `newest/pixi.lock`, which turns the canary into a locked environment. Without the bindings `setup_fp_env.sh` leaves
  `refr_python_path` unset: `LD_LIBRARY_PATH` gets `/refractor/framework_swig` and `PYTHONPATH` an empty entry (the
  current directory).
- Suggested fix (small): quote; in `update-lock` test for the files first and write through a temporary file;
  refuse `update-lock` for a directory without a lock; set the Python paths only when there is a Python package.
- Verified: by reading (shell semantics); the configured `setup_fp_env.sh` of `pixi-env-debug` read.

### P21 Documentation and comments that describe an earlier state
- Where and what (each checked against the tree):
  - `env/README.md` table: "`linux/` | Default: gcc 16, Boost 1.92, python 3.13 (the minimums)"; `env/linux/pixi.toml:51`
    has `python = "3.14.*"`, and the next row says `linux/` moved to 3.14.
  - `env/README.md` ("test_all's RPATH has the environment's `lib/` first") and `env/Makefile:26-27` say the tests load
    the installed `librefractor.so`; `test/CMakeLists.txt:40-70` strips that rpath so `test_all` loads the build
    directory's, and `AGENTS.md` says so. The reason given for one environment per build now holds for the Python
    tests and the RT libraries only.
  - `AGENTS.md`: "`make swig_wrap`" (the generator is Ninja); "`bindings/python/` # Generated SWIG Python bindings
    (build output)" (it holds the CMake and `pyproject` sources); `link-absco.sh` is described as current, but it
    links `./absco` from `~/refractor/absco`, which nothing reads (the tests take `abscodir`).
  - `.vscode/settings.json` and `c_cpp_properties.json`: `"cppStandard": "c++14"`, `PYTHON_EXECUTABLE`, `.venv`,
    `build/debug/test/test_all`, "Unix Makefiles" first.
  - `script/compare_findings.py:29-32`, `:66-68`: "framework starts with about 10,000 warnings in its own code …
    `ZERO_TOLERANCE` is empty: F1 step 3 adds each directory once it is clean". The Debug baseline has 62 kinds in 110
    places, 55 of the kinds in the two Fortran directories; `lib/StateMapping`, `lib/Heritage` and nearly all of
    `lib/Support`, `lib/Interface`, `lib/Implementation` are clean and none is listed, so a new warning there passes
    whenever an old one of the same text in the same file has gone.
  - `script/check_engine_names.py:79`: the default `--dirs` is `lib,cxx_python_rules`; the second doesn't exist here
    (the skeleton's name), and a directory that doesn't exist is skipped silently, so a mistyped `--dirs` prints "ok".
  - `script/list_creators.py:21-22`, `:77`, `:83`: rows for the `muses` and `gmao` modules, deleted since.
  - `script/usercustomize.py`: used by nothing (searched CMake files, scripts, the Python package, the tests and
    refractor-muses); it still has a Python 2 `print`.
  - Docstrings copied from another class: `mapping.py` Composite "Creator for Gaussian mapping"; `ValueFromLevel1b`
    and `ValueFromMet` "Extracts the surface pressure…"; `AerosolOptical` "Creates an AbsorberAbsco";
    `PerChannelMixin.check_num_channels` says it warns and it raises.
  - Minimum versions in CMake that are not the supported ones: `find_package(Python3 3.7 …)` against
    `requires-python = ">=3.13"`; `find_package(Boost 1.72 …)` (`thirdparty/CMakeLists.txt`) against Boost 1.92 in
    `env/minimums`.
- Severity: low
- Kind: docs
- Suggested fix: small each.
- Verified: by reading and the searches named.

### P22 Heritage output and executor: the output file is never closed, and smaller inconsistencies
- Where: `fw/heritage/strategy_executor.py:46`, `:177`, `:194`; `heritage/output/base.py:34`, `:54`
- Severity: low (heritage code)
- Kind: robustness
- What: `StrategyExecutor` opens `Dataset(output_filename, "w")` and never closes it (the data is written when the
  object is collected, or not after an exception); `covariance_storage` is written into the strategy list's own
  dictionary; `retrieval_completed` is sent only if the last strategy index is among the steps run; dimension names
  use `_s{step_index}` (from 0) where groups use `step_index + 1`; `StateVectorOutputBase` fails with
  `step_index=None`; `AtmosphereOutputRetrieval.notify_update` prints a traceback and raises again, the others don't.
  `LoadValuesFromHDF` (`fw/factory/creator/value.py:43`) doesn't close its dataset either.
- Suggested fix (small): `with` blocks or a `close()` in `finally`.
- Verified: by reading.

### P23 Smaller creator behaviour with unusual input
- Where: `fw/factory/creator/common.py:8`; `forward_model.py:86`, `:131`; `absorber.py:209-210`, `:313`;
  `aerosol.py`; `ground.py`; `atmosphere.py:36`; `forward_model.py:365-451`
- Severity: low
- Kind: robustness
- What and verified (`p04_creators2.py`, `p01_creators.py`, `p02_misc.py`):
  - `DefaultConstants.create(self)` takes no `**kwargs`: `TypeError` when it is a nested creator given keyword
    arguments.
  - `NonuniformSpectrumSampling` works for 1 or 3 channels only (the C++ class has those constructors): 2 channels
    give SWIG's overload `TypeError`.
  - `CrossSectionTableAscii`: a 3-column file becomes an `XSecTableSimple` with two data columns; a one-row file is an
    `IndexError`.
  - `AbscoCreator` file name template: `{foo}` gives a bare `KeyError: 'foo'` (only `ValueError` is caught); a common
    store with a key `gas` gives "got multiple values for keyword argument 'gas'".
  - `MicroWindowRanges`: a descending `full_ranges` row gives the generic `Exception("Could not find channel bounding
    microwindow")`.
  - `AerosolProfileExtinction` and `AerosolPropertyHdf` don't check `aerosol_name is None`;
    `EmpiricalOrthogonalFunction` with `sensor_index=None`; `FluorescenceEffect` takes a negative channel index;
    lists of different lengths are cut short by `zip` in `IlsGratingInstrument`, `SolarAbsorptionAndContinuum` and
    `AbsorberAbsco`.
  - `GroundCoxmunk`: `if windspeed_retrieved is not None` is always true (the default is `True`), so the `else` is
    dead; `GroundPiecewise.retrieved_indexes(point_values)` doesn't use its parameter; `GasVmrApriori` declares
    `reference_atm_file` twice.
  - `AtmosphereCreator` leaves `common_store["rayleigh"] = None` when it makes the default `RayleighYoung` itself.
  - The `OssForwardModel` creator tests `obj in retrieval_components`: two proxies of one C++ object are different
    Python objects ("same proxy: False ==: False in list: False is_same_ptr: True"), so the test is false for an
    object that is in the list unless the very same Python proxy was stored; it also has commented-out code and an
    unused `absorber` local.
- Suggested fix: small each; `rf.is_same_ptr` for the membership test.

### P24 `framework_swig/all.py` imports by directory listing, and the package cleans up by a hand-written `del` list
- Where: `swig_rules/all.py`; `fw/__init__.py` (the `del` of `dt, mname, np, os, typing, weakref, …`);
  `bindings/python/version.py.in`
- Severity: low
- Kind: robustness
- What: `all.py` imports every `*.py` of the installed directory in file system order, `__init__` included (a second
  module object `…framework_swig.__init__`), so a stale file left in the directory by an older install is imported
  too. `refractor/framework/__init__.py` then deletes leaked helper names by name; when a generated module stops
  importing one of them the `del` raises at import. `version.py` puts `BUILD_USER` (`$ENV{USER}`) and
  `SOURCE_DIRECTORY` into the installed `framework_swig/version.py`; `refractor.framework` deletes them from its own
  namespace only.
- Suggested fix (small): write the module list at configure time (`create_python_init.py` already has it); take the
  public names from `__all__` in place of star import and `del`; leave the user and source path out of the package.
- Verified: by reading; the installed `version.py` has both values.

## Themes

- **Nested creators run more than once** (P9): at least 8 places call `self.<param>()` repeatedly where one object
  was meant (`alt_grid`, `AltitudeHydrostatic`, `AbsorberVmrLevel`, `AerosolProfileExtinction`,
  `register_with_windowing`, `SolarDopplerShiftPolynomial`, `LsiRt`, the forward model creators' `spec_win`). Fixing the
  accessor once removes the class.
- **Process-wide state in the factory** (P3, P10): `subscribed_observers`, `singleton_instances`,
  `singleton_captured_objects`, `object_stores`, the `config_xxxxx` modules in `sys.modules`. A failed or abandoned
  configuration changes the next one.
- **The caller's values are changed in place** (P8, P16, heritage `covariance_storage`, parameter defaults returned
  by reference): 4 places.
- **Declared type and use disagree** (P7, P17): `IlsTable.wavenumber` dims, `vmr_profile`/`vmr`, `hwhm` unit,
  `num_channels` unused, `Scalar` and numpy types.
- **Resources left to the garbage collector**: `StrategyExecutor`'s output file, `LoadValuesFromHDF`, `read_shelve`'s
  file and shelf, `SQLiteShelf` (no context manager), `version_util`'s pipes.
- **Python 2 and debugging leftovers**: `buffer` and `sys.version_info` in `swig_shelve.py`, `bytes` results and
  Subversion in `version_util.py`, `script/usercustomize.py`, three `print` calls in the OSS director.
- **Tests follow the usual configuration**: each verified creator finding is input the creator tests don't give
  (initial guess ≠ a priori, radians, an array where a list is usual, two channels, a dictionary result, a creator
  that raises). A table-driven "odd input" test per creator module would have caught most of P1 to P9.
- **A check passes when it has nothing to check**: clang-tidy in `ci_local.sh` (P11), `ctest -R` with no match
  (P13), `ninja full_test` (P19), `check_engine_names.py --dirs` with a wrong name (P21). The C++ test harness does
  this right and is the model.

## Not findings

- A Python exception raised in a director method called from C++ comes back as the same exception and the next call
  works: `python/tests/swig_director_test.py::test_exception_raised_through_cpp` covers every director scenario.
- Decimal comma locale (`p05_locale.py`, `de_DE.UTF-8` after `setlocale(LC_ALL, "")`): `np.loadtxt` in
  `CrossSectionTableAscii`, `str(DoubleWithUnit)`, and the `.xml`, `.json` and SQLite round trips of `write_shelve`
  and `read_shelve` all give the right numbers.
- `GroundPiecewise.retrieved_indexes` builds its indexes from a set in arbitrary order, but `StateMappingAtIndexes`
  sorts them (`retrieval_indexes: [6 7 8 9]`).
- `factory.ArrayWithUnit` being the creator and not the parameter type is deliberate (comment in
  `factory/__init__.py`).
- BRDF kernel index order is the same in the two weight creators; `MicroWindowRanges` converts a microwindow in nm
  inside a cm^-1 band correctly, and pads channels with fewer microwindows with (0, 0) harmlessly.
- `read_shelve` restores the working directory; a read-only SQLite file reads fine.
- `HAVE_LUA` reaches the top scope (`thirdparty/CMakeLists.txt` sets it with `PARENT_SCOPE`).
- `vector_<shared_ptr>.push_back(derived instance)` aborts a Debug build (`Assertion 'own' failed`, seen in
  `p01_creators.py`); it is known in the tree (`python/tests/swig_vector_test.py`) and belongs to the bindings
  review.
- `check_all.sh`: the lock per build directory, the refusal to write a warnings baseline from an incremental or
  failed build, the ruff exit status 2 case and the "netCDF4 can still be imported" pre-check of the no-optional run
  are all right.
- Good and to keep: `test/sdk_consumer`; `check_build_id.sh` with `pytest_wrap.sh`; `run_suite.sh`;
  `unit_tests.cmake.in`; `check_test_files.cmake`; `test_suites.py`; `editable_install.sh`; `update_init.sh --check`
  with the generated `__init__` blocks; `input/paths.py` with the data inside the package;
  `find_marked_uniq_function` ignoring imported functions; `create_solar_tables` (everything calculated before the
  file is made); `_shelve_name`'s validation; the strict xfails in the python tests.

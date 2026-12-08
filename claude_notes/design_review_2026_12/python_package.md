<!-- Reviewer report, 2026-12-07, for the plan review of that day. Design review of python/refractor/framework.
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# Design review: `python/refractor/framework` for 2.0

Read-only. Nothing edited, built or committed. The run-time facts come from import-only probes in `/data2/smythdata/framework-build/pixi-env-release` (the SWIG build, python 3.13).

Paths: FW = `/data2/smythdata/refractor-framework`, PKG = `FW/python/refractor/framework`, MU = `/data2/smythdata/refractor-muses`.

## Headline findings

1. **The refractor-muses runtime does not use the config/factory/creator/executor stack.** Every muses use of it is in `MU/python/refractor/omi/config/` (13 files, 980 lines). That directory is excluded from muses's mypy (`MU/pyproject.toml:101`), is imported by nothing else in muses, and is exercised by two tests (`MU/tests/unit/config_test.py`, `MU/tests/unit/raman_effect_test.py`). This contradicts FT2 triage row A15 ("the configuration layer downstream code is written against").
2. **muses builds forward models with its own class.** `RefractorFmObjectCreator` (`MU/python/refractor/muses/refractor_fm_object_creator.py`, 1,329 lines, plus the omi and tropomi subclasses at about 990 lines each) calls the C++ constructors directly through typed `@cached_property` methods. Its strategy loop is its own `MuseStrategyExecutor`; the docstring at `muses_strategy_executor.py:116` names framework's as "that older StrategyExecutor".
3. **What the muses runtime takes from framework's Python layer is small:**
   - `rf.director.OSSForwardModel` (`tropomi_fm_object_creator.py:410`, `tropomi_swir_fm_object_creator.py:116`);
   - `rf.cross_section_filenames` and `rf.cross_section_file_conversion_factors` (`refractor_fm_object_creator.py:713-714`).
   
   Its tests add `rf.write_shelve` (one live use, `tests/unit/tropomi_fm_object_creator_test.py:122`, and one commented out) and `refractor.framework.test` (`config_test.py`).
4. **`refractor.framework` exposes 877 names**: 717 from SWIG, 50 defined in the Python layer, 49 leaked modules and 61 other leaks. There is no `__all__` and no `__version__`.
   - Leaked modules include `rf.np`, `rf.os`, `rf.plt`, `rf.matplotlib`, `rf.netCDF4`, `rf.rf`, and submodules under bare names (`rf.atmosphere` is `output.atmosphere`, `rf.base` is `output.base`).
   - Other leaks include `rf.str`, `rf.print_function`, `rf.logger`, `rf.mname`, `rf.gas_name`, `rf.Dataset`, `rf.readsav`.
   - `from refractor.framework import creator` in muses (5 files in `omi/config`) works only because `PKG/executor/configuration_interface.py:8` imports `creator` and has no `__all__`.
5. **Import cost and side effects.** A warm import takes 0.83 s: SWIG 0.39 s, matplotlib 0.26 s, `scipy.io` 0.12 s, netCDF4 the rest. The one cold import I measured took 11.3 s. With `DISPLAY` unset, the import calls `matplotlib.use('agg')` in the caller's process (`PKG/safe_matplotlib_import.py:7-11`). No module imports `safe_matplotlib_import`; `plot.py:2` imports pyplot itself.
6. **muses keeps its own stub package for framework**: `MU/stubs/refractor-framework-type-stubs` (21,375 lines, `mypy stubgen` output of 2026-10-01, types mostly `Incomplete`). The plan does not mention it (no match for `type-stubs`). By PEP 561's resolution order a stub-only package is found before an inline `py.typed` package, so it would hide the stubs framework ships.

## Q1. Usage table

Coverage is from `ft1_coverage_2026-12-06.md`: per file where it lists one, otherwise the subpackage figure. "cfg" means `FW/test/unit/config/*.py` (11 files), which the hand-run fixture generators `FW/test/unit/serialization/*.py` drive.

| Module (lines) | Purpose | Coverage / test | Users |
|---|---|---|---|
| `__init__.py` (29) | Star-imports SWIG `all`, every top-level `*.py` by glob and `exec`, then `config`, `director`, `executor`, `input`, `output` | n/a | Everyone |
| `swig_shelve.py` (263) | `read_shelve`/`write_shelve` (xml, bin, .gz through C++; `.json` through jsonpickle; `file:key` through sqlite), `SQLiteShelf`, `shelve_time_after` | `swig_shelve_test.py` | Fixture generators (3 scripts) and tests. muses: one live `write_shelve` (test), one `read_shelve` import (`omi/config/simulation_example_config.py:3`). The sqlite and json paths: only their own test |
| `generic_object_extend.py` (38) | Adds `subobject`, `find_subobject_of_type` to `GenericObject` | Tested | `FW/python/test/test_support/sample_data.py` (7 uses). muses: 0 |
| `muses_osp.py` (570) | Reader for MUSES OSP files (`MUSES_File`, `PressureOSP`, `SpeciesOSP`) | 22%, no test | `creator/muses.py`, `config/muses_simulation.py`. muses: only through `omi/config` |
| `version_util.py` (185) | svn/git source version, python 2 era | 12% | `FW/CMakeLists.txt:274` runs it as a script. No importer |
| `plot.py` (79), `safe_matplotlib_import.py` (30) | matplotlib helpers | No test | Nobody in either repository |
| `test/test_support.py` (51) | `dummy_env_var`, `check_config_loading` | 0% | `MU/tests/unit/config_test.py` only |
| `config/config_decorators.py` (16) | `@refractor_config`, `@strategy_list` markers | (`config` 31%) | cfg, `executor`, muses `omi/config` (12 files) |
| `config/muses_simulation.py` (311) | `MusesSimConfig` and four subclasses: patch a config dict from a MUSES case directory or UIP `.sav` | 25% | `MusesUipSimConfig` subclassed once (`MU/.../omi/config/muses_simulation_config.py:8`). The other three subclasses: nobody |
| `executor/config.py` (89) | `load_config_module`, `find_config_function`, `find_strategy_function` | (`executor` 35%) | Fixture generators, `test_support`, `raman_effect_test.py` |
| `executor/strategy_executor.py` (225), `configuration_interface.py` (214) | Multi-step retrieval loop; `ConfigurationCreator` | 17%, no test | `FW/bin/run_rf_config.py` only. muses: 0 |
| `executor/testing.py` (31) | `CaptureRadiance`, `ComparisonExecutor` | No test | Nobody |
| `factory/param.py` (252), `process_config.py` (16) | Typed parameter descriptors; entry point | 78.6%, `factory_test.py` (12 tests) | Creators, fixture generators, muses `omi/config` and `raman_effect_test.py` |
| `factory/creator/base.py` (303), `modifier.py`, `util.py`, `types.py` | `Creator`, `ParamPassThru`, `SaveToCommon`, `PickChild`, `singleton`, `ObjectCapture` | Partly through `factory_test.py` | All creators |
| `factory/creator/*.py` (19 more files, about 4.3k lines, 139 classes) | One Creator per C++ class | 47%, mostly class bodies run at import; one creator test (`factory_creator_test.py`) | By `module.Class` grep: cfg 63, muses `omi/config` 45, **neither 47** (list under dead code) |
| `factory/creator/muses.py` (257), `gmao.py` (41) | OSP-backed and GMAO-backed creators | 27% | muses `omi/config/retrieval_base_config.py:132-162` only |
| `director/oss_forward_model*.py` (181) | Pure-Python OSS forward model on `rf.StandardForwardModel` | 74%, two tests | **muses tropomi (2)** |
| `director/spectral_fit.py` (58), `spectrum_effect_none.py` (21) | `SampleGridImpBase` subclass; no-op effect | No test | Creators only (`instrument.py`, `forward_model.py:168`). muses: 0 |
| `output/*.py` (5 files, 567 lines) | netCDF4 writers as solver and spectrum observers | 22%, no test | `ConfigurationCreator.attach_output` only |
| `input/paths.py` (44) | Data file names under `REFRACTOR_INPUT_PATH` | (`input` 46%) | Absorber creator, `serialize_omi_forward_model.py`, **muses (4 uses)** |
| `input/gmao.py` (235) | GMAO reader; the plan already deletes it | 38% | `creator/gmao.py` |

## Verdicts

**Q2, config/factory/creator.** The model works like this:
- A nested dict whose blocks carry `"creator": SomeCreator`.
- `Creator.__init__` instantiates nested creators (`base.py:103-121`).
- Class attributes that are `ConfigParam` instances are replaced on each instance by `ParameterAccessor` callables (`base.py:122-148`); `create()` pulls them lazily.
- Values resolve from the block, then from a shared `common_store` (`base.py:51`).
- Created objects are broadcast by type to creators that registered interest. That is how the state vector collects its observers (`retrieval.py:79`, `:160`).

It is the OCO-heritage replacement for the Lua configuration. Weaknesses:
- **Hidden global state**: module-level `subscribed_observers` (`base.py:11`) and the singleton stores (`modifier.py:9-13`).
- **Order dependence**: the code says so itself ("The order these are accessed matters", `retrieval.py:26`, `:49`). A component created after the state vector is missed silently.
- **Silent fallbacks**: a missing key takes whatever an earlier creator left in `common_store`; a misspelled key is ignored.
- **`ParamError` derives from `BaseException`** (`param.py:7`), so it escapes `except Exception`.
- **Fragile type checks**: `param.ArrayWithUnit` and `ObjectVector` match a regex against `str(type(value))` (`param.py:190-203`, `:239-248`), which depends on SWIG's type names.
- **Not typeable**: `self.pressure()` is a call on a `ConfigParam` class attribute as mypy sees it, and `create()` returns are unannotated. Three of 457 functions in the package carry a return annotation.
- **Name collisions**: `refractor.framework.factory` flattens 217 names, 64 of them Creator or param classes named like the C++ class (`factory.StateVector`, `factory.DoubleWithUnit`). `factory.ArrayWithUnit` is the creator and hides the param of the same name.

muses's `cached_property` design gives the same single-instance guarantee with types and no global state. Its class docstring gives the reasons.

What can't go: the generator scripts for 8 `.bin.gz` archives that 30 C++ test files load. The plan runs them in F0 and again in F5 step 9. They need `process_config`, `executor/config.py`, the decorators and about 63 creators.

Verdict: slim it. It is a test-support tool plus one legacy downstream directory.

**Q3, director/output/input.**
- `output/` duplicates the role of C++ `Output` and `OutputHdf` in netCDF4, has no test, and its only caller is the executor.
- `OSSForwardModel` is live for tropomi but untidy: two `__init__` definitions (`oss_forward_model.py:13`, `:17`; the first is dead), `print()` on every call (lines 14, 18, 24), a mutable default argument. Its name differs only in case from the C++ `OssForwardModel`, which is built only with `OSS_FOUND`, and from the creator `forward_model.OssForwardModel`, which calls that absent class.
- `SpectralFitSampleGrid.clone()` passes 3 arguments to a 4-argument constructor (`spectral_fit.py:58`).
- `input/paths.py` reads the environment at import and defaults to `'./'`.

**Q4, serialization.**
- Good core: C++ xml and binary archives, and `__reduce__` from `%pickle_serialization`.
- Around it: sqlite and jsonpickle paths that only their test uses, python 2 branches (`buffer`, `swig_shelve.py:44-52`), `os.chdir` during a read (`:92`), and `exec` of an `extra_python_init.py` found beside the data file (`:98`, `:102`, `:106`, `:113`).
- muses uses pickle and deepcopy implicitly, plus the xml path once.
- 2.0 shape: `cxx_shelve.py` with `read_shelve` and `write_shelve` only (xml, bin, .gz; `pathlib` accepted), no `exec`, no chdir. The plan's F5 step 8 already has the per-thread base directory.

**Q5, API conventions.**
- **Properties**: 1,385 `%python_attribute*` uses in 301 `.i` files. The override hook is `_v_<name>`. The trap is recorded in the code itself (`spectral_fit.py:13-14`): a subclass that writes `@property def name` is never seen by C++.
- **Keywords**: none today. `DoubleWithUnit(V=1.0, U='m')` raises `TypeError`.
- **Parameter names**: mixed case in C++ (`Value_units`, `Spec_index`, `Gtype` beside `sensor_index`). A crude regex puts about a quarter capitalised.
- **Enums** are plain `int`. BRDF constants leak to the top level (`rf.LAMBERTIAN`, `rf.UNKNOWN`).
- **`repr`** is the SWIG proxy string. `DoubleWithUnit(1,'m') == DoubleWithUnit(1,'m')` is `False`.
- **`str`**: `str(DoubleWithUnit(1,'m'))` returns `'1 mh'`, the known `"blah"` seed bug (`FW/lib/Support/printable.h:42`), reproduced.
- **Template names**: 9 `ArrayAd*`, 9 `ArrayWithUnit*` and about 35 `vector_*` classes are exposed. The `rf.ArrayWithUnit(value, units)` factory (`array_with_unit.i:108`) is the good pattern.

**Q6, tests.** `FW/python/test/` is flat: 30 files, 2,789 lines, mostly C++ classes tested through SWIG. Tests of the Python package cover `factory` (`param` and `base`), one creator, the shelve, `generic_object_extend` and the OSS director. Untested and reached by muses:
- `input/paths.py` (runtime);
- `MusesUipSimConfig` with `muses_osp`, `creator/muses.py`, `creator/gmao.py`, and the 45 creators `omi/config` uses (only through two muses tests);
- `refractor.framework.test` (0%).

For the nanobind conversion the risk in the Python layer is concentrated in the creators' SWIG-shaped checks listed under Q2.

**Q7, other.**
- Keep one flat namespace for the C++ classes: muses has 104 files with `import refractor.framework as rf` and 136 distinct `rf.` names.
- The Python-layer subpackages should be imported explicitly.
- No lazy-import machinery is needed once matplotlib, scipy and netCDF4 leave the import path.
- `muses_osp.py` is in framework only to serve `creator/muses.py`; both belong with `omi/config`.

## Ranked proposals

| # | Change | Evidence | Blast radius | Benefit / risk | Recommendation, when |
|---|---|---|---|---|---|
| 1 | **Cut the executor stack and helpers nobody uses**: `executor/strategy_executor.py`, `configuration_interface.py`, `testing.py`, `output/`, `plot.py`, `safe_matplotlib_import.py`, `bin/run_rf_config.py`, `bin/construct_config_diagram.py` (about 1,350 lines) | 0 uses in muses. `construct_config_diagram.py:10-12` imports `refractor.executor`, which no longer exists. No tests | framework only. Triage rows D6 and A15 change from "test" to "delete" | Never converted, typed or tested. Risk: an older instrument repository used `run_rf_config.py`; by decision they need not build against 2.0 | **Do in 2.0.** Decide at the FT2 sitting, delete in F1 before F5 |
| 2 | **Move the MUSES-specific pieces to refractor-muses, or delete them with `omi/config`**: `muses_osp.py`, `config/muses_simulation.py`, `creator/muses.py`, `creator/gmao.py`, `input/gmao.py` (about 1,400 lines) | Only user: `MU/.../omi/config` (980 lines, mypy-excluded, 2 tests) | muses: 13 files and 2 tests. framework: 5 files | Removes the upward dependency. Risk: the maintainer and James must say whether `omi/config` is still wanted | **Do in 2.0**, same sitting. This extends the plan's GMAO deletion |
| 3 | **Shrink `factory/` to what the fixtures need**: about 63 creators plus `param`, `base`, `process_config`, `executor/config.py`, the decorators. Fix the listed defects | Usage counts above. `base.py:11`, `:126`, `:222`; `param.py:7`, `:190`, `:239` | cfg (11 files), 3 generators, `factory_test.py` | Half the creator code goes. Risk: counts are by `module.Class` grep | **Consider**, F1. If muses drops `omi/config`, move the layer under `FW/test/` and stop installing it |
| 4 | **Explicit top-level namespace**: no glob/`exec`, Python layer not star-imported, no third-party imports at package import, `__all__`, `__version__` | 877 names; leaks listed above; import 0.83 s with about 0.4 s avoidable; the matplotlib backend side effect | muses: `from refractor.framework import creator` (5 files), `rf.director.OSSForwardModel` (2), `rf.cross_section_*` (4), `rf.write_shelve` (1 live, 1 commented), `rf.load_config_module`/`find_config_function`/`process_config` (1 test) | Clean stubs, faster import. Risk: F7's `mkinit` with "compare `dir(package)` before and after" would preserve the leaks, so the target namespace must be decided first | **Do in 2.0.** Decide before FT6 fixes its name list. Implement in F1; it is pure Python |
| 5 | **Lower snake case keyword names in the bindings from the first nanobind release** | No kwargs under SWIG, so no muses call depends on a name; mixed C++ parameter case | Converter rule; 0 muses uses | Free now, an API break later | **Do in 2.0**, F5 converter (the plan's F1 `-Wshadow` note covers only renames) |
| 6 | **Keep `_v_<name>`, add a guard**: an `__init_subclass__` check that raises when a subclass defines `name` where the base binds `_v_name`; put `_v_` methods in the stubs | muses overrides: 18 in the package and 3 in tests, 10 names, `_v_num_channels` 12. framework: 2. Trap at `spectral_fit.py:13-14` | Rules library shared with geocal and the skeleton | Turns a silent wrong result into an import-time error. Replacing `_v_` would cost those 23 overrides and diverge from the shared rules | Guard: **do**, F5. Replace: **leave** |
| 7 | **Serialization surface** as in the Q4 verdict | `swig_shelve.py` lines cited; 0 muses uses of sqlite or json | `swig_shelve_test.py`; muses 3 lines keep working if the two names stay at top level | Removes the `exec` and the chdir | **Do in 2.0.** `exec` removal in F1, the rest in F5 step 8 and F7 |
| 8 | **Real enums and useful value-type dunders**: `nb::enum_` with `is_arithmetic`, `__repr__`, `__eq__` on `DoubleWithUnit` and `Unit`, no top-level BRDF constants | muses enum uses: 25, all `rf.Pressure.*` (23) and `rf.AbscoAer.*` (2); 0 uses of the top-level constants | Bindings only | Arithmetic enums keep the int comparisons working | **Consider**, F5 |
| 9 | **Template instances**: add an `rf.ArrayAd(value, jacobian)` factory; keep the suffixed class names | muses: `ArrayAd_double_N` 51 in 17 files plus 3 in tests; `ArrayWithUnit_double_N` 23 in 12; `ArrayAdWithUnit` 7; `vector_*` 10 plus 5 | None if additive | Renaming would cost about 100 muses lines for looks | Factory: **consider**, F5. Rename: **leave** |
| 10 | **Stubs**: ship `py.typed` and the stubgen `.pyi`; add "delete `stubs/refractor-framework-type-stubs`" to §9 and the release notes. Move or clean `OSSForwardModel` | Headline 6; Q3 verdict | muses: one directory; 2 call sites if the class moves | Otherwise muses type-checks against stale `Incomplete` stubs | Stubs: **do**, F5 step 7. OSS move: **consider**, F7 |

## Dead-code candidates

- **Nobody in either repository:** `plot.py`, `safe_matplotlib_import.py`, `executor/testing.py`, `SQLiteShelf`, `shelve_time_after`, `to_db_type`, `from_db_type`, the `.json` shelve path, `MusesCaseDirectoryConfig`, `MusesThermalCaseDirectoryConfig`, `MusesThermalUipSimConfig`, `bin/construct_config_diagram.py` (broken imports).
- **Reached only by `bin/run_rf_config.py`:** `StrategyExecutor`, `ConfigurationInterface`, `ConfigurationCreator`, all of `output/`.
- **Creator that cannot work here:** `forward_model.OssForwardModel` calls `rf.OssForwardModel`, which does not exist in this build (`hasattr` is `False`).
- **47 creators referenced by neither cfg nor muses**, by `module.Class` grep and not a base of another creator. This is a candidate list, not a verified one:
  - `absorber`: `GasVmrApriori`, `AbsorberVmrLevelScaled`, `AbscoInterpolationOption`, `AbsorberVmrOnly`
  - `aerosol`: `AerosolProfileExtinction`
  - `atmosphere`: `TemperatureLevelOffset`, `AtmosphereDictCreator`
  - `cloud`: all four classes
  - `forward_model`: `UniformSpectrumSampling`, `NonuniformSpectrumSampling`, `Cloud3dEffect`, `OssForwardModel`
  - `ground`: `GroundRossLi`, `GroundEmissivityPolynomial`, `GroundEmissivityPiecewise`, `GroundLambertianPiecewise`, `BrdfIndexes`, `BrdfWeightFromContinuum`
  - `instrument`: `IlsGaussian`, `EmpiricalOrthogonalFunction`, `RadianceScaling`, `ApplyInstrumentUnits`
  - `l1b`: `RelativeAzimuthFromLevel1b`, `UncertaintyFromL1b`
  - `mapping`: all except `NotRetrieved` (10 classes)
  - `muses`: `SurfaceTemperatureMUSES`
  - `rayleigh`: `RayleighYoung`
  - `retrieval`: `NLLSSolverGSLLMSDER`, `NLLSSolverGSLLMDER`, `ConnorSolverMAP`
  - `rt`: `VlidortRt`, `FirstOrderRt`, `TwostreamRt`
  - `solar_model`: `SolarReferenceSpectrumAsciiFile`, `SolarDopplerShiftDistanceVelocity`

## Found sound

- No SWIG name is shadowed at the top level today: all 759 names of `framework_swig.all` are identical in `rf`, except the loop variable `mname`.
- muses imports only through `refractor.framework`, never `framework_swig`.
- `param.py`'s type checks are tested (12 tests).
- The xml and binary shelve path and `generic_object_extend` are small and tested.
- Doxygen docstrings reach Python.
- `version_util.py` is live as a configure-time script; it only needs to stop being a package module.

## Not verified

- `matplotlib.use('agg', warn=False, force=True)` (`safe_matplotlib_import.py:25`) probably raises `TypeError` on current matplotlib. It is on the fallback path; not run.
- The defects at `base.py:126` (`attr_name` undefined in `register_parameter`), `base.py:222` (dispatches `(key, value)` tuples for dict results) and `spectral_fit.py:58` were read, not triggered.
- That nanobind's `bind_vector` accepts Python lists implicitly, which would make the `vector_*` constructors unnecessary for callers.
- Whether the creators' `str(type(value))` regexes survive nanobind's type names.
- The 11.3 s cold import is a single measurement.
- Whether James or any older instrument repository still runs `bin/run_rf_config.py` or `omi/config`. Only the two source trees were searched.
- The capitalised-parameter share comes from a crude regex.
- The muses stub package shadowing framework's shipped stubs follows from PEP 561's ordering; I did not try it.

# Checker's report: review of `maintain_1.12` (`87ebc1d9..58cd57cf`), 2026-12-25

**Result.** No finding is high. Six are medium, and four of those have fixes of a few lines. Two readers' findings are rejected, one could not be reproduced and eight are overstated in part. Every "suspected" item in the brief was run or settled against a header, except the fixture writer, which is confirmed by reading and by 2.0's own record of bug 37.

**How I checked.** Small scripts against the installed Debug builds (`pixi-env-debug-1.12` and `pixi-env-debug`), one at a time. The 1.12.0 behaviour comes from `git show 87ebc1d9:<path>` and, for the archive message, from a small C++ program linked against the pre-port `librefractor.so` the lead left in `/tmp/claude-1000/s/639148413652/scratchpad/oldlib` (it has "Trouble opening file" and not the new text). My scripts are in `/tmp/claude-1000/s/639148413652/scratchpad/chk/`. Both trees are unchanged, and no process is left running.

**Not checked:**
- A compile against HDF5 1.10 (no such headers here).
- A run of `bin/run_rf_config.py` on 1.12 (minutes, not seconds).
- Regenerating the fluorescence fixture.
- refractor-muses' tests against this branch.
- The test-strength remarks (V22) beyond reading the test code.

## Table

| # | Finding as verified | Verdict | How checked | Regression / gap / old | 2.0 too? | Severity | Recommendation and size |
|---|---|---|---|---|---|---|---|
| V1 | Reading an archive file that isn't there says "input stream error (the file isn't an archive of the kind its name says, or it is damaged or incomplete)". 1.12.0 said "input stream error-No such file or directory", without the file name. | confirmed | Ran on both builds; ran the pre-port library | Regression in the message's content (row 94's port) | yes | medium | Fix on both: test `f.is_open()` instead of the dead `if(!is)`, about 8 lines and a test of the message. The reader's fix is right. |
| V2 | `H5Treclaim` (`lib/Support/hdf_file.h:275`) doesn't exist before HDF5 1.12.0, so the header won't compile there. | confirmed by the header ("\since 1.12.0"); not compiled | HDF5's `H5Tpublic.h` and `H5Dpublic.h`; the envs' `conda-meta`; the supplement's `variants.yaml`; the 1.12 tree's manifests | Regression (build only) from rows 213/214. The T28 note listed it as "to check before starting (not checked yet)"; no decision recorded | same call; every env here has HDF5 2.2.0 | medium | Fix on 1.12 now: `#if H5_VERSION_GE(1,12,0)` … `#else H5Dvlen_reclaim(...)`, 5 lines. The reader's fix is right: `H5Dvlen_reclaim` is still declared in 2.2.0 with the same arguments. 2.0: nothing, or state the minimum. |
| V3 | An object holding a LIDORT/VLIDORT master ends the process (exit 2, a Fortran runtime error) when the temporary file can't be made in the current directory. That is the archive's directory for a file read, and the process's directory for `pickle.dumps` and for any write. | confirmed, and wider than reported | Ran on both builds | Old bug (`unique_path()` was there at `87ebc1d9`). The plan's F2 replaces `unique_path` as a Boost removal, not as this bug | yes | medium | Fix on both: `temp_directory_path() / unique_path()` in the two `TemporaryFile` classes and `fortran_record_image.h`, 3 lines and a test. The reader's fix is right. |
| V4 | `ninja install` succeeds when pip fails; without setuptools in the environment pip exits 2 and no Python package is installed. | partly | pip experiment in a fresh venv (rc 2, `BackendUnavailable`); read `bindings/python/CMakeLists.txt` on both branches | The unchecked result is old; the port adds a new way to fail. Scope ruled 2026-12-25 ("the pip options only") | no (`COMMAND_ERROR_IS_FATAL ANY`) | medium | Ask the maintainer: add `RESULT_VARIABLE` and `message(FATAL_ERROR ...)` to the two pip calls, about 8 lines. It goes beyond the ruled scope, which is why it is a question. Leave `setup.py` as ruled. |
| V5 | Any array argument whose stride isn't a multiple of the element size aborts the process, e.g. a field of a packed record array. | confirmed | Ran four constructors on each build: rc -6 each | Old bug (same line at `87ebc1d9`); not in the bug list | yes | medium | Record for 2.0, fixed in the skeleton's `swig_rules` (about 20 lines over four typemaps and the vector helper). 1.12: a "Known problems" line. |
| V6 | Nothing with Lua was compiled or run on 1.12, and refractor-muses was not run against it. `lua_test.py::test_config` is `@skip` without a condition (as before the ports), so row 176's corrected value can't run. | confirmed | `CMakeCache.txt` of both 1.12 builds (`LUABIND_LIBRARY-NOTFOUND`); the progress log's "Not run" list | Not a code defect; the lead's log already says it | n/a | medium (process) | Before the push: one Lua build of 1.12 (a Lua env exists for 2.0, `pixi-env-debug-lua`) and one run of refractor-muses' tests. Port the `skipif` line (1 line). |
| V7 | 44 of the 129 ported rows have no number in `RELEASE_NOTES_1.12.md`. Among them: 113 (muses' path), 120, 102, 59 (new throws), 159 and 136 (results change), 175 (Lua callbacks on Python 3.11+), 25, 95, 105, 107, 7 and 213 (leaks), 214, 217, 145, 111, 123, 148. | confirmed | Parsed the notes against the row list | Gap in the notes | n/a | low to medium | Note lines only: one "Also fixed" paragraph, with 113, 120, 102 and 59 in words, and 136 and 159 under "Results that change". |
| V8 | The Doppler half of row 31 gives the spectral domain a derivative that nothing reads: the radiance Jacobian column for the velocity is exactly 0. | confirmed | Ran on both builds (column max 0.0; finite difference 5.7e-9 per m/s) | Old bug; the note's wording is the new part | yes | low (reader: medium) | Note now: take "and Doppler" out of "Jacobians that were wrong", add a Known problem. Code: a new 2.0 bug row. Only Lua's `instrument_doppler` has a retrieval flag; the Python creator and refractor-muses don't retrieve it. |
| V9 | With observations that carry no uncertainty, the first `measurement` works and every later `measurement`, `measurement_size` and `measurement_error_cov` throws "The observations' uncertainty has size 0, the measurement 10". | confirmed | Ran on both builds with a Python `Observation` | Regression from row 113's fix | yes | low | Fix on both: leave `Se` empty when the summed uncertainty is empty, about 3 lines and a test. No user found. |
| V10 | `shelve_time_after` raises `TypeError` for a `pathlib.Path`, though `read_shelve` and `write_shelve` now accept one. | confirmed | Ran: 1.12 `TypeError`, 2.0 works | Gap in the port (`74aa1a13`'s shelve half; its `ParamError` half is row 202, left out) | no | low | Fix on 1.12 now: 2 lines and the test. |
| V11 | A `.gz` write to a full device raises a bare "No space left on device", without the file name, for middle sizes. | confirmed | Ran on both builds: xml.gz at n=200, 300, 500 and bin.gz at 300, 500; n=1, 100, 1000 name the file | Left over from row 93's fix (1.12.0 hung or said nothing) | yes | low | Fix on both: `try { sb.reset(); } catch(...) {}` before `throw_if_error()`, 3 lines, plus a middle size in the test. |
| V12 | A `.bin` file of 100 `0xff` bytes raises "basic_string::_M_replace_aux" without the file name. | confirmed | Ran on both builds | Left over from row 94's fix | yes | low | Fix on both: catch `std::length_error` beside `std::bad_alloc`, 2 lines. |
| V13 | `Cloud3dEffect::apply_effect` throws "Size of gradient in AutoDerivative doesn't match…" for a spectrum without a Jacobian when the effect is in a state vector. | confirmed | Ran on both builds | Old bug, row 31's sibling; no bug row | yes | low | New 2.0 bug row; fix on both if cheap (about 4 lines, as Raman's). No user in refractor-muses or Lua. |
| V14 | The `AerosolOptical` creator's `reference_wn` now refuses an `int` (`ParamError`); before it accepted only an `int`. | confirmed | Ran `Scalar(float).check_type` on 1.12; read both declarations | Side effect of row 168 | yes | low | A note line, or accept both (2 lines). No user in the tree or in refractor-muses. |
| V15 | Statements in the notes that aren't accurate; the six of them are listed after the table. | confirmed (the row 29 part by reading only) | Read the diffs and refractor-muses' source | Notes | n/a | low | Wording only. |
| V16 | `radiance(i, skip_jacobian=True)` returns a spectrum with a Jacobian when a Raman scale factor is in the state vector, and the ILS then takes its slower path. | partly | Read; row 31's own test asserts the Jacobian | Intended by row 31 | yes | low | One note line. The Doppler half is wrong: only the domain gets a Jacobian, so the ILS path doesn't change. |
| V17 | `LsiRt` throws "Gas named H2O is not in the absorber" for an atmosphere without H2O (it read index -1). `FluorescenceEffect` does the same with O2. | confirmed by reading | Read `lsi_rt.cc:416`, `atmosphere_standard.cc:449-455`, `fluorescence_effect.cc:83` | Row 99's behaviour | yes | low | One note line. |
| V18 | `derivative_test_support.h` and `model_measure_test_double.h` are installed; the first includes `unit_test_support.h`, which isn't. | confirmed | `install_manifest.txt` of the 1.12 build | New headers, old exclusion list | yes | low | Fix on both: two `EXCLUDE` patterns. |
| V19 | The `FORCE_COPY` typemap sets the `TypeError` and goes on; 2.0 returns. | confirmed, latent | Ran 15 bad inputs on 1.12: all `TypeError`, since every use is in an overload set | Gap in the port of row 180 ("the checks only") | no | low | Port the 3 lines, or nothing. |
| V20 | `PressureWithCloudHandling` refuses a NaN cloud pressure level even with `do_cloud` false. | confirmed by reading | Read the constructor | Row 102's sibling check | yes | low | Nothing. |
| V21 | Row 55 has only the "captured" test on 1.12. `executor_retrieval_test.py` keeps 2.0's header and five unused imports. | confirmed by reading | Compared the test lists of both branches | Gap in the port's tests | n/a | low | Run `run_rf_config.py` on the lambertian example once by hand and say so; trim the header. |
| V22 | Weak or pinned tests: `gamma_before_solve` in an optimized build, `refl == [1]*5`, `dirty_heap`, `mallinfo` under the sanitizer, hard-coded state indexes, the row 169, 127 and 86 gaps, the copy and pickle tests, four `/dev/full` links left in `test_out`. | partly | Compiled the `gamma_before_solve` pattern at -O0 to -O3; read the others | Tests | mostly | low | Add the `__OPTIMIZE__` guard (2 lines); drop the `[1]*5` line or leave it (row 208 was left out by ruling). |
| V23 | The fixture writer on 1.12 would write a fluorescence fixture C++ can't load: the example has the effect on channel 0 only, and the creator fills the rest with the Python `SpectrumEffectNone`. | confirmed by reading; not run | `fluorescence_example_config.py`, `creator/forward_model.py:168`, bug 37's record on 2.0 | Old bug 37, ruled "decide when fixed on 2.0" (2026-12-25) | fixed in the writer on 2.0 | low | A comment at the top of the script, or nothing. Nothing on 1.12 runs it. |
| V24 | `DispersionPolynomial::dispersion_offset()` and `dispersion_spacing()` and `FluorescenceEffect`'s `…_uncertainty()` use the retrieval view. | confirmed by reading | grep: no caller in framework, Lua or refractor-muses | Old | yes | low | Record for 2.0. |
| V25 | The two new `serialize()` (`fd_forward_model.cc`, `solar_doppler_shift_distance_velocity.cc`) have no `#ifdef FP_HAVE_BOOST_SERIALIZATION`. | confirmed, harmless | `fp_config.h:5` defines it always | Style | n/a | none | Nothing. |
| V26 | `add_observer_do`'s rollback doesn't undo a `notify_add(t)` that succeeded before `notify_add()` threw. | confirmed by reading | `observer.h:307-322` | Row 123's fix | yes | none | Nothing. |
| V27 | The stale errno text can still appear for a file cut short. | not reproduced | Cut the uncompressed lambertian fixture (11 MB) at six points: none had errno text | — | — | none | Nothing. |
| V28 | `<malloc.h>` and `mallinfo` in the new tests stop `test_all` compiling on macOS. | wrong | `global_fixture.cc:25` at `87ebc1d9` already uses glibc's `feenableexcept` | — | — | none | Nothing. |

V15's six statements:
- **114 and 115** are listed under "throw", and neither throws: 114 guards an out-of-bounds write in `l_surface.F90`, 115 changes an argument type and a column in `pca_eigensolvers.f90`.
- **45** is listed under "now work"; it adds a `ParamError` where wrong indexes were returned silently.
- **169** says "the optical properties or the ground". `PCARt` passes each point's optical properties itself, so the cut wavenumber reached only the ground and the thermal emission.
- **131** says "it read past the end". With fewer VMR rows than broadeners the old code treated the table as having one broadener; 1.12's own `absco_aer/read_o2` did this, as the progress log says.
- **"Nothing in the framework uses these copies"** (`clone()`): `Level1bCache`'s constructor calls `SampleGrid::clone()` (`level_1b_cache.cc:94`). The values are right; the mapping is lost.
- **29** names only `MusesRaman`. refractor-muses' default is the plain `rf.RamanSiorisEffect` (`omi_fm_object_creator.py:406-423`). Its results should not change either: `PressureWithCloudHandling` notifies the pressure's observers before each clear and cloudy run. That is by reading, not run.

## The medium findings: input and output

**V1, missing archive file.** `rf.serialize_read_generic("<dir>/nothere.xml")` on both builds gives `RuntimeError: Trouble reading file <dir>/nothere.xml: input stream error (the file isn't an archive of the kind its name says, or it is damaged or incomplete)`.
- `.bin` and `.xml.gz` give the same text; `.bin.gz` gives "gzip error: iostream error (…)"; `read_shelve` gives the same.
- The pre-port library gives `input stream error-No such file or directory` for `.xml` and `.xml.gz`, and `input stream error` for `.bin`.
- So the port added the file name and lost the reason, for the most common read error, a wrong path.
- Cause: `if(!is)` at `serialize_function.cc:369` tests the filtering stream, which doesn't know the inner `ifstream` failed, and `errno = 0` at line 385 then wipes `ENOENT`.

**V2, `H5Treclaim`.** The HDF5 header in the 1.12 env says `\since 1.12.0` for `H5Treclaim`, and "1.12.0 Function was deprecated" for `H5Dvlen_reclaim`, which is still declared in 2.2.0.
- The call is in a non-template class in `hdf_file.h`, so with an older HDF5 every file that includes it fails to compile. The baseline had no reclaim call.
- Is a 1.10 build realistic? Every environment here has HDF5 2.2.0 (muses-env and the four framework envs I looked at). The supplement held 1.14.6 only until its 2.x port and pins nothing now.
- The 1.10 evidence in the 1.12 tree is old: `conda_recipe/Manifest_*.yml` is a 2019 snapshot (python 3.6, Boost 1.67), and `environment.yml` with the `Dockerfile` (2021, `python<3.9`, `hdf5` unpinned, `defaults` channel first) may still solve to 1.10.
- `hdf_file.h` keeps `#if H5_VERSION_GE(1,10,1)` branches, and `find_package(HDF5)` asks for no minimum.
- No user of ours is on 1.10 today; a build against a distribution's HDF5 package could be. The failure is a compile error, not a wrong result.

**V3, temporary Fortran file.** `drv = rf.LidortRtDriver(4, 6, False, 1, np.array([30.0]), False)`, on both builds:
- `serialize_write_binary(d + "/drv.bin", drv)`, then `chmod 555 d`, then `serialize_read_binary_generic(d + "/drv.bin")`: rc 2, `Fortran runtime error: Cannot open file '9532-36a3-80bf-0fe3': Permission denied` at `lidort_interface_masters_io.F90:164`.
- With the current directory mode 555, `pickle.dumps(drv)` gives the same exit.
- With the current directory mode 555, `serialize_write_binary` to a writable directory elsewhere gives the same exit.
- Reading from a writable archive directory with a read-only current directory works, because the read changes to the archive's directory.
- The reader reported only the first case. refractor-muses pickles its retrieval objects, into its own run directory.

**V4, pip.** In a venv made from the env's Python 3.14 (pip only), `pip install --no-deps --no-build-isolation --prefix … ./proj` ends with `BackendUnavailable: Cannot import 'setuptools.build_meta'`, rc 2. With the env's setuptools 84.2.1 it installs.
- Neither `install(CODE "execute_process(...)")` on 1.12 looks at the result; it didn't before the ports either.
- conda-forge's pip 26.2.2 no longer depends on setuptools (its `conda-meta` record lists only python and ca-certificates). An environment made with `python pip` and no `setuptools` therefore hits this; the 1.12 dev env lists `setuptools` on purpose.
- The release note does say, in bold, that setuptools has to be there. What is missing is the failure at install time.

**V5, stride.** `rec = np.zeros(5, dtype=[('a','f8'),('b','i4')])`, then any of `rf.StateMappingScale(1.0, rec["a"])`, `rf.ArrayAd_double_1(rec["a"])`, `rf.SpectralDomain(rec["a"])`, `rf.PressureSigma(rec["a"][:3], …)`.
- Each ends with `terminate called after throwing an instance of 'std::runtime_error' … blitz::Array can't handle strides that aren't an even multiple of sizeof(T)`, rc -6, on both builds.
- A record with stride 16, a column of a 2-D array, a byte-swapped array and a float32 array all work.
- The row 180 note is true for what it names (rank, unconvertible input).

**V6, Lua and refractor-muses.** Both 1.12 build directories have `LUABIND_LIBRARY-NOTFOUND`.
- No ported hunk touches a `REGISTER_LUA` block or `HAVE_LUA` code; the one file under `lib/Lua` that changed is `lua_callback.i` (row 175).
- `IlsGrating`'s Lua registration never had the number constructor that row 108 removed from the `.i`.
- So I expect a Lua build to compile, but Lua is why this branch exists and nobody has built it.

## Rejected or overstated claims

- **macOS (python reader, 7):** rejected. The baseline's `global_fixture.cc` already needs glibc, so the new tests add no platform limit.
- **Stale errno (serialization reader, 9):** not reproduced at six truncation points of a fixture that opens HDF5 files while loading.
- **pip "regression" (serialization reader, 1):** narrower than stated. On 1.12.0 that user (Python 3.12 or later, no setuptools) already had row 1's configure traceback and an empty `PYTHON_INSTALL_DIR`; pip itself worked only with a network.
- **"four packages nothing imports" (same finding):** wrong for two. `bin/write_optical_properties.py` imports `progressbar`, and `nlopt_constrained_test.py` imports `nlopt`. `future` and `six` are unused.
- **"refractor-muses doesn't use the class" (crashes reader, 4):** wrong. `refractor_fm_object_creator.py:607` builds `rf.PressureWithCloudHandling`. The conclusion stands: the level is the mean of two pressure grid levels, so a NaN cloud pressure doesn't reach it.
- **Doppler under `skip_jacobian` (numbers reader, 2):** the radiance gets no Jacobian from the Doppler effect (see V8), so the ILS path doesn't change. True for Raman only.
- **Doppler severity (numbers reader, 1):** medium is too high for the use; I rate it low. The note's wording is what needs changing.
- **`gamma_before_solve` (python reader, 7):** "passes with or without the fix" is more than is shown. gcc 16 drops the fill from -O1 up, and the member then reads stack garbage (bits `…0001` in my probe, 0x5a5a… at -O0), so without the fix it may pass or fail.
- **Row 4 (python reader, 2):** the notes do say it; 4 is in the list of the bullet that ends "or ended the process".
- **"the branch still supports 1.10" (crashes reader, 1):** not shown; see V2. The compile failure itself is certain.
- **"regression for .xml" (serialization reader, 2):** right, with the precision that 1.12.0's text had no file name.

## New while checking

1. **Row 136 changes a result and isn't in the notes.** A state update after `AerosolOptical`'s setters now invalidates the cache. It is a B row of the T28 list.
2. **V3 is wider than reported:** pickling and writing with a read-only current directory also end the process.
3. **The four readers never ran refractor-muses or a Lua build,** and the progress log's "Not run" list says the lead didn't either (also OSS and the sanitizers). A Release build is running now.
4. **2.0's `gamma_before_solve` is the weaker one.** It uses `boost::make_shared` (heap memory, often zero); 1.12's fills the buffer.
5. **Each load of a LIDORT/VLIDORT master writes its image to a temporary file twice** since row 219, once to measure and once to read. A `LidortRtDriver` archive is 9.9 MB and still reads in well under a second.
6. **No bug row exists** for V5, V8's ILS half, V9, V11, V12 or V13. All six are on 2.0 and should be added to its bug list whatever is decided for 1.12.

## Suggested order for the maintainer

1. V2 (5 lines), V1 (8 lines), V3 (3 lines), V10 (2 lines), then V9, V11, V12, V18: about 30 lines of code in all, each with a test, most on both branches.
2. Rule on V4: the pip result check, 8 lines beyond the ruled scope.
3. The release notes: V7, V8, V15, V16, V17, and a Known problems line for V5.
4. Before the push: a Lua build of 1.12, a refractor-muses test run, and `run_rf_config.py` once on the lambertian example.

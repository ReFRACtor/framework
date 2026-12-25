# Review of `maintain_1.12`: serialization, archive files, SWIG wrappers, build

Nothing in my area is high severity. There are four medium findings (two are regressions from the ports, two predate them and the ports leave them open) and seven low ones. I changed nothing in either tree or in git.

## Answers to the brief's questions

- **Do 1.12.0 archives still load?** Yes. Across the whole range `87ebc1d9..58cd57cf` no existing `serialize()` writes or reads anything different. The additions are cast registrations (`FP_GENERIC_BASE`, `void_cast_register`), a `split_member` whose `save`/`load` do no archive I/O (`GroundPiecewise`), and two classes that had no serialization before (`FdForwardModel`, `SolarDopplerShiftDistanceVelocity`). No class version needed raising, and none was. The LIDORT/VLIDORT record image is unchanged.
- **Was `serialize_function.cc` resolved correctly?** Yes. It differs from 2.0 only where it should (`boost::regex` for `ends_with`, `boost::filesystem`, `PtrSerializeLock` and `clear_ptr_serialized_reference` kept because bug 185 isn't ported). Three error paths are imperfect on both branches (findings 2, 5, 6).
- **Do the typemap changes leak, and are the siblings consistent?** No leak that matters; the `PythonObject` locals clean up on both the `return NULL` and the `throw`. The siblings are not consistent: `FORCE_COPY` was fixed in 2.0 and not here (finding 7), and every array typemap still calls `to_blitz_array` outside the `try` (finding 3).
- **Does the install change work?** With `PIP_DEVELOP_MODE` and in the conda recipe, yes. For a user without setuptools it fails, and `ninja install` doesn't say so (finding 1).

## What I read

- **In full:**
  - `swig_rules/lib/serialize_function.cc`: 1.12 before and after, and diffed against 2.0.
  - The whole diff of `f951001b` except the solar line list files.
  - `python/refractor/framework/swig_shelve.py`, `swig_rules/include/swig_array.i` (the typemap half), `to_blitz_array` and `iter_to_vector_of_arrays` in `swig_array_inc.i`, `swig_exception.i`.
  - `bindings/python/CMakeLists.txt` with both commits' hunks and the diff to 2.0; `setup.py`, `bindings/python/setup.py`.
  - `lib/Interface/ground_piecewise.cc`, `lib/Support/fp_exception.h`, `lib/RadiativeTransfer/fortran_record_image.h`, the top of the two `*_masters_serialization.cc`.
  - `RELEASE_NOTES_1.12.md`.
  - The supplement's `muses-package/refractor-framework/recipe.yaml`.
  - The 2.0 commits 220700a2, 24220045, 74aa1a13, 9ea7c77c, 27364142 (stat and hunks).
  - The generated wrappers `_wrap_new_StateMappingScale` and `SwigDirector_NLLSMaxAPosteriori::residual` in `build-debug-1.12`.
- **Skimmed:**
  - `solar_absorption_gfit_file.cc` and `_f.F90` (row 4's status return only; I took it as the other reader's).
  - `lidort_interface_masters_io.F90`, `lidort_interface_types_io.F90` (to see that the record sizes don't depend on content).
  - Boost.Iostreams `chain.hpp`.
  - refractor-muses by grep (`vmr_modify.py`, `refractor_fm_object_creator.py` opened).
  - 2.0's `shelve_xml_bin_test.py`.
- **Not opened:** `vlidort_interface_masters.h` beyond its hunks (it is byte-identical to 2.0's), the generated `.i` documentation, `claude_notes/`, the rest of `58cd57cf` and `c7bcddee`.
- **Run:** six small Python scripts against the installed `pixi-env-debug-1.12` (installed 10:54–11:00 today, the tree as committed at 11:03), each a few seconds, and one pip experiment with a dummy `setup.py` project. They are in `/tmp/claude-1000/s/639148413652/scratchpad/rev_0DZG/` as `t1.py` to `t7.py`. No build, no test suite, no process left running.

## Findings

### 1. `ninja install` reports success when pip fails, and a user without setuptools now gets no Python package (medium)

- **Where:** `bindings/python/CMakeLists.txt:147,150,177`; `setup.py:24-39`.
- **What happens:** with `--no-build-isolation`, pip needs setuptools in the environment. A plain `python -m venv` on Python 3.12 or later has pip only. pip then exits 2 with `BackendUnavailable: Cannot import 'setuptools.build_meta'`, for the normal and the `--editable` install alike. The two `install(CODE "execute_process(...)")` calls don't look at the result, so the install target succeeds and `refractor.framework` isn't installed.
- **Regression:** on 1.12.0 the same user, with a network, got a working install, because pip fetched setuptools into its isolated build.
- **2.0 side:** it has `COMMAND_ERROR_IS_FATAL ANY` on both calls and dropped `future`, `nlopt`, `progressbar33` and `six` from `setup.py`. The row's scope is "the pip options only", so both were left out here.
- **Consequences of leaving them out:**
  - The failure is silent.
  - `install_requires` still lists four packages nothing imports, so `pip check` reports them missing.
  - The release note's "the Python packages in `setup.py` have to be in the environment already" asks for packages that aren't needed. What `import refractor.framework` really needs is numpy, netCDF4, matplotlib and scipy.
- **How checked:** the pip experiment with the env's Python 3.14 and pip 26.2.2. With setuptools 84 both installs work; in a fresh venv both fail with rc 2. The CMake side is by reading.
- **Suggested fix:** `RESULT_VARIABLE` plus `message(FATAL_ERROR ...)` on both pip calls (`cmake_minimum_required` is 3.12, so not `COMMAND_ERROR_IS_FATAL`). Add a configure-time `import setuptools` check with a clear message. Take 2.0's four-line `setup.py` clean-up, or correct the release note.

### 2. Reading an archive file that isn't there now says the file is damaged (medium, regression for `.xml`)

- **Where:** `swig_rules/lib/serialize_function.cc:367-373` and `385-393`.
- **What happens:** `read_shelve("nothere.xml")`, or `serialize_read_generic` / `serialize_read_binary_generic` on a missing file, raises: `Trouble reading file nothere.xml: input stream error (the file isn't an archive of the kind its name says, or it is damaged or incomplete)`. "No such file" appears nowhere.
- **Cause:** the `if(!is)` test at 369 is dead code. `is` is the filtering stream, whose state doesn't reflect whether the inner `ifstream` opened. That was so before the port too. The port then sets `errno = 0` at 385, which wipes the `ENOENT` the failed open left.
- **Regression:** 1.12.0 reported `input stream error-No such file or directory` for a missing xml file. That was the stale errno bug 94 removed, but for this case it was the true reason. For `.bin` it is not a regression, only still unhelpful.
- **How checked:** `t1.py` on the 1.12 build (missing `.xml`, `.bin`, `.xml.gz`, and through `read_shelve`). The 1.12.0 text is from the old code plus Boost's xml grammar (`strerror(errno)`); I didn't run 1.12.0.
- **2.0:** same code, and its `test_read_missing_file` checks only the exception type. Neither branch tests the message.
- **Suggested fix:** give `IstreamCompress` an `is_open()` that returns `f.is_open()`, test that in place of `!is` with the errno captured right after construction, and add a test that the message has "for reading: No such file or directory".

### 3. Any array typemap still ends the process for an array whose stride isn't a multiple of the element size (medium, predates the ports, both branches)

- **Where:** `swig_rules/include/swig_array.i:331, 352, 371`; `swig_array_inc.i:317`.
- **What happens:** row 180's note says a bad array "is a `TypeError`... it ended the process". The rank and null checks are fixed, but `to_blitz_array` is still called in the `in` typemaps, outside the wrapper's `try`. Its remaining throw escapes the wrapper and the process aborts.
- **Input:** a column of a structured array, for example `rf.StateMappingScale(1.0, np.zeros(5, dtype=[("a","f8"),("b","i4")])["a"])` or `rf.ArrayAd_double_1(<the same>)`. Result: `terminate called after throwing 'std::runtime_error' ... strides that aren't an even multiple of sizeof(T)`, rc -6.
- **Who could hit it:** anyone passing a field of a compound HDF5 or record array.
- **How checked:** `t3.py` on the 1.12 build, three cases, all abort. 2.0 has the same typemap and `to_blitz_array` code; not run there.
- **Suggested fix:** in `to_numpy`, or in each typemap, make an aligned copy when a stride isn't a multiple (`np.ascontiguousarray`). Or wrap the `to_blitz_array` call in a `try` that sets a `TypeError` and fails.

### 4. An archive holding a LIDORT or VLIDORT master can't be read from a directory the user can't write: the process ends (medium, predates the ports, both branches; the new check copies the pattern)

- **Where:** `lib/RadiativeTransfer/fortran_record_image.h:32-35`; `lidort_interface_masters_serialization.cc:13-22` (`TemporaryFile`), and the VLIDORT twin.
- **What happens:** `boost::filesystem::unique_path()` is a relative name, so the temporary Fortran file goes in the current directory. During a file read that is the archive's own directory (`DirChange`); for `pickle.loads` it is the process's directory. The Fortran `open` has no `iostat`.
- **Observed:** reading an archive of a `LidortRtDriver` in a mode 555 directory prints `Fortran runtime error: Cannot open file 'dbef-970b-0607-471d': Permission denied` at `lidort_interface_masters_io.F90:164`, exit code 2.
- **Effect of the port:** line 164 is the write that bug 219's new check makes, so the new code is now the first to fail. Before the port the read's own `open` failed the same way, so this is not a regression. It is the same class of failure bug 219 set out to remove.
- **How checked:** `t5.py` and `t6.py` on the 1.12 build.
- **Suggested fix:** `boost::filesystem::temp_directory_path() / unique_path()` in both places, on both branches.
- **Side note:** each load of a master now writes its image twice (9.9 MB for one `LidortRtDriver`, read still 0.12 s).

### 5. A `.gz` write that first fails while the file is being closed raises without the file name (low, both branches)

- **Where:** `swig_rules/lib/serialize_function.cc:167-176`.
- **What happens:** `sb.reset()` at 170 closes the chain. Boost swallows a sink's exception in `sync`, but not when the gzip filter's `close` flushes more than the sink link's 4096-byte buffer. Then the sink's bare `std::runtime_error("No space left on device")` leaves `close()` before `throw_if_error()` runs.
- **When:** a medium-size compressed archive, where zlib has emitted under 4 KB before close and more than that at close. The tests' "small" and "large" cases sit on either side of it.
- **Observed:** a `GenericObjectMap` of 300 `PressureSigma` written to a `/dev/full` symlink, both `.xml.gz` and `.bin.gz`, gives `RuntimeError: No space left on device`. The cases n = 1, 30, 100, 1000 and 3000 and all the uncompressed ones name the file.
- **How checked:** `t1.py`.
- **Suggested fix:** `try { sb.reset(); } catch(...) {}` before `throw_if_error()` (the error is already recorded in `err`), and add n = 300 to the test.

### 6. A garbage `.bin` whose first length word has its top bit set raises `basic_string::_M_replace_aux` with no file name (low, both branches)

- **Where:** `swig_rules/lib/serialize_function.cc:400-404`.
- **What happens:** `std::bad_alloc` is caught; `std::length_error` (a length above `max_size`) is not. Bug 94's "read errors name the file" holds for about half of random binary input.
- **How checked:** `t4.py`: a file of 100 `0xff` bytes named `ff.bin` gives `RuntimeError: basic_string::_M_replace_aux`.
- **Suggested fix:** catch `std::length_error` beside `std::bad_alloc`.

### 7. The `FORCE_COPY` typemap didn't get the check 2.0 gave it (low, latent)

- **Where:** `swig_rules/include/swig_array.i:340-355`.
- **What happens:** it still sets the `TypeError` and goes on to `PyArray_NDIM(NULL)`. 2.0's db035479 fixed it together with the by-value and director typemaps; the port took two of the three.
- **Why latent:** every `FORCE_COPY` use in 1.12 (`ArrayWithUnit`, `ArrayAd`, `AutoDerivative`, `SpectralDomain`) is in an overload set, and the dispatcher's typecheck refuses bad input first. `t2.py` and `t7.py` gave a `TypeError` for all eleven bad inputs tried.
- **Suggested fix:** port the three lines, so a future non-overloaded use isn't a segfault.

### 8. `shelve_time_after` doesn't take a path, though `read_shelve` and `write_shelve` now do (low)

- **Where:** `python/refractor/framework/swig_shelve.py:144-167`.
- **What happens:** row 95 names two 2.0 commits; only 6e509f39 is here. 74aa1a13's two `os.fspath` lines and its test `test_shelve_time_after_paths` are missing.
- **Observed:** `rf.shelve_time_after(Path, Path)` gives `TypeError: argument of type 'PosixPath' is not a container or iterable` (`t4.py`).
- **Suggested fix:** port the two lines and the test.

### 9. The stale-errno text can still appear for a file cut short (low, suspected, both branches)

- **Where:** `swig_rules/lib/serialize_function.cc:385-393`.
- **What happens:** errno is zeroed once, before the archive is constructed. The `input_stream_error` handler appends errno's text whenever it is non-zero, which includes anything the loaded classes' own code left behind (HDF5 probing, for example) before the stream ran out.
- **Not reproduced:** that needs a large fixture.
- **Suggested fix:** append the errno text only when the archive constructor fails, or not at all.

### 10. Release notes (low)

- Row 95 isn't mentioned. `read_shelve(None)` is now a `TypeError` (was `AttributeError`), `read_shelve("dir/")` a `ValueError` (was `IndexError`), a `pathlib.Path` is accepted, and a shelf key may now contain ":".
- "Read errors name the file (94)" is untrue for findings 5 and 6, and misleading for finding 2.
- The `setup.py` sentence is covered in finding 1.
- Rows 105, 107, 175, 77 and 221 have no line. That is fine for 77 and 221; 105, 107 and 175 are user-visible fixes that could have one.

### 11. Tests (low)

- No test of the message for a missing file, on either branch (finding 2).
- No middle size in the full-disk tests (finding 5).
- `test_spectral_range_and_domain_copy` and `test_spectrum_and_named_spectrum_copy` check equality only, not that the copy is independent of the original. `clone()` does copy deeply; I read it.
- `test_fm_nlls_problem_pickle` checks two sizes and `isinstance`, so it shows the round trip runs rather than that the content survives.
- `generic_object_map/write_full_disk` leaves four symlinks to `/dev/full` in `test_out/`.
- The other new tests can fail and test their fix.

## Themes

- **"The options only" and "the checks only" scopes dropped the part that makes the change safe.** Findings 1 (pip's result unchecked), 7 (`FORCE_COPY`) and 8 (`shelve_time_after`) are all small lines from the same 2.0 commits.
- **Bug 94's fix names the file on the paths it thought of.** Findings 2, 5, 6 and 9 are the paths it didn't, and all are on 2.0 as well.
- **Typemap and Fortran code that runs outside any `try` or `iostat`** is where "ends the process" survives (findings 3 and 4).

## Is anything too big for a maintenance branch?

- **The pip change** is the one I'd think twice about. It changes what `ninja install` needs from the environment and, as ported, fails silently. With the result check it is fine, and the bold release note is right to be bold.
- **The write path of `serialize_function.cc`** is a real rewrite, but it matches 2.0 line for line and the `/dev/full` cases behave.
- **`FmNLLSProblem` gaining a Python base and `IlsGrating` losing its number constructor** are API changes, but nothing in framework or refractor-muses is broken by them. Both `IlsGrating` callers pass a `DoubleWithUnit`.

## Not findings

- **`GroundPiecewise::serialize` now calls `split_member`:** `save` and `load` touch no archive data, so the layout is the same. `load` only rebuilds the interpolation from members already read.
- **`FP_GENERIC_BASE` in the two caches and the extra `void_cast_register` in `linear_interpolate.cc`:** they write nothing.
- **The new `serialize()` in `fd_forward_model.cc` and `solar_doppler_shift_distance_velocity.cc` have no `#ifdef FP_HAVE_BOOST_SERIALIZATION`:** `fp_config.h` always defines it, and `generic_object_map.cc` has none either.
- **`.i` says `class FmNLLSProblem : public NLLSProblem` while C++ inherits virtually:** the generated casts are compiled against the real class. Same as 2.0.
- **`return NULL` rather than `SWIG_fail` in the by-value typemap:** it matches the const-reference sibling and 2.0. It skips `fail:` cleanup of an earlier `std::string` argument only on the error path. The wrappers aren't `-builtin`, so no `int`-returning wrapper is affected.
- **`throw PythonException()` in the directorout:** the class exists in 1.12, the `%exception` block restores the error, and the locals are RAII.
- **The vector-of-arrays typemaps:** untouched, and they fail through `SWIG_exception_fail`. Their typecheck leaks one iterator reference per call; that predates the ports on both branches.
- **`check_fortran_record_image` comparing sizes:** every record is a whole fixed-size field, so the size doesn't depend on the object's content and a valid archive is never refused. A fresh round trip of `LidortRtDriver` reads.
- **The interface master headers:** not generated by anything in the repository, so the row 96 edit won't be undone.
- **`sysconfig` in place of `distutils`:** it gives the same `lib/python3.14/site-packages` as the old call in this environment, and works back to Python 3.7.
- **`SWIG_USE_SWIG_DEPENDENCIES`:** it is set before `swig_add_library`. The 1.12 build's `build.ninja` has 298 depfile entries, and older CMake ignores the variable.
- **The conda recipe:** it has `pip` and `setuptools` in `host`, so the new flags work there, and pip no longer pulls unused PyPI packages into the package.
- **`PIP_DEVELOP_MODE`:** `--editable` stays next to the path in both pip calls. An editable install with `--prefix --no-deps --no-build-isolation` worked on the dummy project with pip 26.2 and setuptools 84. I did not run the real tree's install.
- **Three new C++ test files in 1.12 where 2.0 put the cases elsewhere:** all are in `TEST_SOURCES`, and ctest has `unit/generic_object_map`, `unit/pressure_imp_base` and `unit/vlidort_interface_masters`.
- **The exception type for archive errors:** still `RuntimeError` in Python. refractor-muses matches on none of the changed messages, and has no subclass of `AbsorberVmrImpBase` or `SpectrumEffectImpBase` that the `vmr_grid` or `_v_name` changes could reach.
- **`Exception::what()` caching:** identical to 2.0, the copy constructor leaves the cache empty, and `operator<<` clears it.
- **Failed writes leave an empty or partial file behind:** so did 1.12.0, and the mark pass runs before the file is opened, so an unregistered class doesn't clobber an existing file.

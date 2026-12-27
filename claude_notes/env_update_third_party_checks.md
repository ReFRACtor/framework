# Env updates: checking for problems that come from third party libraries

Written 2026-11-27 from the geocal session, at the maintainer's request, to pass on what geocal is doing after the
GDAL VRT / VICAR plugin problem (GDAL 3.10 changed a default, and it was found only by accident, in EMIT). The
full plan is in the geocal repository, `claude_notes/third_party_testing_plan.md` (step F14 of geocal's Phase 10);
this is the part that applies to every project that takes its libraries from a conda or pixi env. Nothing here
has been done in this repository yet.

## The procedure, at every env update

1. Keep the previous env (its lock file and, if possible, the env directory).
2. List the packages whose version changed (diff the lock files) and read the release notes of the ones this code
   calls, looking for: changed defaults, new threading, removed or renamed options and drivers, changed numerics.
   Write a short note of what was found.
3. Run a fixed set of real operations in both envs, at the same commit of this code, and compare the outputs
   (integer images exactly, numbers numerically).
4. Explain every difference (expected, with the release note; or a finding) before the new env is adopted.

## Tests that can see this kind of problem

* Data generated with a known answer, just past the library's thresholds: several tiles or files, compressed,
  large enough that the library's fast paths (threads, caches) are used. Small single file tests don't reach them.
* The same data read by two independent routes and compared.
* Each case run several times and compared (the VRT failure was random, and when it didn't fail it wrote wrong
  pixels).
* Every value compared, not the size and a few samples.
* A check in the test fixtures that fails a test when a library has started threads nobody asked for.
* A list of the libraries that are process wide and not thread safe, and of what can call them from a thread.

## For this project

framework doesn't use GDAL, but has the same exposure through HDF5, Boost, Eigen, Blitz, the Fortran runtime and
the radiative transfer codes built from source: a threaded BLAS or OpenMP reaching Fortran code with saved state,
changed HDF5 defaults, and numeric changes from a new compiler or library. The two env comparison here is of
retrieval and radiative transfer outputs, compared numerically. It belongs in framework's bug finding phase (the
maintainer asked on 2026-11-19 for one modeled on geocal's Phase 10).

**The OSS reference** (the maintainer, 2026-12-13, F0 handoff question 42): when `muses-oss` changes version,
rerun `script/make_oss_reference.py` in a supplement `muses-env` with that version (its header says how) and
explain any difference from the committed `test/unit/data/expected/oss_interface/oss_airs_reference.h5` before
taking the new one. Both sides call the same `liboss`; the test checks framework's wrapper against
refractor-muses' `MusesOssHandle`.

**The golden archives and Boost** (F1's phase end, 2026-12-27): each Boost release may raise the library version written
in every archive (1.92 writes 20, 1.93 writes 21), so `golden_archive`'s byte comparison fails at the first build with
the new one, and Python tests that write the same bytes with it. Before regenerating them (`ninja
golden_archive_generator && ninja golden_archive_generate`), check that the old archives still read, and that the
new ones differ only in that number (their XML forms are the same but for `version=`). Boost 1.93 also reports a damaged
XML archive with another exception class (`xml_archive_exception`; `serialize_function.cc` knows both). After that,
older Boost can't read the new files: the `minimums` configuration's Boost has to be at least the one that wrote them.

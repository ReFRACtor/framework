# Threading in framework, second look (2026-11-13)

Status: evaluation only. Decided by the maintainer on 2026-11-13: considered, **deferred to future work**. Cheap
support goes in as we pass; no work towards full thread safety until it is decided to be worth it, and the
experiment of §6 is not scheduled (`modernization_plan.md` §0 and F8 hold the decision). It revisits "Threading: not a goal" (§0 and Phase F8 of
`modernization_plan.md`), whose stated reason was that the Fortran RT codes are not thread-safe.

Short answer: that reason is only true of **how we build** LIDORT and VLIDORT, not of the codes. Built with
`-frecursive` LIDORT 3.8 has no shared work state left, and VLIDORT 2.8 has one small piece. The real obstacles are
the stack the RT codes then need (100 to 200 MB per thread) and framework's own C++, where nothing on the forward
model path can be shared between threads. Threads are possible, with one copy of the RT and atmosphere per thread.
Whether they are worth it depends on whether the time of a single retrieval matters, since many retrievals already
run as separate processes.

## 1. LIDORT and VLIDORT

Measured on the installed conda libraries and on a test build of `thirdparty/` with `-frecursive -fstack-usage`
(same `MAXLAYER` 70, `MAX_ATMOSWFS` 7 as the conda packages).

| | LIDORT 3.8 | VLIDORT 2.8 | 2stream |
|---|---|---|---|
| Static data (`bss`) as built now | 255 MB | 615 MB | 20 MB |
| Static data with `-frecursive` | 32 MB | 90 MB | not built |
| Largest stack frames with `-frecursive` | `lidort_lps_master` 68 MB, `lidort_lps_fourier` 22 MB | `vlidort_lps_fourier` 125 MB, `vbrdf_lin_mainmaster` 82 MB, `vlidort_lps_master` 65 MB | not built |

* **As built: not thread-safe.** The build passes `-fno-openmp`, so gfortran gives every large local array static
  storage. Those 255 MB and 615 MB are work arrays shared by all calls. Two calls at once corrupt each other.
* **The codes are written to be thread-safe.** LIDORT's header lists "ThreadSafe (3.7)", and VLIDORT calls
  `VLIDORT_PIMATRIX_SETUP_OMP`, a variant written for OpenMP. No `COMMON` blocks, no module variables.
* **With `-frecursive`** the work arrays move to the stack. What stays static is read-only (default initializers of
  the derived types, constant tables), plus:
  * `fluo_data` and its loaded flag in the surface-leaving supplements (LIDORT, VLIDORT, 2stream). Loaded once from a
    file. The `*_rt_driver.cc` files don't call the surface-leaving supplement.
  * **VLIDORT only:** 15 `SAVE` arrays in `VLIDORT_PIMATRIX_SETUP_OMP` (`vlidort_miscsetups.f90:2367`). They are
    written at Fourier term 0 from the stream and solar angles, and read at the later terms. Two threads with the
    same streams and angles write the same values (how upstream's OpenMP tests run: a loop over wavelengths). Two
    threads with **different geometry** (two channels at once) can give wrong answers. Fix: make them locals, about
    15 lines, a hand edit to `thirdparty/`.
  * VLIDORT's own copy of LAPACK `DLAMCH` (`lapack_tools.f90`) fills saved machine constants on first call. Every
    thread writes the same values.
  * Debug write and input-file routines use fixed unit numbers. Not on the calculation path.
* **The stack is the cost.** A linearized call needs about 100 MB (LIDORT) or 200 MB or more (VLIDORT) of stack.
  The default 8 MB overflows, which is the segfault the comment in `CMakeLists.txt` describes. So a `-frecursive`
  library must be called from a thread made with a large stack. That includes the serial case: called from Python's
  main thread it crashes unless `ulimit -s` is raised. `std::thread` and `boost::asio::thread_pool` can't set a
  stack size; `boost::thread::attributes` or pthreads can.

Corrections to the plan's F8 text: the 32 `SAVE` arrays counted in VLIDORT are 17 in a routine that is never
called plus 15 in the one that is; and the fixed unit numbers are not on the calculation path.

## 2. Other libraries

| Library | Thread-safe? | Effect |
|---|---|---|
| Blitz (env) | `BZ_THREADSAFE`, pthread mutex per memory block for the reference count (no TBB atomics) | Safe. Every array copy locks. `AutoDerivative` holds a Blitz gradient, so Jacobian code does a malloc and a lock per temporary; may limit scaling |
| Boost 1.92 | `shared_ptr` counts atomic; serialization fine per archive | Fine |
| GSL 2.8 | Safe with a workspace per thread; error handler switched off once (`fp_exception.h:208`) | Fine, solvers stay on one thread anyway |
| HDF5 2.2.0 | Built thread-safe (one global lock); the C++ API we use is not covered by that guarantee | ABSCO reads: one file object per thread, no speedup from reading |
| OpenBLAS 0.3.34 | pthreads build, safe | Its own threads multiply with ours: set to 1 inside workers |
| Eigen | Fine | Only `nlls_solver_lm` |
| 2stream, first order | Same as LIDORT: static work arrays as built | Same flag and stack |
| Framework's own Fortran | `l_rad_second*.F90` has `save almost`; `radiant2.8_direct.F90` has `SAVE`d allocatables | L-RAD needs a small fix; Radiant stays serial |
| OSS (optional) | Not checked | Serial |
| Python (SWIG) | GIL held during C++ calls, no `-threads` | Worker threads must never reach a Python subclass (director) |

### 2.1 Blitz reference counts

Not one global mutex: each `MemoryBlock` has its own `pthread_mutex_t`, locked and unlocked around every
`++references_` and `--references_` (`blitz/memblock.h`, macros in `blitz/blitz.h`). Blitz already has a second
path, `BZ_THREADSAFE_USE_ATOMIC`, where the count is an atomic and the mutex macros are empty, but it is only
reachable through `tbb::atomic`, which oneTBB has removed.

The change worth making is small: a `std::atomic<int>` variant of that path, about 20 lines in `blitz.h` (the
count declaration and which macro set is chosen). `memblock.h` needs nothing, since `++`/`--` on the atomic
return the new value and `doLock` already has an atomic branch. Nothing else in Blitz is shared between arrays.
It would also make every array copy cheaper in serial code (no lock and unlock pair). Not measured.

Costs: it changes the layout of `MemoryBlock`, so everything compiled against Blitz in one process must use the
same setting (framework, geocal, anything in refractor-muses). And the environment's `libblitz` 1.0.2 is
conda-forge's package, not ours: the tarball of our fork in `thirdparty/blitz` is not what the conda build uses.
So this needs our own `libblitz` package. There is a pattern for that: `../afids-conda-package/libblitz` is the
conda-forge feedstock copied, with `fix-gcc-warnings.patch` added, build number 1000 so it wins over
conda-forge's, and a `blitz_test.cc` that fails the package build if `BZ_THREADSAFE` is lost. The supplement can
do the same (maintainer, 2026-11-13) if this proves useful: one more entry in `patches`, and a line in the test
that checks the atomic path is the one in use.

One thing differs from that package. Its README has the rule that patches are for building only, and that code
using Blitz must keep building against conda-forge's unpatched libblitz (the skeleton does so on purpose). The
warning patch keeps that; an atomic count does not, because objects compiled against the two headers disagree
on the layout of `MemoryBlock` and can't be mixed in one process. So the patched package would have to be the
only Blitz in any environment that uses it. The rule is tentative (maintainer, 2026-11-13, now noted in that
README): the main reason to stay with the GitHub source is to pick up future updates, there haven't been any for
a while, and patches against the source can be included if they prove useful. geocal's evaluation lists the same option, so one package for
both is better than two. Deferred with the rest.

(2026-12-13, F0 handoff question 37) Until threading is taken up, framework stays on conda-forge's `libblitz`
and covers the missing clang header with a forwarding header in the build (`env/README.md`, "Blitz:
conda-forge's package, on purpose", has the reasons). If threading is taken up, the atomic count makes the
switch to one patched Blitz for framework, geocal and refractor-muses part of that work; the afids package's
llvm header then comes with it. The first step stays §6's experiment (1 to 2 days).

## 3. Framework's own code

The hot loop is `RadiativeTransferSingleWn::stokes_and_jacobian` (`radiative_transfer_single_wn.cc:60`): one RT call
per spectral point, independent of each other. The channel loop in the forward model is the other place.

Nothing on that path can be shared between threads:

* `SpurrRt` has one `rt_driver_`, whose Fortran input and output structures are filled per spectral point.
* `AtmosphereStandard` keeps a one-entry cache (`opt_prop`, `spec_index_tau_cache`) refilled per spectral point.
* `AbsorberAbsco` and `Absco` return the same scratch arrays every call (`taug`, `res`); `AbscoHdf` has a read cache.
* About 120 `mutable` members in all, and the statics listed in the code quality evaluation (the four
  `AccumulatedTimer`s are written on every call).

So in geocal's terms every class here is `COPYABLE` at best, none `THREAD_SAFE`. The workable design is one copy of
the RT and its atmosphere per worker, made with the serialization we already have, each attached to the state
vector like the original.

## 4. Would it help?

* The spectral loop is the bulk of a forward model run and is independent per point, so it should scale until the
  Blitz reference count locks and malloc get in the way. **Not measured.**
* Production runs many soundings as separate processes. Threads add nothing there and can oversubscribe the machine.
  They help the wall time of a single retrieval: development, tests, interactive use, or a node with spare cores.
* Memory: each worker copy holds its own atmosphere and ABSCO caches, and touches part of its 100 to 200 MB stack.

## 5. Like geocal, or another way

Take from geocal: the `ThreadPool` idea (one global pool, one `number_thread` knob, threads joined after each use so
a fork is safe, exceptions rethrown in the caller, a nested call runs serially), the serial-against-parallel test
per threaded algorithm, and a ThreadSanitizer build.

Different here:

* The pool must make threads with a large stack (§1). geocal's asio pool can't.
* geocal's main work, making shared objects safe (the per-thread fronts on tile caches, the lazy caches, the
  SPICE lock), has no counterpart. Framework would thread one loop, with copies. The opt-in marking shrinks to one
  check: run serially if anything in the graph is a Python subclass or isn't known to copy correctly.
* VLIDORT needs the `SAVE` fix, or a rule that only one geometry runs at a time (true for the spectral loop of one
  channel).

Cheaper alternative with no C++ change: run the channels of one forward model in separate processes from Python.
The speedup is at most the number of channels and each process holds the whole configuration.

## 6. Recommendation (not taken up, see Status)

Keep threading out of F0 to F7, but change the reason in the plan: the RT codes can be made thread-safe by a build
flag, and the cost is in the stack and in framework's C++.

Before deciding for F8, run a small experiment (1 to 2 days), which answers the two things not measured:

1. Build LIDORT with `-frecursive`; call `LidortRtDriver` from N threads with large stacks, one driver each.
2. Check the results equal the serial ones, under ThreadSanitizer.
3. Time 1, 2, 4, 8 threads on a real spectral window with Jacobians.

If the speedup is good and single-retrieval time matters: thread pool with stack size, per-worker copies in
`RadiativeTransferSingleWn`, VLIDORT `SAVE` fix, L-RAD fix, timers made safe. Roughly 2 to 3 weeks.
If not: leave the decision as it is.

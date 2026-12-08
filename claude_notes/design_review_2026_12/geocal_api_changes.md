<!-- Reviewer report, 2026-12-07, for the plan review of that day. How geocal changed its API going to 2.0.
     Written by a read-only sub-agent and saved unedited by the lead session. A reviewer's claim is not
     a verified fact: ../architecture_review_2026-12-07.md says which claims the lead checked, and it wins
     where the two differ. -->

# How geocal changed its API going to 2.0 (for framework's plan)

Everything is read from the geocal files unless marked *(inference)*. Paths are under `/data2/smythdata/geocal-repo/`; "RN" is `RELEASE_NOTES_2.0.md`, "CQA" is `claude_notes/CODE_QUALITY_ANALYSIS_2.0.md`.

## Three things to know first

- **The plan title's "library" means third-party libraries, not a library split.** `claude_notes/cpp_modernization_and_library_plan.md` is the "C++ Modernization and Third-Party Library Plan" (GSL to Eigen, FFTW to pocketfft, libsdbx to a Boost.Geometry R-tree, Boost types to std). One `libgeocal` is a recorded decision. The directory-layering recommendation (DC9/DF6) is "later, internal".
- **The largest deliberate API change was not planned.** Output arguments to return values was found by a from-scratch review after the last phase (2026-12-03) and done in five stages on 2026-12-04, after nanobind, threading and the bug hunt.
- **The design review's recommendations are almost all still undecided.** The fresh review (2026-12-06) made 36 design recommendations; only "group 1" (regressions, crashes, wrong results) is approved and being fixed (commits `8ab4aad2d`, `6d846307a`; batch 3 is uncommitted in the working tree). Groups 2 to 6 of CQA §10 have no recorded answer.

## 1 and 2. Kinds of change, with origin and timing

| Kind | Examples | Why | Planned? When |
|---|---|---|---|
| **Results returned, not output arguments** | `void cf_look_vector(Ic, Lv&, P&)` to `LookVectorAndPosition cf_look_vector(Ic)`; `Dem::height_range(..., double&, double&)` to `std::pair`; `MapInfo::coordinate_to_index` to `std::pair`. About 45 rows in RN's porting table; 55 `bool& Success` and 20 `int* Diagnostic` lines to 0 | Output arguments existed only for SWIG; nanobind needed 88 hand-written `make_tuple` lambdas and the stub had 132 untyped `-> tuple` | Unplanned (review item C6). Done last. |
| **Structured results** | `bool& Success` to `std::optional` (`Ipi::image_coordinate`, `image_coordinate_with_status`: Python gets value or `None`, was `(ic, ok)`); three named structs (`MatchResult`, `LookVectorAndPosition`, `IgcComparison`) that unpack in Python like the old tuple, via the rules library's `tuple_struct` | Names matter; typed stubs | Same change. `std::expected` rejected for `MatchResult` (no nanobind caster; a success can carry a nonzero diagnostic) |
| **Overloads and virtuals that existed for the wrapper removed** | `cf_look_vector_lv`/`_pos`, `footprint_resolution_line`/`_sample`, the re-entry guard, three `convert_position_and_velocity` overloads | SWIG directors couldn't return two values | Same change |
| **Throwing default made pure virtual** | `ImageGroundConnection::cf_look_vector` (`c4c579045`) | A missing override showed only at run time | Maintainer follow-up, 2026-12-06. Rule: if more than one or two library classes would need a throwing stub, keep the default |
| **Virtual signature modernized, shim kept** | `RasterImage::read_ptr(…, int*)` to `read_into(Lstart, Sstart, const RasterView&)` (mdspan) | "Blitz inside, mdspan at interfaces" | Planned (decision 2026-11-09), Phase 7a.3 |
| **Virtual signature changed for threading** | `CalcRaster::calc(L, S)` filling member `data` to `calc(L, S, Array& Res)`; `image_coordinate_jac_parm_fd` lost `const` (rule: `const` means safe from several threads) | Per-object scratch state blocks threads | Forced by Phase 8 |
| **std types, values instead of filled buffers** | `boost::optional`/`array` to std; `double[3][3]` argument to returned `Matrix<double,3>` (`ci_to_cf`); `SpiceHelper::m` static buffers gone | Planned | Phases 4 and 5 |
| **`std::shared_ptr`** | everywhere; `script/boost_to_std_ptr.py` ports downstream | Planned | Phase 5 |
| **Error types** | `GeoCal::TypeError` to Python `TypeError` (not caught by `except RuntimeError`); a wrong override return is a `TypeError` naming the override; wrong-length array is `ValueError`/`TypeError`; rewritten `Exception` (std::format, `source_location`, `stacktrace`); `cpp_exception`/`cpp_source` attributes | Planned (decided 2026-10-25) | Python side early, C++ in Phase 6 |
| **Enums bound** | `CcorrMatcher.Diagnostic`, `LsmMatcher.Diagnostic`, `DemMatch.Diagnostic` | Python compared bare ints; binding them exposed a code collision (10 meant two things since 2015) | Review follow-up, 2026-12-06 |
| **Removals** | GSL API (`gsl_fit` to `linear_least_squares`), `PaintClass`, `JiaSample`, sqlite shelve, `test_support`, vendored docopt, `GdalNotAvailableException`, protected members and raw GDAL handles no longer bound | Dead, licence, or superseded | Mixed: GSL and sqlite planned; the rest from the reviews |
| **Renames** | package `geocal_swig` to `geocal_cxx._bindings`; `Fftw2d*` to `Fft2d*`; `geocal_gsl_root.h` to `geocal_root.h`; three keyword typos; `delta_x_with_derivative` | | Planned (Phases 3, 6, 7a). A general rename list (decision 13) is still open |
| **Python binding semantics** | `isinstance` with a second or virtual C++ base is `False`; keyword names are C++ parameter names; several outputs are a tuple, not a list; no `.this`/`thisown`; same C++ object is the same Python object; abstract classes raise `TypeError` on construction; mutable value types unhashable | nanobind | Planned: listed before Phase 6 in `claude_notes/archive/phase6_intended_changes.md` |
| **numpy conventions** | blitz arrays are numpy views that keep the owner alive; `const&` arrays are read-only views; fixed-size array properties are read-only copies; property getters of copyable classes return copies (28 getters, bug-hunt finding 112); float array for an int argument is `TypeError` | Silent aliasing and truncation bugs | Partly planned (Phase 6), partly from the bug hunt (Phase 11, decision D3) |
| **Global state made explicit** | opt-in `GEOCAL_THREAD_SAFE(Class)` by exact type with `thread_safety(obj)`; one kernel list owns the SPICE pool (`SpiceHelper.make_current`); archive reads no longer `chdir` (`ArchivePath`); `Observer`/`Observable` non-copyable; shared mutable default arguments gone; `EciTodBurl::delta_ut1` atomic | Threading and silent wrong results | Phase 8, bug hunt, rifle finding 219 |
| **Pickling** | old pickles load through a stub `geocal_swig` package; every `bind_vector` class and result struct pickles; archive bytes unchanged | Compatibility | Planned (decision 2026-11-07) |
| **Package layout** | `__init__.py` written by `mkinit` (was `exec` over a glob); star import no longer leaks `np`, `os`…; stubs list the C++ bases; `docopt-ng` | | Review items P2 and P3, 2026-12-05 |
| **ABI** | soname `libgeocal.so.2`; `geocal.pc` without rpaths; C++23/gcc 14, Python 3.13, GDAL 3.10 minimums | | soname and GDAL minimum from the review (K5, C4) |

**What doing the return-value change late cost.**
- Read: the 88 lambdas and the split-virtual trampolines were written in Phase 6 and then deleted (about 800 binding lines).
- Read: ECOSTRESS's C++ was ported again (three more commits).
- Read: the bug hunt and its tests ran on the old API; test files were edited for `(ic, ok)`.
- Read: geocal's own verdict, in `claude_notes/code_quality_followup_lessons_for_framework.md` §2: "inventory it early … do it once, before the bug finding phase, not after".
- *(Inference)* the cheapest slot is the window where bindings are allowed to be broken (geocal decided "bindings may be broken from Phase 5 until Phase 6"), so the new bindings are written once against the final signatures. No geocal note says "before the binding conversion" in so many words.

**Conventions that worked** (`claude_notes/return_value_api_plan.md`):
- Order: leaves first, most-overridden virtuals last; a full check after each stage; downstream C++ ported in the same stage.
- Left alone: buffers being filled, in-place operations, accumulators, streams, private helpers.
- An inventory script listing non-const reference and pointer parameters sized and tracked the work.
- Traps: never `std::tie` into blitz arrays (it silently copies nothing); two overloads differing only in output types need a rename.

## 3. Considered and rejected or deferred

**Decided against** (CQA §8, and §9(d) "not worth it"):
- Python exception subclasses: Phase 6 decided "`RuntimeError` as before". Flagged as the strongest case to reopen, since four reviewers reached it independently and `except ImageGroundConnectionFailed` is itself a `TypeError`.
- Non-virtual bases so `isinstance` works: virtual inheritance is needed by Boost serialization, and archives would break.
- Lowercase keyword names: C++ names kept; scriptable, but in the shared rules library.
- Small value types off `GenericObject`: "not before a benchmark".
- Deleting heritage or always-throwing code (SDP toolkit, CartLab sensors): stays; users outside the tree are unknown.
- A named struct for a `(value, bool)` pair where the bool is not a failure.
- Exact `ImageCoordinate ==` (the tolerance is deliberate).
- Array getters returning copies instead of read-only views.
- `std::expected`; HighFive; deducing-`this` for `Printable`; replacing Blitz or Boost.Serialization.
- Unique ownership instead of `shared_ptr` for models; unifying parallel hierarchies (multi-band, Earth/planet); batch coordinate APIs (about 3 µs per point).

**Proposed, undecided** (CQA §10 group 3):
- DC3: narrow `ImageGroundConnection`.
- DC5: one primary parameter virtual.
- DC4: a written failure rule plus optional/null metadata getters replacing `has_X()`.
- DP4: `__repr__`/`__eq__` on value types.
- DP5: an explicit `__all__` and lazy imports.
- DF8: named construction (`open`/`create`) instead of nine positional constructors.
- DP6: install the binding SDK headers for downstream nanobind modules.
- DC12/DF11: one observer notify name and an `Observed<T>` member.
- DC6: collapse `OrbitData`.
- DC14: template the `_with_derivative` twins (large, later).

## 4. Fat interfaces and hierarchy changes

**No interface was split or narrowed and no class hierarchy was changed.** What changed were signatures of virtuals:

| Interface | Change | Touched | Shim |
|---|---|---|---|
| `RasterImage` | pure `read_ptr`/`write_ptr` to `read_into`/`write_from` | 13 geocal overrides, 1 ECOSTRESS | Yes: `read_ptr`/`write_ptr` stay as non-virtual wrappers, so callers are unchanged |
| `CalcRaster` | `calc` takes the output array | 17 geocal classes, 3 ECOSTRESS; oco3 and emit still to do | None in C++; Python subclasses unchanged (binding still fills `self.data`) |
| `ImageGroundConnection` | four virtuals return values; four split virtuals removed; `cf_look_vector` pure | 13 C++ subclasses, 2 ECOSTRESS, 4 Python, 3 test classes | None. A Python override returning a 2-tuple converts; the 1.x shape raises `TypeError` naming the override |
| `ImageMatcher`, `TimeTable`, `Dem`, `QuaternionCamera`, `CoordinateConverter`, `GroundCoordinate`, `RsmBase` | return values | every override | None |

The review found the real fat interface and left it for the maintainer: `ImageGroundConnection` has about 39 virtuals, 11 never overridden by any subclass, and three jobs (DC3). Its wrappers forward by hand, each a different subset, which produced live bugs (DC1/DF1: one forwarding base plus one test comparing every virtual of a wrapper with the wrapped object). `OrbitData` has 22 pure virtuals and one implementation (DC6).

Downstream migration: ECOSTRESS's C++ was ported on a `geocal_2.0` branch in the same stage as each change, compiled by geocal's own `ecostress_archive_check`. Python and bindings downstream are not ported (ECOSTRESS and EMIT are still on SWIG).

## 5. Recording and communication

- **RN layout**: "API breaking changes" first, one section per change. The return-value section has the rule, a struct table, a porting table (function, old C++, new C++, Python effect), a "Removed" list, Python-subclass rules, behaviour changes and a grep checklist of names for Python callers.
- **Criticism recorded**: the review calls RN hard for upgraders (about 3,600 lines mixing user changes with phase and finding numbers; open item D1). *(Inference)* framework should keep the upgrade guide separate from the change log from the start.
- **Intended-changes list before the binding phase** (`claude_notes/archive/phase6_intended_changes.md`): the conversion may change behaviour only as listed, and three things are checked against it:
  - a pytest result comparison (`script/compare_pytest.py`) with an expected-differences file;
  - a names snapshot (`script/api_snapshot.py --names`, generator-independent, runs on the 1.x SWIG install too);
  - every row in the release notes.
- **Migration scripts**: only `script/boost_to_std_ptr.py`. The output-argument inventory and rewrite scripts stayed outside the repository (`/data2/smythdata/geocal-build/outparam_tools`).
- **Compatibility aids**: stub `geocal_swig` for old pickles; result structs that unpack as the old tuples; non-virtual `read_ptr`; the versioned soname so a stale binary fails at load.
- **Bug fixes** are listed for backport to `maintain_1.28`; behaviour changes never are.

## 6. Applicable to framework (flag only)

- **Output arguments and wrapper leftovers**: inventory early, convert once, before or with the binding conversion. Look for virtuals split for SWIG directors, `_v_name` property dispatch, and overloads that exist only to drop an output.
- **Throwing or silently-doing-nothing defaults on interface virtuals** to pure virtual where every implementer has one. This matters most for Python-subclassed interfaces (Observation, ForwardModel, StateMapping…); pin the "pure virtual called" error with a test.
- **Wrapper and decorator classes**: one forwarding base and one test over every virtual.
- **Failure model**: one written rule (optional, exception, result struct) before converting.
- **Python override contract**: a loud `TypeError` naming the override; value arguments passed to overrides by copy (NB2); `super()` dispatch not recursing.
- **Converter bug that hits framework**: `i_to_nanobind.py` drops `FORCE_COPY` on constructors, and framework has five `.i` files using it (`spectral_range.i`, `spectral_domain.i`, `array_with_unit.i`, `auto_derivative.i`, `array_ad.i`).
- **numpy rules decided once in the rules library**: read-only views for `const&`, copies from property getters, no float-to-int truncation.
- **Enums** returned as int: bind them.
- **`isinstance` with multiple or virtual bases** (StateVectorObserver-style mixins) and **Python exception classes**: decide before the binding phase. Geocal's "decided otherwise" on exceptions is the row most likely to be reopened, and the change sits in the rules library shared with framework.
- **Keyword names and `__repr__`/`__eq__`**: cheap only before 2.0.
- **Mutable scratch members and global state**, if framework plans threading: `calc`-style signatures; `const` means thread-safe.
- **Process**: the intended-changes list, names snapshot and pytest comparison; a design review with verifiers as a planned phase, with a maintainer decision per item, before the API freezes rather than after.
- **Probably not applicable**: the raster/mdspan change; SPICE and GDAL items; replacing Blitz or Boost.Serialization (geocal decided to stay).

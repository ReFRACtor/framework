# Review pass 1: analysis, fix plan and decisions (2026-12-28)

Nine reviewers on Fable (five for bugs, three for the design, one for the tests) read the tree at `7120bea6` without these
notes; nine verifiers on Opus checked the reports with the notes, the plan and `maintain_1.12`. The reports are in `reports/`,
unedited: `<area>.md` and `<area>_verify.md`. **The verifier's word wins.** This file is the lead's summary; an ID names the
report (S support, A atmosphere, I instrument and solver, R radiative transfer, P Python and build, DC, DF, DP design, T tests; V.. found by a
verifier). B1 to B10 without a mark are DF's, DP's have (DP); V1 is DF's, V1(T) the tests'; V2 = R11, VDP1 = A2. The fix plan was reviewed by another
session (`reports/fix_plan_review.md`, 24 corrections, taken here). Status: **all 14 decisions ruled 2026-12-28, as the
defaults; the batches are being carried out.**

## 1. The picture

* **The design holds.** All three design reviewers would keep the load-bearing ideas: small interfaces, a state vector that
  notifies observers, value types with derivatives, run-time units, serialization of whole object graphs, RT drivers that
  don't know the atmosphere, the generated Fortran layer. Nobody asks for a rewrite.
* **The main paths are right.** Jacobians compared with finite differences agree there; LIDORT, VLIDORT, first order and l_rad agree with
  the same Stokes signs.
* **No finding checked was wrong as a whole**; many reach less far than written. Three faults stay high.
  Nearly all library faults checked are in 1.12 too; what the 2.0 work brought in is in the tests, the scripts and the documentation.

**Five themes explain most of the bugs:**

1. **State kept between calls or lost by a load.** RT drivers keep the previous call's surface, moments, sums or layout (R1, R2,
   R4 to R7, R11, R18); objects come back from an archive without their registration or a setting (A1, A2, R7, B2, S13). The tests
   build a new object and call it once, in one order.
2. **Who is told of a change is a convention.** `AbsorberXSec` never notifies (DP2); caches that depend on a pressure they don't observe
   (DC1, A4); the ground, which nothing observes (R4).
3. **"No Jacobian" read as "none wanted"** (I1, I4, R3), and gradients of different lengths taken without a check (DC7).
4. **Right at the point tested, wrong beside it:** one uniform grid, one band where CO2 is zero, one tolerance for a whole Jacobian
   (I3, I6, I9, I15, T1, T5).
5. **Unchecked input at the public boundary:** scalar reads, sizes, indices, NaN (S3, S16, R10, R12, A17, I2, I12).

## 2. What stays high or medium

| ID | what | reach today | in 1.12 |
|---|---|---|---|
| **A1** high | `PressureWithCloudHandling` comes back from a load with the grid reversed | refractor-muses' `save_pickle` files hold such objects; using one throws. No current code does | yes |
| **A2 = VDP1** high | a loaded `AbsorberXSec` ignores the state; the first cloudy calculation is already wrong, silently | hidden behind A1 in refractor-muses: **fix both in one commit** | yes |
| **R1** high | l_rad's surface Jacobian transposed if the object's first call had no Jacobians | more than one Stokes component, Cox-Munk or BPDF, surface retrieved; not the usual solvers, not refractor-muses | yes |
| DP2, A3 | `AbsorberXSec` doesn't notify: stale radiance | hand-built systems; a component's own setter | yes |
| R4, B1 | surface type changes under a live driver: wrong radiance, then an index out of range | Cox-Munk or BRDF under a Lambertian cloud; hidden in the creators by V1 | yes |
| V1 | the cloud creator's forward model never switches its pressure and ground to the cloud | framework's creators; **fix with R4** | yes |
| R2, R3 | 2stream thermal: emissivity of the previous call; no thermal Jacobian | nobody turns it on | yes |
| R7, R18 | first order driver loses delta-M in a load; `LsiRt::stokes` returns its own work array | full state archives; a kept result | yes |
| I1 | instrument Jacobians lost when the radiance has none; SUCCESS with elements that never moved | a step fitting only EOF, scaling, dispersion or the cloud fraction; refractor-muses' OMI and TROPOMI classes could | yes |
| I2, VI-1 | `NLLSSolverLM` never ends on a NaN at a trial point; `NLLSSolverGSLSM` says SUCCESS at a NaN | `NLLSSolverLM`: framework's creator, `omi/config`; the other has no creator | yes |
| I4 | radiance scaling drops the pixel grid's Jacobian | dispersion retrieved with scaling | yes |
| I7 | `spectral_bound` counts (0, 0) windows; the wrong band's ABSCO scale can be picked | framework's `MicroWindowRanges` creator | yes |
| I8 | widths converted as positions | the `IlsGrating` half width or an extension given in another unit | yes |
| B2 | driver settings lost by a load: 48 to 54% for plane parallel, 5 to 10% for downwelling, silent | users of the public setters; refractor-muses' reloaded RT throws | yes |
| P1 | the four MAP solver creators start at the a priori, not the initial guess | creators only | yes |
| P5 | Python OSS forward model: Jacobian from uninitialized memory without `jacobian_ids` | `tropomi_fm_object_creator.py:410` calls it so | yes |
| P11 | `ci_local.sh` never runs clang-tidy | the check itself | no |
| S1, S2, S3 | `HdfFile`: a load empties a `CREATE` file; names go through the shell's expansion; a scalar read has no size check | small | yes |
| S7, S14, S16 | removing a state vector proxy aborts; `frac_year` divides by one day too few; `StateMappingGaussian` returns uninitialized memory for one coefficient | small | yes |
| A7, A10 | aerosol property Jacobian; cross sections negative just outside their table | no built-in class; any window at a table's edge | yes |
| DC1 (= A4), DC3, DC7 | stale level caches; shared `StateMappingAtIndexes`; gradient lengths | Phase FD rows, decision 6 | yes |
| T1, V1(T), T2, T5, T13 | tests that wouldn't notice: small Jacobian columns, the retrieved state, Rayleigh, CO2, no closed loop | the tests FD relies on | partly |

## 3. Fix plan

Rules as always: a test that fails first; the siblings; an `Origin` comment; a bug-list row (from 237); a header or CMake change
gets a clean build; results that change go into the release notes; a fix that changes an archive says so and regenerates the golden files.
Where a verifier gave a different cure from the reviewer's, the verifier's is taken (A1, S11, S15, S28, R3, T13). Batches, in order:

1. **Tests that would notice** (first, so the later batches are measured by them): T1 with V1(T) and T4 (a scale per column; a scale
   argument for states, gradients, variances and covariances; RT Jacobians at 1e-8; checked on Release and the sanitizer build too), T2 with
   its third site, T3, T5 with T6 (4820 cm^-1), T13 (a closed loop from `quick_cost_function` and `retrieval_run`: H2O, pressure, albedo,
   dispersion; the A band has no CO2 information), then T7, T9 (name lists regenerated), T11, T12, T14. T10 at the next environment update.
2. **Loaded objects.** One commit, no archive change, old pickles repaired: A1 (`type_preference()` overridden, `PressureImpBase::pressure_grid`
   calls the virtual), A2 (a `load()` that registers the cache again), DP2 with A3 (the cache notifies through an owner, `invalidate_cache()`
   empties the atmosphere's caches). Test: every state change and a cloud toggle, on an object and its loaded copy, the pressure
   in decreasing order too. Then R7 (**class version raised**, old archives load with `true`) and S1.
3. **RT state between calls.** The helper that compares a reused RT with a new one (varied order and input, archive round trip, earlier
   results compared again at the end) with R19's missing tests; R1; R2 with R3; R4 in all RTs, `LRadRtBase` too, with R11; **then V1 together
   with the first half of DC1 (the temperature, VMR and aerosol creators take the clear pressure) and A27's guard**: V1 alone would
   replace "no cloud at all" by a wrong cloudy half. V1 changes every creator configuration with a cloud: release note. Then R5, R6, R18, R10,
   R12, R8 (refuse a zero), R9 (refuse too many bins), R14 to R17, R20 (= B9). R4 brings FD3 step 1 forward for these drivers.
4. **Instrument and solvers.** I1 with I4 (a `Skip_jacobian` run then carries a partial Jacobian until FD4, bug 166: time it), I7 (an empty band
   stays (0, 0)), I8, I2 with VI-1 and I19 (with the GSL solver's rejected end point), I11 (1: document the call limit), I12, I6, I5(a), I9
   (release notes for I6 and I9), I10, I13, I15, I16, I18, I20, I22, I3 (refuse), I23 (the guard only), I24.
5. **Support and atmosphere.** S3, S16, S7 (= A13), S6, S8, S9, S10(a), S12 (= A23), S15 (the `uncaught_exceptions()` form), S20, S21, S22, S23, S24,
   S25, S27, S28 (repair the overload with callers), S29, S30; A6 to A9, A11, A12(b), A14, A16, A17, A18, A20, A22's comment, A24, A26, A19's comments; B5.
6. **Python package.** P1, P5 (an error only when the RT returns variables, a Jacobian is asked for and `jacobian_ids` is empty: refractor-muses' SWIR list
   may be empty, and `radiance(0, True)` without ids goes on working; that session was told 2026-12-28 and found no live user; §9 row), P2 to P4 (with the two `_dispatch` calls), P7 to P10 (the small
   halves), P16, P17 (`IlsGaussian`: release note), P23; `Level1bCache.number_spectrometer`, `averaging_kernel` bound, the logger's leak, `Time` compared
   (and added to DR31's list for F5), B11(DP), B16(DP).
7. **Tooling and documentation.** P11 (before the next `ci_local.sh`), P13, P14, P19 to P22, DC12's includes, B7.

**After the rulings of §4:** S2 with `is_hdf` and I13.3, S14, A15 with VA1 (own commit), A10 in batch 5; I17 in batch 4; DP3, P15 and DP9's default in batch 6;
DC13 as its own commit.

**Left, with the reason.** *Dropped at F5 step 8:* P6, B7(DP), B8(DP). *F5:* P12 (step 6a), P24, S17, S18, S26, S11(b), S15's binding, S23's `svd`, DP7,
R13 (bug 33), B2(DP), B4(DP), B6(DP), B12(DP), DC8 (DR30), `ObserverGround` and its siblings as directors (DR10), A19's meaning (DR17). *F7:* P18, P9's accessor,
P10's registry. *Phase FD's rows:* S11(a), I14(a), I5(b), DF3, B3, B8, R21 (DR16), A21 (bug 165), DP4(a) (FD8), DF13's first and fifth.
*FB:* DC4's leak and error status. *Lua:* R22. *Advised against by the verifier or only if cheap:* S10(b), (c), DC10, DC11's unit, `subobject_list`, DF2b,
the rest of DF13. A5: measured in FD5.

**The wide clang-tidy probe** (2026-12-29, report only; `lib/` without the tests and Lua, sources and headers; the analyzer, `cert`, all of
`bugprone`, and parts of `misc`, `cppcoreguidelines` and `portability`): 1407 findings, about nine in ten of them style. The 60 or so that could be bugs were
read in the code and none is: the "garbage value" in `AbscoAer` is set whenever it is used, the calls of virtual functions in
constructors mean the class's own, the public destructors that aren't virtual belong to classes held by `shared_ptr`, and the self-assignments copy
first. As in geocal's pass, it found no bug. The plan's boundary probes
(locale, sizes, half-built copies, damaged archives, names with blanks) were made by the readers of S, A and I; what they left goes to FB.

## 4. Decisions for the maintainer, each with a default

**Ruled 2026-12-28: all 14, yes to each default** (the backports committed on `maintain_1.12`, not pushed).

1. **Backports to 1.12.** *Reopens "no last backport batch" of 2026-12-28, for faults found since.* Default in: A1 with A2 (its `load()` only, not DP2);
   R1; I2 with VI-1 and I19; I7; P1; P5 (refractor-muses told first); S3, S7, S16 (memory, abort); R18; the logger's leak. Out: I1 (four
   classes, and it changes what a run without Jacobians returns and costs; noted as a known problem instead), and the rest. Reviewed on the old branch by
   another session. The 1.12 builds are kept until this is done.
2. **File names (S2).** `HdfFile` (and `is_hdf`) expands a leading `~`, `$VAR` and `${VAR}` itself, once, and takes everything else literally: blanks work,
   `$(...)`, wildcards and backslash escapes no longer do. An unset variable is an error that names it. Release note. Default: yes.
3. **Numbers that move.** `frac_year` (S14: 1e-5 to 1e-4 of the a priori VMR) and the refractive index of moist air (A15, VA1: 1.7% and 3%
   of the refractivity at 3% water; only `ChapmanBoaRT`'s ray bending). Default: fix both on 2.0, each with a release note.
4. **Outside a table (A10, I17, I24.7).** Cross sections: an error naming gas, table and range, at evaluation, with a small tolerance at the edge. No
   live configuration was found that leaves a table (refractor-muses' `omi/config`, to be removed, does with H2O). `IlsTable`: zero beyond the table, after looking at
   refractor-muses' TROPOMI band 7 table. Solar tables: the same error. Default: yes.
5. **RT settings and archives (B2, DF1).** The public driver settings (plane parallel, downwelling) are saved with the constructor's, in four RT
   classes (class versions raised, with FD4); flags written directly into the Fortran types give a warning when saved without `serialize_full_state`, also in
   each refractor-muses capture. The smaller form: DR32 refused an options struct. Default: yes.
6. **Additions to ruled FD steps.** FD1: the gradient length check (DC7, timed), names in the archive (S13), S4, S5, a size check before any observer is updated
   (DC2), B15(DP). FD2: a mapping with state is copied when a component takes it (DC3; `obj.state_mapping` is then not the object given). FD3: the VMR and
   Gaussian aerosol caches with bug 30 (DC1's second half), and what a Gaussian aerosol means under a cloud. FD: components stop archiving the whole state and
   covariance (DC6; archives change). FD5: A12(a), DF12. FD7: DC9's test, I14(b). Default: all.
7. **Geometry arguments (DF4).** The RT classes and `LRadDriver` take (sza, zen, azm), every other driver (sza, azm, zen), all bare degrees. A small
   geometry type for the drivers in FD4, agreed with James McDuffie. Default: yes, new row.
8. **How a system is put together (DP1, DP11).** Say in the documentation that constructing the objects directly is the main way and the
   creators a convenience on top (DR7 keeps them); a first page and one runnable example before the 2.0 release. Default: yes.
9. **Unknown configuration keys (DP3)** given to a creator raise an error in place of being ignored. Default: yes.
   `RelativeAzimuthFromLevel1b` (P15) is repaired, not deleted.
10. **Logging (DP9).** In Python, framework's messages go to Python's `logging` (`refractor.framework`) by default, in place of INFO lines on
    stdout (three for each `radiance` call); by `logging`'s own default only warnings and errors then show. C++ programs are unchanged. Default: yes.
11. **`Output` and `OutputHdf` to Heritage (DC13):** used only by Lua and Heritage. Default: yes.
12. **Deletions, ruled item by item 2026-12-28** (each searched again on the day). **Deleted:** `nlls_solver_gsl_sm_helical_valley.cc` (not compiled; its cases
    that no other test has are moved first); `set_aerosol` of `AtmosphereStandard` and `AtmosphereLegacy`; `AerosolPropertyRhHdf`'s three `*_not_used` functions with
    their test; the expected data no test reads (T14); `python/test.sh`, `test/full` and the `full_test` target; `ArrayWithUnit`'s three ambiguous
    `operator()` templates; the copy constructors the compiler rejects (A25); the unreachable lines of `AbscoCoeff::read_float` (its error stays).
    **Kept and repaired:** `ScalarWithUnit` (OSS uses it; its `.cc` goes into the build). **I21, B10:** `ErrorAnalysis` loses the atmosphere argument it never uses
    (API break, release note). Not ruled, so left: the SWIG stream typemaps (gone with F5).
13. **New recommendations nobody has ruled.** DF7(d), a script that checks that installed headers have their code: yes. DF11, DP5, DP6, DP8: questions for F5's
    rehearsal. DF6, DF8, DP10, DP12: after 2.0.
14. **Rulings the reviewers would have made otherwise,** without knowing them: DF5 (DR15), DF7(b), (c) (C4, B5), DF9 (§15.6), DF10 (bug 184), DC1 step 2 (DR24), DC2's
    private setter (DR21), DC4's `message_t` (DR2), DC5 (DR19), DC9's aliasing (DR26), DC11's and DP4's band names (DR29 (c)), DC12's move (F5 step 1), DP1's
    move of the factory (DR7), DP10's `version_util.py` (D6), DF1's struct (DR32), A22's quadrature (bug 157), T8 (FT9: the long cases stay). Default: all stand.

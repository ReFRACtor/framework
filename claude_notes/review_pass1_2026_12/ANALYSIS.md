# Review pass 1: analysis, fix plan and decisions (2026-12-28)

Nine reviewers on Fable (five for bugs, three for the design, one for the tests) read the tree at `7120bea6` without these
notes; nine verifiers on Opus checked the reports with the notes, the plan and `maintain_1.12`. The reports are in `reports/`,
unedited: `<area>.md` and `<area>_verify.md`. **The verifier's word wins.** This file is the lead's summary; an ID names the
report (S support, A atmosphere, I instrument and solver, R radiative transfer, P Python and build, DC, DF, DP design, T tests; V.. found by a
verifier). Status: **fix plan written, being reviewed; the decisions below are open.**

## 1. The picture

* **The design holds.** All three design reviewers would keep the load-bearing ideas: small interfaces, a state vector that
  notifies observers, value types with derivatives, run-time units, serialization of whole object graphs, RT drivers that
  don't know the atmosphere, the generated Fortran layer. Nobody asks for a rewrite.
* **The main paths are right.** Jacobians compared with finite differences agree there; LIDORT, VLIDORT, first order and l_rad agree with
  the same Stokes signs.
* **No finding checked was wrong as a whole**; many reach less far than written. Three findings (two faults) stay high.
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
| I1 | instrument Jacobians lost when the radiance has none; SUCCESS with elements that never moved | a step fitting only EOF, scaling or dispersion; refractor-muses' OMI and TROPOMI classes could | yes |
| I2, VI-1 | `NLLSSolverLM` never ends on a NaN at a trial point; `NLLSSolverGSLSM` says SUCCESS at a NaN | framework's creator, `omi/config` | yes |
| I4 | radiance scaling drops the pixel grid's Jacobian | dispersion retrieved with scaling | yes |
| I7 | `spectral_bound` counts (0, 0) windows; the wrong band's ABSCO scale can be picked | framework's `MicroWindowRanges` creator | yes |
| I8 | widths converted as positions | extension given in another unit | yes |
| P1 | the four MAP solver creators start at the a priori, not the initial guess | creators only | yes |
| P5 | Python OSS forward model: Jacobian from uninitialized memory without `jacobian_ids` | `tropomi_fm_object_creator.py:410` calls it so | yes |
| P11 | `ci_local.sh` never runs clang-tidy | the check itself | no |
| S1, S2, S3 | `HdfFile`: a load empties a `CREATE` file; names go through the shell's expansion; a scalar read has no size check | small | yes |
| S7, S14, S16 | removing a state vector proxy aborts; `frac_year` divides by one day too few; `StateMappingGaussian` returns uninitialized memory for one coefficient | small | yes |
| A7, A10 | aerosol property Jacobian; cross sections negative just outside their table | no built-in class; any window at a table's edge | yes |
| DC1, DC3, DC7 | stale level caches; shared `StateMappingAtIndexes`; gradient lengths | Phase FD rows, decision 6 | yes |
| T1, V1(T), T2, T5, T13 | tests that wouldn't notice: small Jacobian columns, the retrieved state, Rayleigh, CO2, no closed loop | the tests FD relies on | partly |

## 3. Fix plan

Rules as always: a test that fails first; the siblings; an `Origin` comment; a bug-list row (from 237); a header or CMake change
gets a clean build; results that change go into the release notes. Where a verifier gave a different cure from the reviewer's,
the verifier's is taken (A1, S11, S15, S28, R3, T13). Batches, in order:

1. **Tests that would notice** (first, so the later batches are measured by them): T1 with V1(T) and T4 (a scale per column;
   a scale argument for states, variances and covariances; RT Jacobians at 1e-8), T2 with its third site, T3, T5 with T6 (4820 cm^-1), T13
   (a closed loop from `quick_cost_function` and `retrieval_run`), then T7, T9, T11, T12, T14. T10 at the next environment update.
2. **Loaded objects:** A1 with A2 and DP2 in one commit, R7, S1. Test: every state change on an object and on its loaded copy.
3. **RT state between calls:** the helper that compares a reused RT with a new one (varied order and input, archive round trip,
   earlier results compared again at the end), then R1, R2 with R3, R4 with V1 and R11, R5, R6, R18, R10, R12, R13, R8, R9, R14 to R17, R21.
   R4's half that moves the read of the type to first use is FD3 step 1 brought forward for these drivers.
4. **Instrument and solvers:** I1 with I4, I7, I8, I2 with VI-1 and I19, I11, I12, I6, I5(a), I9, I10, I13, I15, I16, I18, I20 to I22,
   I3 (refuse), I23, I24.
5. **Support and atmosphere:** S3, S16, S7, S6, S8, S9, S10(a), S12, S15, S20, S21, S28; A6 to A9, A11, A12(b), A13, A14, A16 to A21,
   A22's comment, A23 to A26; B5, B6, B9, B10.
6. **Python package:** P1, P5 (refuse), P2 to P4, P7 to P10, P16, P17, P23; `Level1bCache.number_spectrometer`, `averaging_kernel`
   bound, the logger's leak, `Time` compared, `python/test.sh`.
7. **Tooling and documentation:** P11 (before the next `ci_local.sh`), P13, P14, P19 to P22, R19, R20, DC12's includes, B7.

**Left, with the reason:** P6, B7(DP), B8(DP): dropped at F5 step 8. P12: F5 step 6a. P24, S17, S18, S26, S11(b), DP7: F5.
S4, S5, S13, S11(a), I14(a), I5(b), DF3, B3, B8(DF): Phase FD's own rows. A5: measured in FD5. DC4's leak: FB.

**Still to run in this pass:** the wide clang-tidy probe over sources and headers (report only), when the machine is free.

## 4. Decisions for the maintainer, each with a default

1. **Backports to 1.12.** Default: A1 with A2 and DP2; R1; I1; I2 with VI-1; I7; P1; P5. The rest stays out: no user reaches it, or it fails
   with an error. The 1.12 builds are kept until this is answered.
2. **File names (S2).** `HdfFile` expands a leading `~`, `$VAR` and `${VAR}` itself and takes everything else literally: blanks work,
   `$(...)` and wildcards no longer do. An unset variable is an error that names it. Default: yes.
3. **Numbers that move.** `frac_year` (S14: 1e-5 to 1e-4 of the a priori VMR) and the refractive index of moist air (A15, VA1: 1.7% and 3%
   of the refractivity at 3% water; only `ChapmanBoaRT`'s ray bending). Default: fix both on 2.0, each with a release note.
4. **Outside a table (A10, I17).** Cross sections: an error naming the table's range, checked at evaluation, in place of extrapolation;
   it could stop a configuration that runs a little over an edge today. `IlsTable`: zero response beyond the table. Default: both.
5. **RT settings and archives (B2, DF1).** The public driver settings (plane parallel, downwelling) are saved with the
   constructor's; flags written directly into the Fortran types give a warning when saved without `serialize_full_state`. With FD4. Default: yes.
6. **Additions to ruled FD steps.** FD1: the gradient length check (DC7). FD2: a mapping with state is copied when a component takes it (DC3).
   FD3: the VMR and Gaussian aerosol caches with bug 30, after the creators take the clear pressure (DC1). FD: components stop storing the whole
   state and covariance (DC6). DR31: `Time`. Default: all.
7. **Geometry arguments (DF4, T3).** `LRadDriver` takes (sza, zen, azm), every other driver (sza, azm, zen), all bare degrees. A small
   geometry type for the drivers in FD4, agreed with James McDuffie. Default: yes, new row.
8. **How a system is put together (DP1, DP11).** Say in the documentation that constructing the objects directly is the main way and the
   creators a convenience on top (DR7 keeps them); a first page and one runnable example before the 2.0 release. Default: yes.
9. **Unknown configuration keys (DP3)** given to a creator raise an error in place of being ignored. Default: yes.
   `RelativeAzimuthFromLevel1b` (P15) is repaired, not deleted.
10. **Logging (DP9)** goes to stderr, not stdout, by default. Default: yes.
11. **`Output` and `OutputHdf` to Heritage (DC13):** used only by Lua and Heritage. Default: yes.
12. **Rulings the reviewers would have made otherwise,** without knowing them: DF5 (DR15), DF7(b), (c) (C4, B5), DF9 (§15.6), DF10 (bug 184), DC4's
    `message_t` (DR2), DC5 (DR19), DC9's aliasing (DR26), DC11 (DR29 (c)), T8 (FT9: the long cases stay). Default: all rulings stand.

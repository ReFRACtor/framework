# Review of the fix plan (ANALYSIS.md of 2026-12-28)

Reviewer VFP. Read: ANALYSIS.md, the nine verifications in full, the reports' finding headings and the low findings, plan §0, §1, Phase FD,
F5 step 5a, §9, FB's start. "Read" = by reading; one probe (`scratch/VFP/d4.py`, table ranges). Nothing was built. Line numbers of
code are of `develop_2_0`. Each correction names the text to change. **M** = needs the maintainer.

**Judgement:** the plan follows the verifications well and the batches are sound. What needs correcting: about 25 IDs are nowhere,
five items are in a batch although a ruled later step does them, one fix in batch 3 exposes a fault left to FD3, and decision 1 doesn't say that it
reopens a ruling of the same day.

## Corrections, most important first

### A. Order and coupling

**1. V1 exposes DC1: the creators' clear pressure must come with V1, not in FD3.**
`AtmosphereCreator.create` puts the *cloud* pressure into the common store (`creator/atmosphere.py:27`), and the temperature, VMR and Gaussian
aerosol creators build on it (`atmosphere.py:155,167`, `aerosol.py:59,85`). Today that is harmless because V1 never switches the cloud on. Once V1 is fixed:
a `TemperatureLevel` works only because the clear half fills its cache first (VDC, `vdc4`), and a Gaussian aerosol keeps the clear grid's layers
while the pressure has fewer (VDC, DC1, "The cloud switch": other values, no error). So V1 alone replaces "no cloud at all" by a silently wrong cloudy half.
*Change, batch 3:* "R4 with V1 and R11" becomes "R4 (all RTs, `LRadRtBase` too) with R11 (= V2), **then V1 together with the first half of DC1: the temperature, VMR and
aerosol creators take the clear pressure**, and A27's guard (`set_do_cloud(false)` after an exception), which V1 brings into the creators' reach. V1 changes the
result of every creator configuration with a cloud: release note."
*Change, decision 6, FD3:* "after the creators take the clear pressure (done with V1 in batch 3); what a Gaussian aerosol means under a cloud is decided there (**M**)".

**2. A1 + A2 + DP2: name the cure, or old files stay deaf and the archive changes.**
DP2 can be cured by making `AbsorberXSec` a typed `Observer` of its inputs. That changes the components' archived observer lists, and archives
already written still have no edge to the absorber, so A2 stays for every existing refractor-muses pickle.
*Change, batch 2, add:* "A1: `type_preference()` overridden and `PressureImpBase::pressure_grid` calling the virtual. A2: a `load()` that registers the cache again (as `ChapmanBoaRT`). DP2: the
cache gets an owner and notifies through it (as `AltitudeHydrostaticCache`), and `AtmosphereStandard::invalidate_cache()` empties the caches. None of the three changes an archive."
*Change the test sentence:* "every state change **and a cloud toggle**, on an object and its loaded copy, **with the pressure in decreasing order too**". Without those two the test finds neither A1 nor
the new half of A2 (VA, end).

**3. R7 changes an archive format and the plan doesn't say so.** The new member raises `FirstOrderDriver`'s class version (VR).
*Change, batch 2:* "R7 (class version raised, old archives load with the default `true`; the files that hold a `FirstOrderDriver` are regenerated in the same commit, or the commit says
that none does)". Add to §3's rules: "a fix that changes an archive says so and regenerates the golden files (FD's rule 4)".

**4. Five items in batches 3 to 6 belong to ruled steps and would be done twice.**

| Item | Now in | Belongs to | Change |
|---|---|---|---|
| R13 (`None`) | batch 3 | bug 33, open, F5 step 5 (DR32) | take out of batch 3; "Left: R13 (bug 33, F5 step 5)" |
| R21 (LSI and PCA copies) | batch 3 | FD5, DR16: "the LSI and PCA forms stay as thin subclasses" with shared helpers | take out; "Left: R21 (FD5, DR16)" |
| A21 (`nvar`) | batch 5 | bug 165, FD1 (VA says so) | take out; "Left: A21 (bug 165, FD1)", with DC7 |
| A19 (meaning of `total_air_number_density_layer`) | batch 5 | F5 step 5a, DR17, moves both density functions off the interface | take out, see 5 |
| `Time` compared | batch 6 **and** decision 6 | DR31 is F5 step 5a, not an FD step | keep one. I would do it now in `fp_time.i` (VDP: "can be done now") and add `Time` to DR31's list so F5 keeps it. In decision 6 write "F5 step 5a (DR31): `Time` added to the list" |

**5. A19 changes numbers and an API and is in a batch without a word (M).** Making it the wet column in `AbsorberAbsco` moves the Raman effect's
input (`raman_sioris.cc:297`) and heritage's `dry_air` output (`heritage/output/atmosphere.py:70`) by about 1% at 2% water, and refractor-muses overrides
the function (`old_py_retrieve_wrapper/muses_optical_depth_file.py:163`). VA did not rerun A19. *Change:* batch 5 keeps only the comments; the rest is a new
point under decision 6: "F5 step 5a (DR17): what `total_air_number_density_layer` means, and what the Raman effect asks for".

**6. I1's fix meets FD4's ruled step (JPL #83, bug 166).** After it a `Skip_jacobian` run carries the instrument's columns and convolves them (VI).
FD4 passes `Skip_jacobian` to the effects and the instrument. *Change, batch 4:* "I1 with I4 (a skipped run then carries a partial Jacobian until FD4 passes
`Skip_jacobian` on, bug 166; time one radiance-only run before and after)".

### B. Decisions

**7. Decision 1 reopens a ruling and must say so (M).** Plan "Next": "no last backport batch, ruled 2026-12-28". Q31: crashes, errors and leaks go back by default, a fix that
changes a result for valid input only when the maintainer names it. *Change:* begin with "Reopens 'no last backport batch' (2026-12-28)", and give the default in two lists:

| Item | Q31 class | Small and safe on 1.12? | My advice |
|---|---|---|---|
| A1 | error (and a wrong order) | yes: the same code and the same virtual there (`pressure_imp_base.cc`, `.h:54`), no archive change | in |
| A2 | result, in loaded objects only | yes, a `load()`; **must go with A1** | in |
| DP2 | result | not needed for A2: the `load()` alone cures it (VA, VDP). It adds notifications in refractor-muses' production path, which is right without it | **out**; the default's "with DP2" holds for 2.0 only |
| R1 | result, silent | yes, column-major members in one header | in, named |
| I1 (with I4's share) | result, silent | **not small**: four classes, and it changes what a `Skip_jacobian` run returns and costs in production | in only if named, and after a refractor-muses run; otherwise a known problem in the notes |
| I2, VI-1 | hang; false SUCCESS | yes, but **needs I19's `STALLED` half** (VI). The status exists on 1.12 | in, write "I2 with VI-1 and I19" |
| I7 | result (wrong table scale) | yes; an empty band must stay (0, 0), Lua's `spec_flag` relies on it | in, named |
| P1 | result | yes, one line; nothing known changes (all examples use `AprioriFromIG`) | in, named |
| P5 | garbage becomes an error | yes. It makes refractor-muses' `tropomi_fm_object_creator.py:410` raise with `use_oss=True`: tell them first | in |
| **S3, S7, S16** (left out) | memory overwritten; abort; uninitialized memory | yes, a few lines each, only bad input changes; VS recommends them | **add** |
| **B14 (DP), the logger's leak** (left out) | leak | yes, the same calls on 1.12 (`fp_logger.i`), and refractor-muses turns this logger on around each target | **add** |
| **R18** (left out) | silent wrong data in a kept array | yes, `.copy()` twice | **add**, named |
| S1 | file emptied | yes | optional, no holder known |
| S2, S14, A15/VA1, R4/V1, R2/R3 | behaviour, numbers, or no user | - | out, as the plan has it |

The plan's reason "the rest stays out: no user reaches it, or it fails with an error" is wrong for B14 and R18, and "fails with an error" is what Q31 sends back.
Also say that a backport batch is reviewed on the old branch by another session (§1 rule 13).

**8. Decision 4: what can run over an edge (asked for in my brief).** Table ranges read from `input/cross_sections` (nm): O3 195.1-660.2, CHOCHO 250.0-510.0, HCHO 224.6-400.2,
NO2 280.0-666.8, SO2 280.0-416.8, BrO 286.4-401.0, **H2O 500.0-650.0**.

| Configuration | Gases | Range used | Verdict |
|---|---|---|---|
| refractor-muses, live OMI and TROPOMI UV (`refractor_fm_object_creator.py:183,706`) | O3 only by default; pre-convolved bands use `MusesOpticalDepth`, which overrides the function and never evaluates its dummy 1-2 nm table | the instruments' UV bands (OMI UV1, UV2; TROPOMI BAND1 to 3); the windows are in strategy tables I could not read | inside: those bands lie well within O3's table |
| refractor-muses, TROPOMI SWIR | H2O, CO, CH4, HDO | uses ABSCO | not concerned |
| **refractor-muses, `omi/config/base_config.py:282`** | **O3 and H2O**, by `AbsorberXSec` | 262-386 nm | **H2O is always more than 110 nm outside**: extrapolated today to about -1e-25 cm^2. An error stops it at the first point |
| framework, `uv_atmosphere.py` with its expected values | six gases | 290.5-340 nm | inside all six (closest: BrO, 4 nm) |
| framework, `omi_underlying_forward_model.xml` | one temperature-dependent table, O3's grid | OMI UV | inside |
| framework's creators in general | user's | window plus the high resolution extension | OMI UV1 (from about 267 nm) with NO2, SO2 or BrO is the first to leave |

So the default stands: no live configuration stops. `omi/config` would, but it is ruled to go (DR8) and already can't build its ILS on 2.0 (VP). The strategy tables' windows are outside both repositories.
*Change:* "(A10) an error naming gas, table and range, checked at evaluation, **with a small tolerance** (the point has been through nm to cm^-1 and back, and a window may start exactly at
the table's first point). No live configuration found leaves a table; refractor-muses' `omi/config`, to be removed, does with H2O: §9 row."
*For I17:* framework's example half widths (4.1e-4, 1.08e-3, 1.4e-3 um) are inside the tables (1.1e-3, 2.2e-3, 2.8e-3), so nothing moves there. refractor-muses' only `IlsTable` user is
TROPOMI BAND7 (half width 0.36 cm^-1); its table comes from data outside the repositories, so **check there before the change**. The clamp below the first and above the last wavenumber is a second change;
name it. `IlsTableLog` extrapolates in the logarithm, so it is never negative: say whether it gets the zero too.
*Add to the same decision:* the solar tables that extrapolate (I24.7: `SolarAbsorptionTable`, `SolarContinuumTable`, `SolarReferenceSpectrum`), and whether `SolarReferenceSpectrum` should apply the Doppler stretch it is given.

**9. Decision 6 misses items.** *Add:*
- FD1: S13 (names in the archive; **class version**), S5 (the flag reset per call), DC2's size check before any observer is updated (against the largest `pstart + plen`, **not** `observer_claimed_size()`), the cursor reset in `clear_observers()` (S4; a size set by hand must survive: refractor-muses' protocol), B15 (DP). None is in FD1's text, so "Phase FD's own rows" in the Left line is wrong for S4, S5, S13.
- DC7: "with the speed of the four operators timed".
- DC3: "`obj.state_mapping` is then no longer the object passed in for `StateMappingAtIndexes`" (visible change).
- DC6: "`sv_sub` and `sv_cov_sub` must be archived themselves (many readers); archives change; `PressureSigma`'s own 1.0 uncertainty too".
- FD5: A12(a), needed when DR16 makes that class the cross-check; DF12; B3.
- FD7: DC9's test and I14(b) (observers are handed a spectrum that changes afterwards): DR26 cures it.

**10. Decisions missing (M).** Batches contain these without a ruling:
- **Deletions** (A25's unused functions, `set_aerosol` of A17 "fix whole or drop", S28's dead overload, `ScalarWithUnit` family and stream typemaps, B6, the `full` test target of P19): the maintainer rules on deletions item by item (`AGENTS.md`). Default: repair what has a user, list the rest with history and users. S28: keep the `(Default_unit, Start, Size)` overload, it has three callers (VS).
- **I21/B10: dropping `ErrorAnalysis`' atmosphere argument** is an API break. Default: yes, release note.
- **R9: refuse too many V5 bins, or drop V5 from the enum.** Default: refuse. **R8: refuse a zero, not floor it** (flooring moves results).
- **I11.1: honour `ConnorSolverMAP`'s call limit, or document it.** Honouring it could stop the examples (limit 10) early (VI). Default: document.
- **DP5: arithmetic on `ArrayAd` in Python; DP8: `Meteorology`, `NoiseModel`, `SurfaceTemperature`, the solar interfaces and `ConvergenceCheck` as extension points?** Both are questions to F5 that VDP marks for the maintainer. Default: F5's rehearsal answers.
- **DF6, DF7(d), DF8, DF11, DP6, DP10, DP12**: new recommendations nobody has ruled. Default: DF7(d) yes as a script; DF11 and DP6 (unit names as strings) at the F5 rehearsal; the `OSSForwardModel` rename with F5; the rest after 2.0.

**11. Decision 2:** say which batch does S2 once ruled (I suggest 5, with I13.3), that a variable's value isn't expanded again, that `HdfFile::is_hdf` gets the same expansion (VS), and that a caller who escaped
blanks with a backslash must stop: release note.

**12. Decisions 3, 4, 9, 10 and 11 have no batch either.** *Add to §3:* "**After the rulings:** S2 and S14 with batch 5, A15 with VA1 as one commit of its own there, A10 and I17 with batches 5 and 4, DP3 and P15 with batch 6, DP9's default with the leak in batch 6, DC13 as its own commit." (P15 is under decision 9.)

**13. Decision 5:** add that DR32 refused an options struct, so this is the smaller form, and that the warning will appear in each of refractor-muses' captures. Also say "four RT classes, class versions raised, regenerated with FD4".

**14. Decision 7** is incomplete: the RT classes also take (sza, zen, azm) (VDF, DF4), so the drivers differ from their own RTs, not only `LRadDriver` from the other drivers. *Change:* "The RT classes and `LRadDriver` take (sza, zen, azm), every other driver (sza, azm, zen)". T3's 30 edits in batch 1 stay useful.

**15. Decision 12:** *add* DC1's step 2 (DR24), DC2's private setter and compacting (DR21), DC11 is only its `num_channels` part (DR29 (c)), DC12's move of the serialization core (F5 step 1), DP1's move of the factory (DR7), DP4's one name for bands (DR29 (c)), DP10's `version_util.py` (D6), DF1's struct (DR32), A22's quadrature (bug 157).

### C. Coverage: what is nowhere

**16.** *Add these to a batch or the Left line* (the ones above not repeated):

| ID | Suggested place |
|---|---|
| S22, S23 (the overwritten `const` matrix, comments), S24, S27 (five misspelt names), S29, S30's file-damaging and error-state points | batch 5. S23's `svd` binding, S27's `Unit` hash: F5 |
| S25 | batch 5 or "test support, DR6" |
| S10(b), (c) | Left: VS says don't |
| S15's binding half (dangling reference) | F5; batch 5 takes only the `uncaught_exceptions()` form |
| A4 | "= DC1" in §2 |
| A27 | batch 3, with V1 (correction 1) |
| VA's by-product: `ObserverGround` (and probably `ObserverPressure`, `ObserverAbsorber`) isn't a director | F5 (DR10's table); a bug row now |
| R22 | Left: Lua, F5 replaces `DirChange` |
| P18 | Left: F7. P9's accessor and P10's registry per call: F7 too, batch 6 does only the small halves |
| DC4: also set `ERROR` and rethrow | with the leak, FB |
| VDC's GSL end point (a rejected trial recorded as accepted, also with `SUCCESS`) | batch 4 under I19: name it, it is wider than I19 |
| DC8 | Left: DR30, F5 step 5a, with VDP's note that none of 279 throw sites uses the subclasses yet |
| DC10, `subobject_list` of DC13, the pressure with a unit of DC11 | Left: VDC advises against or later |
| DF2b, DF13 | Left: DF13's first is DR18, its fifth DR13; the rest only if cheap |
| B2, B4, B6, B12 (DP) | Left: F5. B11 (DP): batch 6 if cheap |
| DP4 (a) | Left: FD8 |

**17. Garbled or ambiguous IDs.** B1 to B10 exist in design_families *and* design_python, V1 in design_families *and* tests. The header doesn't say so, and B5, B6, B7, B9, B10 appear bare. *Change:* add to the header "B1 to B10 without a mark are DF's; DP's have (DP); V1 is DF's, V1(T) the tests'; V2 is R11".
Listed twice under two names: B9 = R20 (batches 5 and 7), B10 = I21 (5 and 4), B6 = part of S28, A13's first half = S7, A23 = S12 = I24.5, I24.6 = A27, I24.8 = B3. Keep one place each, with "=".

### D. Facts and numbers

**18.** §1: "Three findings (two faults) stay high" is wrong: A1, A2 (= VDP1) and R1 are **three faults**, found under four IDs. A1 and A2 are separate faults that must be fixed together.

**19.** §2 has no row for **B2**, which its verifier rates medium: settings lost in a load, silent 48 to 54% for plane parallel, 5 to 10% for downwelling; refractor-muses' reloaded RT throws. Add the row, "in 1.12: yes".

**20.** §2, I1: add "or only the cloud fraction" (VI's silent case, not in the report). I2/VI-1: `NLLSSolverGSLSM` has no creator, so "framework's creator, `omi/config`" holds for `NLLSSolverLM` only. I8: the reason it is medium is the `IlsGrating` half width, name it.

**21.** Batch 1: T1's scale argument is for the solver gradient too; the check on Release and the sanitizer build is part of the step (VT: 1e-10 fails there by rounding). T13: the A band has no CO2 information, so the closed loop tests H2O, pressure, albedo and dispersion; CO2 needs another window. T9 needs its name lists regenerated.

**22.** Batch 4: I6 changes an outside user's results, I9 the order of a result: release notes. I23 as the guard and the owner check only. Batch 6: P17's `IlsGaussian` changes results for a width not in the grid's unit; P4's fix must remove the `_dispatch` of `ParamPassThru` and `SaveToCommon` in the same change (VP). P5 needs a §9 row.
P1 goes before I11.2's test if that test uses the creator (VI).

**23.** R19 is in batch 7 (tooling), but it lists the missing RT tests: put it in batch 3 with the helper; its skip guards go with T11.

**24.** "Still to run": the plan's list for this pass also has damaged and missing archive files, zero and negative sizes, and copies of half-built objects. Say which reviewers' probes covered them or that FB takes them.

## Checked and right
- The cures the plan says it takes from the verifiers are theirs: A1, S11, S15, S28, R3, T13. No cure a verifier rejected is in a batch by name.
- Severities in §2 agree with the verifications for every ID listed; reach and the "in 1.12" column agree but for corrections 19 and 20.
- Numbers: 1e-5 to 1e-4 (S14), 1.7% and 3% (A15, VA1), 1e-8 (T1), 4820 cm^-1 (T5), all as verified. Bug rows start at 237 (the log ends at 236).
- Left lines right as they stand: P6, B7(DP), B8(DP) (DR36), P12, P24, S17, S18, S26, S11(b), S11(a), I14(a) (DR13), I5(b) (bug 229), DF3 (DR11), B8(DF) (DR13), A5, DC4's leak.
- The order tests, then loaded objects, then RT state is right; so are "R2 with R3", "I1 with I4", "P11 before the next `ci_local.sh`", and bringing FD3 step 1 forward for the drivers. FD3 step 3 becomes easier after DP2, not harder: the absorber's notification uses the edges the atmosphere already registers (`atmosphere_standard.cc:219-224`, read).
- Decision 12's rulings cited (DR15, C4, B5, §15.6, bug 184, DR2, DR19, DR26, DR29 (c), FT9) are what the plan says. Defaults 2, 3, 5, 7, 8, 9, 10, 11: I would keep them.

## Not checked
The high numbered low findings were compared by title and verification only. The V1 consequence in correction 1 is from the verifier's runs on parts and from reading the creators; no whole cloudy
configuration was run. I didn't open the TROPOMI ILS tables (outside the repositories), and nothing was run on 1.12.

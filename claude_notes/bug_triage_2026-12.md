# Triage of the bugs left open after F0 step 9 (2026-12-10)

Plan F0 step 9a. Covers every row of the bug list (`modernization_progress_log.md`, rows 1 to 195) whose status
is not fixed or closed: 53 rows, including the two "ruled correct" rows (87, 156), bug 32's unfixed half, and
the rows found by step 9's batches (184, 189 to 193). Checked against the tree at `e068b093` by reading and
grepping (no build, no test run). **Every row needs the maintainer's decision; the outcome column is a proposal.**

Outcomes, as in geocal's `bug_triage_2026-11.md`:
* **Fix now**: in F0, before the phase ends; one commit each with a test that fails first.
* **Phase X**: fixed by the phase that rewrites that code; the xfail or expected failure stays as the reminder.
* **Accept**: the limit goes into the class comment, the xfail or expected failure becomes a test of that behavior.
* **Delete**: the code goes (the step named).
* **Question**: hangs on a ruling (the question is in the last section).

Effort: S = under an hour, M = a few hours, L = a day or more. "Behavior change" = a stored or computed result
changes (a release note line).

**Counts:** fix now 9 (4, 5, 13, 96, 107, 108, 176, 191's constructor, 192); a later phase 29; accept 4; delete 4;
question 6 (55, 97, 124, 184, 189, 193; 27 and 191 also carry a question); close as already fixed 1 (35).
Fix now is about two days in all.

## The table

| Bug | Short description | Proposed outcome | Phase/owner | Behavior change | Effort | Notes |
|---|---|---|---|---|---|---|
| 4 | `SolarAbsorptionGfitFile`: disabled case `basic` has a wrong path; the Fortran `stop` ends the process (status 0) on a missing file | Done (`57a9d692`) | F0 (step 9's table: "this step") | No (an exception in place of process exit) | M | Still there: `solar_absorption_gfit_file_f.F90:223-230` (`inquire`, `stop`, and two more `stop`s at :206 and :230, siblings). FT4's `absorption_real_path` covers the real file, so `basic` can be deleted; its comment ("crashes in solar_pts") is stale |
| 5 | `fluorescence_effect/timing` fails "Units not commensurate" | Done (`73dc66a9`) | F0 (step 9's table) | Not known until the cause is found | M | Cause not looked at. Its unit string is the same as the passing `apply_effect` case's (`fluorescence_effect_test.cc:64,133`), so the error is elsewhere. Only runs with `L2_FP_TIMING_CHECK` (about 50 s); its skip reason doesn't name the bug |
| 13 | `expandvars_test/basic` builds a `std::string` from a null `getenv("abs_top_srcdir")` | Done (`015a3487`) | F0 (step 9's table) | No (test) | S | Still at `expandvars_test.cc:13`; `REFRACTOR_SKIP_UNLESS` is the pattern |
| 21 | Component `clone()` gives wrong copies (maps twice, drops members) | Delete | F1 step 2b (DR1) | No | in F1 | Plan's 2b list has DR1 and its steps |
| 27 | Unit label of thermal and Chapman RT results is `sr^-1` | Phase, with a question | FD4 (Q38) | Yes (labels; Chapman's result refused by `SolarModel` if relabelled) | L | Strict xfail `thermal_rt_test.py:108`. Questions 15a/b **Fixed in FD4, 2026-12-29** |
| 28 | Two creators set attributes C++ never sees | Phase | F5 step 5a (DR7) | No | S | Still there, lines moved: `creator/forward_model.py:504`, `creator/cloud.py:109` |
| 29 | `RamanSiorisEffect` layer temperatures lag one update or never refresh | Phase | FD3 item 2 (DR24) | Yes (Raman with the Lua attach order) | M | Confirmed by probe; two strict xfails in `raman_sioris_test.py` **Fixed (`a8901ce0`)** |
| 30 | `TemperatureLevel` cache not invalidated by a pressure change | Phase | FD3 item 2 ("looked at") | Yes if fixed (only when pressure changes alone) | M | Expected failure `temperature_level/pressure_changed_alone` (2) **Fixed in FD3, 2026-12-29** |
| 32 | `copy.copy`/`deepcopy` of `AutoDerivativeDouble` (rest of the row) | Phase | F5 step 5a (DR31) | No | S | The spectral `copy()` half fixed in `9ea7c77c` |
| 33 | `None` for a pointer argument crashes | Phase | F5 step 5 (DR32) | No | L | 20 subprocess tests in `none_argument_test.py` pin the crash |
| 35 | Three C++ cases that checked nothing | Done (row closed, `67383145`) | done in FT4 `6f24c7fa` | No | none | Row not updated: `fp_logger_test.cc` and `absco_aer_test.cc` (`read_o2`, `full_wn_range`) now check values, with `Origin: plan FT4, bug 35`. The driver `serialization` cases check through `run_test` |
| 37 | Fluorescence fixture: a Python `SpectrumEffectNone` C++ can't load | Phase | F5 step 5 (DR32, ruled 2026-12-08) | No | S | Fixture script writes null pointers meanwhile; strict xfail `factory_creator_forward_model_test.py:137` |
| 55 | `ConfigurationCreator` captures no solver for the example configurations | Question | (a)/(b)/(c), see question 1 | (a) changes the example configurations' runs | S to L | Strict xfail `executor_retrieval_test.py:130` |
| 56 | `state_used` aborts on an unattached `GroundImpBase`/`ObservationSvImpBase` | Delete | F1 step 2b (DR5) | No | in F1 | Subprocess crash test in `swig_smoke_test.py:295` goes with it |
| 57 | Protected `total_aod` as a `%python_attribute` aborts on a non-director | Phase | F5 (binding) | No | S | `aerosol_extinction_imp_base.i:57` unchanged |
| 58 | `PressureImpBaseCache` and six `vector_*` not exported | Phase | F5 step 6 (one module) | No | S | Two strict xfails |
| 65 | `%python_attribute_derived` makes no property (`AbsorberAbsco`) | Phase | F5 step 5a (DR33) | No | S | Strict xfail `swig_smoke_test.py:351` |
| 66 | LIDORT/VLIDORT array setters don't check shape | Phase | F1 step 2a (the generator's templates), not "F2/F3" | No | M | Row's owner is wrong: F2/F3 don't touch the RT interface. The setter (`lidort_interface_types.h:1213`) is generated; after 2a a template change fixes every setter |
| 68 | numpy array from a LIDORT structure outlives it (use after free) | Phase | F5 step 2a (the array caster keeps the owner) | No | M | |
| 69 | Six `vector_*` types unusable | Phase | F5 | No | S | Strict xfails, `swig_vector_test.py` |
| 70 | No Python list to `vector` of a value class | Phase | F5 | No | S | Strict xfails |
| 71 | Iterating a value-class vector gives raw `SwigPyObject` | Phase | F5 | No | S | Strict xfails |
| 72 | Default element of a spectral vector segfaults | Phase | F5 | No | S | Subprocess crash test |
| 73 | `push_back` of a derived instance aborts (`own` assert) | Phase | F5 | No | S | Subprocess crash test |
| 74 | Slice past the end returns the whole vector | Phase | F5 | No | S | Strict xfail |
| 75 | Erasing from `vector_ArrayAd_*` changes arrays pushed earlier | Accept | FD7 (DR26: `ArrayAd` stays shallow, documented) | No | S | The xfail becomes a test of the documented sharing at FD7; recheck under nanobind's vector at F5 **Documented in FD7, 2026-12-29** |
| 76 | `vector_spectrum.push_back` raises `TypeError` | Phase | F5 | No | S | Strict xfails |
| 84 | `*_Brdf_Sup_Accessories` can't be read back (null input pointers) | Phase | F1 step 2a (templates), not "F2/F3" | No | M | Same owner error as 66 |
| 87 | `LRadRt` Jacobian 1 to 4% off finite differences | Accept (ruled 2026-12-08) | JPL #131 | No | S | Status should read "accepted". The expected failure's comment (`derivative_all_test.cc:375-383`) still says "the maintainer decides": cite the ruling and #131, and say it in `LRadRt`'s class comment |
| 88 | `deepcopy`/pickle of a Python `SpectralWindowRange` subclass loses the subclass | Phase | F5 step 4 (DR10 trampolines) | No | S | Strict xfail `downstream_contract_test.py:460` |
| 89 | Protected `apply_raman_effect` aborts on a non-director | Phase | F5 | No | S | Subprocess crash test |
| 90 | `cache_valid_flag` on a plain `CacheInvalidatedObserver` aborts | Phase | F5 | No | S | Subprocess crash test |
| 96 | A LIDORT failure's exception has the location, not the reason | Done (`483f07b4`) | F0; the hand edit carried into the template at F1 step 2a | No (message text) | S to M | One line at `lidort_interface_masters.h:1699-1706` (stream `status()` into the message, not only to stderr), and the VLIDORT twin. Hand edits before 2a are allowed: 2a carries them back. Makes the answer to question 4 (bug 97) cheap |
| 97 | `LidortRt` accepts fewer moments than twice the streams | Question | question 4 | No | S to M | refractor-muses relies on it (`refractor_fm_object_creator.py`) |
| 104 | `SQLiteShelf.__del__` after a failed constructor | Delete | F5 step 8 (DR36: sqlite dropped), not "F1 step 2b" | No | in F5 | Row's owner is wrong: the plan drops sqlite in F5 step 8 |
| 106 | `SubStateVectorArray<InstrumentCorrection>` director lacks `%sub_state_virtual_func` | Phase | F5 step 4 (DR10) | No | S | Strict xfails (director scenario) |
| 107 | `vmr_grid` not declared in `absorber_vmr_imp_base.i` (`RecursionError`) | Done (`66127b7a`) | F0 | No | S | One `.i` line. refractor-muses subclasses this base, and F5's converter reads the `.i` files, so the fix carries. Strict xfail in `swig_director_test.py` |
| 108 | `ils_grating.i` declares a `double` half-width constructor the header lacks | Done (`56897e35`) | F0 | No | S | Delete `ils_grating.i:19-21`; strict xfail `swig_director_test.py:1517` becomes a `TypeError` test. Same reason as 107 |
| 109 | `Observer<Instrument/Ils/SampleGrid>` not directors | Phase | F5 step 4 (DR10's list) | No | S | Strict xfails `observer_test.py:567` |
| 110 | `observation.i` lacks `%fp_director_serialization` | Phase | F5 step 8 | No | S | Strict xfails (pickle) |
| 124 | `nonuniform_lsi_rt` asks for more than LSI gives | Question | question 5 | No (test only) | S once ruled | Fails when `L2_FP_REALLY_LONG_CHECK` is set; its skip reason doesn't name the bug |
| 156 | `PCARt` Jacobian leaves out d(corr)/dx | Accept (ruled 2026-12-08) | JPL #132 | No | S | Status should read "accepted"; say it in `PCARt`'s class comment (nothing there now) |
| 157 | Surface pressure Jacobian off finite differences by 5e-4 | Accept, if the maintainer agrees | question 14 | No | S | Understood (derivative of the exact integral). Say it in `AbsorberAbsco`'s comment and beside `derivative_all`'s wider tolerance |
| 165 | Jacobian widths can mix (JPL #63) | Phase | FD1 (its #63 test, ruled 2026-12-08) | Maybe | M | **Fixed in FD1, 2026-12-29** |
| 166 | `Skip_jacobian` reaches only the RT (JPL #83) | Phase | FD4 (ruled 2026-12-08, plan FD4 "Also for FD4") | No (cost only) | M | Row's status still says "a question for the maintainer": stale **Fixed in FD4, 2026-12-29** |
| 167 | `Time::time_pgs` may be off by the leap seconds | Phase | FB (item on `time_pgs`'s offset) | Yes if wrong | M | |
| 176 | `lua_test.py::test_config` surface pressure 102911.6, expected 96716.6249 | Done (`7ea58c56`) | F0 | No (test value, if stale) | M | Needs the `debug-lua` build. Do with the build's two other failures: `test_callback` (bug 175, fixed but not run there) and `swig_smoke_test.py::test_every_class_accounted_for` (no row: its `NOT_IN_MODULE` lists the five Lua classes as "not built", so in a Lua build they are stale) |
| 184 | ~20 classes under a serialized interface have no serialization | Question | question 7 | No | S each | |
| 189 | `ChapmanBoaRT` round trip gains 3 null cache observers per trip | Question | question 8 | Options change the archive format | M | Expected failure `serialize_all/round_trip_chapman_boa_rt` (1) |
| 190 | Ten more `clone()`s that map twice or drop the mapping | Delete | F1 step 2b (DR1, with 21) | No | in F1 | |
| 191 | `DispersionPolynomial`: a constructor ignores its mapping; the output accessors use the retrieval view | Done (the constructor, `2f88b61e`); question (the accessors) | F0; question 11 | Constructor: only for a caller passing a mapping (none found) | S | `dispersion_polynomial.cc:62` `UNUSED(Mapping)`, `init(Coeff)` confirmed. The creator (`creator/instrument.py:97`) uses the `ArrayWithUnit` constructor, which honours it |
| 192 | `GroundPiecewise` loops by the retrieval size | Done (`7a996827`) | F0 | No for today's configurations | S | `ground_piecewise.cc:71` confirmed: loop over `mapped_state_coeff.rows()` and check it against `spectral_points_`; test with an `AtIndexes` mapping |
| 193 | VLIDORT b2 sign for nstokes 4 may be wrong | Question | question 16 | Yes if wrong (V and U for aerosols, nstokes 4) | M | Read only |

### Bugs found with no row (proposed new rows)

From batch 1's question 3 (ruff F821), each still in the tree today:

| Where | What | Proposed outcome |
|---|---|---|
| `config/muses_simulation.py:227` | `atmosphere_column` undefined (`NameError`) | Delete, F1 step 2b (DR8 removes the file); row 200 |
| `muses_osp.py:456` | `cbase_dir` undefined in an error message | Done (row 198, `adebaea3`); the file still goes at F1 step 2b (DR8) |
| `plot.py:41` | `uncert` undefined (`show_residual=True`) | Done (row 199, `1a98d3a4`); the file still goes at F1 step 2b (DR7) |
| `swig_shelve.py:44,52` | `buffer`, a Python 2 branch of the sqlite code | Delete, F5 step 8 (sqlite dropped); row 201 |
| `director/oss_forward_model.py:13` | first `__init__` replaced by the second, dead | Done (row 196, `3711a1fa`) |
| `factory/param.py:7` | `ParamError` derives from `BaseException` | Question 3; row 202 |
| `swig_smoke_test.py::test_every_class_accounted_for` | fails in a Lua build (row 176 above) | Done (row 197, `14211ad0`) |

### Row statuses or owners that are stale

35 (fixed in FT4), 87 and 156 (ruled, should read "accepted"), 166 (ruled to FD4), 104 (F5 step 8, not F1 step
2b), 66, 84, 96 (no RT interface work in F2/F3; the generator's templates come in at F1 step 2a). Also the plan:
step 9's owner table gives 4, 5 and 13 to step 9, which didn't do them (hence fix now). F5 names few rows
explicitly (25, 26, 28, 32, 33, 34); its acceptance (step 11) would be easier to check against a list of the F5
rows (57, 58, 65, 68 to 74, 76, 88 to 90, 106, 109, 110), as geocal's Phase 6 step 7 had.

**Done 2026-12-10 (F0 step 9a, the fix-now rows):** the rows marked "Done" above, and the factual cleanups: row 35
closed, the owners of 66, 84, 104, 166 corrected (`67383145`); the comments and reasons below that named a stale
state, and `xfail_strict = true` (`f3c02cbb`). The progress log's "F0 step 9a, the fix-now rows" has the detail.

**The accept and delete rows closed 2026-12-18** (F1 "Before starting", item 2): 87, 156 and 157 read
"accepted" in the bug list, and the reason is in `LRadRt`'s and `PCARt`'s class comments (with JPL #131 and
#132), by `AbsorberAbsco::tau_gas_der` and beside `derivative_all`'s tolerance. 75 stays open for FD7 (DR26: the
xfail becomes a test of the documented sharing there). The delete rows have their owners in their status: 21, 56
and 190 at F1 step 2b (DR1, DR5), 104 at F5 step 8 (DR36). Comments only, no build run for them.

## Strict xfails and expected failures

**pytest:** every xfail in `python/test` is written `strict=True` (no non-strict one found), and `pytest.ini` has
`xfail_strict = true`, so a later one can't slip in.

Every Python xfail names a bug row, directly or through a table (`swig_vector_test.py` `KNOWN`,
`swig_director_test.py` `XFAIL_SCENARIO` and `PICKLE_XFAIL`, `swig_smoke_test.py` `PICKLE_BUGS`, now empty):
rows 27, 29, 37, 55, 58, 65, 69, 70, 71, 74, 75, 76, 88, 96, 97, 106, 107, 108, 109, 110, all open.
**One points at a fixed row:** `downstream_contract_test.py:944`, "bug 34: an override under the plain name
`name` is not dispatched". Row 34 is fixed (`SpectrumEffectNone`); this xfail holds the general case, which is
DR33's (F5 step 5a). The reason should name DR33 and F5 step 5a, or a new row, not 34.

**C++ expected failures** (`expected_failures(N)` with `check_expected_failures(N)`; 10 in 4 cases):

| Case | N | Names | State |
|---|---|---|---|
| `derivative_all/l_rad_rt` | 6 | bug 87 | Row ruled "correct"; comment stale ("the maintainer decides"); becomes the accepted behavior (row 87) |
| `serialize_all/round_trip_chapman_boa_rt` | 1 | bug 189 | Gone: bug 189 fixed by ruling (e), 2026-12-11 (`56707b5f`) |
| `temperature_level/pressure_changed_alone` | 2 | bug 30, DR24 | Open, FD3 (the comment doesn't name FD3) |
| `forward_model_spectral_grid/empty_band_unit` | 1 | DR4, F1 step 2b | No bug row, but phase and reason given: fine |

None stale against a fixed row.

**Disabled C++ cases:** `solar_absorption_gfit_file/basic` (bug 4; its comment gives an old reason); the suites
`oss_interface` and `oss_forward_model` (built only with OSS; no reason in the file; the plan's F0 step 2a
replaces them). Suggest a one-line reason on each OSS suite naming F0 step 2a.

**Expected skips** (`test/unit/expected_skips/*.txt`): every line has a reason (long, timing, multiview, missing
tables). Two cases skipped by default **fail when they run**, with nothing saying so: `fluorescence_effect/timing`
(bug 5) and `nonuniform_lsi_rt/stokes`, `stokes_and_jacobian` (bug 124). Both go away with their rows.

**Crash-pinning tests** (subprocess tests that assert today's crash, so a fix makes them fail): rows 33, 56, 57,
66, 68, 72, 73, 89, 90, all open. Fine as reminders.

## Questions for the maintainer

From step 8a, step 10 and the five batches of step 9, and from this triage. Each with its bug.

**Ruled 2026-12-10** (the maintainer, in the F0-end session, questions 1 to 10; each also in its bug row):

* 1, bug 55: (a) and (b): the examples use `ConnorSolverMAP`; `ConfigurationCreator` refuses a `ConnorSolver`
  with a message naming `ConnorSolverMAP`. First check whether the golden fixtures and tests are built from the
  examples, and report before regenerating anything.
* 2, bug 34's sibling: agreed, left to DR33 and DR12.
* 3, `ParamError` (bug 202): derive from `Exception` (done, `74aa1a13`).
* 4, bug 97: (a), no check of ours: LIDORT's reason in the exception at the first calculation; the strict xfail
  becomes a test of that.
* 5, bug 124: the low-stream part checked exactly and the full result at about 6e-3, with a comment saying why;
  stays behind `L2_FP_REALLY_LONG_CHECK`.
* 6, bug 187's follow-up: throw, with the base in the message ("all the arrays we need start with 0"; come back
  to it if a real class trips it). The golden entry `member/blitz_double_1d_base_3` becomes an expects-throw test.
* 7, bug 184: group 1 (`ApplyInstrumentUnits`, `SpectrallyResolvedNoise`, `Level1bAverage`,
  `Level1bScaleRadiance`, `IlsFastApply`, `AerosolPropertyRhHdf`; `ChisqConvergence` and `RadiantDriver` if a
  serialized object holds one) get serialization; groups 2 to 4 stay without, with the reason recorded.
* 8, bug 189: (d), an `Observable` drops null entries when it loads its observer list; the written format is
  unchanged.
* 9, bug 95: keep `Path`, and close the gap in `shelve_time_after` (done, `74aa1a13`). `shelve_time_after` stays
  (the skeleton and geocal still have it).
* 10, bug 113: a note in the plan's "After the framework work" (`6f772713`).

**Ruled 2026-12-11** (the maintainer, after the rulings above were tried):

* 1, bug 55: the committed configuration fixtures keep a `ConnorSolver`: `serialize_config_fixtures.py` sets the
  solver back to `LegacyConnorSolver` itself, because `ErrorAnalysis` and the fixture tests take a `ConnorSolver`;
  moving them to the MAP solver is FD's.
* 8, bug 189: (d) alone broke the rewrite checks (37 round trips, 33 golden rewrites: an object written alone has
  null entries for observers outside the archive in its first write and none after). Ruled (e): when writing,
  leave out an observer entry whose observer isn't in the same archive; loading still drops nulls, so old archives
  read. The golden files are regenerated once; the checks stay strict. Now, before F0 ends.
* 5, bug 124: `stokes` meets 6e-3, but `stokes_and_jacobian`'s Jacobian differs by up to 3.4e-2. Measure first:
  one run comparing the Jacobian on two uniform grids (how much it moves between grids without LSI), then a
  tolerance above that and above LSI's.

1. **Bug 55** (batch 1): the example configurations' `LegacyConnorSolver` makes a `ConnorSolver`, which the
   executor can't capture or drive. (a) the examples use `ConnorSolverMAP`; (b) `ConfigurationCreator` refuses a
   `ConnorSolver` with a message; (c) the executor and outputs take a `ConnorSolver`?
2. **Bug 34's sibling** (batch 1): `OSSForwardModel.spectral_grid` is a method where the others have a property.
   Left for DR33 and DR12; agree?
3. **No row** (batch 1): `ParamError` derives from `BaseException`, so `except Exception` misses it. Intended?
   (The other ruff findings: table above.)
4. **Bug 97** (batch 4b): leave the moments check to LIDORT (with bug 96 putting its reason in the exception), or
   check at calculation time from the flags then set?
5. **Bug 124** (step 8a): `nonuniform_lsi_rt`: a tolerance LSI meets (about 6e-3), the low stream only, or the
   same LSI bins for both calls?
6. **Bug 187's follow-up** (batch 2): throw on saving a nonzero-base Blitz array, as the skeleton and geocal do
   (changes the golden entry `member/blitz_double_1d_base_3`), or keep today's?
7. **Bug 184** (batch 2): which of the ~20 classes with no serialization under a serialized interface should be
   serializable?
8. **Bug 189** (batch 2): serialize `ChapmanBoaRT`'s caches, drop null entries when an `Observable` is written,
   or accept?
9. **Bug 95** (batch 2): a shelve name may now be a `pathlib.Path`; keep?
10. **Bug 113** (batch 3): remove the Se TODO in refractor-muses' `cost_function.py:161-170`, now closed in
    framework?
11. **Bug 191** (batch 3): should `dispersion_offset()`/`spacing()` and their uncertainties report the full
    polynomial (mapped values, covariance mapped through the Jacobian)?
    **Ruled 2026-12-13 (with handoff question 29):** the four `DispersionPolynomial` accessors
    (`dispersion_offset`, `dispersion_spacing` and their uncertainties) are deleted: their only user,
    `DispersionPolynomialOutput`, no longer exists (no caller in framework or refractor-muses; checked again on
    the day). `GroundLambertian::albedo_covariance` and `GroundEmissivityPolynomial::emiss_covariance` report the
    mapped view (covariance J C J^T, zero variance for a coefficient not retrieved), each with a test under
    `StateMappingLog` and `StateMappingAtIndexes` that fails first. F1 fix-now work.
12. **Bugs 117/122's sibling** (batch 3): `AerosolExtinctionImpBase::aerosol_parameter()` returns the retrieval view
    (log(AOD) for the log class). Intended and documented so, or the same bug as 117?
    **Ruled 2026-12-13: intended** (accepted): `aerosol_parameter()` and its uncertainty are the retrieval view in
    both `AerosolExtinctionImpBase` and `AerosolPropertyImpBase`, value and uncertainty in the same space; both
    headers say so and point to the physical accessors, and a test under `AerosolExtinctionLog` checks the value is
    log(extinction). F1.
13. **Bug 120** (batch 3): `add_aerosol` after `aerosol()` now throws (rather than silently dropping the kept
    object). Agree?
    **Ruled 2026-12-13: agreed** (throwing is the fix; a rebuild would leave holders of the first `AerosolOptical`
    stale).
14. **Bug 157** (batch 4a): accept the 5e-4 surface pressure mismatch as the derivative of the exact integral?
    **Ruled 2026-12-13: accepted.** The wider tolerance on that column stays, with the reason and the probe named in
    `derivative_all`'s comment, and a note by `AbsorberAbsco::tau_gas_der` (the exact integral's derivative, not the
    quadrature's). Row 157 closes as accepted.
15. **Bug 27** (batch 4a, for FD4): (a) the mixed solar and thermal result: refuse or document? (b) `ChapmanBoaRT`
    as a transmittance is refused by `SolarModel::apply_solar_model`: let the solar model take a transmittance,
    or keep `sr^-1` for Chapman and document it?
    **Ruled 2026-12-13 (FD4):** (a) refuse solar and thermal sources together (construction raises; nobody uses the
    combination: refractor-muses' framework RTs have thermal off, no framework configuration has both); (b)
    `ChapmanBoaRT` labelled dimensionless (a transmittance), and `SolarModel::apply_solar_model` also takes a
    dimensionless input (the result in the solar spectrum's unit), tested through the Lua creator.
16. **Bug 193** (batch 4a): the b2 sign for nstokes 4: to James McDuffie with item 7, or a benchmark run?
    **Ruled 2026-12-13: both.** A probe now (`script/bug_hunt/`: one aerosol's greek coefficients through VLIDORT's
    `vfzmat` and through the driver, slot by slot); if the sign is wrong, fixed on `develop_2_0` with the probe as
    the test that fails first, **not backported** (James works on `master`). James already knows of the problem;
    the probe is item 10 of his list. `master` and 2.0 are brought to agree once he has verified it (row 193's
    backport column: no, until then).
17. **Bug 86** (batch 4a): close JPL issue #130 (not done from here: no push)?
    **Ruled 2026-12-13: when the fix reaches `master`**, not before. Kept in the plan's reminder "When a fix
    reaches `master`: JPL issues to close" (§5, after the framework work).
18. **Bugs 10 to 12** (batch 4a): backport candidates only as test data (`maintain_1.12` has the same SSA limit
    and expected files, its long cases presumably fail); wanted?
    **Ruled 2026-12-13: yes, in the T28 batch**: on `maintain_1.12` the long cases run first (they must fail; 48356a2d
    is there and the four expected files are the old ones), the four files regenerated from 1.12's own build (not
    copied: 2.0's values carry other fixes), the cases run again.
19. **Bug 163** (batch 4b): the RTs refuse a viewing zenith of 90 (LIDORT accepts it); allow it after a test at 90?
    **Ruled 2026-12-13: keep refusing 90** (kept on purpose): the check's message and a comment give the reason (a
    horizontal view has no plane-parallel solution; `FluorescenceEffect` divides by its cosine); the test that 90
    is refused stays. F1.
20. **Bug 102** (batch 4b): `update_state` with NaN raises from inside the notification, after some observers have
    been told. Acceptable, or refuse a non-finite state before notifying anyone?
    **Ruled 2026-12-13: refuse before notifying**: both `update_state` overloads check `x` and the covariance's
    diagonal are finite before storing anything, and throw naming the first bad index and its state vector name;
    the state vector and every observer keep the previous state (a test that fails first checks that). On the day:
    confirm no observer expects an infinite state element. F1.
21. **Bug 103** (batch 4b): an error for a non-finite wavenumber (rather than NaN out), also in `AbsorberXSec`. Agree?
    **Ruled 2026-12-13: agreed** (as done in `c98c76a6`).
22. **Bug 101** (batch 4b): `NLLSSolverLM` returns `ERROR` (no exception) for a non-finite residual or Jacobian, as
    the GSL solvers do. Agree, or throw?
    **Ruled 2026-12-13: `ERROR`, agreed**; sibling: `ConnorSolverMAP` gets the same finite check of the residual and
    the Jacobian and returns `ERROR` at once (not its iteration limit, nor a throw from `update_state` after T20),
    with a test that fails first. F1.
23. **Bug 16** (batch 5): a negative `ArrayAd` index from Python raises `IndexError`; count from the end instead?
    **Ruled 2026-12-13: count from the end, at F5 step 5a** (the nanobind indexing; the rule and its tests are in
    that step); SWIG keeps refusing until then.
24. **Bugs 18/32** (batch 5): `copy()` of the spectral types returns the C++ class (the old Python one kept a
    Python subclass; none exists). Acceptable?
    **Ruled 2026-12-13: accepted** (no Python subclass of the four in framework or refractor-muses' source; keeping a
    subclass's type, if ever wanted, comes with F5's pickling-based copy).
25. **Bug 22** (batch 5): `OSSForwardModelSpectralGrid.high_resolution_grid` now reaches C++ callers; check
    refractor-muses' tropomi results are unchanged at its next run.
    **Closed 2026-12-13 by reading** (the maintainer agreed): with `use_oss=True` TROPOMI's results can't change.
    `OSSForwardModel.radiance` (Python) replaces `StandardForwardModel::radiance`, and the one route that would hand
    the OSS grid to C++ (`apply_spectrum_corrections`, the spectrum effects) is commented out of it. A real
    comparison waits for refractor-muses on 2.0 (plan, "look at refractor-muses"). F1: the debugging `print`s of
    the OSS classes deleted ("OSS python full constr", "OSS setup_grid", "OSS spectral grid python").
26. **Batch 5, the director warnings left** (`SpectrumEffectImpBase`, `RadiativeTransferImpBase`,
    `CacheInvalidatedObserver`): declare the two-argument `print` in `%sub_state_virtual_func` now, or leave to F5?
    **Ruled 2026-12-13: left to F5** (step 4's trampolines replace the macro); the warnings are silenced for the
    `swig_wrap` target by handoff question 36's ruling (F1 step 3); no caller reaches the hidden `print`.
27. **Step 10's settled choices**, to overrule if wanted: the new `doxy2swig.py` at F5; no `std::formatter` in
    `Printable`; no `swig_boost_array.i`; no `-Wno-cast-function-type` for `swig_wrap`; the redundant
    `SWIG_HAVE_BOOST_SERIALIZATION` definitions stay until F1's CMake targets step.
    **Ruled 2026-12-13:** 1, 2, 3 and 5 kept as settled; **4 changed** to match handoff question 36: the
    cast-function-type warning (`-Wcast-function-type`, clang's `-Wcast-function-type-mismatch`) silenced on
    `swig_wrap` only, both compilers, at F1 step 3, with the reason (SWIG's runtime; gone at F5).
28. **Backports** (plan 9a: handed over now): 93 rows are "candidate" and 34 "yes" in the bug list's backport
    column; which go to `maintain_1.12`, and when (the plan: cheapest before F1 step 2b and FD)?
    **Ruled 2026-12-13: one batch before F1 step 2b**: the 34 "yes" rows and the "candidate" rows under the
    default (crashes, errors, leaks); the candidates that change a result for valid input listed for the
    maintainer to name one by one. Each a C++14 rewrite whose test fails first on the unfixed 1.12 library, on
    top of today's `maintain_1.12`; the batch reviewed on that branch. Heavy: waits for a free machine.

Not a question, an action: bug 175's fix is to be run in the `debug-lua` build (`lua_test.py::test_callback`), with
row 176.

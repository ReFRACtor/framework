# Verification of support_statemapping.md (verifier VS)

Probes and outputs: `/data2/smythdata/framework-build/review_pass1/scratch/VS/` (`v1.py`, `v2.cc`, `v3.py`, `v4.cc`, `v5.py`, each with a
`.out`). `v1.py` stopped at its S17 section (a wrong name in my probe); S17 to S27 are in `v3.py`. All runs are on the
Debug build; what a Release build does is from reading only.
"1.12" was checked with `git show maintain_1.12:<path>`. **None of S1 to S21 is new in 2.0.** Where a row says "not
found" under known, `modernization_plan.md`, the progress log's bug list, `RELEASE_NOTES_2.0.md` and the notes were
searched by class and function name.

## Summary table

| ID | reviewer's | verdict | mine | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| S1 | high | **overstated** (the loss is real; no object in the tree holds a `CREATE` file and can be pickled) | medium | yes | not found; F5 step 1 item 5 (`ArchivePath`) touches the same `load` | small | now |
| S2 | high | **confirmed** | medium | yes | the plan's review pass 1 names "file names with spaces" as a probe; bug 92 fixed the empty name only | small | now |
| S3 | high | **confirmed**, now run | medium | yes | not found | small | now |
| S4 | medium | **overstated** (the behavior is real, the named user isn't one) | low | yes | known: log, round 4 (DR21); release on remove was "not taken" | small | FD1 |
| S5 | medium | confirmed, no user | low | yes | known: "sticky and has no user" (log, DR21) | small | FD1 |
| S6 | medium | confirmed | low | yes | not found | small | now or FD1 |
| S7 | medium | **confirmed**, and the size 0 case is reachable from a creator | medium | yes | not found | small | now |
| S8 | medium | confirmed, no caller | low | yes | not found | tiny | now |
| S9 | medium | confirmed, no caller | low | yes | not found | tiny | now |
| S10 | medium | **overstated** | low | yes | not found | small | now for (a), the rest optional |
| S11 | medium | confirmed; **the fix for (b) is wrong** | low | yes | (a) decided: FD2; (b) F5 | small | FD2 / F5 |
| S12 | medium | confirmed, only for a host that sets the C++ global locale | low | yes | the plan's review pass 1 asks for this probe | small | now |
| S13 | medium | confirmed | low | yes | not found (the log notes only that `SubStateVectorObserver` ignores `sv_name`) | small, archive version | FD1 |
| S14 | medium | **confirmed** | medium | yes | not found | small, results move | now, own commit |
| S15 | medium | confirmed, also the dangling reference the reviewer only suspected | low | yes | bug 233 changed the same destructor | small | now (C++), F5 (binding) |
| S16 | medium | **confirmed, understated**: returns uninitialized memory | medium | yes | not found (bug 217 is another fault there) | small | now |
| S18 | medium / low | confirmed | low | yes | partly: F5 step 5a, DR31's `rf.ArrayAd(value, jacobian)` factory | small | F5 |
| S19 | medium | confirmed | low | yes | F5's DR31, but **`Time` isn't in its list** | small | F5, add `Time` |
| S20 | medium | **overstated**: the cache class is wrong, `AtmosphereStandard`'s result isn't shown to be | low | yes | known: log, FT3 probes, "Noticed ... not checked"; never given a row | small | now |
| S21 | medium | **overstated**: NaN confirmed, needs equal zenith angles; the link claim has no case | low | yes | not found | tiny | now |

Counts for S1 to S16 and S18 to S21 (20 findings): 15 confirmed, 5 overstated, 0 wrong, 0 by design, 0 undecided.
I rate none high. Low findings: one claim is wrong (S28), see the end.

## Details

### S1 `HdfFile` opened with `CREATE`
- `v1.py`: `after dumps 6048`, `after loads 195`, then reading `/x` fails. A `READ_WRITE` file survives the round trip.
  If the first object is still open, HDF5 refuses the truncation: the load throws and the file is intact.
- Who holds one. Members of type `HdfFile` in serializable classes: `AbscoHdf`, `AbscoCoeff`, `AbscoAer` (all
  `make_shared<HdfFile>(Fname)`, so `READ`), `ExampleLevel1b`, `ExampleMetFile`, `ExampleLevel1bInfo` (given a file;
  every caller opens `READ`). The writers can't be serialized: `HdfFileGenerating`, `OutputHdf`, `OutputHdfIteration`
  have no `FP_SERIALIZABLE`; pickling the first two raises `TypeError` (`v1.py`). No non-test code in framework opens
  `CREATE` except `HdfFileGenerating`; refractor-muses has one `HdfFile` use, a test that reads. So "any object that
  holds an output `HdfFile`" is empty today; only a user who pickles the `HdfFile` itself is hit.
- Fix: in `load`, open a saved `CREATE` as `READ`. `READ_WRITE` stays as it is. Opening by "the file exists" as the
  reviewer proposes isn't needed. `mode()` of the loaded object then says `READ`. No archive change. Candidate for 1.12.

### S2 word expansion
- `v1.py`, files made with `CREATE`: `"with blank.h5"` makes `with`; `"tab\tx.h5"` makes `tab`; `"$(echo x).h5"` makes
  `x.h5`; `"back\slash.h5"` makes `backslash.h5`; `"da$h.h5"` makes `da.h5`; `( ) & { }` and an unmatched quote throw.
  An existing file in a directory with a blank can't be opened, and the message shows the right name.
  **A variable whose value has a blank fails too** (`${VSBL}/ok.h5`), which quoting only the caller's text doesn't show.
- Why medium: the reading case (the usual one) fails with an error; losing another file needs a `CREATE` name with a
  blank; the configuration that supplies names is itself Python or Lua code, so the command substitution gives an
  attacker little that is new. It is still the first of the three to fix.
- **Who relies on the expansion (a fix must keep `$VAR` and `${VAR}`):**
  - `factory/creator/absorber.py:213-215`: checks `os.path.expandvars(name)` and deliberately passes the unexpanded
    name on, "let HdfFile expand internally ... portable filenames".
  - `factory/creator/solar_model.py:173,187`, `aerosol.py:96`: pass the configured name straight to `HdfFile`.
  - `test/unit/config/example_base_config.py:20-24,98` (`${abs_top_srcdir}`, `${abscodir}`),
    `factory_creator_solar_model_test.py:4`, `factory_creator_aerosol_test.py:4`, `factory_creator_forward_model_test.py:231,234`.
  - **The committed archives**: 195 names with `${abs_top_srcdir}` and 80 with `${abscodir}` (every `.xml` and `.gz`
    in git searched). `HdfFile` stores the name unexpanded for this purpose (comment at `hdf_file.cc:276-284`).
  - `~`: only `expandvars_test.cc:28`. Lua: paths are joined from `os.getenv`, no `$` or `~` in a name.
  - refractor-muses: relies on nothing. It passes full paths (`AbscoAer(str(local_file(...)))`,
    `refractor_fm_object_creator.py:757`) and expands its own configuration in Python. **It is exposed**, though: an
    `OSP` directory with a blank or a parenthesis can't be read.
  - Nothing uses `$(...)`, backticks, globs or `${VAR:-x}` except `expandvars_test.cc:30`.
- Fix: the reviewer's first form, framework's own expansion of a leading `~`, `$VAR` and `${VAR}`, everything else
  literal, the value not expanded again. The second form (`WRDE_NOCMD` after quoting) is worse: `~` isn't expanded
  inside quotes and `"`, `\`, backtick need escaping. Keep an unset variable as "" (`no_words` tests it) or, better,
  throw naming it; that is a decision. Two test lines change (`expandvars_test.cc:30` command substitution, `:43`
  `a|b` is an error), and it needs a release note.
- Sibling: `HdfFile::is_hdf` doesn't expand at all, so `is_hdf("$VAR/x.h5")` throws for a file the constructor opens.

### S3 scalar `read_field<T>`
- `v2.cc`, a small file: 1 element, scalar and 1 x 1 right; **two doubles: returns 1.5 with no error**; the same read
  into a guarded struct shows the neighbour overwritten (`guard[0] (was -1) = 2.5`); four ints: returns 1, no error;
  4000 doubles: signal 11; **an empty dataset returns an uninitialized value** (`6.95e-310`), which the reviewer missed.
- Callers that take a file from outside: `gas_vmr_apriori.cc:125,129,135` (`latitude`, `tropopause_altitude`,
  `increasing_altitude_order`; the file is the configuration's `reference_atm_file`), and Lua's `read_double_scalar`
  (`hdf_file.cc:82`, used by `config_common.lua:464` with any field name). The rest read test data:
  `oss_configuration_fixture.cc:51-62`, `raman_sioris_test.cc:38-42,265-267`, `output_hdf_test.cc`, `hdf_file_test.cc`.
  Python has no scalar read; refractor-muses doesn't use it.
- The shipped files are all right: `h5ls` shows `SCALAR` for each of these fields in the reference atmospheres, the
  Lua static input, the OSS and the Raman files. Hence medium: a malformed user file is needed.
- The `std::string` specialization doesn't have the pattern (it goes through the rank 1 read), but `(0)` on an empty
  dataset is out of range.
- Fix: as proposed, `getSimpleExtentNpoints() != 1` throws, for any rank (a 1-element array must stay accepted);
  the same check for the string's `rows()`. No result changes. Candidate for 1.12.

### S4 claimed size
- Reproduced (`claimed 2` after `clear_observers()`, the next update wants 3).
- "`strategy_executor.py` clears the observers between retrieval steps for exactly this reuse" is not right:
  `config_instance()` (`:53-62`) builds a new configuration, with a new `StateVector`, for each step. When one is
  passed in, the same instance is used and nothing re-adds the observers. refractor-muses also starts from a new
  `rf.StateVector()` and writes the counter to *place* objects (`current_state.py:664-670,700`), not to work around a
  removal. "Empties `x` and `cov`, which it already does" is wrong too: the state is still `[1. 2.]` after the clear.
- Decided: log, round 4: "`remove_observer` doesn't lower the counter"; FD1: "~~Named blocks with release on
  remove~~ ... not taken", "the explicit total size stays". So setting the size to 0 on a full clear is a question for
  FD1, not a bug fix now: a size written by hand (refractor-muses' protocol) must not be lost by surprise.

### S5 the sticky flag
- Reproduced (`flag True`, a later plain removal keeps 2.0). `clear_observers()` does reset it (`state_vector.h:59`),
  so the reviewer's "`clear_observers()` ... leave it" is only right for a call through the base class.
- Known: "its `keep_state_when_removed_` flag is sticky and has no user" (log, DR21). Still true: no call with `True`
  in framework, Lua or refractor-muses. Fix with FD1: the plain overload calls the other with `false`.

### S6 removing an observer that isn't registered
- Reproduced (`start -1`, then `pstart < 0`). The template serves every `Observable`, and
  `observer_test.py::test_clear_observers_and_remove_unknown` says removing an unknown one "does nothing": the code
  contradicts the test's own comment. Fix as proposed, in **both** `remove_observer_do` overloads (`observer.h:366`, `374`).
  Check `set_aerosol` (`atmosphere_standard.cc:287`, `atmosphere_legacy.cc:240`), which removes an aerosol that may
  not be attached; it needs no notification.

### S7 `SubStateVectorProxy`
- Reproduced with the real class (`GroundCoxmunkPlusLambertian`, from Python): `clear_observers()` → signal 6;
  `clear_observers(True)` and a plain `GroundLambertian` are fine.
- The size 0 case has a supported configuration: `creator/ground.py:388-409` gives the Cox-Munk part a
  `StateMappingAtIndexes` with `windspeed_retrieved=False` and combines it with a Lambertian part. That object
  aborts in `update_state` in a Debug build (`v1.py`, "windspeed not retrieved": rc -6). In Release `Range(0, -1)`
  has length 0 and probably works by accident. Removal in Release copies `coeff.rows()` values out of an empty array
  (`sub_state_vector_array.h:95-101`, since the slice claims rows): a crash or garbage.
- `StrategyExecutor.retrieval_cleanup` does call `clear_observers()`, so that configuration aborts after its first step in Debug (read, not run through the executor).
- Fix as proposed, in all three loops of `sub_state_vector_proxy.cc` (`update_sub_state`, `state_vector_name_sub`,
  `sub_state_vector_values` build the same `Range`). Tests: removal, and the creator with `windspeed_retrieved=False`.

### S8 rank 2 `auto_derivative`
- Reproduced (2 x 3 throws, 3 x 3 and a constant 2 x 3 pass). **No caller**: every `to_array()` in `lib` is on rank 1
  (`chapman_boa_rt`, `lsi_rt`, `absorber_absco`, `relative_humidity`, `altitude_hydrostatic`, `ils_table`,
  `spectral_domain`, the mappings). It fails with an exception, not a wrong number. Two-character fix; the rank 3
  message has the same `Jac.rows()` slip.

### S9 `ArrayAd = AutoDerivative`
- Reproduced (a constant right side: signal 6; a constant left side drops the gradient). The `double` overload is
  right. No library code assigns a whole `ArrayAd` from an `AutoDerivative`; one test does
  (`blitz_array_serialize_support_test.cc:169`). Fix as proposed.

### S10 the Jacobian column
- (a) reproduced: `ArrayAd(val, 0)` has a 3 x 0 Jacobian and slicing aborts. A search for a library call of that
  constructor with 0 found none. `std::max(nvar, 1)` as in the other constructors: do it.
- (b) reproduced, but not special to `AtIndexes`: `StateMappingLinear` with no elements also gives 2 x 1. The caller,
  `max_a_posteriori_sqrt_constraint.cc:148,160`, meets it only for a retrieval of nothing. The proposed change of the
  non-const `jacobian()` would touch every caller that writes to it, for no gain: **don't**; bind to `const` in
  `jacobian_retrieval` if anything.
- (c) true by reading, harmless.

### S11 `StateMappingAtIndexes`
- (a) reproduced. Decided already: FD2, "`StateMappingAtIndexes::mapped_state` returns a copy (... a hazard, no live
  bug)".
- (b) reproduced. Worse than reported: `[-1, 2]` gives `[2]` without an error, because the flag array is as long as
  the largest index. **The proposed fix makes it worse**: without the conversion SWIG picks the `bool` constructor for
  an integer array, `[3, 1]` becomes `[0 1]` (`v5.py`), which is what the comment in the `.i` warns of. Until F5, check
  in the `pythonprepend`: refuse negative, repeated or unsorted indexes, and make an empty array empty flags. At F5
  the converter tells the two apart (F5 step 1: "float arrays refused for integer or `bool` parameters").
- Framework's callers pass flags or indexes built from a set; refractor-muses passes flags.

### S12 locale
- Reproduced with my own probe (`v4.cc`): with `std::locale::global(de_DE)` the archive has `2,5`, a classic archive
  fails with "input stream error", `Time` prints `12:00:00.500.000Z`, the name is `State vector 1.200`. With only C's
  `setlocale` nothing changes. No code in framework or refractor-muses sets either.
- The plan's review pass 1 lists this probe first ("numbers written and read ... silently wrong"). Here a mismatch is
  refused, not silent. Fix as proposed; the archive imbue matters most, and belongs in the shared rules library too.

### S13 names
- Reproduced for `StateVector` (`['My']` → `[]`). For the observer, `serialize` writes only the base (read).
  refractor-muses sets `default_state_vector_name` (`current_state.py:702`). Names only: no number changes. Needs a
  class version and the golden archives stay readable. Fits FD1, which touches these classes and their archives anyway.

### S14 `frac_year`
- Reproduced (`v2.cc`): 2011-12-31T00:00 → 2012.000000, the same as 2012-01-01T00:00; 2011-12-31T12:00 → 2012.001374.
- Reach: `ReferenceVmrApriori` (`apply_secular_trend`, `apply_seasonal_cycle`), so `GasVmrApriori` from Python, Lua and
  C++. The error is at most one day in the year's phase: a relative change of about 1e-5 (trend) to 1e-4 (season) of
  the VMR. refractor-muses doesn't use it.
- `frac_day_of_year`: **leave the number, correct the comment.** `dispersion_fit.cc:70` subtracts 4.1 with perihelion
  about January 4, so it expects January 1 = 1. Changing the base would move the solar Doppler shift.
- Fix: the denominator to January 1 of the next year. Results change, so its own commit, a release note, and a
  decision on 1.12 (I'd not port it).

### S15 `HdfFileGenerating`
- Reproduced: the old output is gone as soon as `hdf_file()` is called; without `close()` the destructor renames.
- The normal path is protected: `Output` calls `end_because_of_error()` on an exception (`output.cc:91`), which
  abandons. The renaming destructor is documented ("automatically called by the destructor"), and the Lua path
  (`l2_fp_configuration_lua.cc`) depends on it, as nothing there calls `close()`. So "abandon unless `close()` was
  called" would lose every normal Lua output: **take the `std::uncaught_exceptions()` form only**. Dropping the
  `remove` is safe.
- The dangling reference (the reviewer: suspected) is **confirmed**: `h = g.hdf_file(); g.close(); h.has_object(...)`
  ends Python with signal 11, and `HdfFileGenerating("x").hdf_file().file_name` returns garbage. Binding fix: return
  the `shared_ptr`.

### S16 `StateMappingGaussian`
- Worse than reported: with 1 coefficient the profile **is uninitialized memory**. `component.value()` is never set
  when `ngaussians` is 0 (only the Jacobian is zeroed), and four identical calls gave four different profiles
  (`v5.py`), each scaled to the requested optical depth, so it looks plausible. 4 coefficients equal 3.
- Reach: `AerosolShapeGaussian` from the Python creator (`creator/aerosol.py:59`, `shape_params` isn't checked for
  length), Lua, `MerraAerosol`. Every configuration in the tree passes 3.
- Fix as proposed: throw unless the count is odd and at least 3. Sibling: none of the other mappings reads the count this way.

### S18, S19 Python surface
- Both reproduced (`v3.py`). The binding is written again at F5; not worth work on the SWIG files. What F5 must be
  told: one constructor per rank, `__array__(dtype, copy)`, a bare index on rank 2. **`Time` is missing from DR31's list**
  (`DoubleWithUnit`, `Unit`, `ArrayWithUnit`, `AutoDerivativeDouble`): add it, with ordering.

### S20 the caches
- Class behavior reproduced: the map keeps the first value; the vector finds the first and holds two entries.
- `AtmosphereStandard`: `total_od_cache`'s new value comes from `fill_cache`, which itself returns the entry of
  `opt_prop_cache` for that wavenumber, so old and new are equal whatever `insert` does. Only
  `column_optical_depth` computes afresh from the absorber and then returns the old value; the two differ only if the
  absorber changed without telling the atmosphere, which observes it and clears both maps
  (`atmosphere_standard.h:189-193`). I found no way there. The log noted the same (FT3 probes: "`std::map::insert`
  keeps the old entry, so the returned value may be stale") and left it unchecked; it deserves a bug row now.
- Growth isn't a separate problem: `opt_prop_cache` grows by a larger object per wavenumber in the same way.
- Fix: `insert_or_assign` in the map, overwrite in the vector. Nothing else.

### S21 `scattering_angle`
- NaN reproduced: 4 of 16200 whole-degree geometries, all with equal zenith angles and azimuth 180; with equal random
  zeniths and azimuth 180, 665 of 20000. With azimuth 0, none. The two angles must agree to about 1e-8 rad, so
  measured geometries don't meet it; a synthetic test case does. The NaN goes into the Raman calculation silently.
- "Breaks the link": true for two sources of one binary, but the header's three includers (`raman_sioris.cc`, the
  test, the wrapper) are in three binaries. Clamp and `inline`, as proposed; the `sin` change isn't needed.

## Low findings

Checked: S17, S22, S23, S24, S26, S27 (run), S25, S28, S29 (read), S30 (four of its points: the missing quote in
`read_units`' message, `add_observer_and_keep_reference`, the `Range` siblings, `rayleigh_greek_moment`).

- **S28 is wrong on one point, and it matters for its fix.** "No caller of any of the three" `read_field_with_unit`
  overloads: the one with `(Default_unit, Start, Size)` has **three callers**, `lib/Example/example_level_1b.cc:84,110,137`.
  Deleting it breaks `ExampleLevel1b`. Its fault is therefore live: a file with the lowercase `/units` attribute,
  which `read_units` accepts, is given the default units without a word. Repair it (and the two-argument one, the same
  lines); delete only the `(Dataname, Start, Size)` overload that can't compile.
- S17 confirmed for a plain `name`; a `_v_name` override isn't dispatched either (`v3.py`, both give the base's
  text). F5 step 5a (DR33) is the place.
- S22 confirmed (left end padded by 0.3 for a request of 1.0; a negative padding aborts).
- S23's `const` overwrite confirmed (largest change of `A` 10.3). `svd` is in F5's list of pure outputs.
- S24, S26 confirmed.
- S25 confirmed by reading: `skip_rows++` in the loop. Test support by decision (DR6).
- S27 confirmed: `hash(Unit)` run; the misspelled names (`NonImplementedError` twice, `RuntimeException` three times)
  by grep. DR31 already plans `__hash__` for `Unit`. The names are worth correcting now, they are five words.
- S29 confirmed for the four `BOOST_CHECK(true)` and `array_assignment`.
- S30: `rayleigh_greek_moment` is bug 235, open, owner FD4.

## Order I would do them in

Now, small, one test each: S2, S3, S1, S16, S7, then S14 (results move), S6, S8, S9, S10(a), S20, S21, S28's units,
S12, S15's `uncaught_exceptions` form. With FD1/FD2: S4, S5, S11(a), S13. At F5: S11(b), S17, S18, S19, S15's binding.
For 1.12, if it is still taking fixes: S1, S2, S3, S7, S16.

# Verification of design_families.md

Verifier VDF, tree `develop_2_0` at `8820685f`. Probes: `review_pass1/scratch/VDF/` (my own, not the reviewer's), run with
`PROBE_ENV="abs_top_srcdir=/data2/smythdata/refractor-framework"` (the configuration fixtures need it). Installed debug build.
The report gives "when" and no severity, so the severities here are only mine. "Read" = by reading, not run.

## Summary table

### Bugs noticed in passing (B1 to B10), and what I found on the way (V1, V2)

| ID | reviewer's severity | verdict | your severity | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| B1 BRDF kernels appended on a type change | before 2.0 | **confirmed**, worse than reported (wrong radiance on the first cloudy pass; the proposed reset alone does not cure it) | medium | yes, same code | Seen, never probed: plan Phase FB "probes already waiting" (line 3522, "a BRDF type that changes under a driver when the cloud flag flips"); `design_review_2026_12/atmosphere.md:150`. **No row in the bug list.** FD3 step 1 touches the same lines for another reason | S | FD3 step 1 |
| B2 driver settings lost by save and load | before 2.0 ("a wrong answer without an error") | **overstated** for refractor-muses (its reloaded RT throws, not silent); **confirmed** as silent for other settings (plane parallel: 54%). Also **by design** in part (`spurr_rt.h`) | medium | yes | The default is documented in the header; no ruling in the plan; no bug row | S (check) / M (options) | FD4, maintainer's choice |
| B3 `FluorescenceEffect` null atmosphere | before 2.0 | **confirmed**, no caller reaches it | low | yes | No bug row. DR15/FD5 rules the opposite cure: it *takes* `AtmosphereStandard` | S | FD5 |
| B4 `NLLSSolverLM` not serializable | before 2.0 | **by design** | none | yes | Bug 184, ruling 7, group 2: "stay without" | - | - |
| B5 `ExampleLevel1b` default units `deg` | - | **confirmed** (read), latent: the example file has both `Units` attributes | low | yes | not in the list | 2 lines | any |
| B6 `scalar_with_unit.cc` in no target | suspected | **confirmed**: link error (`scalar.cc`) | low | yes | not in the list | 1 line plus instantiations, or delete | any |
| B7 headers installed without their code | before 2.0 | **confirmed** | low | OSS yes, `golden_archive.h` is new in 2.0 | not in the list; the optional-library rule (question 63) covers OSS | S | with DF7 |
| B8 `print` in `oss_forward_model.py` | - | **confirmed** (read) | low | yes | bug 196 is the neighbour (the dead `__init__`), not the prints | 2 lines | FD4 (DR13 rewrites both functions) |
| B9 `LidortRt::print` labels | - | **confirmed** (read); sibling `VlidortRt::print` (`vlidort_rt.cc:159-160`) has the same wrong label | low | yes | not in the list | S | any |
| B10 `ErrorAnalysis` unused cast | - | **confirmed** (read and search, `ConnorErrorAnalysis` too) | low | yes | not in the list | S | any |
| **V1 (new)** the cloud creator's forward model never switches to the cloud | - | found and run | **medium** | yes, same code | not in the list (28 and 49 are its neighbours) | S | now, but with B1 |
| **V2 (new)** `LRadDriver::surface_type(int)` doesn't update its own member | - | found and run | low | yes | not in the list | 1 line | with B1 |

### Recommendations

| ID | beside the DR table and Phase FD | agree? |
|---|---|---|
| DF1 RT settings as a value | **new**, but it runs into **DR32's ruling** ("no options struct" for the source flags of the six RT classes; keywords at F5). The settings the constructor can't express are outside that ruling | the smaller version yes; the struct only as a new row |
| DF2a reset and re-check | **new** as a fix; belongs to **FD3 step 1** (DR24) | yes, both halves are needed |
| DF2b kernels as data | **new** (DR17 only makes `spurr_brdf_type` pure, DR28 types the enum) | later; no new surface type is planned |
| DF3 `RadiativeTransfer` reduced | **same row**: DR11, FD4. The merge of the two Python bases is F5 step 5a. New: moving the header to `lib/Interface` | yes |
| DF4 geometry type | **new** | yes for the order mismatch, as a new row; touches James McDuffie's multi-view code (DR37: his to shape) |
| DF5 any `RtAtmosphere` | **against a ruling**: DR15 takes `column_optical_depth` off the interface and has clients take `AtmosphereStandard` by type | no, except the unused member of `ErrorAnalysis` |
| DF6 `PCARt` given its RTs | **new** | later; optional |
| DF7 what is installed | (a) and (d) **new**; (b) **against a ruling** (C4, D2: the test problems stay in the library); (c) **against a ruling** (B5: `AtmosphereLegacy` is deleted as FD's last step, not moved) | (a) yes, (d) yes as a script; (b), (c) no |
| DF8 directory rules | **new**; no row | only if cheap, after FD4 |
| DF9 Lua out of the active sources | **against a ruling**: §15.6 "No improvement of the Lua code" | no |
| DF10 serialize the solver | **against a ruling** (bug 184, ruling 7) | no; the "deliberately not" list is new and cheap |
| DF11 mirror in a submodule | **new**, fits F5 step 0 (table form templates) | yes, decide at the F5 rehearsal |
| DF12 one driver sequence | **new** in part; next to DR37 ("Leave") and DR15, which rewrites the four optical blocks | do it inside FD5 or not at all |
| DF13 small things | first: **same row** DR18 (FD5). Third: DR28 (FD7), partly. Fifth: **same row** DR13 (FD4). The others new | yes; the new ones only if cheap |

## Details

### B1. Kernels appended when the surface type changes: confirmed

Code: `MultiScattRtDriver::notify_update` (`multiscatt_rt_driver.cc:106-119`) and `TwostreamRtDriver::notify_update`
(`twostream_driver.cc:710-721`) call `initialize_brdf_inputs` on the live driver; `initialize_brdf_kernel` starts at
`n_brdf_kernels()` and nothing resets it. `FirstOrderDriver` (`:39-46`) rebuilds everything and is not affected.

Run, `cloud_type.py`: an `AtmosphereStandard` with `PressureWithCloudHandling` and `GroundWithCloudHandling(Cox-Munk,
Lambertian)`, the flag flipped on both objects as `ForwardModelWithCloudHandling::set_do_cloud` does. First Stokes element:

| | LidortRt | TwostreamRt |
|---|---|---|
| cloudy, a fresh RT (right) | 3.2098e-02 | 5.879e-04 |
| cloudy, first pass, pressure flipped first (refractor-muses' order) | **1.4987e-03** (driver still set up for Cox-Munk, 2 kernels) | **2.279e-05** |
| cloudy, first pass, ground flipped first | **1.4987e-03** (3 kernels, 9, 1, 1) | not run |
| next change of type | Blitz abort, index 4 of 4 (Debug); an out of range write in Release (read) | the same |

So there are two faults, not one:
1. the append (the reviewer's);
2. **the driver hears of the type one flip late, or not at all.** Nothing observes the ground, so the driver reads the type when
   the *pressure* notifies, and in refractor-muses' order the ground hasn't flipped yet. `SpurrRt` then passes
   `ground_->spurr_brdf_type()` (new) to `setup_brdf_inputs` on a driver set up for the old type. The first wrong number above has
   2 kernels: nothing had been appended yet. **Resetting the counters alone leaves this wrong**, and silent, where today the second
   change at least aborts in Debug.

Reach:
- **refractor-muses: not reachable today.** `ground_clear` and `ground_cloud` are both `GroundLambertian` in omi and tropomi;
  the OSS creator doesn't use a Spurr RT. A Cox-Munk or BRDF `ground_clear` would reach it at the first cloudy radiance.
- **Swapping the ground of a live atmosphere: not possible**; `ground_ptr` has no setter.
- **framework's creators: not reachable, only because of V1.** `AtmosphereWithCloudHandling` puts a Lambertian cloud over any
  ground, so once V1 is fixed, a Cox-Munk or BRDF configuration with a cloud runs straight into this. Fix the two together.
- By hand (`rf.GroundWithCloudHandling` of two types): reached, as in the probe.
- A state vector update can't change a type.

Fix: `initialize_brdf_inputs` starts from zero (the four counters, and the per kernel arrays of the kernels no longer used), **and**
the type is checked where the BRDF is set up, not in the notification. FD3 step 1 already moves exactly these reads to first use
(ruled for the stale pressure), so the reset, a type check at use and a test belong in that step. Test: the table above,
against a fresh RT, both flip orders, LIDORT, VLIDORT and 2stream. Results change only where they are wrong now. No API change.
`LRadRtBase::notify_update` reads the type in the notification too, so it is one flip late the same way (read, not run): same step.

### B2. Settings lost by save and load: overstated for refractor-muses, confirmed for others

What refractor-muses sets: six flags and `ts_earth_radius` after constructing `LidortRt` and `PCARt`
(`refractor_fm_object_creator.py:950-957, 1000-1007`). It never sets `serialize_full_state` (search of its Python).

Run, `settings.py` and `settings2.py`, on the OMI forward model file:

| Configuration | flags after `pickle.loads(pickle.dumps(rt))` | radiance |
|---|---|---|
| refractor-muses' `LidortRt` (4 streams, 2 moments), with and without `use_lrad` | the constructor's | **throws**: "Fewer than 2N Expansion coefficients with delta-M" |
| refractor-muses' `PCARt` (4 streams, 3 moments, no `first_order_rt`) | the constructor's | **throws**, the same |
| the same `LidortRt`, configured again after reading | as set | identical |
| 16 moments, focorr nadir in place of outgoing | the constructor's | silent, 2e-5 to 2e-3 |
| 16 moments, earth radius 6371 | the constructor's | silent, 1e-7 to 3e-6 |
| 16 moments, `set_plane_parallel()` | the constructor's | silent, **48% to 54%** |
| 16 moments, `set_downwelling(True)` | the constructor's | silent, **5% to 10%** |

"A saved forward model that is loaded again then computes with different LIDORT flags" is therefore wrong for the main user: delta-M
comes back on and LIDORT refuses. It is right for a user of the public driver setters.

Does refractor-muses pickle an RT afterwards? Yes, for diagnosis, not in production: `RefractorRetrieve.save_pickle`
(`RefractorRetrieveCapture`, `if False` in `refractor_config_lrad.py`), `retrieval_swir_test.py:102,250` (a cost function) and
`tropomi_fm_object_creator_test.py:122` (`write_shelve`). I found no code that reads such a file back and runs its RT:
`continue_retrieval` runs the step, which makes a new cost function (`retrieval_strategy_step_oe.py:274`, read). The parallel
runs use `fork` and pickle nothing.

Decided? Not as a ruling. It is a documented choice (`spurr_rt.h`, above `serialize_full_state`): "If you are doing something special
where you have directly modified the SpurrRtDriver ... then you can elect to save the complete state." The plan names the flag
only as test state to restore (line 687). framework's own test works round it: `forward_model_with_cloud_handling_test.cc:36-47` sets
the flags again after reading ("We don't save these values, should perhaps change the serialized data").
What the comment doesn't cover is `set_plane_parallel`, `set_downwelling` and the like, which are public API, not direct changes.

Fix, my preference: (1) save the public driver settings (sphericity mode, downwelling) with the constructor's five values, class
version raised, in each of the four RT classes; (2) for the generated flags, the reviewer's smaller version as a **warning**, not a
refusal: a refusal would break refractor-muses' captures, which work today. The options struct is a new row for the maintainer,
since DR32 turned one down for the source flags. Archive layout changes, so do it with FD4's fixture regeneration.

### B3. `FluorescenceEffect`: confirmed, no reach

Run, `fluor2.py`: `AtmosphereLegacy` and also `None` are accepted by the constructor, and `apply_effect` aborts on Boost's
assertion. Callers: framework's creator (`creator/forward_model.py:216`) and the Lua configuration, both with
`AtmosphereStandard`; refractor-muses has none; `AtmosphereLegacy` is made only by tests. FD5 (DR15) already says "`FluorescenceEffect`
takes `AtmosphereStandard`", which removes the cast. The reviewer's cure (keep `RtAtmosphere`) depends on `column_optical_depth`
staying on the interface, which DR15 removes. The `None` case is bug 33's kind (F5, DR32); a null check in the constructor is one
line if wanted before. Sibling casts: `lsi_rt.cc:325`; `error_analysis.cc:27,45` (never used).

### B4, B6, B7
- B4: the bug list's row 184, ruling 7: group 2, "the solver objects (`NLLSSolverLM`, ...): made for a retrieval and run where they
  are made; nothing serialized holds a solver of this kind". The reviewer's list of 20 headers without `FP_SERIALIZABLE` is
  right (repeated); 184 gives a reason for most of them.
- B6: `scalar.cc`: "undefined reference to `ScalarWithUnit<double>::convert_wave(Unit const&, SpectralDomain const&) const`". The
  `.i` has it commented out and nothing calls it; `DoubleWithUnit` has its own, compiled one. Compiling the file isn't
  enough, a template needs explicit instantiations. Deleting the declaration and the file is as good.
- B7: `golden_archive.h` and the three `oss_*.h` are installed; `nm` on the library finds no such symbols.

### V1 (new). The cloud creator's forward model never uses the cloud

`creator/cloud.py`, `ForwardModelWithCloudHandling.create` makes `rf.ForwardModelWithCloudHandling(fm_clear, cloud_fraction)` and never
passes or adds the pressure and ground objects; nothing else in framework's Python calls `add_cloud_handling_object`. Run,
`cloud_creator.py`: "cloud handling objects registered: 0", and after `set_do_cloud(True)` both objects still have `do_cloud` False. So
`radiance` computes the clear scene twice and mixes it with itself: the cloud fraction, pressure and albedo have no effect, and the
Jacobian by the cloud fraction is 0 (this last step by reading; I didn't run a radiance). refractor-muses adds its two objects
itself (`refractor_fm_object_creator.py:1077-1078`), so it is right there. The creator's test only checks types and the attribute
`spectral_grid`. In 1.12 too, where bug 49 stopped the ground creator before anyone could notice.
Fix: find the `GenericObjectWithCloudHandling` objects of the forward model and add them; test that the radiance changes with the
cloud fraction. Small. **Not before or without B1.**

### V2 (new). `LRadDriver::surface_type(int)`
`l_rad_driver.cc:98-101` sets the Fortran structure and not `surface_type_`. Run, `lrad_type.py`: made with 2, set to 1, reads 2. The
member is what is printed and serialized, and `load` calls `lr_init` with it (read), so a driver saved after a type change comes back
with the old type. One line.

### The recommendations: facts checked
- **DF3**: the callers of `stokes`, `stokes_and_jacobian`, `number_stokes` are all inside the RT family (search repeated). FD4's text
  says the same. `lib/Interface` for the header is one more `git mv`.
- **DF4**: the two orders are there (`spurr_rt_driver.h:100` `(sza, azm, zen)`, the RT classes `(sza, zen, azm)`); `SpurrRt` converts
  correctly, so no wrong number today. The type's value is for direct driver users, who are framework's tests.
- **DF2b**: the five places are right; no plan item asks for a new surface.
- **DF7(b)**: the plan struck this proposal (F1 step 9: "Not taken (2026-12-07, triage C4 with D2 and DR2)").
- **DF8**: the bold cells are right (search repeated); `lib/README` already says the division is loose.
- **DF10**: a list of the deliberate exceptions would have saved the reviewer this finding; row 184 has the reasons.
- **DF12**: DR15 replaces the block repeated four times by `optical_properties()` calls, so half of this comes free with FD5.

## Counts and facts checked
Right: 130 class headers; `SpurrRtDriver` 20 virtuals, 9 pure; `SpurrBrdfDriver` 25 and 15; 20 headers without serialization; 13 test
problem sources; the upward includes; `reflectance_*calculate` called only by tests. Slightly off: the active `.cc` files with
`#ifdef HAVE_LUA` are 134 by my count, not 131 (the reviewer counted includes of `register_lua.h`). Not repeated: the line counts of
the generated code, the 174 of 687 classes, the archive size.

## Low findings
Checked: B5 to B10, all right. None of the bugs is wrong. The one claim I would strike from the report is DF1's "a wrong answer without
an error" as a description of what refractor-muses would see.

## For the bug list
New rows: B1 (with the late type and the L_rad sibling), B2 (the public setters), V1, V2; B3, B5, B6, B7, B8, B9, B10 as low.
None of them is a regression of the 2.0 work; only `golden_archive.h` in B7 is new in 2.0.

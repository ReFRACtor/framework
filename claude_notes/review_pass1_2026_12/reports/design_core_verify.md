# Verification of design_core.md

Verifier prefix VDC. Tree at 8820685f. Probes and their outputs are in `/data2/smythdata/framework-build/review_pass1/scratch/VDC/`:
`vdc1.cc` (DC1, DC2, DC3, DC9), `vdc2.cc` (DC7 without Blitz's checks), `vdc4.cc` (what DC1's fix does under a cloud),
`vdc5.py` (DC1 to DC6 through Python and the factory's creators), `vdc6.py` (GSL end point), `vdc7.py` (a kept
spectrum), `vdc8.py` (GSL leak), `vdc9.cc`. `vdc3.cc` didn't link and was replaced by `vdc6.py`. The outputs of
`vdc7` to `vdc9` were only printed, not saved; they are quoted below.

The report is careful: every number I repeated came out the same. What needs correcting is mostly reach, two lists,
and three recommendations that meet a ruling the reviewer could not know.

## Summary table

| ID | reviewer's severity (when) | verdict | your severity | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| DC1 stale caches | before 2.0 (step 1) | **confirmed**; class list partly wrong; not reached in muses; **the fix as proposed breaks a cloud configuration** | medium | yes | bug 30 (open, FD3), for `TemperatureLevel` only and called latent | small to medium | FD3 |
| DC2 state vector contract | before 2.0 | **confirmed**; no wrong result in muses | low | yes | DR21, FD1 for the main part; three small parts new | small | FD1 |
| DC3 shared `StateMappingAtIndexes` | smaller version before 2.0 | **confirmed**; no live user | medium | yes | DR22, FD2 ("a hazard, no live bug"); **FD2's step does not cure it** | small | FD2 |
| DC4 error channel, failure state | before 2.0 | **confirmed**, leak measured | low | yes | `message_t`: **against DR2**. Leak: review §5 item 7, "seen, not confirmed" | small | FB |
| DC5 problem caches | (a) before 2.0 | **confirmed** | low | not checked | **both parts against DR19** (left), FD6 struck | — | not, unless reopened |
| DC6 full state in each component | step 1 before 2.0 | **confirmed**; what must be kept is understated | low | yes (`sv_full`) | new | small (archives change) | FD, with other archive changes |
| DC7 gradient lengths | before 2.0 | **confirmed**, the suspected release part included: silently wrong, and it reads outside the array | medium | yes | bug 165 (open, FD1) has the missing check; no step says to add it | small | FD1 |
| DC8 exception subclasses | decide before 2.0 | facts confirmed | low | not checked | same row: DR30 | — | as ruled |
| DC9 copy rule | small version before 2.0 | **confirmed**; table wrong in one cell; a visible effect found | low | yes | DR26, FD7. **The preferred option is against the ruling** | small | FD7 |
| DC10 boilerplate | if cheap | facts confirmed | low | — | first part is DR23 (FD1); rest new | small | FD1, or leave |
| DC11 names and units | before 2.0 or never | facts not recounted | low | — | `sensor_index`: DR29 (a), FD8. `num_channels`: **against DR29 (c)**. Pressure with a unit: new | medium | see details |
| DC12 layering | before 2.0 | includes confirmed | low | — | includes new; the move meets F5 step 1 | small | any time |
| DC13 `Output`, `subobject_list` | if cheap | `Output`'s users confirmed | low | — | new question for the maintainer | small | later |

## Details

### DC1 Caches that don't register with their pressure
**Confirmed** in C++ (`vdc1`). Only the pressure is in the state vector; it goes from 1000 to 2000 Pa; asked at 800 Pa:

| | first asked at 1000, then at 2000 | first asked at 2000 | fresh object |
|---|---|---|---|
| `TemperatureLevel` | 275 | 216.667 | 216.667 |
| `TemperatureLevelOffset` | 275 | 216.667 | not run |
| `AbsorberVmrLevel` | 2.5 | 1.3333 | 1.3333 |
| `AerosolShapeGaussian`, layer 0 | 3.644e-4 | 1.822e-4 | 1.822e-4 |

The stale value also keeps the old derivative (-0.1 against -0.0333 for the temperature). The reviewer's "empty gradient" is
the case where the cache was filled before the first `update_state`. With all attached, the values are right.

**Corrections**
- *Class list.* `AerosolExtinctionLinear` is not affected (0.15 in every case, run), and by reading neither is
  `AerosolExtinctionLog`: `aext` is `mapped_state(coeff)`, no pressure in it (`aerosol_extinction_level.cc`). Of that
  family only a mapping that holds a pressure is affected (`StateMappingGaussian`, the interpolating ones). By reading,
  `AbsorberVmrMet` interpolates on the meteorology's own levels (`pressure_profile()`), and `TemperatureMet` doesn't
  override `pressure_profile_ad`, so neither depends on `press`.
- *"Two already have one"*: of the three `ImpBase` classes only `TemperatureImpBase` has a `CalculationCache`.
- *Reach.* **Not refractor-muses**: `pressure_fm` is a `PressureSigma` that no creator adds to a state vector
  (`refractor_fm_object_creator.py:540-555`; no call with `PSUR` among the `add_fm_state_vector_if_needed` sites), and
  the temperature and VMRs are built on it, not on the cloud pressure. **Framework's factory does reach it**: run with
  the two retrieval creators and `exclude=["TATM"]`, T(800) stays 275 where a fresh object gives 216.667 (`vdc5`).
  `factory_creator_retrieval_test.py:85-92` tests that `include`/`exclude` select so.

**Two ways it goes wrong with everything attached** (not in the report)
1. Something reads the temperature inside the notification, after the temperature and before the pressure is updated.
   The cache is filled from the old pressure and never cleared: 275 after the update to 2000 (`vdc1`). I looked for no
   such reader in the library; FD3 step 1 moves the four known eager reads.
2. The cloud switch. `PressureWithCloudHandling` notifies when `do_cloud` changes, outside the state vector. A Gaussian
   aerosol built on it keeps 3 levels while the pressure has 2; a fresh one has 2 levels and other values
   (0.00128, 0.0000561 against 0.000297, 0.000432, 0.0000215).

**The fix needs a step before it.** Registering the cache with the pressure makes a `TemperatureLevel` built on a
`PressureWithCloudHandling` throw when the cloudy half is calculated: "Size of pressure grid: 2 != size of temperature
levels: 3" (`vdc4`; as today, 233.333 both times). Today the stale cache is what makes it work, because
`ForwardModelWithCloudHandling` calculates the clear half first. `AtmosphereWithCloudHandling` puts the *cloud* pressure
into the common store (`creator/atmosphere.py:27`), where the temperature, VMR and aerosol creators look for it (read; no
whole configuration run). So: (1) those creators take the clear pressure, as refractor-muses and
`serialize_omi_forward_model.py` do; (2) then register the caches; (3) decide what a Gaussian aerosol means under a cloud,
since recalculating it puts the whole optical depth above the cloud. Archives change (a new entry in the pressure's cache
list), so do it with FD's other regenerations.

**Known:** bug 30 is the same edge for `TemperatureLevel`, "latent ... harmless while the temperature is attached whenever
the pressure is". It should be widened to the VMR and Gaussian classes, and "latent" dropped. FD3 step 2 says "looked at";
this makes it a fix. The reviewer's step 2 (one helper, the `cache_stale` flags retired) is **against DR24**, which leaves the
flags as cosmetic.

### DC2 The state vector's contract
**Confirmed** (`vdc1`): the keep-state flag sticks; remove and re-add gives starts 3, 1, 2 and claimed size 4;
`clear_observers()` leaves 4; a short state throws with the first observer at 1234 and the second still at 2000.

**What refractor-muses does with the cursor.** `setup_fm_state_vector` sets it to the full size and calls `update_state`
(`current_state.py:700-701`; second copy `muses_py_fm/current_state_uip.py:561-562`). `add_fm_state_vector_if_needed`
(`:664-670`; copy `:610-616`) saves it, writes the element's offset, attaches, and restores it in a `finally`. Repeated in
`vdc5`: objects land where asked and the claimed size stays 5. Until `update_state(state)` is called they hold their
constructor values with no derivative; the five lines the report cites do that and are where it says. The use is correct and
needs a settable total, because some elements have no object. It never removes or clears an observer of a framework
`StateVector` in its library code (one old test does), so the holes and the sticky flag don't reach it.

**Beside the plan**
- Items 1 and 2: same as DR21/FD1 (`attach(obs, start)`, setter deprecated for one release, derivatives seeded).
  "Private" would be against the ruling.
- Item 3 (check the size first): new, worth adding, **but not against `observer_claimed_size()`**. After the last observer
  is removed the claimed size stays 3 and an update with 2 works today (`vdc1`), and the header says a state may be
  smaller than claimed. Check against the largest `pstart + plen` of the attached observers, which `blocks()` provides.
- Item 4: resetting the cursor in `clear_observers()` is new and small. Compacting on remove was not taken (FD1).
- Item 5: noted at the sitting ("sticky and has no user", progress log, round 4), no bug row. Resetting it per call is enough.

### DC3 A `StateMappingAtIndexes` given to two components
**Confirmed** (`vdc1`): A's profile 1 2 3 becomes 10 2 30 when B is constructed. A cache already filled hides it until the
next update, then A's VMR at 400 Pa is 7.33 instead of 1.33. The alias is real too: a result of `A.mapped_state()` reads
10 20 30 after `B.mapped_state()`.

**Reach.** Through the factory's `AbsorberVmrLevel` creator (`vdc5`): one mapping *object* for two gases corrupts the first;
the creator class form (`creator.mapping.NotRetrieved`, the form in the example configurations) makes a new mapping per gas
and is right. refractor-muses makes a new `StateMappingAtIndexes` or `StateMappingUpdateArray` on each `object_state` call
(`current_state.py:610`, `:482`), so it isn't affected. "muses had to add `clone()`" is overstated: `clone()` was pure
virtual in `StateMapping` on 1.12.

**The ruled step doesn't fix this.** FD2 makes `mapped_state` return a copy. That ends the alias; the shared
`full_state` is still replaced by the second component. The stateless form stays conditional on DR25.

**Fix.** Instead of the reviewer's refusal flag: a virtual on `StateMapping` that `SubStateVectorArray::init` calls to get
the mapping it keeps, returning the mapping itself by default and a new object for `AtIndexes` (and for a `Composite`
holding one). Sharing then works, and Python mappings are untouched. `SubStateVectorArray2` needs the same (gone with DR23).
Cost: `obj.state_mapping` is no longer the object passed in for that class. New addition to FD2, for the maintainer.

### DC4 Error channel and state after a failure
**Confirmed.** After a forward model exception the status is `CONTINUE` and the problem and state vector are at the failed
trial point (`vdc5`: last accepted 1100, left at 1004.54). `mssg` is assigned only by a test helper
(`cost_func_test.cc:60`), so the report's "including tests" is slightly wrong.
**The GSL leak, only read by the reviewer, is measured** (`vdc8`): 31,162 heap bytes per throwing solve with 400 residuals and
one parameter, 0 for a normal one. `NLLSSolverGSLSM` has the same shape (read); `cost_minimizer_gsl.cc` I didn't open.
Deleting `message_t` is **against DR2**. Freeing the workspace, setting `ERROR` and rethrowing is compatible with DR2 and
answers review §5 item 7.

### DC5 A state changed behind the problem
**Confirmed** (`vdc5`): after `sv.update_state(1500)` the problem says 1100, returns the old residual with no forward
model call, and `parameters = 1100` leaves the state vector at 1500. (a) is word for word part of DR19, (b) its main part.
Both were **left** on 2026-12-07 and FD6 is struck. Nothing here is new enough to reopen it; a sentence in the class
documentation is within the ruling.

### DC6 The full state in every component
**Confirmed**: 162,050 bytes at N = 100, 2,566,850 at 400. Nothing outside `SubStateVectorObserver` reads `sv_full` or
`sv_cov_full` (C++, `.i`, both Python trees). **Correction:** `sv_cov_sub` must stay for more than
`AerosolExtinctionImpBase`; `AerosolPropertyImpBase`, `AbsorberVmrScaled`, `EmpiricalOrthogonalFunction`,
`FluorescenceEffect`, `StokesCoefficientFraction` and two `RadianceScaling` classes read it, and two C++ tests use `sv_sub`.
Today `load()` rebuilds both from the full arrays, so they must be written themselves.
The uncertainty of 1.0 is confirmed, but for an unattached `PressureSigma` it comes from its own constructor
(`pressure_sigma.cc:49-50, 70-71`), not from the state vector's identity matrix, so step 2 must change that too. New; no DR row.

### DC7 Gradients of different lengths
**The suspected part is confirmed.** `vdc2` is compiled with `BZ_DEBUG` undefined and uses the header templates. The short
gradient is the front of a buffer with 777 behind it:

| | result |
|---|---|
| 4 long `+=` 2 long | 11 22 **807 817** (777 added from outside the array) |
| 4 long `-=`, `*=`, `/=` 2 long | the same, all four operators |
| 2 long `+=` or `*=` 4 long | 2 long, the rest dropped |

No exception, no crash. Blitz runs over the destination's extent.
**The installed library.** `build-debug` has `-DBZ_DEBUG` (859 lines of its `build.ninja`), so the operators compiled into
the installed debug library check. `build-release` has none and compiles with `-O3 -DNDEBUG`, so there the same templates
behave as in the table. I did not run the release library; this is from its flags and the header. Tests in a debug build can't show it.

**Reach.** Both widths have to be non-zero. Pressure in a state vector of 5, temperature in one of 3, asking for T:
`LinearInterpolate` throws "All X and Y need to have the same number of variables" (`vdc8`), and `ArrayAd` assignment
throws too, so the common paths are guarded. What is left is direct arithmetic; bug 165 names one path (`AerosolOptical` with a
holder whose state vector is gone). refractor-muses isn't affected per that row.
**Fix**: as proposed, one integer comparison in the four operators, throwing. FD1's test for JPL #63 should have it.
Speed should be timed, since this is the hottest code.

**The `ArrayAd` oddities.** Both confirmed. The 3 by 1 Jacobian of a constant is **by design** ("we always ensure that the
Jacobian has at least one column", `array_ad.h`). Making `ArrayAd()` constant changes `is_const` in archives (it is
serialized); do it with other archive changes or not at all.

### DC9 Copies of a `Spectrum`
**Confirmed** (`vdc1`). A copied `Spectrum` has its own domain values, but shares the **sample index**, range and uncertainty.
The table's "deep" for `SpectralDomain`'s copy constructor is therefore wrong for `sindex_` (`spectral_domain.h:35`); its
assignment is deep. DR26 already lists `sindex_`. `NamedSpectrum(Spectrum, ...)` shares the range too.

**A visible effect** (`vdc7`, not in the report). `StandardForwardModel` hands observers a `NamedSpectrum` that shares its
range with the spectrum the effects then change in place. With `Cloud3dEffect` and no interpolation needed:

| spectrum | when notified | the kept object afterwards |
|---|---|---|
| `high_res_rt` | 2.0 | 4.0 |
| `high_res_interpolated` | 2.0 | 4.0 |

The observers I read copy or write at once (muses' `_CaptureSpectrum`, its test's `SaveSpectrum`, framework's
`ForwardModelRadianceOutput`), so nothing is wrong today.
**Beside the plan:** DR26/FD7 makes all four types deep with defaulted moves, which cures this. The reviewer's preferred option (make
`SpectralDomain` alias as well) is **against that ruling** and would keep the effect above. The three-line table is a good
test for FD7.

### DC8, DC10 to DC13
- **DC8**: same as DR30 (subclasses derive from `RuntimeError` and the matching Python class). In F1 step 6 and F5 step 5a.
- **DC10**: `SubStateVectorArray2` is DR23 (the diff is three places, as reported). New: one `add_observer` in `Observable`,
  removing `notify_add()`/`notify_remove()` (overridden only in `observer_test.cc`), releasing a kept reference. On the last:
  the `Observable` comment promises the observer lives as long as the `Observable`, so it is documented for the normal case and
  silent about removal. I would do that one and leave the 27 forwarders, which go naturally if DR25 changes the mixin.
- **DC11**: `sensor_index` is DR29 (a), FD8. Changing `num_channels` is **against DR29 (c)**: refractor-muses has 12
  `_v_num_channels` overrides and an alias can't redirect a virtual. A pressure with its unit in `volume_mixing_ratio` is new;
  I would not do it for 2.0 (hot path, every implementer changes, no error found).
- **DC12**: the includes are as reported; new and small. Moving the serialization core: `swig_rules/` is the shared rules
  library, replaced by `cxx_python_rules/` at F5 step 1, so a move into `lib/Support` would fork it from the skeleton and geocal. Not recommended.
- **DC13**: outside tests, `Output`/`OutputHdf` are included only by themselves, `lib/Lua` and two Heritage headers. Moving
  them is for the maintainer to name (§0). `subobject_list` later: agreed.

### The two suspected items
1. **DC7 in a release build: confirmed**, above.
2. **Bug 15, parameters after a GSL solve: confirmed, and wider.** With a forward model rounded to 0.01 and the right
   Jacobian, `NLLSSolverGSL`, `LMSDER` and `LMDER` end `STALLED` at 1002.349006, cost 0.050002759, after an accepted point
   1002.348616, cost 0.050002758: the last "accepted point" recorded is a rejected trial. The same happens with status
   **`SUCCESS`** at the default tolerances. The error is about the size of the last trial step (4e-7 relative here), so low. Not
   seen with `NLLSSolverGSLSM` or `NLLSSolverLM` in these cases. Old: the code is the same on 1.12. Fix: set the problem to
   GSL's `s->x` before the last recording. New; needs a bug row.

### Bugs noticed in passing

| # | verdict | severity | in the bug list? |
|---|---|---|---|
| 1 stale level classes | confirmed, list corrected (DC1) | medium | bug 30, temperature only |
| 2 sticky keep-state | confirmed | low | no row; noted in the round 4 check |
| 3 cursor after clear, hole | confirmed | low | no row; the review's §3.4 has "never reduced on remove" |
| 4 short state half applied | confirmed | low | no |
| 5 shared mapping, alias | confirmed | medium | no row; DR22 calls it a hazard |
| 6 gradient lengths | confirmed, release too | medium | bug 165 |
| 7 `ArrayAd()` not constant | confirmed | low | no |
| 8 `mssg` never set | confirmed | none | DR2, left on purpose |
| 9 GSL leak, `CONTINUE` | confirmed, measured | low | no row; review §5 item 7. Bug 7 was the other leak, fixed |
| 10 uncertainty 1.0, old covariance kept | confirmed; keeping it is **by design** ("Don't overwrite anything that may have been written by the other overloaded update_state method", `state_vector.cc`) | low | no (bug 159 is a neighbour) |
| 11 16·N² bytes | confirmed | low | no |
| 12 kept reference after remove | confirmed: destroyed only with the `Observable`, also after `clear_observers()` | low | no |
| 13 defaulted copy constructors deleted in effect | confirmed for `GroundLambertian` and `SampleGridSpectralDomain`; `ObservationSvImpBase` read | none | no |
| 14 comment, `used_t`, second `values_len +=` | all three confirmed | none | no |
| 15 GSL end point | confirmed (above) | low | no |

### Counts
- **56 of 73: repeated exactly** with my own script (75 names with `add_observer`/`remove_observer`, 73 without), as are the six
  overridden in framework's Python tests. The search is by name only: `averaging_kernel` and `model_measure_diff_jacobian`
  count as overridden through unrelated classes (`ErrorAnalysis`; muses' `ForwardModelCombine`), so the true
  figure is 58 of 73.
- **27 `add_observer` copies: exact.** Four more bases are the event streams (three `NamedSpectrum`, one vector).
- **8 that observe a `Pressure`: confirmed.** I count 33 headers naming `boost::shared_ptr<Pressure>`, not 31, three of them
  test fixtures.

## Recommendations beside the plan

| | same row | new | against a ruling |
|---|---|---|---|
| DC1 | step 1: bug 30, FD3 | VMR and Gaussian classes; the creators' clear pressure | step 2: DR24 (flags left) |
| DC2 | items 1, 2: DR21 | items 3, 5; reset in `clear_observers()` | a private setter; compacting |
| DC3 | returning a copy: DR22 | protection against sharing | full version, unless DR25 rewrites the mixin |
| DC4 | — | free the workspace, set `ERROR`, end point | deleting `message_t`: DR2 |
| DC5 | — | — | (a) and (b): DR19 |
| DC6 | — | both steps | — |
| DC7 | bug 165, FD1 | the check itself; `ArrayAd()` | — |
| DC8 | DR30 | — | — |
| DC9 | deep copies: DR26 | — | the aliasing option: DR26 |
| DC10 | first item: DR23 | the rest | — |
| DC11 | `sensor_index`: DR29 (a) | pressure with a unit | `num_channels`: DR29 (c) |
| DC12 | — | includes | moving the serialization core: F5 step 1 |
| DC13 | — | both | — |

## Low findings
Everything in "Bugs noticed in passing" was checked. Of the Assessment's other counts and claims (serialization keys, units,
`print`, `ImpBase` meanings, the 12 concepts per component, the size of `AutoDerivative`) I checked none.
Wrong or overstated: the DC1 class list and "two already have one"; the `SpectralDomain` cell of the copy table; "including
tests" for `mssg`; the source of the 1.0 uncertainty; "keep `sv_cov_sub`, which `AerosolExtinctionImpBase` uses"; muses and `clone()`;
muses as an example of DC1's reach.

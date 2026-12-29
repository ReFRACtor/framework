# Verification of design_python.md

Verifier prefix VDP. Own probes in `/data2/smythdata/framework-build/review_pass1/scratch/VDP/` (`v1.py` to `v10.py`,
`v5.cc`; `common.py` builds the small UV system), run with `probe.sh` on the installed debug build. Bn = the report's "Bugs
noticed in passing" number n. Line numbers are of `develop_2_0` at 8820685f.

## Summary table

| ID | reviewer's severity | verdict | your severity | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| DP2 / B1 stale radiance | before 2.0 (wrong result) | **confirmed; cause found; reach corrected**: `AbsorberXSec` only, not `AbsorberAbsco`; and it also happens with everything attached when a component's own setter is used | medium (high for a hand-built system; refractor-muses and the creators avoid it) | yes, same code | no row; nearest are DR24/FD3 and an unchecked note in the progress log | small (one class) | now, as a bug fix, before FD3 step 3 |
| **VDP1 (new)** a loaded or deep-copied system with `AbsorberXSec` ignores state changes, atmosphere attached or not | not in the report | **confirmed** (v3) | **high** (wrong optical depth, silent, correct assembly) | same `serialize` and constructor (read, not run) | no; bugs 185, 186, 189 are neighbours | small; same fix | now, with DP2 |
| B2 `ArrayAd_double_1(2,3,4)` aborts | bug | confirmed; `resize` too | low | yes, same `.i` | no row (DR27/bug 17 cover other checks) | small | F5 binding, or now if cheap |
| B3 `Time` comparisons | bug | confirmed | medium-low | yes (`fp_time.i:235` there) | **new**: DR31's list omits `Time` | small | add to DR31; can be done now |
| B4 `DoubleWithUnit ==` | bug | confirmed | low | same kind | DR31, F5 step 5a | - | F5 (ruled) |
| B5 `Level1bCache.number_spectrometer` | bug | confirmed | low (no live user) | yes | no row (bug 65 is similar) | one line | now |
| B6 override under the natural name | bug | confirmed; reach smaller | low | not run | bug 34's general case, DR33 | - | F5 |
| B7 `read_shelve("missing.db:key")` makes a file | bug | confirmed | low | `CREATE TABLE` line is | DR36: sqlite dropped at F5 step 8 | none | leave |
| B8 `SQLiteShelf` `len`/`iter` | bug | confirmed | low | not checked | as B7 | none | leave |
| B9 dict items dispatched as tuples | bug | confirmed | low | yes (`base.py:222`) | no row | one word | now |
| B10 failed creator stays registered | bug | confirmed | low | yes (module global) | no row | small | with DP3 |
| B11 `GenericObjectMap` misses | bug | confirmed | low | not checked | no row | small | only if cheap |
| B12 `pressure_grid(17)` | bug | confirmed; -3 and 3 the same | low | not run | DR28, F5 (real enums); bug 212 made such values defined, not refused | - | F5 |
| B13 `averaging_kernel` not bound | bug | confirmed | medium-low | absent there too | no row; the release notes describe it as `MaxAPosteriori.averaging_kernel` | one line | now |
| B14 logger leaks | read only | **confirmed and measured** | low | yes, same calls | no row | small | now |
| B15 Jacobian with one column | not understood | confirmed; **explained** | low | not checked | DR21 ("derivatives seeded on attach") is near | small | FD1 |
| B16 docstring; `python/test.sh` | bug | confirmed (both) | trivial | `test.sh` exists there, and `python/test` too | no row | trivial | now |
| DP1 which way of assembling | before 2.0 | facts confirmed; one option is **against a ruling** | - | - | DR7 (rounds 2 and 6) | small | the statement: before 2.0 |
| DP3 creators' silent paths | if kept active | confirmed (two of its points rerun) | low | yes | the layer stays active (DR7), so its condition is met; content new | small | before 2.0 |
| DP4 one name for bands | before 2.0 | counts confirmed; **half against a ruling** | - | - | DR29 (a) = FD8; (c) ruled against | - | FD8 / F5 |
| DP5 value types | before 2.0 | confirmed | - | - | DR31, but at F5 | - | F5; `Time` is new |
| DP6 units in constructors | mixed | not re-run; new | - | - | no row | medium | string units cheap; angles F5 |
| DP7 nanobind requirements | F5 | mostly ruled already; three new | - | - | see below | - | F5 |
| DP8 which interfaces from Python | later | fact confirmed; mostly ruled | - | - | DR10/Q37 | small | F5 |
| DP9 logging | before 2.0 | the leak confirmed, the rest read | low | yes | no row | small | leak now; default to the maintainer |
| DP10 leftovers | before 2.0 | partly against a ruling | low | - | triage D6, DR34, bug 37 | small | as below |
| DP11 first page, example | before 2.0 | agree; new | - | - | no step in the plan writes user documentation | small | before the release |
| DP12 small classes | later | agree | - | - | DR17 covers one of the five | small each | after 2.0 |

Bugs in passing: 16 checked, 16 confirmed, 0 wrong (B1's reach and B6's are corrected below). Recommendations: the facts held wherever I
checked them; DP1, DP4 and DP10 each contain a part that goes against a ruling.

## Details

### DP2 / B1: the stale radiance

**The reviewer's result reproduces** in my own system (v1). O3 x 3 in the state vector, optical depth at 320 nm:

| state vector holds | optical depth | radiance |
|---|---|---|
| O3 and the atmosphere (either order) | 5.6749 -> 15.2175 | 0.0056760 -> 0.0019151 |
| O3 only | 5.6749 -> **5.6749** | 0.0056760 -> **0.0056760** |
| O3 and the `AbsorberXSec` | 5.6749 -> **5.6749** | unchanged |
| O3 only, nothing computed before the change | 15.2175 | (right) |

The same holds for the temperature, and for the surface pressure once `atm.number_layer` has been asked for. The ground is
always right: the RT reads it afresh and no cache holds it.

**The cause: two missing links.** The first alone explains the VMR; temperature and pressure go stale only because both are missing.

1. **`AbsorberXSec` never tells its observers anything.** Its constructor registers its `AbsorberXSecCache` with the
   pressure, temperature, altitudes and VMRs (`absorber_xsec.cc:53-60`), so its *own* densities are recomputed. But
   the class has no `notify_update` and the cache's `invalidate_cache()` is the base's, which only sets a flag. Verified
   with a counting `CacheInvalidatedObserver` on the absorber (v2): 0 calls, with the absorber itself in the state vector.
   `AbsorberAbsco` is written the other way: an `Observer` of all four, and each handler ends in `notify_update_do(*this)`
   (`absorber_absco.h:38-79`).
2. **`AtmosphereStandard::invalidate_cache()` doesn't invalidate its cache** (`atmosphere_standard.h:203-207`). The
   atmosphere is registered with pressure, temperature and altitudes through that channel (`.cc:222-240`), but the override
   only calls `notify_update_do(*this)`: the RTs are told, `opt_prop_cache`, `total_od_cache` and `column_od_cache` stay.
   The pressure's typed handler clears them only when the number of layers changes (`.h:196-202`). It has no edge to the
   VMRs at all; it relies on the absorber.

So with `AbsorberXSec` the only thing that empties the atmosphere's three caches (when neither the layer count nor the
sensor changes) is `notify_update(const StateVector&)`, i.e. `sv.add_observer(atm)`.

**Not by design; an earlier guard was bypassed.** `178c5f7c` (James McDuffie, 2020-05-14) saw this case and chose not to
cache unless a `StateVector` is attached (`can_cache_channel`; the comment is still in the header: "otherwise the cache could
become inconsistent"). `bceffabc` (2022-04-28) replaced the single-wavenumber `fill_cache` by the map `opt_prop_cache`, which
does not look at `can_cache_channel`. The guard has had no effect since: with it false, `optical_depth_wrt_rt` calls
`fill_cache`, which returns the old entry. The handlers and caches named are the same in `maintain_1.12`.

**The reviewer's suspicion about `AbsorberAbsco` is wrong.** With ABSCO tables the VMR, temperature and pressure all reach the
optical depth without the atmosphere attached (v4). A system whose caches were filled before the state vector existed
gives a bit-identical radiance and Jacobian, attached or not (v9; no aerosol tested).

**The reach is wider in one way: "add the atmosphere" is not a full cure.** With O3 and the atmosphere attached,
`pressure.surface_pressure = 8e4` leaves the optical depth at 5.6749 where 4.5511 is right (v1, last line). Any change that
doesn't come through the state vector is lost with `AbsorberXSec`.

**Who can hit it.**
- *refractor-muses*: not today. It uses `AbsorberXSec` and its subclass `MusesOpticalDepth` in production, so its results
  depend on the one line `self.fm_sv.add_observer(atm)` (`refractor_fm_object_creator.py:863`), inside the only live
  `rf.AtmosphereStandard(...)` call; the other, `tests/refwrapper_lite/simulation.py:169`, uses ABSCO and attaches too. The
  clear/cloudy switch is safe: `PressureWithCloudHandling` only truncates the grid, so the grid changes exactly when the layer
  count does, which the pressure handler sees (read, not run).
- *The creators*: not through a retrieval. `retrieval.StateVector` collects every `StateVectorObserver` without a
  `sub_state_identifier` and adds it, the atmosphere included. A configuration without a state vector whose components are
  then changed by hand is exposed.
- *Anyone assembling by hand* with cross sections, in C++ or Python.

**The fix: repair the notification.** `AbsorberXSec` should tell its observers when an input changes, as `AbsorberAbsco` does.
v5.cc tries it by subclassing: with only the absorber changed, VMR, temperature and pressure all give the right optical depth
without the atmosphere attached. With only `AtmosphereStandard::invalidate_cache()` changed to empty the caches, temperature
and pressure are right and the VMR is still stale. Do the first; the second is also worth doing, since a function of that name
that leaves the cache is a trap. The codebase has the pattern: `AltitudeHydrostaticCache` has an owner and its
`invalidate_cache()` notifies through it (`altitude_hydrostatic.cc:211-216`). Small. Results change only where they are
wrong today. Tests: one input changed, checked downstream, for each input, attached and not.

**Order against the plan.** This belongs before **FD3 step 3** (DR24). The plan keeps the duplicate registrations for now
because "with `AbsorberXSec` only the duplicate cache edge does" the repair; the missing notification found here is why. Once
the absorber notifies, FD3 step 3's reason to wait on it is weaker, and its test ("changes one input and checks a value
downstream") should use `AbsorberXSec` as well as ABSCO. DR17's `AbsorberImpBase` (F5) is where the two absorbers would share
the handlers. The progress log (2026-12-07, "Noticed by the sub-agents, not checked") has "with `can_cache_channel` false ...
the returned value may be stale after a state change": the same area, never followed up.

**Could it fail loudly?** Better to make it right than loud. If a check is wanted as well: the DR21 diagnostic (FD1, opt-in,
"every holder attached or fixed") would **not** catch this, because the atmosphere holds no state; it would have to look at
every `StateVectorObserver` reachable through `subobject()`. The atmosphere could throw when the absorber's result has
derivatives while `can_cache_channel` is false, but that would reject ABSCO systems that work today. I recommend neither.

**The reviewer's part (b)**, one function that attaches a state vector to a forward model: a good idea and compatible with
FD1, but adding *every* observer found would go wrong for refractor-muses, which leaves holders unattached on purpose in each
step (DR21's ruling). It should add only the observers that hold no state, and `subobject_list()` doesn't reach the ILS, the
dispersion or refractor-muses' Python forward models. `AtmosphereStandard::attach_children_to_sv` already does a version of
this in C++, used by tests and a fixture only and not bound.

### VDP1 (new): after a load or a deep copy, an `AbsorberXSec` never hears of a change

Found while tracing DP2. `AbsorberXSec::serialize` writes no `cache` member, and nothing registers the new object's cache with
the components after a load (`absorber_xsec.cc:17-22`; there is no `load()`). The observer lists keep only entries whose
observer is in the archive, so the loaded components have no edge to it. The first calculation fills the cache and it is valid
for ever.

v3, with the component **and the atmosphere attached**, state vector and atmosphere pickled together and loaded:

| changed | original: optical depth | loaded: optical depth | loaded: gas density |
|---|---|---|---|
| O3 x 3 | 5.6749 -> 15.2175 | 5.6749 -> **5.6749** | unchanged (should be x 3) |
| temperature x 1.1 | 5.6749 -> 5.6765 | 5.6749 -> **5.6751** | unchanged |
| surface pressure x 0.8 | 5.6749 -> 4.5511 | 5.6749 -> **5.4942** | unchanged |

The last two are mixtures of old and new inputs. The report lists pickling and `deepcopy` of the object graph as a strength
(its p4 compared only the radiance straight after loading, which is right). A retrieval on a loaded cross-section system would
see no O3 signal.

- **Siblings, by reading:** `AltitudeHydrostatic` serializes its cache and sets the owner again; `ChapmanBoaRT`
  registers new caches in `load()`; the pressure and temperature caches are cleared by their owner. `AbsorberAbsco` is itself
  the observer, so its entry is written. `AbsorberXSec` is the only one I found with the fault.
- **Reach in refractor-muses:** its pickles in live code are of observations, UIPs and the retrieval object
  (`save_pickle`), and one test pickles an OSS forward model. I didn't trace whether a pickled retrieval object can hold a
  cross-section forward model.
- **Reach in framework:** the committed `uv_atmosphere` fixture is loaded by `absorber_xsec_test.cc`, which never updates a
  state, so no test can see this.
- **Fix:** the same change as DP2 if `AbsorberXSec` becomes a typed `Observer` of its inputs, or a `load()` that registers the
  cache again (as `ChapmanBoaRT`; `merge_loaded` handles the order, bug 186). The second leaves the archive format alone and
  repairs old archives when they are read, so I prefer it. Test: load, change each input, compare with the original.

### Bugs in passing, where there is more to say

- **B2.** `rf.ArrayAd_double_1(2, 3, 4)` and `ArrayAd_double_1(2, 3).resize(2, 3, 4)` both end with exit 134; the reverse
  mistake, `ArrayAd_double_2(2, 3)`, is accepted silently (v7). Out-of-range access in an optimized build: not run. DP7.11's
  fix (constructors of the class's own rank) is right.
- **B3.** `<` and `sorted` raise, `==` of two equal times is `False` (v6). DR31 and F5 step 5a name `DoubleWithUnit`, `Unit`,
  `ArrayWithUnit` and `AutoDerivativeDouble`; **`Time` should be added**.
- **B4.** Confirmed (v6). DR31 rules it to F5 and lists "`DoubleWithUnit ==` is identity though C++ has `operator==`". A value
  `__eq__` removes the hash; that rule is part of the ruling.
- **B5.** A property on `Level1bCache`, a method on `Level1b`, `Level1bSampleCoefficient` and `Level1bAverage` (v6). The creators
  and heritage's radiance output call it as a method. No configuration and nothing in refractor-muses builds a
  `Level1bCache`.
- **B6.** With no override, `.name` and `_v_name()` are a `RecursionError`. With a plain `name` property Python reads it
  correctly and only the C++ side (`_v_name`) recurses; with `_v_name` both work (v6). DR33's check at class definition covers
  the second case, not the first (no override of a function that has none), which F5's "pure virtual left undefined raises
  an error naming the class and the function" covers.
- **B7, B8.** Confirmed (the file is 12,288 bytes). DR36 drops the sqlite shelf at F5 step 8, as for bug 104: don't fix.
- **B9.** A listener for `AbsorberVmr` got nothing from a dict result; a listener for `tuple` got one item (v8). The fix,
  `.values()`, makes objects arrive that didn't before, so the example configurations have to be rebuilt and compared.
- **B12.** 0 and 1 are the two orders, 2 the native order; 3, 17 and -3 all give the decreasing grid (v6). F5's real enum
  settles it only if a bare integer out of range is refused, which the plan leaves to the rehearsal: this is a case for it.
- **B13.** Neither `MaxAPosteriori` nor `MaxAPosterioriStandard` has it in Python; `ErrorAnalysis` does. The release notes
  twice name `MaxAPosteriori.averaging_kernel`, which a Python reader will take for a Python name.
- **B14.** Measured (v10): 5,000 messages of 10 kB grow the process by 49 MB each round, about 10 kB a message, so every
  message text is leaked. refractor-muses turns this logger on around each target, and the plan (Phase FB) wants the source of
  "the leak refractor-muses avoids by running each sounding in its own process": this is one, small at real message sizes.
  The method name and the call's result are leaked too (read).
- **B15.** An unused `StateVector` reports `state_with_derivative.number_variable` = 1 with an empty state; `notify_add` copies
  it into the atmosphere's `sv_jac_size`, which sizes the Jacobian. An atmosphere in an otherwise empty state vector gives
  (5, 1) as well; with no state vector it is (0, 0) (v8). Harmless, but the shape says "one variable" where there is none.
  FD1's seeding on attach is the place.

### The recommendations beside the DR table and the later phases

- **DP1.** The facts hold (`factory` is 4,732 lines; the only non-`omi/config` hits in refractor-muses are the ones listed; its
  solver grep "finds nothing" isn't exact, there are `self.slv.solve()` on its own solver, a comment, and `omi/config`). §3.3 of the
  plan already records this use. **Moving `factory`, `config` and `executor` beside `heritage` is against DR7**: "no
  trimming, one rule: a creator stays if its C++ class stays", and `executor/config.py` "is live and stays where it is".
  What is missing is a sentence that tells a user so. I agree with the statement and would write the first form (creators
  supported, the runner kept in `heritage`). The larger form (a builder class) is new and additive: after 2.0.
- **DP3.** DR7 keeps the layer active, so the condition is met. Nothing in the plan covers unknown keys or the module-level
  registry. New row; agree. The unknown-key check needs care for the creators that iterate over their keys and for parameters
  meant for the common store.
- **DP4.** `spec_index` to `sensor_index` is **DR29 (a)**, FD8. **One name for `num_channels` and `number_spectrometer` was
  ruled against** (DR29 (c), Q39: both stay; 12 `_v_num_channels` overrides downstream, and an alias can't redirect a virtual
  call). The report adds no fact that changes that. Property against method is **DR33**, F5, with existing names converted only
  where refractor-muses doesn't use them. New: the list of mixed siblings, useful input for DR33, and `Level1bCache` (B5).
- **DP5.** **DR31**, F5 step 5a. "Before 2.0" and "F5" don't conflict, since F5 is before the release. New: `Time`, `shape` and
  array arithmetic on `ArrayAd`, and the chain-rule helper. The arithmetic is worth a question to the maintainer: it is the
  one item that would let Python physics drop hand-written Jacobians.
- **DP6.** No row. Accepting a unit's name where a `Unit` is taken is cheap at F5 (one converter; 107 `rf.Unit(` in
  refractor-muses' Python). Angles with units would add overloads to six RT constructors; the `None` and keyword rule (DR32)
  is about the same constructors, so decide them together.
- **DP7.** 1 is DR29 (b) and DR32; 2 is DR33; 3 is DR30 (**the throw sites really are at 0 of 279**, and "as they are touched"
  has produced none yet, so F5 will bind classes nobody throws); 5 is DR35; 6 is §6.9 and DR28; 8 is Q32 and F5 step 12; the
  leaks part of 9 is DR34. Not found in the plan: **4** (the rules library refuses *float arrays* for integers; numpy scalars
  and `Path` should be in the rehearsal), **7** (the rules library puts `dynamic_attr` on every root class, so a misspelt
  attribute will still be accepted: a decision by default), **10** (a check that every public C++ function is bound or
  listed; B13 is the example).
- **DP8.** Confirmed: no `director` feature in the six `.i` files I looked at. **DR10/Q37 is the table the reviewer asks for**:
  every class subclassed today, every `ImpBase`, the named extension points. It adds `GroundImpBase`, `RayleighImpBase` and
  `StokesCoefficientImpBase`. It doesn't mention `Meteorology`, `NoiseModel`, `SurfaceTemperature`, the solar interfaces or
  `ConvergenceCheck`: a question for the maintainer, not a contradiction.
- **DP9.** No row. Fix the leak now. The default (Python `logging`, nothing on stdout) is a behaviour change to put to the
  maintainer; I agree with it. The progress log says the crash at exit didn't reproduce in three runs, so `atexit` is a
  precaution.
- **DP10.** `version_util.py` **stays** by triage D6 (configure runs it, `CMakeLists.txt:329`); moving it to `script/` keeps it
  and is cheap, but it is a change to a ruled item. `SpectrumEffectNone`: the fixture writer's part of bug 37 is done, the
  creator's isn't. Renaming `OSSForwardModel`, deleting `python/test.sh` and dropping the stream and SWIG names: no row found;
  agree (the last is in the spirit of DR34).
- **DP11.** I found no step in the plan that writes user documentation or replaces `doc/doxygen.h`. New row; agree. The example
  run as a test would have found DP2.
- **DP12.** `MusesOpticalDepth`'s base is DR17 (F5). The LIDORT flags are not the options struct DR32 refused (that was the
  solar and thermal source flags). The rest is new and can wait.

## Low findings

All 16 "bugs in passing" were checked, not a third; none is wrong. Counts re-run and matching: 4,732 factory lines, 1,200 `rf.`
references, 12 `_v_num_channels`, 23 and 10 `.i` files for the two band names, 279 `throw Exception` and 0 of the four
subclasses, 12 `.i` files with `subobject_list`, 1,333 and 2,055 lines in refractor-muses. Small differences: 107 `rf.Unit(`
(the report has 110), and 139 classes in the creator modules by a plain count (the report has 129 creators; I didn't separate
the ones that aren't creators). Not re-checked: the 39 mixed names, the 768 and 308 name counts, the timings of p10.

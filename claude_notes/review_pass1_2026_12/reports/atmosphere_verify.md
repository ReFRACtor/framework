# Verification of atmosphere.md

Verifier VA, `develop_2_0` (code as at 8820685f; HEAD is now 4217275e, which adds only reports). Probes are in
`/data2/smythdata/framework-build/review_pass1/scratch/VA/`, all through `probe.sh`: `a1a2.py` (A1, A2, on a system assembled
as refractor-muses' `RefractorFmObjectCreator` does), `muses_pickle.py` with `muses_stub.py` (reads forward models out of
pickles refractor-muses' own tests wrote), `rest.py` (A5 to A10, A13, A17), `va.cc` (A11, A12, A15, A17), `prox.cc` (A13).
Two results are a rerun of the reviewer's probe, not my own: A22 (`p7.py fdps`) and A17's empty broadener (`pa.cc absco`);
for A5 I ran both. "In 1.12" means the same code read there; nothing was run on 1.12.

The report is good: no finding checked is wrong. What changes is mostly reach (A6, A7, A8, A12 have no user), one missed
consequence (A1 hides A2 in refractor-muses, so the two must be fixed together) and one missed bug beside A15 (VA1).

## Summary table

| ID | reviewer's severity | verdict | your severity | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| A1 cloud pressure reversed after a load | high | **confirmed**, on two real refractor-muses pickles too. There it is an exception, not a silent wrong number | high | yes | no | small | now, **together with A2** |
| A2 loaded `AbsorberXSec` deaf | high | **confirmed**; it is VDP1. Wider: the first *cloudy* calculation after a load is wrong with no state change | high | yes | VDP1 | small | now, with A1 |
| A3 atmosphere keeps its optical properties | medium | **confirmed**, nothing left beyond DP2 | medium (= DP2) | yes | DP2; no row in the plan | small | with DP2 |
| A4 level temperature, VMR | medium | **confirmed**, nothing left beyond DC1 | medium (= DC1) | yes | bug 30, FD3 | small to medium | FD3 |
| A5 a cache entry per wavenumber | medium | **confirmed** (62 kB a point); the link to the 2 to 3.6 GB is **unsupported** | low to medium | yes | no row; DR15's step touches the same cache | medium | FD, measured |
| A6 `AbscoCoeff` at an extent's start | medium | **confirmed**; no user | low to medium | yes | no | one line | now |
| A7 `AerosolOptical` Jacobian | medium | **confirmed**; no built-in class reaches it | medium | yes | no | small | now |
| A8 `brdf_covariance` | medium | **confirmed**, and it can be silently wrong; no caller | low | yes | no | small | now |
| A9 `Nsub`, "h2o" | medium | **confirmed** | low to medium | yes | no | small | now |
| A10 cross sections extrapolated | medium | **confirmed**: negative 1 nm outside | medium | yes | no | small | now, behaviour for the maintainer |
| A11 `interpolate_to_grid` | medium | **confirmed**; only downstream classes reach it | low to medium | yes | bug 160 is a neighbour | small | now |
| A12 (a) `WrtInput` | medium | **confirmed**; tests only | low, until DR16 | yes | DR16 keeps the class as the cross-check | small | with DR16 at the latest |
| A12 (b) `WrtRt` without gases | medium | **confirmed** | low | yes | no | one line | now |
| A13 composite ground | medium | **confirmed**, both parts now run; not with the state kept | low | yes (same slicing) | no | small | now or FD1 |
| A15 water vapour term, 1.6 and 2.06 um | low | **confirmed** by an independent formula | low | yes | no | one line | now, with VA1 |
| **VA1 (new)** 0.76 um: dry air counted at the full pressure | not in the report | **confirmed**, larger than A15 | low | yes | no | small | with A15 |
| A17 calls that end the process | low | **confirmed** (seven of eight run, one read) | low | the four looked up: yes | no | small each | now or FB |
| A22 surface pressure Jacobian | low | **confirmed**; the comment understates, the code is **as accepted** | low | not there (comment is 2.0's) | bug 157, accepted | comment only | now |

## Details

### A1 `PressureWithCloudHandling` after a load
**Reproduced** (`a1a2.py a1`), the same through `pickle` and `copy.deepcopy`: preference 1 becomes 0 while the clear pressure
inside keeps 1; the "increasing" grid goes from 10000..100000 to 100000..10000 Pa.

**What the forward model then does.** Not a silent wrong radiance in this setup: it can't be calculated at all.

| system, loaded | clear | cloudy |
|---|---|---|
| decreasing (refractor-muses' order) | exception "X needs to be sorted" | exception "Cloud pressure level too low ..." |
| increasing | right | wrong, that is A2 |

Silent for whoever asks only the pressure (`pressure_grid()`, `surface_pressure`), as the reviewer showed.

**refractor-muses, traced.**
- *Can its saved files hold one? Yes, and they do.* `RefractorRetrieve.save_pickle` dumps `[self, kwargs]`.
  `RefractorRetrieveCapture` passes the event, and `RetrievalStepEvent` holds the `cost_function`; the output classes also
  keep the last event's cost function (`retrieval_l2_output.py:568`, `retrieval_radiance_output.py:146`), so a file taken at
  the *start* of a step holds the previous step's forward model. By the class names in the files,
  `end_to_end_run/retrieval_strategy_airs_omi/.../retrieval_result_{3,4,8}.pkl`, `retrieval_strategy_retrieval_step_{4,5,9}.pkl`
  and `omi_eof/.../retrieval_strategy_retrieval_step_1.pkl` have it. `tests/end_to_end/retrieval_swir_test.py:102,250` pickle a cost
  function directly.
- *Do they come back broken? Yes.* `muses_pickle.py` read the forward model out of `swir_simulation/cfunc_initial_guess.pkl`
  (`AbsorberAbsco`) and `retrieval_result_4.pkl` (OMI, `MusesOpticalDepth`): both have preference 0 against the clear
  pressure's 1, a grid from the surface up, and `fm.radiance(0, True)` ends in "X needs to be sorted". (refractor-muses'
  source was imported read only, with missing third-party modules stubbed.)
- *Does its code use one after loading? Not today.* `continue_retrieval` builds a new cost function in each step
  (`retrieval_strategy_step_oe.py:274`); `test_run_pickle_2` prints the solver result; nothing in the repository reads
  `cfunc.pkl` or `cfunc_initial_guess.pkl` back. A person who loads one to look at a problem, which is what these files are for, hits it.
- *deepcopy*: none of its calls copies such a forward model (states, observations, handle sets, UIPs).
  `MusesRadiativeTransferOss.clone` deep-copies an RT, but I found no caller of `clone()` in its active packages.
- *multiprocessing*: both uses ask for "fork" and say why ("nothing is pickled"), `refractor_retrieve.py:343`,
  `retrieval_target_loop.py:404`. Not reached.

**1.12:** the same `serialize`, constructor and `PressureImpBase` version 1.

**Fix: not the reviewer's.** Serializing `PressureImpBase` changes the archive and leaves every existing file wrong.
Setting the member from `pressure_clear_` in a `load()` is not safe either: when the clear pressure is read first, its observer
list reads this object while the clear pressure's own preference has not been read yet (by reading, `pressure_imp_base.cc:21-29`).
Better: `PressureWithCloudHandling` overrides `type_preference()` to return `pressure_clear_->type_preference()`, and
`PressureImpBase::pressure_grid` (`.cc:38`) calls the virtual instead of the member. No archive change, no golden file, old
pickles repaired, no result changes for an object that wasn't loaded. Check `PressureImpBase`'s Python subclasses, if any
override the function. Test: the decreasing order in the serialization case, clear and cloudy, through a whole small forward model.

**Siblings.** I listed every class that derives from an `ImpBase` against the bases its `serialize` names.
`DispersionPolynomial` also skips one level (`SubStateVectorArraySampleGrid`, not `SampleGridImpBase`), harmlessly: the skipped
class has no data of its own and serializes only that same base. `PressureWithCloudHandling` is the only one that loses something.
`GroundWithCloudHandling` derives from `Ground` directly and is right.

### A2 A loaded `AbsorberXSec`
The state part is VDP1; repeated once in my system and with a Python subclass shaped like `MusesOpticalDepth`
(`a1a2.py a2`): O3 x 3 gives optical depth ratio 3 in the original and 1 in the loaded one, for both classes.

**New: no state change is needed.** `ForwardModelWithCloudHandling` switches the pressure to cloudy between two
calculations, and the loaded absorber doesn't hear that either. Increasing order (so A1 is out of the way), nothing changed:
clear 0.00325508 in both; cloudy **0.00325645** in the original and **0.00325281** in the loaded one, no error. The cloudy half uses
the clear atmosphere's gas densities.

**Order of the fixes.** In refractor-muses' order A1's exception comes first and hides this. **Fixing A1 alone turns a loud
failure into a silently wrong cloudy radiance** in every loaded OMI or TROPOMI forward model with cross sections. Fix both in one commit.

**refractor-muses:** the same files as A1; `retrieval_result_4.pkl`'s absorber is a `MusesOpticalDepth`, which takes its densities
from the C++ cache (`gas_number_density_layer`). Not used after loading today, as above. SWIR uses `AbsorberAbsco` and is not affected.
**1.12:** the same.

**Fix:** VDP1's: a `load()` that registers the cache again with pressure, temperature, altitudes and VMRs (as
`ChapmanBoaRT` does), or DP2's typed observers. I agree with preferring the `load()` over the reviewer's "serialize `cache`", which
changes the archive and leaves old files deaf. Test: after a load, change each input **and toggle the cloud**.

### A3 What is left beyond DP2
Nothing new. DP2 has both causes (the absorber that doesn't notify, `invalidate_cache()` that doesn't invalidate) and the
reviewer's two cases. The reviewer's fix (`invalidate_cache()` empties the caches) is DP2's second half: alone it leaves the VMR
stale. "Clear always" in `notify_update(Pressure)` is then redundant but harmless. `AtmosphereLegacy`: by reading only; it is
used by tests and Lua, and goes with DR16.

### A4 What is left beyond DC1
Nothing new. The classes, numbers and factory reach are DC1's. The correction there applies to this report too: **refractor-muses
does not reach it** (its `current_state.py` attaches only retrieved components, but surface pressure is never one).
The suggested fix has DC1's trap: with the caches registered, a level temperature built on a *cloud* pressure throws in the cloudy
half. The creators must take the clear pressure first.

### A5 One cache entry per wavenumber
**Confirmed.** The reviewer's case repeats (311, 621, 1242 MB at 5000, 10000, 20000 points). My smaller one (5 layers, one
gas, no aerosol, no phase function) is 6 kB a point, and the memory is reused after `update_state`.
- **Unsupported:** "likely a large part of the 2 to 3.6 GB". That figure is for tests that *build* configurations, and the
  progress log (bug 220) puts much of it down to loading eight fixtures. `opt_prop_cache` isn't serialized. Nobody measured a
  configuration's share.
- **The fix is less simple.** `PCARt` keeps its own list of the band's optical properties (`pca_rt.cc:111`), so a bounded
  map saves nothing there; it helps `LidortRt` and `LsiRt`. A second pass over a band (radiance, then Jacobian; clear, then
  cloudy at another sensor order) may use the map: log hits first. Dropping derived arrays after use helps both.

### A6 `AbscoCoeff::wn_index`
**Confirmed** on the O3 table: at 21840 and 33840 cm^-1 it returns 1.522e-21, the value at 19840; just above, 2.32e-22 and
6.55e-19. The fix is right, one line; `AbscoAer::wn_index` is the pattern. Reach: no creator, Lua registration or refractor-muses
code makes an `AbscoCoeff`; tests only.

### A7 `AerosolOptical`'s product rule
**Confirmed** with a different property (constant extinction 2, retrieved scattering coefficient 3): Jacobian 0.027, finite
difference and exact value 0.009, a factor of exactly k. Both functions (`:183`, `:238`). No class in the tree reaches it; it is a
SWIG director base, so it stays medium: a silent wrong Jacobian for the first user. Fix as proposed. `OpticalPropertiesWrtRt` leaves the
scattering Jacobian out on purpose (its comment), so the fix does not by itself make such a property retrievable.

### A8 `GroundBrdf::brdf_covariance`
**Confirmed, both ways** (4 of 7 parameters in each of two bands): band 0 returns the diagonal 1..7, which mixes band 1's variances
into band 0 and puts parameter 5's in place 3, **silently**; band 1 is out of bounds. No caller but the class's test and the `.i`
(searched `lib`, `python`, refractor-muses). The siblings' `mapped_state_covariance()` is the fix.

### A9 `AbsorberAbsco` settings
**Confirmed**: `Nsub` 1 and 0 give 0 for both gases, 3 is the same as 2; "h2o" gives CO2 0.01694 against 0.01667 and **H2O
0.03749 against 0.05497**, a third too low, more than the 1.6% reported. The factory passes `num_sub_layers` through
unchecked; only a test sets it. refractor-muses uses the default and "H2O". Reject `Nsub < 2`; for odd values the
constructor should say what it does, since rejecting them could stop a working configuration.

### A10 Cross sections outside the table
**Confirmed**: table to 340 nm, optical depths negative at 341 nm already (-0.097 in the top layer). Reach is the widest of this group:
refractor-muses' `absorber_xsec` and the creators use these tables; whether a real window or the high resolution grid's
margin leaves a table was not checked. `LinearInterpolate` already has `OUT_OF_RANGE_ERROR` and `OUT_OF_RANGE_CLIP`. An error is
the safe default but can stop a configuration that today extrapolates a little at a margin, so it is the maintainer's choice.
`MusesOpticalDepth` gives a dummy table of 1 to 2 nm and never evaluates it, so a check must be made when evaluating, not when constructing.

### A11 `Meteorology::interpolate_to_grid`
**Confirmed**: `[0 nan nan 0.0037]` for a profile with one zero; a short profile ends in a Blitz assertion. The only
`Meteorology` in the tree is `ExampleMetFile`; real ones are downstream. Fix as proposed; throwing with the level named is better
than changing the interpolation for one interval.

### A12 `OpticalProperties` initialization
(a) **Confirmed**: constant Rayleigh, gas with 3 variables: the "identity" is all zeros, then a shape failure in
`total_optical_depth()`. Tests only today, but **DR16 keeps this class as the cross-check** for the merged one, and a
cross-check with this fault would mislead: fix by then. (b) **Confirmed**: the gas row holds what was in memory (7e77 in my probe). A finite value is
multiplied by a zero weight, so only NaN or infinity does harm, and an absorber without species is needed. `intermediate_jacobian_ = 0` after
the resize cures it.

### A13 `GroundCoxmunkPlusLambertian`
**Confirmed** in C++, and the part the reviewer only read is true: after a state update the composite's observer is called 0 times, its Cox-Munk
part's once, and an observer of a `GroundWithCloudHandling` around it 0 times (a plain `GroundLambertian`: 1). **Limit:**
`remove_observer(g, true)` (state kept) works; only the default aborts. Nothing in framework's Python or refractor-muses removes a
ground from a state vector, and no atmosphere observes its ground, so low today. If R4 is fixed by observing the ground, the missing
notification starts to matter: do it with R4.

### A15 and VA1 The refractive index of moist air
**A15 confirmed without the paper.** I could not get Colavita's Table 1 (only the abstract is open), so I checked the pressure the
table value belongs to with the vapour formula the same file has from Ciddor 1996, eq. 3 (`calc_nw`, for 1333 Pa, 20 C):

| wavelength | Ciddor eq. 3 at 1333 Pa | scaled to 410 Pa | the code's table value | the code at 410 Pa |
|---|---|---|---|---|
| 1.6 um | 3.028e-6 | 9.31e-7 | 9.154e-7 | 2.815e-7 |
| 2.05 um | 3.024e-6 | 9.30e-7 | 9.076e-7 | 2.791e-7 |

So the table values are for 410 Pa, as the comments say, and dividing by the density at 1333 Pa is the error. The compressibility
`Zw` just above is already taken at 410 Pa, 293.16 K. The reviewer's one line is right (both branches share it).

**VA1 (new): the 0.755 to 0.785 um branch counts the dry air twice where there is vapour.** `La` is calculated from `calc_Dair(p, tc)` at the
**full** pressure (`refractive_index.cc:146-160`) and the vapour's term is added (`:184`); the dry part is never reduced to
its share `1 - xw`, as the other branch does (`rhoa`, `calc_rho(p, 1 - xw, ...)`). Pure vapour at 1333 Pa gives 6.62e-6 where the
code's own `calc_nw` gives 3.06e-6; the difference is dry air at 1333 Pa.

Refractivity of air with 3% vapour over that of dry air, 1e5 Pa, 295 K (expected: 0.97 + 0.03 x vapour/dry, by hand):

| wavelength | code | expected | error |
|---|---|---|---|
| 0.765 um | 1.0258 | 0.996 | +3.0% (VA1) |
| 1.6 um | 0.9779 | 0.995 | -1.7% (A15) |
| 2.05 um | 0.9778 | 0.995 | -1.7% (A15) |

The errors have opposite signs, so the O2 and CO2 bands disagree by 4.7% of the refractivity in wet air where they should agree to 0.1%.
- **Why no test saw it:** the only value test uses a water VMR of 2.4e-6.
- **Reach:** `ChapmanBoaRT` through `OcoRefractiveIndex` only (ray bending), when CO2 and H2O are both present. refractor-muses has its
  own refractive index. The effect on an air mass was not measured; expected small.
- **Fix:** scale `La` by the dry component's density, `La * calc_rho(p, 1 - xw, Ma, Z, T) / calc_rho(p, 1, Ma, Z(xw = 0), T)` (not run). One commit
  with A15, since both change numbers: a release note, and expected values of the Chapman tests to look at. Tests: pure vapour at each
  table's conditions; moist over dry nearly equal in the three bands.

### A17 Calls that end the process
Run by me: `pressure_cloud(3)` of 1, `aerosol_optical_depth(7)` of 1, `set_aerosol` on an atmosphere without aerosol, `Cache_nline = 0`
(`AbscoHdf`, SIGFPE), one wavenumber in `ScatteringMomentInterpolate` (segmentation fault). The empty broadener: the reviewer's probe
again. Read: `pfv[1]` in `aerosol_property_rh_hdf.cc:184,207`; `scale_cloud_direct.cc` is `pcloud_direct.cc`'s twin. In 1.12 as well: `pcloud_direct`,
`absco_hdf`, `scattering_moment_interpolator`, looked up; the rest not. None has a plausible path from refractor-muses. The fixes
are right. `set_aerosol` also skips the constructor's registrations, as bug 136 was for `AerosolOptical`'s setters: fix it whole or
drop it (tests only).

### A22 The surface pressure Jacobian's comment
**Confirmed** with the reviewer's probe: 5 layers of 190 hPa, CO2 at 6200 cm^-1: up to 4.6% with 10 sublayers, 1.3% with 40; H2O 1.9% and 0.7%.
At 4900 cm^-1 up to 0.9% (H2O) and 0.2% (CO2). The behaviour is **decided**: bug 157, "accepted", with the same cause (the quadrature error's
derivative), measured on the 20-level fixture. So only the comment's number is wrong as a general statement: say "about 5e-4 for 20 levels,
percent for layers of 200 hPa, smaller with more sublayers". Differentiating the quadrature would reopen bug 157; I don't recommend it.

## Low findings
Checked: A15, A17, A22 above. Of A14, A16, A18 to A21 and A23 to A27 all were read, and these looked up in the code or seen in passing:
- **A25**, the claim on `OpticalPropertiesWrtInput` (tests only) is right; its fate is decided (DR16), so not a keep-or-drop question.
- **A26**, `pressure.h`'s comment: `:99-100` says number of *layers* is `rows() - 1`, which is right; the wrong one is `:105-108`, as cited.
- **A27** by reading: `set_do_cloud(false)` is indeed not reached after an exception (`forward_model_with_cloud_handling.cc:56-88`).
  My probe had to reset the switch by hand after A1's exception.
- **A21** is bug 165's `nvar` (open, FD1), not new.

None is wrong as far as checked; A14, A16, A18 to A20, A23 and A24 were not re-run.

By-product, not a finding of the report: a Python class derived from `rf.ObserverGround` is never called, because the template is not a
director in `ground.i` (control in `last.py`: a plain Lambertian's Python observer got 0 calls, the C++ one 1). `ObserverPressure` and
`ObserverAbsorber` are declared the same way; not run.

Of the Themes: "a generic test: build, serialize, load, update, compare with the original that got the same update" is the most useful
proposal in the report. It would have found A2; adding "toggle the cloud" and a decreasing pressure to the instances finds A1. It fits
`serialize_all_test.cc`, whose table has both classes, the pressure only in the increasing order.

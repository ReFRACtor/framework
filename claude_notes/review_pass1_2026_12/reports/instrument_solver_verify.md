# Verification of instrument_solver.md

Verifier VI, tree at `8820685f`. My probes are in `/data2/smythdata/framework-build/review_pass1/scratch/VI/` (`v1.py`, `v2.py`, `v4.py`,
`v6.py`, `v3.cc`, `v5.cc`, `v7.cc`, `run3.sh`; outputs of the first two in `v1.out`, `v2.out`; `m12/` has the `maintain_1.12` files compared). "Bug N"
is a row of `modernization_progress_log.md`.

**Overall.** The report is good: every number I repeated came out the same. Of 24 findings, 21 are confirmed, 2 overstated (I3, I8) and 1 is by
design in its main part (I23). What changes is mostly the severity: many of the "medium" ones have no user in framework's configurations or in
refractor-muses' live code. No finding I compared with `maintain_1.12` was brought in by the 2.0 work.

I add one finding, **VI-1**: `NLLSSolverGSLSM` reports `SUCCESS` at a point where the residual is NaN (under I2).

## Summary table

| ID | reviewer | verdict | mine | in 1.12? | known or decided? | fix | when |
|---|---|---|---|---|---|---|---|
| I1 | high | **confirmed**; with two forward models or cloud handling it is silent, and the solver says SUCCESS | **medium**, first in line | yes | no; bug 31's sibling | small to medium | now; backport candidate |
| I2 | high | **confirmed** (hang reproduced) | **medium** | yes | bug 101 fixed the starting point only | small | now; backport candidate (101 was ported) |
| VI-1 | - | new: `NLLSSolverGSLSM`, SUCCESS at a NaN cost | **medium** | yes (no finite check there either) | bug 101 records "all return", not the status | small | with I2 |
| I3 | medium | overstated: right, but the one user has a uniform grid | low | yes | no (bugs 4, 24 are others) | throw: small; per run: medium | throw now |
| I4 | medium | **confirmed** for both classes | **medium** | yes | no | small to medium | now, with I1 |
| I5 | medium | confirmed; (b) is known | low | yes | (b) **bug 229**, owner FD4 | (a) small | (a) now, (b) FD4 |
| I6 | medium | confirmed; no existing user's result changes | low | yes | class kept (whole solver framework) | small | now |
| I7 | medium | **confirmed**; reach is *larger* than written | **medium** | yes | no | small | now; backport candidate |
| I8 | medium | overstated in one case (that one ends in an exception); the rest confirmed | **medium** | yes | no (the unit argument is DR4) | small | now |
| I9 | medium | confirmed; no user with a descending grid found | low | yes | no | small | now or FD |
| I10 | medium | confirmed | low | yes | class kept, notebooks | small | now |
| I11 | medium | confirmed, 1 and 2 by probe, 3 and 4 by reading | low | yes | 1 is known (progress log, line 2722) | small each | now |
| I12 | medium | confirmed, all three outcomes | low | yes | no | small | now |
| I13 | medium | confirmed; 3 is the support review's S2 | low | 1, 2 yes | S2 | small | now; 3 with S2 |
| I14 | medium | (a) confirmed, **already decided** | low | yes | **DR13**: "the three pointer setters of `StandardForwardModel` rebuild it" | none now | FD |
| I15 | medium | confirmed | low | yes | no | small | now |
| I16 | low | confirmed by probe | low | not compared | no | small | now |
| I17 | low | confirmed by reading | low | not compared | no | small, changes results | maintainer |
| I18 | low | confirmed by probe | low | not compared | no | small | now |
| I19 | low | confirmed by probe | low | not compared | no | small | with I2 |
| I20 | low | confirmed | low | yes | no | delete after a comparison | now |
| I21 | low | confirmed by reading | low | not compared | no | small | now; the argument at FD |
| I22 | low | confirmed by reading | low | not compared | class kept | small | now |
| I23 | low, suspected | order of columns **by design** (documented); one OSS per process confirmed by reading | low | order yes | bug 211's fix wrote the rule down | small | now or FD |
| I24 | low | right where checked (1, 2, 5, 6) | low | not compared | no | small each | now |

## Details

### I1 Instrument Jacobians lost with a constant radiance: confirmed, medium

**What happens** (`v1.py`: real `StandardForwardModel`, `IlsGrating` with a dispersion, EOF and scaling, `MaxAPosterioriStandard`,
`NLLSSolverLM`; an RT that returns plain numbers; one of the three objects retrieved, truth different from the start):

| Setting | Result |
|---|---|
| RT gives a (zero) Jacobian | converges to the truth for dispersion, EOF and scaling |
| RT constant, one forward model | exception "Model Jacobian and measurement error covariance matrix must have the same number of rows." |
| RT constant, a second forward model that has a Jacobian | **status SUCCESS**; the constant model's elements stay at their first guess, their columns of `K` are exactly 0 |
| RT constant, `ForwardModelWithCloudHandling`, cloud fraction and EOF retrieved | Jacobian of the full width, **the EOF's column is 0**, no message |

The last case isn't in the report. `ForwardModelWithCloudHandling::radiance` sizes its result by the cloud fraction too
(`forward_model_with_cloud_handling.cc:74-77`), so a retrieved cloud fraction hides the empty Jacobian even with one forward model.

**Does anything warn?** No. The single model case stops with an unrelated text, the other two say nothing.

**Which real retrievals reach it.** The condition is: none of the elements in the state vector touches the RT or a spectrum effect. An RT-side element
gives the radiance the Jacobian width of the whole state vector, and then everything is right.
- *framework:* the Python creators and Lua can build such a step (`include` a dispersion, EOF or scaling only). I found no configuration in the
  repository that does.
- *refractor-muses, ReFRACtor forward models:* they use the classes concerned: `IlsInstrument` with `EmpiricalOrthogonalFunction`
  (`omi_fm_object_creator.py:155-255`) and `RadianceScalingSvMusesFit` (`tropomi_fm_object_creator.py:212-240`), always inside
  `ForwardModelWithCloudHandling`, so they would meet the *silent* form. A step with `OMIEOF*` or `TROPOMIRESSCALE*` alone, or with only the cloud
  fraction, would do it. The step lists I could read (`tests/end_to_end/omi_eof_test.py`) have the EOFs together with O3 and the albedos, so they
  are right. The strategy tables themselves are outside the two repositories; I didn't read them.
- *refractor-muses, UIP-based models* (`muses_py_fm/muses_forward_model.py`): not affected. They build their own `Spectrum` and use no `IlsInstrument`.
- *refractor-muses' dispersion* belongs to the observation (`MusesDispersion`), whose Jacobian takes another path. Not affected.

**1.12:** the same tests are in `ils_instrument.cc:113`, `empirical_orthogonal_function.cc:353`, `radiance_scaling.cc:25`, `radiance_scaling_sv_muses_fit.cc:40`.

**One detail is wrong:** `ApplyInstrumentUnits` has the same test but nothing to lose (a constant factor). Four places, not five.

**Severity.** Medium by the measure used for P1: wrong and silent, but no known configuration meets it. It is the first of the mediums to fix.

**Fix.** The reviewer's direction is right: the `Ils` branch looks at `pixel_grid().data_ad()` as well, and each correction resizes a constant
radiance to its own coefficient's variables, as the two spectrum effects do. Points to watch:
- The branch is also the fast path for `Skip_jacobian`. After the fix a skipped run would carry a partial Jacobian (instrument columns only) and do
  the work for it. The spectrum effects already behave so. If the time matters, `apply_instrument_model` needs the flag.
- The corrections run in order, so a resize in the second must keep the first's values (`resize_number_variable` on a constant is enough).
- Test each class, plus the two silent cases above. Results change only where they were wrong.

### I2 `NLLSSolverLM` never returns: confirmed, medium

`v3.cc lm` (residual log(x0) + 3 and x1 - 2, start (1, 0), limit 10): after 5 s still in `solve()`, **685872 residual evaluations**. The reading
is right: with a NaN no branch changes the radius, and the same step is computed again.

- **Known in part.** Bug 101 fixed exactly this for the *current* point (`iterate()` returns `ERROR`) and said "the trust region loop never ended
  on NaN". The trial point was missed. `RELEASE_NOTES_2.0.md:196` promises `ERROR` for a residual that isn't finite, which isn't true here.
- **Who has the solver.** framework's `creator.retrieval.NLLSSolverLM`. In refractor-muses only `omi/config/base_config.py:366`, which is to be
  removed (DR8). Its live retrievals use their own `muses_levmar_solver.py`. The report's "refractor-muses uses this solver" is overstated.
- **How a NaN gets there.** Less easily than the report says: `StateVector::update_state` refuses a state that isn't finite, and the Spurr RTs throw on a
  NaN radiance (`spurr_rt.cc:253, 449, 533`). What is left is a Python forward model or RT, a mapping or a component giving NaN from a finite state.
- **Fix, one line:** a `next_res_norm_sqrd` that isn't finite becomes infinity. The existing code then rejects the step and shrinks the radius by 0.1. If no
  step is ever accepted this ends as `SUCCESS` at the start, so it needs I19's `STALLED` too.
- Bounding the inner loop by `max_cost_f_calls` goes against a comment that allows a few evaluations more (`nlls_solver_lm.cc`, above the call
  of `iterate()`). A generous bound is still worth having.

**The siblings on the same problem** (`v5.cc nan`; answer x = (0.0498, 2)):

| Solver | Result |
|---|---|
| `NLLSSolverGSL` | right: SUCCESS at (0.0498, 2) after 14 evaluations |
| `NLLSSolverGSLSM` | **SUCCESS at (-1.997, 1.998), cost NaN**, 2 evaluations (**VI-1**) |
| `ConnorSolverMAP` | by reading: checks the trial point, `ERROR` |

**VI-1, fix (small):** the callbacks of `gsl_sm_lsp.cc` return an error code for a residual that isn't finite, or `solve()` checks the final cost and
returns `ERROR`. It has no Python creator. Not checked: `CostMinimizerGSL`.

### I3 `SolarAbsorptionGfitFile` with a gap: overstated, low
- Reproduced (`v2.py`): the largest change in the first window is 0.0006, 0.0098 and 0.083 for gaps of 3, 30 and 100 cm^-1.
- **Reach:** the only user is `programs/create_solar_tables.py`, which builds a uniform grid (`band_grid`). No creator, no Lua registration, nothing
  in refractor-muses.
- **Fix:** throw when the spacing varies by more than a tolerance. A grid uniform in wavelength varies slightly and must pass. One call per run of
  uniform spacing can wait for a user.

### I4 Radiance scaling drops the grid's Jacobian: confirmed, medium
- Reproduced for both classes (`v1.py`, largest error in the dispersion offset's column): `RadianceScalingSvFit` 2.6e-2 of 0.255 (10%),
  `RadianceScalingSvMusesFit` 2.0e-3 of 0.234 (1%, with a slope of 20). The scale and slope columns agree to 1e-10.
- **Reach:** dispersion and a scaling slope retrieved together. Framework's creators and Lua can do it; I found no configuration that does.
  refractor-muses uses `SampleGridSpectralDomain`, which is constant, so its results don't change.
- **Fix:** as proposed. Watch the case of a grid with a Jacobian and a constant radiance, so do it in the same change as I1.

### I5 `InstrumentDoppler`: confirmed, low
- (a) Reproduced: 7000 m/s shifts by 0.3035 cm^-1, 7 km/s by 0.0003035. Lua always passes "m / s"; the Python creator passes what it is given.
  Convert in the constructors.
- (b) **Known: bug 229**, open, owner FD4, a known problem in 1.12's release notes. Nothing new to decide.

### I6 `FmNLLSProblem`: confirmed, low
- Reproduced with a solve (`v4.py fm`, linear model): the minimum found is (0.511, -0.204), the right one (0.376, -0.128). The Jacobian's a priori rows are
  right, the residual's finite difference has two equal rows.
- **Does any existing user's result change with the fix? No.** The class is used by its own test, the serialization table and the swig smoke tests.
  No creator, no Lua, nothing in refractor-muses. The value test evaluates at the a priori, where both forms are 0. A golden or pickle comparison
  could hold a residual away from the a priori; run those tests with the fix. An outside user's results would change, so it needs a release note.
- Deleting it goes against the ruling of 2026-12-07 ("The whole solver framework ... we want the structure in place"). Fix it.

### I7 `spectral_bound` counts the (0, 0) windows: confirmed, medium
- Reproduced: lower bound 0, centre 6595 cm^-1 for a window at 13000 to 13190; in nm the upper bound in cm^-1 is infinite. The constructor's comment
  says ranges of 0 to 0 are "perfectly ok".
- **Reach, larger than written.** framework's own creator `MicroWindowRanges` makes such arrays (`np.zeros((num_channels, max_num_mw, 2))`), and
  the ABSCO creator takes `spectral_bound` to choose a **table scale per channel** (`creator/absorber.py:243-268`, `absco_hdf.cc:261-267`).
  `SpectralBound::spectral_index` returns the first match, and with band 1 at 0 to 13190 a point at 6050 cm^-1 gives band 0 instead of 1 (`v2.py`). So
  the wrong band's scale is applied, without a message. It needs unequal numbers of microwindows and a list of scales; no example has both.
- **refractor-muses** pads the same way (`muses_spectral_window.py:485`) and passes the bound to `LRadRt`, but only with `use_lrad=True`, which its
  registered handles don't set. What `LRadRt` does with an infinite bound I didn't run.
- **Fix:** skip windows whose ends are both 0. The report's "the same test `grid_indexes` uses" is wrong: `grid_indexes` has no such test, it only compares.
  For a band with no window left, keep (0, 0): Lua's `spec_flag` relies on `upper - lower > 0` to find empty bands.

### I8 Widths through `convert_wave`: overstated in one case, medium
- Reproduced: 0 nm gives a grid of 0 points, 0.5 nm a grid from -2e7 to 2e7 cm^-1.
- **"No points and no message" is not the end of it:** a whole `StandardForwardModel` with the default `IdentityIls` and a sampling in cm^-1 throws "Spectral
  domain and range aren't the same size". Unhelpful, but not silent. Since DR4 the unit can be given (`IdentityIls(grid, Unit("cm^-1"))`).
- **The `IlsGrating` side is the reason I keep medium:** refractor-muses' author describes line widths that got worse with a half width in nm, and the
  code there now refuses anything but cm^-1 (`refractor_fm_object_creator.py`, `_construct_postconv_ils`). That fits this fault.
- **Fix:** throw for an extension not commensurate with the grid, in both classes, except when it is exactly 0. That repairs the `IdentityIls`
  default without an API change.

### I9 `IdentityIls` and a descending grid: confirmed, low
- Reproduced through a whole forward model: domain 13003 to 13000, radiance 0 to 3 where 3 to 0 is right.
- refractor-muses is the main user. An ascending grid in nm, also with a subset window, is right (`v2.py`, "muses like"). Its spectrum sampling returns the
  low resolution grid, already cut to the pixel list, so ignoring the list does no harm there. I didn't run its observations to check that every
  grid ascends.
- **Fix:** let `IlsInstrument` put the result back when it reversed the input and the `Ils` doesn't convolve, or do it in `IdentityIls`. Check `IlsFastApply` too (not read).

### I10 `Level1bCache::set_radiance`: confirmed, low
Reproduced: 1..5 W/cm^2 with one pixel set to 100 W/m^2 becomes `[1 100 3 4 5] W / m^2`; without an uncertainty the debug build aborts. No caller outside
tests; the class is kept for notebooks, where this function is the point of it. Fix as proposed.

### I11 `ConnorSolverMAP`: confirmed, low
1. **Limit ignored:** limit 1, 20 evaluations. Known: the log says of the examples' value "an upper bound only: `ConnorSolverMAP::solve` stops on its convergence check and never reads it", and
   `example_base_config.py:465` says the same. Either honour it or document it. Honouring it could stop the examples (limit 10) early: check first.
2. **Accepted points:** reproduced (`v3.cc connor`, atan model): the list has the diverged point -2.342 (cost 1.36e6, above the start's 1.08e6) and
   lacks 0.0917, the point reached after seven redos. This contradicts `iterative_solver.h:113-127`. The state and the result are right, only the lists are wrong;
   `SolverIterationLog` and the heritage output read them.
3. **Null `map` after loading:** by reading, right. My attempt in Python failed earlier (its Python problem classes can't be pickled). `map` can be taken from `P`.
4. Comments: right.

**With P1** (`python_build_verify.md`): a separate fault. There the state vector isn't at the problem's parameters when `solve()` starts, and
`ConnorSolverMAP` gets it right or wrong by the rounding of scale and unscale. None of I11's fixes changes that, and P1's fix changes nothing here. A test
of I11.2 through the creator should have the initial guess equal to the a priori until P1 is fixed.

### I12 GSL with n < p: confirmed, low
Reproduced: abort in C++ (exit 134); with the handler off `UNTRIED` and no exception, for `NLLSSolverGSLSM` too; with `verbose` a segmentation fault
(exit 139). It needs a maximum likelihood problem: a MAP problem has the a priori's rows, so n >= p always. The leak and the unread
`P->message()` are right by reading. Fix: throw with n and p; `unique_ptr`. Turning GSL's handler off inside the library also changes a host
program's own GSL calls, so throwing before the allocation is the better half.

### I13 `Output`: confirmed, low
1. Reproduced: `bool` and `float` are missing, `write()` succeeds. A `static_assert` finds it at compile time.
2. Reproduced: after a second `write()` the file is gone.
3. Reproduced: `vi_sp o.h5` is written as `vi_sp`; `close()` does throw, only the destructor is quiet. This is **S2** of the support review; fix it there.
4. Right by reading. The Lua caller passes `num_aer_part + 1`, which gets around it.

The C++ users are the Lua configuration and the iteration output. The Python output code has its own writer.

### I14 `StandardForwardModel`: confirmed, low
(a) Reproduced: 7 samples after the setter, 3 after `setup_grid()`. **Decided:** DR13 builds the grid in the constructor and "the three pointer setters of
`StandardForwardModel` rebuild it" (Phase FD). Resetting `g` now would be undone there. (b) Not run; right by reading. A copy per
notification is a fair small fix for FD.

### I15 `Level1bAverage`: confirmed, low
Reproduced: one band throws in `sounding_azimuth`; azimuths of 359 and 1 average to 180. Users: a test and the smoke table only. The literal 1 is a plain
slip: fix now. Averaging angles through the wrap changes results only near it.

### I23 OSS: what reading allows
- **Order of the columns: by design.** `oss_forward_model.h` says: "If the objects are attached to a state vector, it must have these elements in this order".
  Written with bug 211's fix, tested by `jacobian_by_the_state_vector` and `state_vector_that_does_not_fit`. The reviewer is right that only the count is checked, so
  another order gives zero columns in silence.
- A cheap guard fits: throw when a quantity has a derivative by a column outside its own range. Accumulating over all columns would drop the rule
  altogether; that is a design change for FD.
- **One OSS per process: confirmed by reading.** `OssMasters::init` calls `cppdestrwrapper()` first, the comment says it releases "another `OssMasters'`", and
  nothing records the owner, so the first object then runs on the second's state. Fix: a static owner and a throw.
- **Reach:** no refractor-muses code uses `OssForwardModel` or `OssMasters`. Low.

## Low findings

| ID | Checked how | Result |
|---|---|---|
| I16 | `v6.py` | same: sample 3 dropped on the second pass; `[]` without a sample index |
| I17 | reading | `OUT_OF_RANGE_EXTRAPOLATE` and the one-sided clamp are there. Zero outside the table changes results, so it is a question for the maintainer |
| I18 | `v7.cc` | same: (1,1) then (NaN,1) leaves (1,1) |
| I19 | `v7.cc` | same: LM and GSLSM `SUCCESS` at the start, GSL `STALLED` with a cost above the start's |
| I20 | grep | not in any `CMakeLists.txt`, 15 cases, also on 1.12 |
| I21 | reading | `atm` only in the initializers; `chisq_measure_norm` tests `residual().rows()` |
| I22 | reading | right, all three points |
| I24 | 1 and 2 with `v6.py`, 5 and 6 (in part) by reading | right. 3, 4, 7 to 12 not checked |

None of the low findings I checked is wrong.

**Themes.** 1 and 3 hold. For 2 (constructors keep a reference to the caller's array) I read `FdForwardModel` and the first two `SpectralWindowRange`
constructors, and it is so. For 4, VI-1 is one more reason for the common test of all solvers on the same odd problems.

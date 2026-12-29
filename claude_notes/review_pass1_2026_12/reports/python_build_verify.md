# Verification of python_build.md

Verifier VP, tree at `8820685f` (the reviewed code is unchanged). My probes are in
`/data2/smythdata/framework-build/review_pass1/scratch/VP/` (`vp1_map.py` ... `vp7_low.py`, `vp12.sh`, `p12/`, `p20/`, `ct/`).
`fw/` is `python/refractor/framework/`. "Bug N" is a row of `modernization_progress_log.md`.

**Overall.** No finding is wrong as a whole. Of 24: 18 confirmed, 6 overstated (P2, P6, P8, P9, P12, P21); no
"by design", no "undecided". Part of P8 is wrong, and most of P6 is code already ruled out. P5's reach is *understated*:
it is in the default build, and refractor-muses has a caller that meets it.
Every fault checked against `maintain_1.12` is there too; the 2.0 work brought in P11 and parts of P20 and P21.

**What limits the reach of the factory findings** (plan line 529): refractor-muses' live code calls the C++ constructors
itself and uses none of the factory. Only its `omi/config` does. That is imported by nothing outside itself and two
tests, is ruled to be removed (DR8), and already can't build its ILS on 2.0 (`base_config.py:97` calls
`self.hdf_band_name()`, a parameter F1 removed). The factory's users today are framework's example configurations,
fixture scripts and tests. The creators are kept, fixed and tested by ruling (DR7), so the bugs still want fixing.

## Summary table

| ID | reviewer | verdict | mine | in 1.12? | known or decided? | fix | when |
|---|---|---|---|---|---|---|---|
| P1 | medium (high) | **confirmed**, all four solver creators; `ConnorSolverMAP` can fail to converge | **medium** | yes, since `d44793ce` (2018) | no | small, no API change | now, first; backport candidate |
| P2 | medium | overstated: `include` mostly ends in an error, `exclude` is silent | low | yes | no; a test comment calls the list a regular expression | small | now |
| P3 | medium | confirmed (a), (b), (c) | low | yes | no | small | now |
| P4 | medium | confirmed; no creator loses an object today | low | yes | no | small | now |
| P5 | medium, "only in a build with the OSS classes" | **confirmed, reach understated**: default build, refractor-muses calls it so | **medium** | yes | no (bugs 22, 54, 196 are other faults of these classes) | small | now; tell refractor-muses; backport candidate |
| P6 | medium | overstated: facts right, code already ruled out | low | yes | **yes**: DR36, F5 step 8 item 3; bugs 104, 201 | none | F5 step 8 |
| P7 | medium | confirmed | low | yes | no | small | now |
| P8 | medium | overstated: radians and the in-place change confirmed, "a different second result" **wrong** | low | yes | no | small | now |
| P9 | medium | overstated: `alt_grid` is wrong, but nothing calls it | low | yes | in part: bug 26 says nothing calls the closure | small; accessor medium | small part now, accessor F7 |
| P10 | medium | confirmed by probe, one consequence worse than written | low | yes | no | small (`try`/`finally`), medium (per call) | small part now |
| P11 | medium | **confirmed** | **medium** | no (2.0 tooling) | no; plan line 107 lists the row as a check that runs | small | now |
| P12 | medium | overstated: every claim reproduced, but no user | low | yes | superseded by F5 step 6a (scikit-build-core) | none now | F5 step 6a |
| P13 | low | confirmed | low | dependency yes, `nobindings` new | no | small | now |
| P14 | low | confirmed (hang reproduced) | low | yes | file stays (D6) | small | now |
| P15 | low | confirmed | low | yes | no | delete, small | maintainer (DR7 keeps creators) |
| P16 | low | confirmed | low | yes | no (bug 49 is another fault) | small | now |
| P17 | low | confirmed | low | not checked | no | small each | now or F7 |
| P18 | low | confirmed | low | not checked | no | small | F7 |
| P19 | low | confirmed | low | not checked | no | small | now |
| P20 | low | confirmed by probe | low | `env/Makefile` is 2.0 only | no | small | now |
| P21 | low | overstated in one detail (warning counts) | low | mixed | no | small | now |
| P22 | low | confirmed by probe | low | yes | heritage, "maintained" | small | now |
| P23 | low | confirmed where checked | low | not checked | no | small each | with P17 |
| P24 | low | confirmed by reading | low | not checked | bindings replaced in F5 | none | F5 |

## Details

### P1 The MAP solver creators start at the a priori: confirmed, medium

**Which x the first iteration uses.** `vp1_map.py` runs the real `create()`, `opt_problem()` and `init_state_vector()` of each
creator. Only the observation, `l1b` and `instrument` are replaced; the model is mildly non-linear, a priori [1, 1],
initial guess [2.9, 5.2], truth [3, 5]. "Fixed" is the same class with `update_state(initial_guess, covariance)`.

| Creator | first x of the forward model | point the solver records first | first cost, now / fixed | model runs, now / fixed | status now |
|---|---|---|---|---|---|
| `NLLSSolverGSLLMSDER` | [1, 1] | [2.9, 5.2] | 1.39e6 / 4.5e3 | 8 / 5 | SUCCESS |
| `NLLSSolverGSLLMDER` | [1, 1] | [2.9, 5.2] | 1.39e6 / 4.5e3 | 8 / 5 | SUCCESS |
| `NLLSSolverLM` | [1, 1] | [2.9, 5.2] | 1.39e6 / 4.5e3 | 8 / 5 | SUCCESS |
| `ConnorSolverMAP` | [1, 1] | [2.9, 5.2] | 1.39e6 / 4.5e3 | 7 / 4 | **CONTINUE, not converged**, state [5.28, 11.30]; fixed: SUCCESS, [3.0, 5.0] |

- With `NLLSSolverLM` stopped at `max_iteration=2`: [3.150, 5.649] now, [3.001, 5.005] fixed.
- It is worse than "starts at the a priori". Residual and Jacobian are those of the a priori, but the step is added to the
  initial guess and the prior term uses the initial guess, so the first step belongs to neither point.
- **Why:** `opt_problem.parameters = ig` reaches `ModelMeasureStandard::parameters` (`model_measure_standard.cc:216-225`),
  which stores x and updates the state vector. `init_state_vector()` (`retrieval.py:315-317`) then puts the a priori in the
  state vector only. All the solvers read `P->parameters()` and evaluate, and `parameters(x)` with the same x returns early.
- **`ConnorSolverMAP` escapes by rounding.** `solve()` first sends x through scale and unscale by the a priori sigma. If x/s*s
  isn't exactly x, the point counts as different and the state vector is set right. In `vp6_map2.py` sigma 10 is wrong
  and sigma 1.1 is right (first x [2.9, 5.2], converges). So the same configuration can be right or wrong by its covariance.
- **By design?** No sign of it. No comment says so, the line above it reads "Initialize solver intitial guess", and the call
  came with the `ConnorSolverMAP` creator (`d44793ce`, 2018-02-08). Its useful effect is to hand the covariance to the
  components.
- **`maintain_1.12`:** the same code. The old `LegacyConnorSolver` is right: it passes the initial guess to `solve`.
- **Lua:** right, on both branches. `config_common.lua:323` calls `update_state(initial_guess, apriori_covariance)`, and the
  problem's parameters are then set to the same initial guess.
- **refractor-muses:** not met. `omi/config/base_config.py:346-366` uses `NLLSSolverLM` with `AprioriFromIG`, so the two vectors
  are the same. The live path (`muses/cost_function_creator.py:100`) sets `cfunc.parameters` itself and uses no creator.
- **framework's examples:** `example_base_config.py:454` also uses `AprioriFromIG`. With equal vectors the fix changes nothing
  (same costs, same 5 runs in the probe), so no expected value should move.
- **Severity:** medium, not high: a silently wrong result, but no configuration we know has the two different.
- **Fix:** the reviewer's, `update_state(self.initial_guess(), self.covariance())`; keep the covariance argument. Test each of the
  four creators with initial guess ≠ a priori, checking the first x of the model. For `ConnorSolverMAP` use a sigma
  with an exact round trip (10), or the test can pass without the fix.
- **The cause under it:** any `update_state` from outside after `parameters(x)` has this effect, because the model compares x with
  its own copy and not with the state vector. That is a design point for the state vector work, not part of this fix.

### P2 Substring match: overstated, low
- Reproduced (`vp2_creators.py`): `include=['CO']` gives CO and CO2, `['N2']` gives N2 and N2O, `exclude=['CO']` removes both.
- "With nothing reported" holds for `exclude` only. An extra included component has no entry in `CovarianceByComponent`,
  which raises `ParamError ... missing data`, unless the values dictionary covers every gas.
- `factory_creator_retrieval_test.py` says "An include list is a regular expression", and `/CO$` works as a workaround.
- Fix: anchor the end only for a name found in `sub_comp_names` (`"/" + re.escape(name) + "$"`); other entries stay regular
  expressions. `order` (`re.search(ord_item, ...)`) is a sibling.

### P3 `singleton`: confirmed, low
- Reproduced: the `TypeError` for keyword arguments. After it the creator stays registered for `object`, captures an unrelated
  creator's result, and survives `clear_singleton_objects()`. A creator returning `None` ran twice.
- Reach: refractor-muses' uses are all in `omi/config`; framework's are tests. The reviewer's fix is right.

### P4 Dictionary results: confirmed, low
- Reproduced: a `StateVector` returned in a dictionary isn't received, one returned in a list is.
- Nested creators dispatch their own results, and `ParamPassThru` and `SaveToCommon` dispatch each value, so only an object
  made inside a creator's own `create()` and returned in a dictionary is lost. I know of no such creator.
- With `.values()`, those two classes would dispatch every value twice. `StateVector` drops repeats, but a singleton's
  capture list doesn't. Take their own `_dispatch` out in the same change.

### P5 The OSS director's Jacobian: confirmed, reach understated, medium
- **"Only in a build with the OSS classes" is wrong.** `rf.OSSForwardModel` is the Python director and needs no OSS library. It is
  exported in every build, and `vp3_oss.py` ran it in the default Debug build, where the C++ `rf.OssForwardModel` is absent.
- **Reproduced** with a cheap Python RT and 47 variables. With 47 ids the Jacobian is 2.0 everywhere. With the default ids it has
  the right shape (214, 47) and holds freed memory: `-inf` to `inf` on the first call, then 777000.0 and -1e300 after I
  freed arrays holding those values. Nothing is raised.
- **refractor-muses meets it:** `tropomi/tropomi_fm_object_creator.py:410` calls `rf.director.OSSForwardModel(...)` with six
  arguments and no `jacobian_ids`. The SWIR creator (`tropomi_swir_fm_object_creator.py:116`) passes them.
- **Limit:** `use_oss` is `False` by default there, and I found only tests that set it. The one for this creator asks for
  `radiance(0, True)`, without a Jacobian, so nothing shows today. A TROPOMI retrieval with `use_oss=True` would get
  random Jacobians.
- **Fix:** raise when the RT gives variables and `jacobian_ids` is empty; the existing length check does it if the
  `and len(self.jacobian_ids)` is dropped. Zeros, the reviewer's other option, would be silently wrong too.
  `skip_jacobian=True` still works (0 variables). refractor-muses should pass the ids in the first creator.
- Also confirmed: the three `print` calls, and `spectral_grid` as a method (`ObservationLevel1b(.., fm.spectral_grid)` gives a
  `TypeError`). Making it a property changes `oss_forward_model_test.py`, which calls it; bug 28 and F5 step 5a touch the same name.

### P6 The shelves: overstated, low
- Each behaviour reproduced (`vp4_misc.py`), except the failed-open message, which is bug 104.
- Already ruled: DR36, F5 step 8, "**sqlite: dropped now** ... a `file:key` name raises", and json shelves go too. Bugs 104
  and 201 are open with "code deleted" as the reason. The names refractor-muses writes out are `.xml` (one `omi/config` file reads a name given as an argument).
- Do nothing now. For F5 step 8: `shelve_time_after` has its own `':'` parsing and must change with `read_shelve`.

### P7 `IlsTable.wavenumber`: confirmed, low
- 2-D and 3-D arrays both raise the "truth value" `ValueError`; a list of arrays works. No caller passes an array.
- The reviewer's fix is right. `dims=2` is what `wavenumber[chan_idx, :]` needs.

### P8 `BrdfWeightFromContinuum`: overstated, low
- Confirmed: the caller's array is changed and is the same object as the result. Radians give weight 21.62 where degrees give 29.00.
- **Wrong:** "creating the configuration twice from the same values gives a different second result". The weight is `albedo / kernel`
  and is assigned, not multiplied in, and the kernel doesn't read the element replaced. My second call on the changed
  array gave the identical result. The harm is only to someone who uses the input array for something else.
- No user but its test. Fix as proposed.

### P9 Creators run again on each access: overstated, low
- Confirmed: `alt_grid` makes a second pressure, and three channels of `AltitudeHydrostatic` with their own nested creators make 6
  pressures and 3 temperatures. In the usual nesting the altitude takes the pressure from the common store and makes none.
- It gives a wrong number, more than the reviewer showed: with the surface pressure updated to 900 hPa, `alt_grid(0)` is
  [10.55, 6.14, 3.26, 1.01, -1.01] km where the returned objects give [11.03, 6.75, 3.98, 1.82, 0.0].
- Reach: no code calls `alt_grid` or uses `AtmosphereDictCreator` but the tests (searched framework and refractor-muses; bug 26
  says the same).
- Now: use the locals in both places and drop the cache, or key it on the pressure. Creating once per `create()` in
  `ParameterAccessor` changes what each creator sees (keyword arguments differ between calls), so that belongs in F7.

### P10 The observer registry: confirmed by probe, low
- `vp5_p10.py`: a configuration that raises leaves its `StateVector` creator registered. It then collected the observer of each
  of three later good configurations and keeps them alive.
- Worse than written: an `OssForwardModel` creator that was only constructed makes an unrelated later configuration **fail**, with
  `KeyError: The parameter name pressure requested ... by OssForwardModel`. The creator class exists in every build.
- Later results aren't changed in the `StateVector` case. It takes a process that goes on after a failure, so low.
- Fix now: have `process_config` restore the registry in a `finally`. The registry per call is F7 work.

### P11 `ci_local.sh` never runs clang-tidy: confirmed, medium
- `config_check_args` gives `--style-only` (sets `lint=no`, `check_all.sh:108`) or `--no-style` (skips the whole block with the lint
  step, `:314`, `:384`). No configuration reaches it, though line 135 says "clang-tidy is in the debug check".
- The logs of `ci_local-20261227-092439` have no clang-tidy row in any of the four files. `build-debug/check_all_lint.log` (15:25
  the same day) is from another run, so the tree was linted then, by hand.
- Medium because the phase-end check is believed to include it (plan line 107). Fix: `style) echo "--style-only --lint"`, the
  documented form, and correct the `--list` line, which also omits engine-names and init. It makes `style` a long run.

### P12 `DESTDIR`, `--prefix`, spaces: overstated, low
Settled with a small CMake project holding copies of the install statements (`p12/src`, `vp12.sh`):
- `DESTDIR=stage`: the library goes to `stage/...`, and the Python package into the **real** prefix.
- `cmake --install --prefix pre2`: the library goes to `pre2`; the Python package and the environment script (its
  `DESTINATION` is absolute) go to the configured prefix.
- A space in the build path: pip fails, "Invalid requirement: .../b". A space in the source path: "file COPY cannot find".
- By reading: `lib_swig_wrap.so` is only in the staging directory and is not installed.
- No user: neither `env/Makefile` nor the supplement uses `DESTDIR` or `--prefix`. F5 step 6a replaces this code with
  `scikit-build-core`. Don't repair it now; put the `DESTDIR` and space cases on that step's list.

### P13 `all_test` without the bindings: confirmed, low
- `build-debug-nobindings/build.ninja:8006` depends on `test/python_install`, and no other line of the file names it.
- `ctest -R` with no match exits 0, and 8 with `--no-tests=error` (`ct/`). Fix as proposed; `test_build.sh:46` needs it too.

### P20 Spaces and `update-lock`: confirmed by probe, low
- A copy of the `update-lock` rule with an environment that doesn't exist leaves the committed `pixi.toml` at **0 bytes** and exits 2;
  `pixi.lock` is untouched because make stops. `git checkout` recovers it. For `newest` it does write a `pixi.lock`.
- `export srcdir=/x/a b` sets `/x/a` with no error. Without the bindings `LD_LIBRARY_PATH` gets `/refractor/framework_swig`. With
  `PYTHONPATH` already set it becomes `:/other`, whose empty entry is the current directory.
- Fix: write to a temporary file and move it; quote the exports.

### P22 `StrategyExecutor`: confirmed by probe, low
- After `execute_retrieval()`, with the executor alive, the file is 590 bytes and another process gets "NetCDF: HDF error". The same
  after a solver that raises. Once the executor is deleted the data are there.
- So it matters in a notebook or a program that reads its own output, not in `run_rf_config.py`, which exits.
- `covariance_storage` does appear in the caller's strategy dictionaries, and running step [0] of 2 sends no
  `retrieval_completed`. Close in a `finally`; copy the step dictionary.

## Low findings

- **P14 confirmed.** 2500 modified files (184 kB of `git status`): killed after 15 s; a clean clone answers at once.
- **P15 confirmed** (`vp7_low.py`): the creator gives 20 labelled rad, C++ gives 0.349 rad. The code says "This is deprecated and should
  be removed", but DR7 keeps creators, so deleting it is the maintainer's choice.
- **P16 confirmed.** After a second creator from the same dictionary, `ground_clear` is the first wrapper. `ground` as well as `pressure`.
- **P17 confirmed** for `IlsGaussian` (hwhm 1 cm^-1 and 100 m^-1, the same width, give peaks 0.798 and 0.00798), the `Scalar` types and
  the `vmr`/`vmr_profile` names (by reading). `IlsGaussian` is the one to fix first: a wrong result, silently.
- **P18 confirmed**: the `AttributeError`, and one module left in `sys.modules` after a missing file.
- **P19 confirmed**: `python/test.sh` names a directory that doesn't exist, and the sample test only echoes and exits 0.
- **P21 overstated in one detail**, otherwise right where checked (python 3.13/3.14, the RPATH text, `cxx_python_rules`, the deleted
  modules in `list_creators.py`, `usercustomize.py` used by nothing, the two minimum versions). The Debug baseline has 62
  kinds in 110 places as said, but 59 kinds are in `lib/RadiativeTransfer` and one each in `Implementation`, `Interface` and `Support`.
  The recommendation stands: list the clean directories in `ZERO_TOLERANCE`.
- **P23**: only `DefaultConstants` was run, and is confirmed. The rest not checked.
- **P24**: `all.py` was read, and does import `__init__` and any stale file. The rest not checked.

Not run: the reviewer's "Not findings", and the `solar_model.py` `zip_longest` case (read only; the fill value is a file name).

## Suggested order

1. P1 (four creators, one line, four tests) and P5 (raise, and a note to refractor-muses).
2. P11, before the next `ci_local.sh` run is relied on.
3. One batch for the factory: P2, P3, P4, P7, P8, P9 (locals), P10 (`finally`), P16, P17 (`IlsGaussian`).
4. One batch for scripts and docs: P13, P14, P19, P20, P21, P22.
5. Leave P6, P12 and P24 to F5.

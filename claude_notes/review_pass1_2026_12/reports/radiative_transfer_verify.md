# Verification of radiative_transfer.md

Verifier VR, `develop_2_0` at 8820685f. Probes and their outputs (`.out`) are in
`/data2/smythdata/framework-build/review_pass1/scratch/VR/`; all are my own, run through `probe.sh` on the installed debug
build, those with a configuration with `PROBE_ENV="abs_top_srcdir=<repository>"`. "In 1.12" is by reading
`maintain_1.12`; nothing was run on it.

## Summary table

| ID | reviewer's severity | verdict | your severity | in 1.12? | known or decided? | fix size | when |
|---|---|---|---|---|---|---|---|
| R1 | high | **confirmed**, end to end through `LRadRt`; not reached by the shipped solvers' usual path | high | yes, also in the tag v1.12.0; since 2018 or before | no. Bug 234 is the same kind (array order) | small | now; the 1.12 backport needs the maintainer |
| R2 | high (for thermal) | **confirmed**, through `TwostreamRt` and `PCARt` | medium (nobody has it on) | yes | no | small | now, or with R3 |
| R3 | medium | **confirmed**: abort through `TwostreamRt` | medium | yes | no | small to medium | with R2 |
| R4 | medium | **confirmed, and wider than reported**: at the RT level the result is a wrong finite radiance, also with no notification | medium, the top of the mediums | yes | suspected only: the plan's FB "probes already waiting"; `design_review_2026_12/atmosphere.md` point 4 | small in the drivers, plus one check in the RTs | now |
| R5 | medium | numbers **confirmed**, reach **overstated** | low | yes | no | small | with R1's test helper |
| R6 | medium | **confirmed** through `LRadRt`; no user | low to medium | yes | no | small | with R1 |
| R7 | medium | **confirmed** through `FirstOrderRt` with full state | medium | yes, worse: the flag is uninitialized there | no | small | now |
| R8 | medium | (a) **confirmed** in the solver, **overstated** for `PCARt` (by reading: an exception); (b) reviewer's probe; (c) no endless loop found, **undecided** | low to medium | yes | no | small | now or FB |
| R10 | medium | **confirmed** (NaN, then SIGSEGV) | low to medium | yes | no | small | now |
| R11 | low | **confirmed** | low | yes | no | one line | with R1 |
| R18 | low, suspected | **confirmed**: a kept result changes | medium | yes (same `return`) | no | one line each | now |

No finding checked was wrong.

## Details

### R1. l_rad's surface Jacobian
**Evidence.** `vr1_lrad.py`: Cox-Munk example configuration, `LRadRt(LidortRt)`, 13050 cm^-1, d(I,Q,U)/d(wind speed):

| | I | Q | U |
|---|---|---|---|
| Jacobian call first | -0.00273 | 0.00156 | 0.00038 |
| radiance call first, then Jacobian (and again) | -0.00273 | **-0.06066** | **0** |
| finite difference | -0.00279 | 0.00156 | 0.00038 |

The same with second order on. Through the entry a forward model uses, `reflectance(..., Skip_jacobian=true)` and then
`reflectance(...)`, the Jacobian of the reflectance is **-3.17e-2 instead of -5.86e-4**, 54 times too large. The radiance and
all other state elements are unchanged, so nothing else shows it. I is right here only because the wind speed is
parameter 0; for the other parameters I is wrong too.

**Which configurations.** All of these together:
- `LRadRt` or `LRadRtFixedStokesCoefficient` with 2 or 3 Stokes components;
- a ground with more than one surface parameter (Cox-Munk 4, BPDF vegetation and soil 5); Lambertian has one, and the two
  layouts then coincide;
- a surface parameter in the state vector (otherwise `apply_jacobians` doesn't read the array).

In framework: `creator/rt.py`'s `LRadRt` and `LsiRt` (`use_lrad` is on by default) and `config_common.lua` make the RT;
the `coxmunk`, `coxmunk_lambertian` and `brdf_*` example configurations have such a ground. refractor-muses is not affected: one
Stokes component and only `GroundLambertian`.

**Which call orders.** The first call on the object is without Jacobians. The fault then stays until the number of surface
parameters or Stokes components changes. The driver's arrays are not archived, so an object read from an archive starts
over. The reverse order is safe: once `reference()` has made the array column-major, `resize()` keeps that
(`vr9_storage.cc`).

By reading, for the solvers:

| path | first call | reached? |
|---|---|---|
| `NLLSMaxAPosteriori` with `ModelMeasureStandard` (every solver in `creator/retrieval.py`, `ConnorSolverMAP`, refractor-muses) | `radiance_from_fm` always asks for the Jacobian, also for the residual alone | no |
| Heritage `ConnorSolver` | `radiance_all()` with the Jacobian | no |
| `FmNLLSProblem` with a GSL solver | `residual()` calls `radiance_all(true)` (`fm_nlls_problem.cc:62`), before `jacobian()` | **yes** |
| `FmNLLSProblem` with `NLLSSolverLM` | `solve()` asks for the Jacobian first (`nlls_solver_lm.cc:167`) | no |
| the user calls `fm.radiance_all(True)` or `rt.stokes()` before a retrieval on the same objects | without | **yes** |
| `LsiRt::stokes` first | the low stream RT without, the high stream RT with | **yes, the low stream one** |
| a finite difference check that takes the radiance first | without | **yes** |

So a standard retrieval doesn't meet it unless something took a radiance alone first; `FmNLLSProblem` is
used by its tests only, but is public.

**1.12.** The same code (`l_rad_driver.cc:237-275` there; the `resize` is at line 250 in the tag v1.12.0, and in the file since
its move in 2018, `f7b91bba`). It changes results for valid input, so by Q31 ("a fix that changes a result for valid input
goes only when the maintainer names it") and the ruling of 2026-12-28 (no last backport batch) it goes back **only if the
maintainer names it**. I recommend asking: it is silent, 1.12 has users, and the fix is a few lines in one file. If not,
the release notes should name the workaround: make one Jacobian call first.

2.0 had met a sibling. The progress log (about line 3176, `-Wcast-qual` and conversions) says "the path that sizes the same
array for no Jacobian has to use Fortran order too"; `l_pf_f` was corrected and the other six were not.

**Smallest fix.** Better than the reviewer's six `reference(...)` calls: construct the members column-major in
`l_rad_driver.h`, e.g. `blitz::Array<double, 2> jac_surf_f{blitz::ColumnMajorArray<2>()}`. `resize()` keeps the order (checked,
`vr9_storage.cc`: strides 1,3 against 4,1), so no later path can go wrong. Results change only where they were wrong.
Siblings: `jac_atm_f` and `l_zmat_f` have the same pattern, but bite only with exactly one atmosphere variable.

### R2. 2stream emissivity one call late
**Evidence.** `vr2_thermal.py`, real atmosphere, thermal only, `TwostreamRt`, the same point twice: **2.023e-10, then
5.791e-10**. LIDORT with one stream, multiple scattering only: 5.599e-10. `PCARt`: the first `stokes()` on an object differs
from the second by up to **5.8%**; the second agrees with LIDORT to 0.12%.

**Who could turn it on.** The constructors' last argument of `TwostreamRt` and `PCARt`, and `use_thermal_emission` of both Python
creators (a public parameter; `factory_creator_rt_test.py:70` builds `TwostreamRt` with it and calls nothing). Lua can't:
neither registered `TwostreamRt` constructor has the argument. refractor-muses passes `False` everywhere (`refractor_fm_object_creator.py:909`,
the `omi/config` files). So nobody today; it is one keyword away.

**Severity** medium rather than high for that reason. **1.12:** same code. **Fix:** as proposed: copy the emissivity in
`calculate_rt`, as `FirstOrderDriver` does. `ls_emissivity` is shared by reference and needs nothing. No API change.

### R3. No thermal Jacobians from 2stream
**Evidence.** `vr2_thermal.py`: `TwostreamRt::stokes_and_jacobian_single_wn` with a retrieved surface temperature aborts in
`SpurrRt::state_vector_jacobian`: `Array index out of range: (0, 0) ... Length: (0,0)`. A release build reads outside the array.

**Fix.** The reviewer proposes to refuse. The maintainer's rule is "kept means built, working and tested" (plan §0), and there is
a cheap way to make it work: 2stream's radiance is linear in the blackbody inputs (checked: 0.20228703830030315 against
0.20228703830030248 from unit inputs), so `FirstOrderDriver::copy_jacobians`' method (one run per level and one for the
surface) carries over, about 30 lines. Its cost is layers + 2 extra 2stream runs per point. If that isn't wanted, throw when the
blackbody has derivatives. Either way extend `thermal_rt_test.py`, which covers LIDORT, VLIDORT and first order, to `TwostreamRt`
and `PCARt`: its finite difference check would have found R2 and R3.

### R4. A change of surface type (RT side only)
**Evidence** (`vr5_ground.py`, `vr5b_ground_notified.py`): `GroundWithCloudHandling` with a Cox-Munk clear ground and a Lambertian
cloud of albedo 0.8 in an `AtmosphereStandard`; the RT is built clear, then `do_cloud` is set:

| RT | not notified | notified | a new RT |
|---|---|---|---|
| `LidortRt` | 6.37e-4 | 6.37e-4 | 9.10e-2 |
| `TwostreamRt` | 1.61e-4 | 1.61e-4 | 5.69e-3 |
| `FirstOrderRt` | 3.72e-4 | 8.22e-2 (right) | 8.22e-2 |
| `LRadRt(LidortRt)` | Fortran bounds error (`spars`) | 8.47e-2 | 9.33e-2 |

RT-side facts:
1. **Two faults, not one.** `AtmosphereStandard` doesn't observe its ground, so flipping `do_cloud` alone never reaches
   the RT: `SpurrRt::surface_type()` reads the new type from the ground while the driver still has the old kernels. When
   something else notifies the RT, `initialize_brdf_inputs` appends the new kernels after the old ones (the reviewer's
   finding), and kernel 0 is still the old one.
2. The usual outcome is a **wrong finite radiance**, 140 times too small for LIDORT, not the reviewer's NaN, which I saw only at
   the driver level in the reviewer's probe. Returning to the clear type with notifications adds kernels until an abort at index 4.
3. Reach: framework's own `AtmosphereWithCloudHandling` creator makes this pair whenever the clear ground isn't Lambertian,
   since its cloud ground is always `GroundLambertian`. **refractor-muses is not affected**: both grounds are `GroundLambertian`
   for OMI and TROPOMI, which the reviewer couldn't see.

**Fix.** (a) Zero the kernel count, the weighting function counts and the flags at the top of `initialize_brdf_inputs`, and set
`ts_n_surface_wfs` (and 2stream's count) again. (b) Compare the ground's type with the driver's before each call, or have
`AtmosphereStandard` observe the ground. Without (b), (a) doesn't fix the case above. The verifier of the concrete classes
has the choice between them. Known only as a suspicion: the plan lists for FB "a BRDF type that changes under a driver
when the cloud flag flips". This settles that probe.

### R5. Phase moments left over
**Evidence.** `vr3_drivers.py`, 3 Rayleigh rows after 17 rows, against a new driver: LIDORT and VLIDORT **+52%**, first order
**+98%**, 2stream unchanged. The same call padded with zeros to 17 rows is right (1e-12), so zeroing the rest is a sufficient
fix. `vr6_moments.py`, `LidortRt` given an aerosol-free `Opt_prop` after its own atmosphere: 0.031195 against 0.029558 (5.5%).

**Reach: overstated.** Within one RT the row count is constant. `AtmosphereStandard::set_aerosol` has no caller in framework's
library, its Python or refractor-muses, and changes it only if the new aerosol has fewer moments. The LSI and PCA paths
give the same aerosols and so the same rows. That leaves someone who reuses a driver or passes another atmosphere's `Opt_prop`:
low. **Fix:** as proposed, in the three drivers.

### R6. Q and U summed over the calls
**Evidence.** `vr4_state.py`, `LRadRt` with first order off and second order on, three equal calls: U correction -1.338e-4,
-2.675e-4, -4.013e-4; Q moves by -7.6e-4 each time. The option has no user (C++, creators, Lua, refractor-muses all pass `true`).
**Fix:** `driver->stokes() = 0` in place of `driver->stokes()(0) = 0`, and the two Jacobian arrays whole, in `l_rad_rt.cc`
(three lines). Do it with R1; the same test covers it.

### R7. delta-M after an archive
**Evidence.** `FirstOrderDriver` pickled: 0.010076 becomes 0.007602 (`vr3_drivers.py`). `FirstOrderRt` with
`SpurrRt::serialize_full_state`: 0.013864 becomes 0.012868, 7% (`vr7_misc.py`); without that flag it is right.
In 1.12 the member has no initializer, so there the flag is undefined after a load. **Fix:** as proposed. With the in-class
default `true`, old archives load right without a version branch, unless someone had switched it off. The new
member needs the class version raised.

### R8. PCAEigenSolverGeneric
- **(a)** One zero, a row of zeros or a NaN: `principal_components()` not finite, no exception (`vr3_drivers.py`). Added: data
  that is the same at every point (zero variance) does it too (0/0). Through `PCARt` this is not silent, by reading: the
  perturbed optical depths are NaN and `SpurrRt` throws "encountered a NaN in the radiance". So the fault there is a message
  that hides the cause, not a wrong result.
- **(b)** Not repeated; the code has no check.
- **(c)** The endless loop is **undecided, and I couldn't produce it**. Zeros in 2, 3, 4, 10 and 35 layers, a NaN, constant data,
  1e-300, and 3 points for 35 layers all returned within the 12 s limit. The tolerance grows tenfold a round, so for finite
  data the convergence test must pass once it nears 1. Only NaN could defeat it, and NaN returned in this debug build; a release
  build was not tried. A bound on the tolerance is still worth its one line.
- **Fix:** refuse non-finite logarithms with the variable and layer named; check `num_eofs`; bound the loop. Flooring
  instead of refusing changes results and is the maintainer's choice.

### R10. FirstOrderDriver's number of moments
**Evidence.** `FirstOrderDriver(3, 1, 2, 5000)`, one calculation: prints `nan`, ends with SIGSEGV. **Reach:** `FirstOrderRt` or the
driver directly; `PCARt` builds its `LidortRt` first, which checks. The number is a constructor argument, not data.
**Fix:** the two `range_check` lines.

### R18. LsiRt returns its work arrays
**Evidence.** `vr7_misc.py`, Python: a result held from `lsi.stokes(domain1, 0)` reads `[0.01377, 0.01364]`, and after a call for another
two-point domain `[0.00431, 0.00031]`. The reviewer had it as suspected; it is real, and I rate it medium because it is wrong data in
plain Python use (compare two bands of equal size). `reflectance()` is safe. **Fix:** return `.copy()` in both.

### The state-between-calls findings: smallest fixes, and one test helper
| finding | smallest fix | would the helper catch it? |
|---|---|---|
| R1 | members constructed column-major | yes: radiance call, then Jacobian |
| R2 | copy the emissivity in `calculate_rt` | yes, at the RT level with thermal on; **not** through `reflectance_calculate`, whose order is right |
| R4 | reset the counts, and check the type per call | yes, if one step changes the ground's type |
| R5 | zero the unused moments | yes, if one step has fewer moments |
| R6 | zero the whole output | yes: the same call twice, if the option is among the configurations |
| R7, R11 | archive the flag; set the member | only if one step is an archive round trip (full state) |
| R18 | `.copy()` | only if the helper keeps each result **uncopied** and compares it again at the end |
| R3 | see above | no: a missing output, not state; the helper would abort on it |

So one helper is enough for all but R3, under three conditions: it works on the **RT classes** (`stokes_single_wn`,
`stokes_and_jacobian_single_wn`) and not only on the drivers; its steps include other inputs (wavenumber, sensor, ground type,
number of moments, archive round trip) as well as other orders; and it holds results without copying. Shape:
`check_reused_equals_new(make_rt, steps)`: for each ordered pair of steps, run both on one object and compare the second with
the same step on a new object. Used for LIDORT, VLIDORT, first order, 2stream, l_rad (1 and 3 Stokes; first and second order each
on and off), LSI and PCA, on Lambertian and Cox-Munk, solar and thermal. My probes are this comparison written by hand,
and each of the state findings above failed it. In C++ it can use the existing Cox-Munk and Lambertian fixtures.
It fits the 2.0 fixes now and would guard FD4 and FD5, which rewrite these call paths.

## Low findings
Checked:
- **R9** by reading only: `pca_binning.cc` checks the bin count for V3 and V4 and not V5. Agreed.
- **R14** confirmed for three of its points: `TwostreamBrdfDriver`'s MRO is `[TwostreamBrdfDriver, object]`, `do_deltam_scaling`
  is missing, `ChapmanBoaRT` isn't in the package.
- **R15** confirmed: the caller's array becomes `[0.03884, 1.779556, 0.02, 0]`.
- **R16** confirmed for l_rad (solar zenith 95 gives no exception). The Raman boundary case at a width of exactly 218: the C++ test
  is as described; not run, undecided.
- **R17** confirmed by reading: `wall_clock.elapsed().user` is user CPU time in nanoseconds.
- **R19** count confirmed: 28 skips in `lib/RadiativeTransfer` and 3 in `lib/Heritage`. Known: the progress log records the
  remaining ones. The `pca_rt_test` tolerance was not run, undecided.
- **R20** confirmed for `LidortRt::print`.
- **R21** confirmed by reading: `t.value()` is already divided when the quotient rule uses it. Bug 146 is a neighbour, not this.
- **R22** confirmed by reading; the plan already replaces `DirChange` (F5).

Not checked: R12, R13. None of those checked is wrong.

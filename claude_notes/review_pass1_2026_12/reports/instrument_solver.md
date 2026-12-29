# Instrument, spectrum and retrieval half of lib/Interface and lib/Implementation

Reader I. Probe files are in `/data2/smythdata/framework-build/review_pass1/scratch/I/` and were run with
`probe.sh` against the installed debug build. "Verified" names the probe and gives its output; "by reading" means
the code was read and the claim follows from it without a run; "suspected" means it could not be run.

## Coverage

Read in full (`.h` and `.cc`):

- Instrument: `instrument`, `ils`, `ils_imp_base` (`IdentityIls`), `ils_function`, `ils_instrument`, `ils_grating`,
  `ils_table`, `ils_gaussian`, `sample_grid`, `sample_grid_imp_base`, `dispersion_polynomial`,
  `sample_grid_spectral_domain`, `dispersion_fit`, `instrument_correction`, `empirical_orthogonal_function`,
  `radiance_scaling`, `radiance_scaling_sv_fit`, `radiance_scaling_linear_fit`, `radiance_scaling_sv_muses_fit`,
  `apply_instrument_units`, `instrument_doppler`.
- Spectrum: `spectrum_effect`, `spectrum_effect_imp_base`, `fluorescence_effect`, `cloud_3d_effect`, `solar_model`,
  `solar_absorption_spectrum`, `solar_doppler_shift`, `solar_absorption_and_continuum`,
  `solar_doppler_shift_polynomial`, `solar_doppler_shift_distance_velocity`, `solar_absorption_table`,
  `solar_continuum_table`, `solar_continuum_polynomial`, `solar_reference_spectrum`, `solar_absorption_gfit_file`
  (with `solar_absorption_gfit_file_f.F90`), `spectrum_sampling`, `uniform_spectrum_sampling`,
  `nonuniform_spectrum_sampling`, `spectrum_sampling_fixed_spacing`, `simple_fixed_spectrum_sampling`,
  `spectral_window`, `spectral_window_range`, `forward_model_spectral_grid`.
- Measurement and forward model: `level_1b`, `level_1b_sample_coefficient`, `level_1b_average`,
  `level_1b_scale_radiance`, `level_1b_cache`, `noise_model`, `bad_sample_noise_model`, `spectrally_resolved_noise`,
  `observation`, `observation_sv`, `observation_sv_imp_base`, `observation_level_1b`, `stokes_coefficient`,
  `stokes_coefficient_imp_base`, `stokes_coefficient_constant`, `stokes_coefficient_fraction`, `forward_model`,
  `standard_forward_model`, `fd_forward_model`, `forward_model_with_cloud_handling`, `oss_forward_model.cc`,
  `oss_interface.cc`.
- Retrieval: `problem_state`, `cost_func`, `cost_func_diff`, `cost_func_state`, `cost_func_diff_state`,
  `nlls_problem_state`, `nlls_problem`, `model_state`, `model_measure`, `model_measure_standard`, `max_a_posteriori`,
  `max_a_posteriori_sqrt_constraint`, `max_a_posteriori_standard.cc`, `max_likelihood.cc`, `nlls_max_a_posteriori`,
  `nlls_max_likelihood.cc`, `nlls_problem_scaled`, `fm_nlls_problem`, `iterative_solver`, `iterative_solver_der`,
  `nlls_solver`, `cost_minimizer`, `nlls_solver_gsl`, `gsl_lsp.cc`, `nlls_solver_gsl_lmsder.h`, `nlls_solver_gsl_sm`,
  `gsl_sm_lsp.cc`, `cost_minimizer_gsl`, `gsl_mdm.cc`, `nlls_solver_lm`, `convergence_check`, `chisq_convergence`,
  `connor_convergence`, `connor_solver_map`, `solver_iteration_log`, `error_analysis`, `output`, `output_hdf`,
  `fp_logger`, `bard_nlls_problem`.

Skimmed: the area's `*_test.cc` files (a count of cases and checks for all 79; read: `ils_gaussian_test.cc`,
`fm_nlls_problem_test.cc`, `connor_solver_map_test.cc`, `uniform_spectrum_sampling_test.cc`,
`observation_level_1b_test.cc`, the start of `output_hdf_test.cc`); the `.i` files I needed for the probes
(`level_1b_cache.i`, `output.i`, `cloud_3d_effect.i`, `standard_forward_model.i`); of Support, what the findings
touch (`sub_state_vector_array.h`, `spectral_range.h`, `double_with_unit.cc` `convert_wave`, `state_vector.cc`
`update_state`, `hdf_file_generating.cc`, `expandvars.cc`).

Not opened: the other `.i` files of the area; most test files beyond the count; `oss_forward_model.h`,
`oss_interface.h`, `oss_retrieval_flags` (OSS is not in the probe build, see I23); the test problems other than Bard
(`brown`, `meyer`, `powell`, `rosenbrock2`, `helical_valley`, `jennrich_sampson`, `freudenstein_roth`) and
`model_measure_bard/meyer`, `bard_ml_problem`, `meyer_ml_problem`; `nlls_solver_gsl_lmder`; `ils_fast_apply`.

## Overall

The area is in better shape than its age suggests: the size checks mostly throw with the two sizes in the message,
the state caches of the problem classes (`ProblemState`, `ModelState`, `NLLSProblemState`) are cleared consistently
when the parameters change, the Jacobians that are computed agree with finite differences to 1e-7 or better where
I checked them (ILS convolution by dispersion, EOF, radiance scale and slope), and recent work shows (finite checks
at the start of `NLLSSolverLM` and `ConnorSolverMAP`, size checks before the OSS Fortran is called, RAII in
`CostMinimizerGSL`). The weak spots are of four kinds. First, the instrument chain takes "the incoming radiance has
no Jacobian" to mean "nobody wants a Jacobian", which silently loses the instrument's own derivatives (I1), and two
classes drop a term on purpose or by oversight (I4, I5). Second, the solvers are safe at the starting point but not
during the iteration: a NaN at a trial point hangs `NLLSSolverLM` (I2), and the GSL solvers and `ConnorSolverMAP`
each have an untested corner (I11, I12). Third, quantities that are widths or come in several units go through
conversions meant for positions or through `.value` (I5, I8, I10). Fourth, code that nothing in framework or
refractor-muses uses but which is kept and tested only at one point is wrong away from that point
(`FmNLLSProblem`, I6; `SolarAbsorptionGfitFile` on a grid with a gap, I3). Tests exist for nearly every class, but
several of the findings sit exactly beside a test that checks one convenient case (the a priori point, three bands,
a uniform grid, a radiance that already has a Jacobian).

## Findings

### I1 Instrument Jacobians are lost when the high resolution radiance has none

- Where: `lib/Implementation/ils_instrument.cc:97-108` (chooses the `apply_ils` without derivatives when
  `hres_sr->data_ad().number_variable()` is 0); `empirical_orthogonal_function.cc:314`, `radiance_scaling.cc:23`,
  `radiance_scaling_sv_muses_fit.cc:39`, `apply_instrument_units.cc:26` (the same test); consequence in
  `model_measure_standard.cc:179-199`.
- Severity: high
- Kind: correctness
- What: when the spectrum that reaches the instrument is constant (the radiative transfer has no state vector
  element of its own in this step, or it is a simple or Python radiative transfer that returns plain numbers),
  `IlsInstrument` and the instrument corrections compute values only. The derivatives by the dispersion, the EOF
  scale, the radiance scaling coefficients are dropped, although these objects are in the state vector. The two
  spectrum effects do it right: `FluorescenceEffect` (`fluorescence_effect.cc:118-120`) and `Cloud3dEffect`
  (`cloud_3d_effect.cc:50`) call `resize_number_variable` on a constant spectrum.
- Why it matters: a retrieval step that fits only instrument parameters gets a forward model without Jacobian. With
  one forward model `ModelMeasureStandard` leaves `K` empty and the error is the unrelated "Model Jacobian and
  measurement error covariance matrix must have the same number of rows"; with several forward models the constant
  one gets rows of zeros without any message (`K(r_to, rall) = 0`, line 198), and the solver does not move those
  parameters. `FmNLLSProblem::jacobian` reads out of range (abort in the debug build, `p6_fmnlls.py`).
- Suggested fix (small to medium): decide the branch by "does anything here have a Jacobian": the pixel grid
  (`pixel_grid().data_ad()`), the correction's coefficients and the radiance together. If any has one, resize the
  constant radiance to that number of variables, as the two spectrum effects do. Add a test per class with a
  constant input radiance compared with finite differences.
- Verified: `p1_inst_jac.py` (IlsGrating with DispersionPolynomial, EOF, RadianceScalingSvFit). High resolution
  radiance without Jacobian: result `number_variable 0`, while finite differences give max |d/dx| 0.266
  (dispersion offset), 3.98 (dispersion scale), 2.00 (EOF), 1.66 (radiance scale), 4.98 (slope). `p6_fmnlls.py`:
  `fm.radiance: number_variable = 0 (state vector has 2 elements, RT has no Jacobian)`.

### I2 NLLSSolverLM never returns when the residual is NaN at a trial point

- Where: `lib/Implementation/nlls_solver_lm.cc:521-627` (`iterate()`), the test at 537 and the trust region update
  at 598-619.
- Severity: high
- Kind: robustness
- What: `iterate()` checks that the residual and Jacobian are finite at the current point (line 312; the comment
  there says the loop never ends on NaN), but not at the trial point. If the residual at `x + step` has a NaN,
  `next_res_norm_sqrd` is NaN, `cr_ratio` becomes NaN (line 540), the step is rejected, and neither branch of the
  trust region update (`cr_ratio <= 0.25`, `cr_ratio > 0.25 ...`) is taken, so the radius stays as it is. The loop
  computes the same step again, for ever. `max_cost_function_calls` is not looked at inside `iterate()`. An
  infinite residual is handled (the comparison `>=` is true, the radius shrinks); only NaN hangs.
- Why it matters: every pass through the loop is a forward model run. A model that gives NaN for a state the
  solver tries (a negative quantity under a logarithm or a root) turns a retrieval into a process that never ends
  and never reports. refractor-muses uses this solver (`refractor/omi/config/base_config.py:366`), and framework's
  creator `creator.retrieval.NLLSSolverLM`.
- Suggested fix (small): after line 521, treat a residual that isn't finite as a rejected step with the strongest
  reduction (`tr_scaling_factor = 0.1`), or restore `x` and return `ERROR`; bound the inner loops by
  `max_cost_f_calls` in any case. Add the test beside `model_not_finite` of `connor_solver_map_test.cc`, with the
  NaN at the second evaluation.
- Verified: `p7_solver.cc lm_nan_trial` (residual `sqrt(x)` from x = 1; the Gauss-Newton step goes to x = -1):
  `solve() did not return by itself: probe: residual evaluated more than the limit (max_cost_function_calls was
  100, residual evaluations 5001)`. The probe's problem throws after 5000 evaluations; without that it runs on.

### I3 SolarAbsorptionGfitFile is wrong on a spectral domain that isn't uniform (two windows, a gap)

- Where: `lib/Implementation/solar_absorption_gfit_file.cc:78-83` (grid spacing is the mean spacing of the
  requested points) and 129-143 (linear interpolation back to the requested points).
- Severity: medium
- Kind: correctness
- What: the solar transmittance is computed by the Fortran on a uniform grid of as many points as were asked for,
  from the lowest wavenumber with the mean spacing, and then interpolated linearly to the requested wavenumbers.
  For a uniform domain that is exact. For a domain with a gap (several microwindows in one band, a nonuniform
  sampling) the mean spacing is much larger than the real one, and the solar lines are sampled too coarsely and
  smeared by the interpolation.
- Why it matters: no error, a plausible looking spectrum, and an error of percent in the solar lines. It also
  changes the result for one window when another is added to the same band.
- Suggested fix (medium): call `solar_pts` once per run of (nearly) uniform spacing, or on a grid of the smallest
  spacing that covers the domain; at least throw when the spacing varies by more than a tolerance. The header's
  `\todo` that says `Fraction_solar_diameter` is ignored is stale: the Fortran uses `frac`.
- Verified: `p10_gfit.py` with `input/common/input/solar_merged.108`, 201 points 13000 to 13002 cm^-1 at 0.01:
  alone `min 0.8443 max 0.9987`; the same points with a second window 8 cm^-1 away in the same domain
  `max |difference| 0.0017`; with the second window 98 cm^-1 away `min 0.8981`, `max |difference| on the first
  window 0.0683`. A grid uniform in wavelength agrees with the same points given as wavenumbers to 0.

### I4 RadianceScalingSvFit and RadianceScalingSvMusesFit drop the pixel grid's Jacobian

- Where: `lib/Implementation/radiance_scaling_sv_fit.cc:34-41`, `radiance_scaling_sv_muses_fit.cc:24-31`
  (`grid_ad.resize_number_variable(...); grid_ad.jacobian() = 0;`).
- Severity: medium
- Kind: correctness
- What: the scaling is `radiance * (c0 + c1 * (wavelength - reference))`. The wavelength comes from the pixel
  grid, which depends on the dispersion coefficients when those are retrieved; the code sets that dependence to
  zero. The Jacobian by the dispersion then misses the term `radiance * c1 * d(wavelength)/d(dispersion)`.
- Why it matters: a retrieval of dispersion together with a scaling slope has a Jacobian that is wrong by the
  size of the slope term (here 11%), which slows or misleads the solver and enters the error analysis.
- Suggested fix (small): use the pixel grid's `data_ad()` when its number of variables matches, and zero only
  when the grid is constant. `RadianceScaling::apply_scaling` should take the grid as `ArrayAd`.
- Verified: `p1_inst_jac.py`, radiance with Jacobian: column of the dispersion offset, finite difference
  2.6557e-01, analytic 2.3653e-01; dispersion scale 3.98 against 3.55. The EOF, scale and slope columns agree to
  1e-10. `p2_misc.py` A: `IlsGrating` alone agrees with finite differences (7e-08, 1.9e-07), so the missing part
  is the scaling's.

### I5 InstrumentDoppler ignores the units of the velocity, and its Jacobian never reaches the radiance

- Where: `lib/Implementation/instrument_doppler.cc:51-68` (the unit is stored), `:84`
  (`doppler_val(0) / OldConstant::speed_of_light.value`), `:104` (the unit's only use, in `print`);
  `ils_instrument.cc:97-106` (`hres_sd->data()`, the domain's values only).
- Severity: medium
- Kind: correctness (units), api
- What: (a) the velocity's number is divided by the speed of light in m/s whatever unit was given. (b) The class
  comment says the velocity can be retrieved, and `apply_effect` does give the spectral domain a Jacobian, but
  `IlsInstrument` passes only the domain's values to the ILS, so the radiance has no derivative by the velocity.
- Why it matters: a velocity given in km/s shifts the spectrum a thousand times too little without a message; a
  retrieved velocity has a zero Jacobian column, so it stays at its first guess while the retrieval reports it as
  retrieved.
- Suggested fix (small for a, medium for b): convert with `Relative_velocity.convert(units::m / units::s)` in the
  constructors (or keep the unit and convert in `apply_effect`); for b either pass the domain's `data_ad()` through
  `Ils::apply_ils` or state in the class that the velocity is fixed and remove the mapping argument.
- Verified: `p2_misc.py` B: 7000 m/s gives a shift of 3.033098e-01 cm^-1 at 13000 cm^-1, 7 km/s gives
  3.033098e-04. B2: the domain has `number_variable 1` after the effect; d radiance / d velocity by finite
  difference max 9.2768e-06, analytic 0.

### I6 FmNLLSProblem: the a priori part of the residual is one number repeated

- Where: `lib/Implementation/fm_nlls_problem.cc:63`
  (`res(r2) = sum(sa_sqrt_inv(i1, i2) * (X(i2) - x_a(i2)));`).
- Severity: medium (nothing in framework's Python, the Lua configuration or refractor-muses uses the class; it is
  kept, wrapped and tested)
- Kind: correctness, tests
- What: the `sum` has no index to reduce over, so it sums every element of the matrix expression and assigns the
  one scalar to all rows. It should be `sum(..., i2)`. The Jacobian's a priori block (line 80) is right, so residual
  and Jacobian disagree.
- Why it matters: any solver run on this problem minimizes the wrong cost. The test
  (`fm_nlls_problem_test.cc`, `residual_and_jacobian`) evaluates only at the a priori, where both versions are 0.
- Suggested fix (small): add `, i2`; make the test evaluate away from the a priori and compare the residual's
  finite difference with the Jacobian. Or delete the class if "kept" isn't wanted for it.
- Verified: `p6_fmnlls.py`, covariance [[0.04, 0.01], [0.01, 0.09]], x - xa = (0.2, -0.3):
  `a priori part of residual(): [-0.18321596 -0.18321596]`, `expected L^-1 (x - xa): [1. -1.18321596]`, and the
  sum of all elements of the expression is -0.1832159566.

### I7 SpectralWindowRange::spectral_bound counts the empty (0, 0) microwindows

- Where: `lib/Implementation/spectral_window_range.cc:151-195`.
- Severity: medium
- Kind: correctness
- What: the class documents a microwindow of (0, 0) as "not used" (the array is rectangular, bands with fewer
  windows are padded). `spectral_bound()` takes the minimum and maximum over all microwindows of a band, the padding
  included, so the lower bound of such a band is 0.
- Why it matters: the bound is used to set up radiative transfer per band (`LRadRt` and `ChapmanBoaRT` in
  `input/common/config/config_common.lua`, refractor-muses `refractor_fm_object_creator.py:921,1021`,
  `muses_spectral_window.py:196`). A lower bound of 0 gives a band centre at half the real wavenumber, and for a
  window in wavelength the upper bound in wavenumbers is infinite.
- Suggested fix (small): skip microwindows whose two ends are both 0 (the same test `grid_indexes` uses); for a band
  with none left return an empty bound deliberately.
- Verified: `p2_misc.py` D1: a band with windows (13000, 13190) and (0, 0): `lower 0 cm^-1 upper 13190 cm^-1
  center 6595 cm^-1`; in microns `lower 0 micron`, upper in cm^-1 `inf`.

### I8 Widths are converted with convert_wave: a 0 nm or 0.5 nm extension becomes infinite or 2e7 cm^-1

- Where: `lib/Implementation/uniform_spectrum_sampling.cc:42` (`Edge_extension.convert_wave(u_grid)`);
  `ils_grating.cc:59-66, 192-201` (the ILS's extension, the same way); `lib/Interface/ils_imp_base.h:76-79`
  (`IdentityIls`'s default extension is `0 nm`).
- Severity: medium
- Kind: correctness (units), robustness
- What: `convert_wave` turns a wavelength into a wavenumber by `1/x`. That is right for a position and wrong for
  a width. When the extension's unit and the grid's are of different kinds, 0.5 nm becomes 2e7 cm^-1, and 0 nm
  becomes infinite, whose conversion to `int` is undefined. `SpectrumSamplingFixedSpacing` refuses such a mix with
  an exception; `UniformSpectrumSampling` and `IlsGrating` don't.
- Why it matters: `IdentityIls` with its default unit and a sampling in cm^-1 gives a high resolution grid of no
  points and no message; a small extension in nm gives forty million points.
- Suggested fix (small): throw when the extension isn't commensurate with the grid (as the sibling does), or
  convert a width properly at the ends of the grid (`1/(1/x0 - w) - x0`). Give `IdentityIls` the unit of its sample
  grid by default.
- Verified: `p3_misc.py` E2: `IdentityIls` default (`0 nm`) with a `UniformSpectrumSampling` in cm^-1: grid of size
  `(0,)`; with `0 cm^-1`: 7 points. `p2_misc.py` E3: extension 0.5 nm with a spacing of 1 cm^-1: 40,000,002 points
  from -19987000 to 20013001 cm^-1. E4: `SpectrumSamplingFixedSpacing` throws ("Low res grid units: ...").

### I9 IdentityIls returns the radiance reversed for a descending pixel grid, and ignores the pixel list

- Where: `lib/Interface/ils_imp_base.h:81-96`; the caller's reversal in
  `lib/Implementation/ils_instrument.cc:85-92`.
- Severity: medium
- Kind: correctness (sample indexing)
- What: `IlsInstrument` turns a descending high resolution spectrum into ascending order before the ILS is applied,
  because `IlsGrating` needs that. `IlsGrating` then returns values in the order of the pixel list; `IdentityIls`
  returns its input unchanged, so in ascending order whatever the order of the pixel grid, and for all points
  whatever the pixel list says.
- Why it matters: for a pixel grid in descending wavenumber (a grid in wavelength seen in wavenumbers, a detector
  read out from the red end) the radiance of sample i is that of sample n-1-i, with no error. With a pixel list
  that is a subset the result is an exception from a later size check, which at least is loud. refractor-muses
  uses `IdentityIls` (`refractor_fm_object_creator.py:444`).
- Suggested fix (small): in `IdentityIls::apply_ils` pick the values of `Pixel_list` after putting the input in
  the order of the pixel grid (compare the first two pixel grid values), or have `IlsInstrument` undo its reversal
  for an ILS that says it does not convolve. Add the descending case to `ils_test.cc`.
- Verified: `p2_misc.py` G2: pixel grid 13009 ... 13000, input radiance 0 ... 9 on that grid, output 9 ... 0.
  G: a pixel list of a subset: "Spectral domain and range aren't the same size".

### I10 Level1bCache::set_radiance for a list of pixels: units relabelled, no uncertainty and a bad index read or write out of range

- Where: `lib/Implementation/level_1b_cache.h:220-235`.
- Severity: medium
- Kind: correctness (units), robustness
- What: the new values are written into a copy of the stored data and the result is given `V.units()`. (a) If the
  units of `V` differ from the stored ones, the pixels that were not changed keep their numbers and get the new
  unit. (b) `V.uncertainty()(j)` and the stored `uncertainty()` are indexed without asking whether there is an
  uncertainty. (c) The indexes in `Plist` are not checked.
- Why it matters: (a) is a silent factor (1e4 in the probe) on every pixel not in the list; (b) and (c) abort in a
  debug build and read or write outside the array in a release build.
- Suggested fix (small): convert `V` to the stored units (or convert the stored data to `V`'s); handle the four
  cases of "has uncertainty"; `range_check` each index.
- Verified: `p9_l1b.py set_radiance`: stored 1..5 in W/cm^2, pixels 1 and 3 set to 100 and 200 W/m^2: result
  `[1. 100. 3. 200. 5.] W / m^2 / sr / cm^-1`. New values without uncertainty: Blitz "Array index out of range: 0,
  Length: (0)", abort. `set_radiance_oob`: pixel 7 of 5: "Array index out of range: 7", abort.

### I11 ConnorSolverMAP: the call limit is ignored, a diverged step is recorded as accepted, and a loaded solver has no problem

- Where: `lib/Implementation/connor_solver_map.cc:66-148` (`solve`), `:17-19` (`serialize`),
  `connor_solver_map.h:37-44, 62-71, 110, 138, 181`.
- Severity: medium
- Kind: api, correctness, docs
- What:
  1. `max_cost_function_calls` is passed to the base class and never read in `solve()`. Only the convergence
     check's own limit ends a run.
  2. After each step that isn't itself a redo of a diverged one, the new point is recorded as accepted (line
     138-141) before the next iteration finds out whether it diverged. When it did, the point stays in
     `accepted_points()`, and the point taken after the redo with a larger gamma is never recorded.
     `SolverIterationLog` and the heritage iteration output read these lists.
  3. `serialize` does not write `map` (a `const` member, set only by the public constructor) or `scaled_p`. A
     solver read from an archive has a null `map`, and `solve()` dereferences it in its first statement (by
     reading).
  4. The class comment describes a file argument that dumps the state "in the first iteration" for a
     `test_do_inversion`; `fname_test_data` is stored and never used, and there is no `test_do_inversion`.
     `x_update()` is documented as "the a priori of the last problem solved".
- Why it matters: 1 is a parameter every creator sets (`creator.retrieval.ConnorSolverMAP`,
  `max_cost_function_calls`) with no effect; 2 makes the iteration log and output show a cost that goes up and
  skip a state; 3 is a crash in the one use serialization of a solver has.
- Suggested fix (small each): stop with `CONTINUE` when `P->num_cost_evaluations()` reaches the limit; record
  a point when it is known to be accepted (when the next check does not diverge, and at the end); serialize `map`
  (or take it from `P` in `solve()` and drop the member); remove `fname_test_data` and the paragraph.
- Verified: `p7_solver.cc connor`: `iterations 5 ... num_cost_evaluations 6 (max_cost_function_calls was 1)`.
  `p7_solver.cc connor_diverge` (model atan(x), start 1.7, where the first Gauss-Newton step overshoots):
  `recorded accepted point 1: x0 -2.3419910892 (model evals so far 2)`, `recorded accepted point 2: x0
  0.0163338501177 (model evals so far 13)`, `iterations 6 divergent 10`, cost at the recorded points
  `2725639.8 3468547.9 454405.9 ...`: point 1 is the diverged step (its cost is higher than the start's), and the
  point of evaluation 12, the first accepted one after ten redos, is not in the list. 3 and 4 by reading.

### I12 NLLSSolverGSL with fewer residuals than parameters: abort in C++, silent UNTRIED in Python, crash with verbose

- Where: `lib/Implementation/nlls_solver_gsl.cc:75-152`; the same shape in `nlls_solver_gsl_sm.cc:56-147`;
  `lib/Support/fp_exception.i:10` (the only call of `no_gsl_abort()`).
- Severity: medium
- Kind: robustness
- What: `gsl_multifit_fdfsolver_alloc` fails for n < p (a maximum likelihood problem with fewer measurements than
  parameters). In a C++ program GSL's default handler is still installed (only importing the Python module turns
  it off) and the process aborts. In Python the allocation returns null, `solve()` skips everything, records the
  starting point and returns with status `UNTRIED` and no exception. With `verbose` it then calls
  `print_state(num_step, s, ...)` with the null pointer.
  Related, by reading: `s` is a raw pointer in both solvers, so an exception from the problem's residual leaks it
  (`CostMinimizerGSL` uses `unique_ptr`, lines 95-104); the loop of `NLLSSolverGSL` does not look at
  `P->message()`, the other two solvers do; the callbacks in `gsl_lsp.cc` always return `GSL_SUCCESS`.
- Why it matters: the same input gives a core dump, a silent non-answer or a segmentation fault depending on
  the caller's language and a logging flag.
- Suggested fix (small): throw an `Exception` when the allocation fails (with n and p); hold the workspace in a
  `unique_ptr` as the sibling does; call `no_gsl_abort()` from the library itself (a static initializer or the
  solvers' constructors) so C++ and Python behave alike.
- Verified: `p7_solver.cc gsl_n_lt_p` (n = 1, p = 2): `gsl: fdfsolver.c:37: ERROR: insufficient data points, n <
  p / Default GSL error handler invoked.`, exit 134. With the handler off (`GSL_OFF=1`, what the Python import
  does): `solve returned, status UNTRIED x [0 0] cost 0.5`. `gsl_n_lt_p_verbose` with the handler off:
  segmentation fault, exit 139.

### I13 Output: unsupported types are dropped without a word, a second write() destroys the first, a file name with a space is cut

- Where: `lib/Interface/output.cc:30-71` (`pass_to_write_t`, `pass_to_write`), `output.h:176-205`
  (`register_data_source` templates for any `T`); `lib/Implementation/output_hdf.cc:58-62` (`start_write`);
  `lib/Support/hdf_file.cc:322` with `lib/Support/expandvars.cc:21` (not my area, seen through `OutputHdf`).
- Severity: medium
- Kind: robustness
- What:
  1. `register_data_source(name, value)` accepts any type. `write()` tries the seventeen supported types and does
     nothing when none matches: a `bool`, `float`, `unsigned`, `short`, an `Array<float, 1>` or an
     `Array<double, 4>` is missing from the file and `write()` succeeds.
  2. A second `write()` on the same `OutputHdf` fails in `start_write` (the dimension metadata exists), and the
     error path abandons the file, so the data of the first, successful write is deleted too. The class comment
     advertises "dump data on each iteration" as a use.
  3. `HdfFile` passes the file name through `wordexp`, which splits at blanks and keeps the first word:
     `OutputHdf("p8 out.h5", ...)` writes a file named `p8`. The rename from `.generating` then fails in the
     destructor, where it is only logged. (`wordexp` also runs `$(...)` in a file name, and fails on `(`, `|`, `&`.)
  4. `OutputHdf::initialize` requires `Num_aerosol >= 1` (`output_hdf.cc:38`), so a configuration without
     aerosol can't have this output (by reading).
- Why it matters: 1 and 3 are output that is missing or misplaced with a success status; 2 loses a complete
  file.
- Suggested fix (small): throw in `pass_to_write` when no type matched, or reject the type at compile time in
  `register_data_source` with a `static_assert` over the supported list; make `start_write` write the metadata once
  (or document one `write()` per file and throw before touching the file); quote the name for `wordexp`
  (`WRDE_NOCMD`, and reject more than one word) or expand `~` and `$VAR` by hand.
- Verified: `p8_output.cc`: `1. write() returned without error`, then `/A/int written`, `/A/double written`,
  `/A/bool MISSING`, `/A/float MISSING`, `/A/unsigned MISSING`, `/A/short MISSING`, `/A/float_array MISSING`,
  `/A/double_4d MISSING`. `2. ... second write() threw: While writing attribute /Dimensions/Retrieval/Size ...`,
  `after it: p8b.h5.generating exists: 0 p8b.h5 exists: 0`, `after close(): p8b.h5 exists: 0`. For 3 the directory
  held a file `p8` (HDF5) after the run and no `p8 out.h5`; nothing was printed. A directory that doesn't exist
  gives a clear exception, and `write_best_attempt()` returns normally, as documented.

### I14 StandardForwardModel: the setters leave the old grid in use, and observers are handed spectra that change afterwards

- Where: `lib/Implementation/standard_forward_model.h:66, 73, 79-82, 89-92` (setters), `:35-38` (`setup_grid`);
  `standard_forward_model.cc:72-81, 100-112` (notifications).
- Severity: medium (setters), low (observers)
- Kind: api, correctness (caches)
- What: (a) `instrument(V)`, `spectral_window(V)` and `spectrum_sampling(V)` replace the member but not the
  `ForwardModelSpectralGrid`, which holds the old three until `setup_grid()` is called again. `radiance()` then
  mixes the new instrument with the old grid; a new spectral window has no effect at all. (b) The `NamedSpectrum`
  given to observers shares memory with the spectrum that the next spectrum effect changes in place
  (`Cloud3dEffect`, `FluorescenceEffect`), and when no interpolation is needed "high_res_rt" and
  "high_res_interpolated" are the same memory too.
- Why it matters: (a) a caller that narrows the window gets the old number of samples without an error. (b) an
  observer that keeps the spectrum named "high_res_rt" and reads it after `radiance()` returns sees the spectrum
  after the effects. refractor-muses' `_CaptureSpectrum` (`muses_py_forward_model.py:862`) copies for this reason.
- Suggested fix (small): reset `g` in the three setters (so the next `radiance()` throws "setup_grid needs to be
  called") or rebuild it there; give observers a copy (`Spectrum::clone`), which costs one array per notification
  only when there are observers.
- Verified: `p11_fm.py`. A, value of the first point when notified / when read after `radiance()` returned:
  `high_res_rt 0.5000 / 0.6250`, `high_res_interpolated 0.5000 / 0.6250`. B: wide window 11 samples; after
  `fm.spectral_window = narrow window (3 samples in it): 11 samples`; after `setup_grid(): 3 samples`.

### I15 Level1bAverage: sounding_azimuth uses band 1 for the unit, and angles are averaged across the wrap

- Where: `lib/Implementation/level_1b_average.cc:75` (`l1b[0]->sounding_azimuth(1).units`), `:57-63`
  (longitude), `:73-79`, and the azimuth functions after it.
- Severity: medium
- Kind: correctness
- What: every sibling takes the unit from `...(i)`; `sounding_azimuth(int i)` has a literal 1. With a Level 1b
  of one band every call throws; with more bands the unit is band 1's (the same in practice). Longitudes and
  azimuths are averaged arithmetically. Also by reading: an empty list of Level 1b objects is not checked
  (`l1b[0]`), and `time()` is the first one's.
- Why it matters: the class can't be used for a one band instrument; two soundings either side of the date line
  average to the other side of the planet.
- Suggested fix (small): `sounding_azimuth(i)`; average angles through sine and cosine (or relative to the first);
  throw for an empty list. The test (`level_1b_average_test.cc`) uses three bands and nearby soundings.
- Verified: `p9_l1b.py average`: one band: `sounding_azimuth (0) EXCEPTION: Out of range error in file
  .../level_1b_cache.h at line 79`, the seven other quantities fine; three bands: 40.0. `longitudes 179.9 and
  -179.9 average to 0.0`.

### I16 SpectralWindowRange: the bad sample mask is applied by position, and a window in sample index on a grid without one selects nothing

- Where: `lib/Implementation/spectral_window_range.cc:200-245` (`grid_indexes`).
- Severity: low
- Kind: correctness (sample indexing), robustness
- What: (a) the mask is looked up with the position in the grid passed in, not with that grid's `sample_index`.
  For the full detector grid the two agree. For a grid that is already a subset (the result of an earlier
  selection, a cropped Level 1b) the wrong samples are dropped. The size check throws only when the grid is longer
  than the mask. (b) With microwindows in sample index and a `SpectralDomain` that has no sample index, the
  result is an empty list instead of an error.
- Suggested fix (small): index the mask with `sample_index() - 1` when the grid has one; throw in (b).
- Verified: `p2_misc.py` D3: full grid keeps samples [1, 3, 4, 5, 6]; applying the same window to that result
  keeps [1, 4, 5, 6] (sample 3 dropped). D2: `[]` without sample index, `[1, 2, 3, 4]` with.

### I17 IlsTable extrapolates: negative response beyond the table, and different behaviour below the first and above the last wavenumber

- Where: `lib/Implementation/ils_table.cc:150-155` (`OUT_OF_RANGE_EXTRAPOLATE`), `:178-200`.
- Severity: low
- Kind: correctness, robustness
- What: outside the tabulated `delta_lambda` range the response is extrapolated linearly, which becomes negative.
  For a line centre below the first tabulated wavenumber the two first rows are extrapolated; above the last
  the last row is used unchanged. By reading: the sizes of `Wavenumber`, `Delta_lambda` and `Response` are not
  checked against each other, and an empty table dereferences `end()`.
- Suggested fix (small): zero response outside the table; clamp at both ends (or extrapolate at both); check sizes
  in the constructor.
- Verified: `p4_misc.py` F: table wavenumbers [100, 200], peak responses [1, 3]: centre 50 gives 0, centre 0
  gives -1, centre -100 gives -3, centre 250 gives 3; 3 units beyond the `delta_lambda` table the response is -4.

### I18 ProblemState::parameters_different does not see a change in an element that is or becomes NaN

- Where: `lib/Interface/problem_state.cc:18-43`.
- Severity: low
- Kind: robustness
- What: the comparison `abs((X(i) - x(i)) / X(i)) > tol` is false when either value is NaN. If the only elements
  that change are NaN before or after, the new parameters are ignored: the problem keeps the old point and its
  cached cost. The tolerance 1e-17 is below the spacing of doubles, so the test is `!=` in effect; the comment
  suggests more. (`StateVector::update_state` rejects NaN, so a problem on a forward model throws later; the test
  problems and `FmNLLSProblem`'s a priori part don't.)
- Suggested fix (small): `different = !(X(i) == x(i))` for each element, which is true for NaN, and drop the
  tolerance.
- Verified: `p7_solver.cc nan_param`: `set (1,1,1): cost 20.84; then set (NaN,1,1): parameters() = 1 1 1 cost
  20.84`; `new problem, first set (1,NaN,1): cost nan; then set (1,5,1): parameters() = 1 nan 1 cost nan`.

### I19 A solver that can't take any step reports SUCCESS, and a stalled GSL solver leaves the problem at a rejected point

- Where: `lib/Implementation/nlls_solver_lm.cc:589-593`; `nlls_solver_gsl_sm.cc:100-131`;
  `nlls_solver_gsl.cc:104-146`.
- Severity: low
- Kind: api
- What: with a Jacobian that points the wrong way (or a noisy model) every trial step is rejected and the trust
  region shrinks until the step is below the step tolerance, which both `NLLSSolverLM` and `NLLSSolverGSLSM` report
  as `SUCCESS` at the starting point. `NLLSSolverGSL` reports `STALLED`, but the problem is left at the last
  rejected trial point, which is also recorded as the last accepted point with a higher cost than the start.
- Suggested fix (small): `STALLED` when the step test passes on a rejected step and no step was ever accepted;
  after GSL stops, set the problem to GSL's own position (`s->x`) before recording.
- Verified: `p7_solver.cc` (residual x - 1 with the Jacobian's sign reversed, start 0, cost 0.625): `lm_stall`:
  `status SUCCESS problem x 0 cost 0.625`, one accepted point; `sm_stall`: `status SUCCESS x -7.5e-34`;
  `gsl_stall`: `status STALLED problem x -2.86e-06 cost 0.625003576`, `accepted[1] x -2.86e-06 cost 0.625003576`.

### I20 A 45 KB test file that is not compiled

- Where: `lib/Implementation/nlls_solver_gsl_sm_helical_valley.cc` (tracked by git, not in any `CMakeLists.txt`).
- Severity: low
- Kind: dead code, tests
- What: beside `nlls_solver_gsl_sm_helical_valley_test.cc` (6 cases, compiled) there is a file of the same name
  without `_test`: 15 Boost test cases in a suite named `nlls_solver_gsl_sm_freudenstein_roth_b`, among them
  `powell_singular_multiple`, `bard_ml` and `meyer_ml`. It is the only `.cc` of `lib/Interface` and
  `lib/Implementation` that no CMake list names.
- Suggested fix (small): check whether its last cases (the multiple start points, the two maximum likelihood
  problems with this solver) are covered by the per-problem test files, move what isn't, delete the file.
- Verified: a loop over every `.cc` of the two directories against the two `CMakeLists.txt`; `git ls-files`
  lists it; `grep -c BOOST_AUTO_TEST_CASE` gives 15.

### I21 ErrorAnalysis: an atmosphere argument that is never used, and a check on the wrong array

- Where: `lib/Implementation/error_analysis.cc:27, 45` (`atm`), `:272-283` (`chisq_measure_norm`), `:88-105`
  and `:136-161` (`signal_level`, `noise_level`), `:216-226`.
- Severity: low
- Kind: api, dead code, docs
- What (by reading): `atm` is cast to `AtmosphereStandard` and stored, and nothing reads it; the constructor's
  comment says the class "will *fail*" for another atmosphere, which is no longer so. `chisq_measure_norm(Residual,
  ...)` tests `residual().rows() == 0`, the retrieval's residual (which evaluates the model if it isn't cached),
  where it means its argument, so an empty argument divides by zero rows. `signal_level` averages what there is for
  fewer than ten samples, `noise_level` returns 0. `residual_mean_sq` returns the root of the mean square.
  Radiances are sorted with `std::sort` with no guard against NaN (also `Level1b::signal`).
- Suggested fix (small): drop the argument at the 2.0 break (or keep it with a comment for the derived class);
  test `Residual.rows()`; make the two level functions agree.
- Verified: by reading; `grep -n "atm" error_analysis.cc` finds only the two initializers.

### I22 FdForwardModel: a negative perturbation gives a zero Jacobian column, and an exception leaves the state perturbed

- Where: `lib/Implementation/fd_forward_model.cc:26, 65-84, 88`.
- Severity: low
- Kind: robustness
- What (by reading): `if(perturb(sv_idx) > 0.0) ... else jacobian = 0`: the comment speaks of a perturbation of
  0, the test also catches negative ones, which could be a backward difference or an error. The state vector is
  set back only after the loop, so an exception from the forward model inside it leaves the last perturbed state
  in place. `perturb(Perturbation)` shares the caller's array (see Themes).
- Suggested fix (small): test `!= 0`; restore the state in a guard object's destructor; copy the array.
- Verified: by reading.

### I23 OSS forward model: Jacobian columns assume the state vector's order, and one process has one OSS (suspected)

- Where: `lib/Implementation/oss_forward_model.cc:18-43` (`fill_jacobian`); `oss_interface.cc:69-83`.
- Severity: low (suspected; OSS is not in the probe build, so nothing here was run and its tests did not run
  either)
- Kind: correctness, robustness
- What (by reading): with a quantity attached to a state vector, `fill_jacobian` fills the columns
  `First_col ... First_col + n - 1` with `dy/dq * dq/dx_col` and sets each to zero first. The columns are
  counted in the order temperature, skin temperature, gases, emissivity, reflectivity of the retrieval flags. If
  the state vector holds the same elements in another order, or an element changes two quantities, the columns are
  zero or incomplete without a message; only the total count is checked. Summing `dy/dq * dq/dx` over all
  quantities for every column would need no order. Separately, `OssMasters::init` releases "an earlier
  initialization (another OssMasters')": a second OSS forward model in a process takes the Fortran state away from
  the first, which then computes with the second's channels and gases; nothing records which object owns the
  state.
- Suggested fix (medium): accumulate over all columns; keep a static pointer to the initialized `OssMasters` and
  throw (or initialize again) when another one runs.
- Verified: suspected.

### I24 Smaller points, each checked as stated

- Where and what:
  1. `empirical_orthogonal_function.h:73-76, 137`: `sub_state_identifier` of an EOF built from a waveform is
     always `eof_<order>_1`, because that constructor never sets `spec_index_`. Verified, `p3_misc.py` I: band
     "Band 2" gives `eof_1_1`. Two EOFs of the same order in different bands get the same identifier.
  2. `solar_continuum_polynomial.cc:43`: `Param.units.is_commensurate(...)` is evaluated and thrown away.
     Verified, `p2_misc.py` C: constructed with units "K" without error.
  3. `uniform_spectrum_sampling.h:14-20` says the points are exact multiples of the spacing; they start at the
     first low resolution point minus the extension. Verified, `p2_misc.py` E1: `[2399.983 2399.993 2400.003
     ...]` for a spacing of 0.01. The only test uses points that are multiples.
  4. `ils_gaussian.h/.cc`: the parameter `a` is undocumented and `gamma = a / sqrt(2)`, so `a` is twice the
     standard deviation; the old Fortran quoted in the header uses the half width at half maximum. Verified,
     `p4_misc.py` H: a = 2 gives sigma 1.0000, HWHM 1.1774, integral 1.0.
  5. `radiance_scaling_sv_fit.cc:51`: the state vector name is built with `lexical_cast<std::string>(double)`:
     `Slope, Ref: 0.77000000000000002 micron`, and under a locale with a decimal comma (after Python's
     `locale.setlocale(LC_ALL, "")`) `0,77000000000000002`. Verified, `p9_l1b.py locale` in both locales. The
     GFIT solar file reads the same in both.
  6. `forward_model_with_cloud_handling.cc:61-80`: if the cloudy run throws, `do_cloud` stays true; `dcloud(i)` is
     indexed with the clear spectrum's size without a check; the log text is "Sensor index1"; the doc comment of
     `set_do_cloud` ends in the middle of a sentence ("you can do the exact same thing by"). In the header (line
     75-82) `CloudFractionFromState::cloud_fraction(Cf)` writes the coefficient without telling the class's
     observers. By reading.
  7. `solar_reference_spectrum.cc:46-56`: takes a `SolarDopplerShift` and uses only its distance, never
     `doppler_stretch` (the sibling `SolarAbsorptionAndContinuum` applies it); `print` shows nothing of the
     object. `solar_absorption_table.cc:73`, `solar_continuum_table.cc:57` and this class extrapolate linearly
     outside their tables (the default of `LinearInterpolate`). By reading; the first is a question for the
     maintainer, not a certain bug.
  8. `fluorescence_effect.cc:47`: the atmosphere is cast to `AtmosphereStandard` without a check, and a null
     result is dereferenced in `apply_effect`; `Coeff` needs two elements and its size isn't checked. By reading.
  9. `nonuniform_spectrum_sampling.cc:118-122`: `(*i).first` with `i == res.end()` when a grid point lies above
     all interpolated points or the list is empty. By reading; harmless with libstdc++'s map in practice, undefined
     by the standard.
  10. `chisq_convergence.h:351`: `max_iteration_` is declared `double` with the tolerances. `connor_convergence.cc`
      `print` leaves out `max_divergence` and `max_chisq`; `evaluate_quality` reports "all bands ok" when no band
      has samples. `convergence_check.h:49-56`: `FitStatistic::to_stream` changes the caller's stream precision
      for good. By reading.
  11. `output.h:17-56`: `LevelPad` and `LevelPad2` write `Range(0, t.rows() - 1)` without checking that the data
      fits the full size, and `LevelPad2` uses `rows()` for both dimensions. By reading.
  12. `level_1b_sample_coefficient.h`: the class comment's formula is "x*(coeff[0]^0) + ..."; the code evaluates a
      polynomial in x. `solar_doppler_shift_polynomial.cc`: the comment "noon January 1 set to 1" does not match
      the code (it gives 2.0); the numbers are right (see Not findings), and line 121 checks a solar zenith angle
      against -90 to 90, with a message that doesn't name the value (`p3_misc.py` M: 95 degrees gives "Out of
      range error in file ... at line 121").
- Severity: low
- Kind: api, docs, robustness
- Suggested fix: small, each in its place.

## Themes

1. "No Jacobian on the input" is read as "no Jacobian wanted" (I1: five places; the two spectrum effects are the
   pattern to follow). Related: a Jacobian that exists is cut deliberately (I4: two classes) or not carried
   through an interface that takes plain arrays (I5, `Ils::apply_ils` takes the high resolution wavenumbers as
   `Array<double, 1>`).
2. Constructors and setters keep a reference to the caller's array instead of a copy. Seen in
   `DispersionPolynomial` (`variable_values_(Var_values)`), `EmpiricalOrthogonalFunction` (`eof_(Eof_waveform)`),
   `SpectralWindowRange` (`range_`, the mask rows), `RadianceScaling*` constructors, `Level1bScaleRadiance`,
   `SpectrallyResolvedNoise::set_noise_coefficients`, `FdForwardModel` (`perturb`), `CostMinimizerGSL`
   (`Initial_step_size`), and returned caches (`Level1bCache::radiance`, `StokesCoefficientImpBase`). Verified for
   two: `p4_misc.py` K, the caller zeroes its array after construction and `DispersionPolynomial`'s pixel grid
   becomes all 13000; J, `RadianceScalingSvFit` before a state vector is attached scales by the caller's changed
   value while `coefficient` still shows the old one. From Python the memory stays alive (`p5_alias.py`), so this
   is a surprise, not a crash. `NLLSProblemScaled`, `FmNLLSProblem`, `MaxAPosteriori` copy; the rule could be "copy
   in constructors" everywhere (plan it with the same sweep on the atmosphere side).
3. Tests at the one convenient point: the a priori (I6), three bands (I15), a uniform grid (I3, I24.3), ascending
   grids (I9), a radiance that already has a Jacobian (I1), a full detector grid (I16), the starting point being
   the NaN (I2). A second case per test, chosen to break the symmetry, would have caught each.
4. Solver bookkeeping differs per solver: what `max_cost_function_calls` means (ignored in I11, not checked
   inside `iterate()` in I2), whether `P->message()` is read (not in `NLLSSolverGSL`), what "accepted point" means
   (I11, I19), what status a run without progress gets (I19), who owns the GSL workspace (I12). One paragraph in
   `iterative_solver.h` that fixes these, and one test that runs every solver on the same odd problems (n < p,
   NaN at the start, NaN at a trial point, wrong Jacobian, zero Jacobian, limit of one call), would align them.
5. Quantities with units reduced to `.value` or converted as positions: I5, I8, I10; by reading also
   `DispersionFit::fit` (all its `DoubleWithUnit` arguments are used through `.value`, and
   `aband_solar_line_width.value` is used as a variance) and `ApplyInstrumentUnits` / `Level1bScaleRadiance`,
   which scale the radiance and leave the uncertainty as it was (the latter pinned by
   `level_1b_scale_radiance_test.cc:25`, so perhaps intended: worth a sentence in the class comment).

## Not findings

- `IlsGrating`: the Jacobian by the dispersion agrees with finite differences (7e-08, 1.9e-07, `p2_misc.py` A);
  EOF, radiance scale and slope columns agree to 1e-10 when the radiance has a Jacobian (`p1_inst_jac.py`).
- `IlsInstrument` with corrections does not change the caller's high resolution spectrum (`SpectralRange`'s
  assignment copies).
- Arrays passed from numpy to constructors are kept alive by the wrapper: no dangling memory after the Python
  array goes out of scope (`p5_alias.py`).
- `SolarDopplerShiftPolynomial`: distance and velocity at 2010-01-01, 2010-01-03 and 2010-07-06 are consistent
  with perihelion and aphelion (0.983313 AU, 1.0167 AU, sign change of the velocity within hours of perihelion;
  `p3_misc.py` L). Only the comment is off.
- `SolarAbsorptionGfitFile`: reads the line list the same under a locale with a decimal comma (`p9_l1b.py locale`),
  and a grid uniform in wavelength gives the same values as the same points in wavenumbers (`p10_gfit.py`).
- `ForwardModelSpectralGrid` handles a band with no samples; `interpolate_spectrum` throws outside the range
  instead of extrapolating.
- `SubStateVectorArray::update_sub_state` restores the old state when the hook throws.
- `NLLSProblemScaled`'s scale and unscale round trip did not perturb the parameters in the cases run, and
  `ConnorSolverMAP` needs one model evaluation per trial point, no more (17 evaluations for 6 iterations and 10
  diverged steps, `p7_solver.cc connor_diverge`): the saved `ModelState` is reused as intended.
- `ConnorSolverMAP` and `NLLSSolverLM` end with `ERROR` for a NaN or infinity at the starting point (their
  tests cover it); an infinite residual at a trial point is handled by `NLLSSolverLM`.
- `Output::write` removes the partial file when a data source throws, and a directory that doesn't exist gives an
  exception with the file name (`p8_output.cc` 3).
- `ProblemState` with NaN in an element among others that change: the change is seen (an earlier version of the
  case `nan_param` of `p7_solver.cc`: after (1,1,1), setting (NaN,2,2) gave parameters `[nan 2 2]`); only the case
  of I18 is missed.
- `Unit("0.5 m")` fails to parse in every locale: not a locale effect.

Worth keeping as they are: the `ProblemState` / `ModelState` / `NLLSProblemState` split with `parameters()` as
the single place that invalidates; `NLLSMaxAPosteriori` sharing one model evaluation between residual and
Jacobian; `HdfFileGenerating`'s `.generating` protocol; the zoo of test problems run through each solver; the
exception texts that give both sizes; the size checks in front of the OSS Fortran.

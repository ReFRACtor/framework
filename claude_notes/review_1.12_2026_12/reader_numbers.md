# Review of `maintain_1.12`: the changes that alter numbers

Nothing in my area is a wrong port: every library file touched by `d1aa5e3a`, the Raman fix, row 24 and rows 36/38 matches `develop_2_0` apart from the meant differences. I found no high-severity problem. There is one medium finding (the Doppler part of row 31 changes no radiance Jacobian, and the release note says it does) and several low ones, mostly release-note wording and siblings left open on both branches.

I ran nothing: no build, no test, no script. Everything below is from reading code and diffs; "checked" means read in the 1.12 tree and compared with `git show develop_2_0:<path>`.

## What I read

**In full**
- `d1aa5e3a`: every library hunk and every test hunk.
- The surrounding functions in the 1.12 tree: `atmosphere_standard.cc` (the cache functions), `atmosphere_legacy.{h,cc}` (`fill_cache`), `temperature_level.cc`, `temperature_offset.{h,cc}`, `temperature_level_offset.h`, `temperature_met.h`, `linear_interpolate.h`, `ground_piecewise.cc`, `model_measure.cc`, `max_a_posteriori.cc`, `optical_properties_imp_base.cc`, `optical_properties_init_base.cc`, `pca_rt.cc` (the bin functions), `vlidort_rt_driver.cc` (both phase function setups and the slot tables), `state_mapping_gaussian.cc`, `fd_forward_model.cc`, `level_1b_average.cc`, `scattering_moment_interpolator.h`, `forward_model_with_cloud_handling.{h,cc}`, `cloud_3d_effect.cc`, `fluorescence_effect.{h,cc}`, `ground_coxmunk.cc`, `dispersion_polynomial.{h,cc}`, `instrument_doppler.cc`, `raman_sioris.{h,cc,i}`, `sub_state_vector_array.h`, the `AutoDerivativeRef` and `ArrayAd` parts used.
- `58cd57cf`: `raman_sioris.*`, `python/test/raman_sioris_test.py`, the release-note hunk.
- `f951001b`: `solar_absorption_gfit_file.cc`, `_f.F90`, `_test.cc`.
- `c7bcddee`: `connor_solver.h`, its test, `creator/ground.py`, `factory_creator_test.py`.
- `815b6809`: `dispersion_fit.cc` and its test (row 127).
- `RELEASE_NOTES_1.12.md`, whole.
- refractor-muses source: `muses_raman.py`, the Raman, temperature, pressure, ground, RT and forward-model parts of `refractor_fm_object_creator.py`, `omi_fm_object_creator.py`, `tropomi_fm_object_creator.py`.

**Skimmed**
- `ils_instrument.cc`, `standard_forward_model.cc`, `model_measure_standard.cc`, `spurr_rt.cc`, `l_rad_rt.cc` (what they do with the wavenumber, the Jacobian, `skip_jacobian`).
- `config_common.lua` (dispersion fit, albedo from signal, instrument doppler).
- The 2.0 fix commits' stat lists, to see that no file was left out.

**Not opened**
- The rest of `f951001b`, `c7bcddee`, `58cd57cf` and `815b6809`.
- `claude_notes/`.
- The VLIDORT Fortran beyond a grep.

## Findings

### 1. Medium: the Doppler half of row 31 changes no radiance Jacobian, and the release note says it does
- **Where:** `lib/Implementation/instrument_doppler.cc:75-94`; `lib/Implementation/ils_instrument.cc:96-99`; `RELEASE_NOTES_1.12.md`, "Jacobians that were wrong: … the Raman and Doppler effects for a spectrum that has no Jacobian yet (31)".
- **What happens:** the fix makes the spectrum's `SpectralDomain` carry d(wn)/d(velocity). `IlsInstrument::apply_instrument_model` then builds its high-resolution domain from `spectral_domain().data()` or `convert_wave()`, values only. A grep of `lib` for readers of a domain's `data_ad()` finds only pixel-grid users. So with an `InstrumentDoppler` in the state vector (the Lua creator `ConfigCommon.instrument_doppler` has retrieval flags), the radiance Jacobian column for the velocity is zero before and after the port.
- **Test:** `instrument_doppler_test.py::test_doppler_jacobian_without_input_jacobian` checks the domain's Jacobian only, so it passes without showing any radiance derivative.
- **2.0:** the same (`ils_instrument.cc:94-97` there).
- **Suggested fix for 1.12:** take "and Doppler" out of the "Jacobians that were wrong" line, or say "the spectral domain keeps the derivative". Add under Known problems that the radiance has no derivative with respect to an `InstrumentDoppler` velocity. The real fix (the ILS using the domain's derivative) is too large for the maintenance branch; it is a 2.0 bug-list row.

### 2. Low: `radiance(…, skip_jacobian=true)` now returns a Jacobian when a Raman or Doppler effect is in the state vector
- **Where:** `lib/RadiativeTransfer/raman_sioris.cc:305-319`, `instrument_doppler.cc:88-94`.
- **What happens:** the RT returns a spectrum without a Jacobian. The old by-value copy threw the effect's derivative away. Now the spectrum gets an n-column Jacobian (only the scale factor's column nonzero), and `ils_instrument.cc:111` takes the slower `apply_ils` with derivatives. Values are unchanged. `FluorescenceEffect` already behaved this way.
- **Who is affected:** `FdForwardModel` (each perturbed run) and any Python caller of `radiance(i, True)`. `ModelMeasureStandard` always asks for the Jacobian, so retrievals are not. refractor-muses' `MusesRaman` goes through the same `apply_raman_effect`.
- **2.0:** the same.
- **Suggested fix:** one line in the release notes; no code change.

### 3. Low: release-note points in my area
- **Row 29, refractor-muses.** The note says only "`MusesRaman` has its own temperatures and doesn't change". refractor-muses' default (`match_py_retrieve=False`, `omi_fm_object_creator.py:406`, `tropomi_fm_object_creator.py:431`) is the plain `rf.RamanSiorisEffect`. That path does not change either, for a different reason: refractor-muses always runs `ForwardModelWithCloudHandling` over a `PressureWithCloudHandling` (`refractor_fm_object_creator.py:563-608, 1062-1077`), whose `do_cloud()` notifies the pressure's observers before every clear and every cloudy run, so the layer temperatures were already current. Suggest saying both.
- **Row 169.** "Results change where the optical properties or the ground vary with wavenumber" is not quite right. `PCARt` passes each point's optical properties explicitly (`pca_opt[grid_idx]`), so the truncated wavenumber reached only `ground()->surface_parameter(Wn, …)` and, with thermal emission on, the two blackbody terms (`spurr_rt.cc:225-230, 305-311`). Suggest "the ground or the thermal emission". For size: the shift was under 1 cm⁻¹, about 0.011 nm at 330 nm and about 0.5 nm at 2.3 µm; my estimate for Planck at 1000 cm⁻¹ and 280 K is about 0.2%.
- **Row 127.** refractor-muses does not use `DispersionFit` (no hit in its source). The only user is Lua's `ConfigCommon.dispersion_polynomial_fitted` (`config_common.lua:1048-1073`). The note is right; the change does not reach refractor-muses.
- **Not said in the notes:**
  - `GroundPiecewise` now throws when the mapped size differs from the number of spectral points (192). With the linear mapping, fewer values than points used to be accepted silently, and more values read past the points.
  - The signal-level creators now throw for a solar distance whose unit does not convert to metres (36).
  - `FdForwardModel::radiance` used to leave the state vector at the last perturbed state (121).
  - `StateMappingGaussian` with pressure derivatives used to throw (217).

### 4. Low: siblings of the fixed patterns left on both branches (pre-existing, not regressions)
- **`Cloud3dEffect::apply_effect`** (`cloud_3d_effect.cc:39-47`) has the row 31 pattern: a by-value `ArrayAd` of a Jacobian-less spectrum, then an element assignment of a value with a gradient. By reading, that throws "Size of gradient in AutoDerivative doesn't match…" for `radiance(…, true)`, or under `FdForwardModel`, with a `Cloud3dEffect` in the state vector. Suspected, not run.
- **`DispersionPolynomial::dispersion_offset()` / `dispersion_spacing()`** (`dispersion_polynomial.h:42,49`) return the retrieval view. With a `StateMappingAtIndexes` that retrieves one coefficient, `dispersion_spacing()` reads `coeff(1)` past the end. Nothing in framework calls them and they are not in the `.i`.
- **`FluorescenceEffect`'s `…_uncertainty()`** stay in retrieval space under a non-linear mapping.
- **Fluorescence test:** `fluorescence_effect/log_mapping` compares values only (zero Jacobian columns), so the Jacobian under a mapping is untested.

### 5. Low: test gaps
- **Row 169:** `pca_rt/full_calculation_exact_wavenumber` exercises the two "full" loops only (12 points, 11 bins). The same one-line fix in the two-stream + first-order loops (`pca_rt.cc:291, 389`) has no test that would fail if reverted.
- **Row 127:** the new case tests the empty window (it does fail on the old code). `dispersion_fit/basic` has a 2e-6 absolute tolerance, so no test pins a changed fit value.
- **Row 86:** the absolute tolerance is 5e-9, with a comment that Q differs from the finite difference by up to 4e-9 "which isn't explained yet". The fix is right, but Q's Jacobian is verified only to that level.

### 6. Outside my area, for the reader who has it
- `f951001b` leaves the `serialize` templates in `fd_forward_model.cc` and `solar_doppler_shift_distance_velocity.cc` outside `#ifdef FP_HAVE_BOOST_SERIALIZATION`, unlike the rest of 1.12's convention. `generic_object_map.cc` and `director_example.cc` already did the same.
- The release note's "Nothing in the framework uses these copies" (`clone()`): `Level1bCache`'s explicit constructor calls `SampleGrid::clone()` (`level_1b_cache.cc:94`). The values of that copy are right; the mapping is lost.

## The Raman fix (row 29) on its merits

It is correct and small, and identical to 2.0's working tree.

- **Cost:** one `temperature()` call per layer in each `apply_effect`, negligible beside the optical properties over the Raman grid.
- **`const`/`mutable`:** `compute_temp_layers` became `const` and writes `temperature_layers_`, which was already `mutable`. No signature visible to SWIG changed.
- **Python subclasses:** `MusesRaman` overrides `apply_effect` and calls `apply_raman_effect` with its own temperatures, so the new line never runs for it.
- **Leftover:** `notify_update(const Pressure&)` still computes the layers, now redundantly, and still in a half-updated state when the pressure precedes the temperature in the state vector. Harmless since `apply_effect` recomputes; it can go in 2.0.
- **Tests:** both new Python tests compare against a freshly built effect at rel 1e-12 and fail on the old code.

## Mathematics checked by hand

| Row | Result |
|---|---|
| 85 | Right. With nodes carrying dp_i/dx, `y0 + (y1−y0)/(x1−x0)·(x−x0)` at x = x_i gives exactly grad(y_i), whichever interval `lower_bound` picks; at a fixed pressure it gives the correct nonzero derivative. `TemperatureMet` keeps fixed levels (`met->pressure_levels()`). |
| 86 | Right. Greek = sign·src, so (dGreek/dx)/Greek = (dsrc/dx)/src; the old code multiplied by the sign once more. The floored (1,1) element is handled. |
| 31, Raman | Right. new = v·(r·s+1); the Jacobian is J·(r·s+1) + v·r·∇s, with the value updated afterwards; `resize_number_variable` zeroes the new Jacobian. |
| 112 | Right. WᵀW with W = (K−K_m)/√Se; A = S_post·WᵀW = I − S_post·Sa⁻¹, which the new test checks. For a constant measurement only round-off changes. |
| 24 | Right. Fortran point iv is at fzero_f + iv·grid; with fzero_f = fzero − grid that is fzero + (iv−1)·grid, the C++ `spts_grid`. The expected file is from long before the fix and now agrees to 1e-10, which confirms it independently. |
| 127 | Right. `[lower_bound, upper_bound − 1]`. |
| 83 | Right. nummom + 1 rows, zero-filled past the table. |
| 217 | Right. nvar is the larger of the coefficients' and the pressure's count. |
| 117/122 | Right. The cloud fraction setter maps through `retrieval_state`. |
| 162, 39, 121, 215 | Right. |
| 36 | Right. The distance is converted through its unit; `SolarDopplerShiftPolynomial` gives `OldConstant::AU`. Lua's `albedo_from_signal_level` already used AU correctly. |
| 38 | Right. |

## Themes

- **The fixes are local and faithful.** For a maintenance branch nothing here is too big. The largest are the Doppler rewrite (a new `SpectralDomain` instead of in-place change) and the new protected virtual `TemperatureOffset::pressure_profile_ad()`; both are contained.
- **What is left is the same on both branches:** places where the "apply the mapping" and "keep the derivative" sweeps stopped at the classes that were found (findings 1 and 4).

## Not findings

- **Row 162, "set last":** a throw after an earlier success could in principle leave `total_phase_function_moments_` with new contents under old keys. The only throw after the write is the first-moment check, which does not depend on the sizes, so it cannot differ between calls.
- **Row 162, `clear_phase_function_caches()` emptying the per-particle moments:** every `initialize` goes through a helper (`AerosolPhaseFunctionPassThruHelper` for moments given directly), so no input is stored there. The caches are not serialized.
- **Row 85, mixed gradient sizes:** the interpolation now combines pressure and temperature gradients at construction. With mismatched nonzero sizes the old code had the same mismatch at evaluation, so there is no new exposure.
- **Row 85 siblings:** `AbsorberVmrScaled` is used only by `AbsorberVmrMet` (fixed met levels); `AbsorberVmrLevel` already used the pressure with derivatives.
- **Row 85 in refractor-muses:** its `PressureSigma` is not in the state vector, so nothing changes there.
- **Row 39, performance:** `check_cache_sensor` clears only on a change of sensor, as `fill_cache` already did on the next miss.
- **Row 191:** the Python creator uses the `ArrayWithUnit` constructor and Lua's `create` the string one; both always honoured the mapping. Only direct callers of the `Unit` overload change.
- **Row 117/122 in refractor-muses:** it passes the linear mapping to `CloudFractionFromState` and the Raman effects, so nothing changes.
- **`Cloud3dEffect::clone`:** it becomes correct with the fix (mapped values given to `init`, which maps back).
- **`mapped_state()(0)` on a temporary:** the `AutoDerivativeRef` to `AutoDerivative` conversion copies the gradient.
- **Row 169 snapshot:** the file 2.0's commit changed belongs to a 2.0-only test.
- **Row 29 test fixture:** `lambertian_objects` is function-scoped, so `remove_observer` in the new test does not leak into other tests.
- **Row 38:** the initializer order differs from the declaration order, but the initializers are independent.

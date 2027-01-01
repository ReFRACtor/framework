# The first cheap bug-hunt round (Phase FB), 2027-01-01

Ruled by the maintainer on 2027-01-01, before Phase F4: the parts never run as a step. Finding only: a list with recommended fixes for the
maintainer at the end, then the fixes. Kit: `script/bug_hunt/` (from cxx-python-skeleton's, rewritten for SWIG), results in
`../framework-build/bug_hunt/` (not in git).

## Where it stands (update this first when stopping)

* Cores on frenchpeas, agreed with the other sessions: geocal 0-2, framework 3-8, MAIA 9-11, one heavy job each.
* **All runs are finished (11:02).** The findings are rows 328 to 336 of the progress log's bug list, given to the maintainer on 2027-01-01,
  waiting for the ruling; then the fixes, then F4's rehearsal on a throwaway branch.
* Uncommitted in the tree: `filtering_fstream.h` (`imbue(std::locale::classic())`), the trial fix of 330; it needs its test first.

## Findings so far

1. `GroundLambertian::state_vector_name_i` (and siblings to check) with an index out of range from Python ends the process (Debug: libstdc++'s
   assertion; Release: a wrong read).
2. C++ global locale with a decimal comma: `IfstreamCs` misreads every text data file (`ils_gaussian` then allocated 26 GB from a misread size).
   Trial fix in `filtering_fstream.h`: then only printed text differs, and 3 and 4.
3. The same: `LsiRt`'s configuration file (`lsi_rt.cc`, its own line streams): "missing or malformed".
4. The same: `ConnorSolver`'s saved test data is written with the comma and can't be read back.
   The C locale alone (what Python's `locale.setlocale` changes): no library problem in the C++ suites.
5. `86cf2fad`, `connor_cost_function/all_pixels` (long test): besides the change recorded, columns 24 to 31 (aerosol) of the expected Jacobian moved at
   rows 1146 to 1152 by up to 22% of the column's maximum (column 31, row 1149: -7.74e15 to -2.40e15). Checked with the two files. The absolute
   tolerance, 1e20, can't see those columns (at most 2.5e17). Perhaps an LSI bin boundary (bug 124's kind), perhaps a regression. To settle: the
   case with `9176c78e` and `72d36e60` undone and the old fixtures, compared column by column; then only the fixture's CO2. The test needs a
   tolerance per column.
6. Audit of changed expectations (140 commits, two readers): no regression hidden otherwise. Small: no test sets a Python list or dict on a Lua table
   (lost with `fd2032c1`); no retrieval test solves more than one band (`7c40101f`); `serialized_configuration_fixture_test.cc`'s CO2 tolerance of
   2e-3 % is stale since `3c25237c`; the log and two commit messages name the tropopause fix for the 1e-5 change of CO2, `Time::frac_year` (bug 270)
   made it; the release note's 2.3e-4 for the a priori VMRs is 1.5e-3 for another gas.
7. valgrind: LIDORT structures with members never set, printed (`Lidort_Fixed_Chapman::print`) or saved (`brdf_linsup_outputs_f_write`).
8. Static tools: mypy (`--check-untyped-defs`) and shellcheck, no defect; `test/offline/chapman_boa/build_cf.sh` has no `#!` line.

`None` for a reference still crashes (bug 33, F5 step 5); the probe leaves it out.

## Added 2027-01-01 about 09:55

- **VLIDORT, surface Jacobian with one layer (real, measured).** `thirdparty/vlidort-2.8/.../vlidort_ls_wfsurface.f90`:
  `N` is the surface layer's index, but the copy for one layer (`DO N = 1, NTOTAL`, lines 514 and 676, and 1133 in
  the telescoped solution) uses it as its counter inside the loop over the surface parameters. From the second
  parameter on `K_REAL(N)`, `LCON(K,N)`, `T_DELT_EIGEN(K,N)` are another layer's. Measured with
  `script/bug_hunt/vlidort_single_layer_surface_jacobian.cc` (Ross-Li, three parameters), against centered
  differences: optical depth 0.01: 0.008%; 0.1: 0.7%; 1: 112 to 144% (parameter 2), 12% (parameter 3); two layers and
  the first parameter: exact. Found by valgrind in `ross_li_vlidort/surface_jacobian_fd`, which passes because its
  optical depth is 2e-6. LIDORT's twin and both surface-leaving routines copy after their loop: right.
  `maintain_1.12` has the same lines. Fix: another counter in the three loops; the test is this comparison.
- valgrind, others: `raman_sioris`, `radiance_scaling_sv_fit`, `radiance_scaling_sv_muses_fit`: the tests' own state
  arrays aren't filled (heap allocation in the test method). `output_hdf_iteration/bigger_iterations`: library,
  `OutputHdfIterationHelper::add_iteration`: when a later iteration's array is bigger, the earlier iterations' new
  elements are written to the file uninitialised (when smaller they are set to 0). `lidort_driver_lambertian_thermal`:
  a local of `BRDF_LIN_MAINMASTER` written by the output supplement. `cost_minimizer_gsl/solve_frees_its_memory`:
  no leak (memcheck: 0 bytes lost), valgrind's `mallinfo` counts differently.
- Python suite with the C locale's decimal comma: 2771 passed, 22 failed, all the system's error text in German
  (`shelve_xml_bin_test.py`); no number misread.

### The argument probe's calls that end the process (59 functions, 299 calls; `typed_compare.txt`), read in the code

- An index from Python used without a check, in both builds (an abort or a wrong value): `state_vector_name_i` of
  `AbsorberVmrLevel`, `GroundLambertian`, `GroundLambertianPiecewise`, `GroundEmissivityPiecewise`,
  `GroundEmissivityPolynomial`, `GroundRossLi`; `GroundCoxmunk::refractive_index` and `surface_parameter` (also of
  `GroundCoxmunkPlusLambertian`); `LsiRt::stokes`, `stokes_and_jacobian`, `correction_only` (`calc_correction` uses
  `Sensor_index` at line 342 before any check, where `RadiativeTransferFixedStokesCoefficient` has a `range_check`),
  `LRadRtFixedStokesCoefficient`'s `stokes*`; `AbsorberAbsco::integrand` (species is checked, sensor isn't);
  `StandardForwardModel.speceff_size2`/`speceff_val` (`.i`); `TwostreamBrdfDriver::do_kparams_derivs`.
- Empty arrays or zero moments: `AtmosphereStandard::phase_function_moments_wrt_rt`/`_wrt_state_vector` (explicit
  `nummom`, `numscat` of 0 or beyond what the aerosol has), `OpticalProperties::initialize` (size check is after the
  use), `DispersionPolynomial()` without coefficients, `RadianceScalingSvFit`/`SvMusesFit::apply_correction` with an
  empty pixel list (Release: a segmentation fault), `SimpleFixedSpectrumSampling::print` with a one-point grid (reads the second
  point), `StateMappingGaussian::total_optical_depth`, `LRadDriver`/`TwostreamRtDriver::setup_linear_inputs`.
- `None` inside a Python list of objects: the nine constructors or setters that take a `vector<shared_ptr>` (the
  rest of bug 33, which covered single pointers).
- An empty `bool` array given to the LIDORT, VLIDORT and BRDF settings: Debug aborts, Release ignores it.
- `Brdf_Lin_Sup_Masters.run(True, 1000000)`: a number of moments beyond LIDORT's maximum isn't refused.

### `connor_cost_function/all_pixels`, rows 1146 to 1152 (`86cf2fad`)

Not a regression: in columns 24 to 31 the **old** expected values have a spike at rows 1147 to 1151 (column 30:
1.4e15, 3.0e15, 9.1e15, 1.11e16, 9.9e15, 6.2e15) where the new ones run smoothly through (1.4, 1.9, 2.3, 3.5, 5.5,
6.0e15). CO2 changed by 1 +- 1e-5 in today's library doesn't bring the spike back (`script/bug_hunt/lsi_bin_jump.sh`),
so its cause isn't shown; more shifts are running. The test's Jacobian tolerance (1e20 absolute) can't see these
columns.

### Two stream: the series for a beam secant close to an eigenvalue is switched off (real, proven, 10:17)

The cause of the spike at rows 1146 to 1152 above. `Twostream_Lps_Master` is made with `taylor_order` and
`taylor_small` 0 and nothing in framework sets them (`TwostreamRtDriver`'s setup, `twostream_driver.cc` from line
341, sets the other control values), so 2stream's test `ABS(GAMMA_M(N)) .LT. TAYLOR_SMALL` never holds and the
derivative is divided by a difference close to 0. At 6218.54 cm^-1 of the Lambertian configuration (`LsiRt`'s low
streams: `LRadRt` around `TwostreamRt`) the derivative by state elements 30 and 31 is 4.02e-6, -1.20e-6, and with CO2
times 1 + 3e-6 it is -4.60e-6, 4.85e-6; the neighbors (0.01 cm^-1 away) have 1.24e-6, 1.19e-6 and 7.7e-7, 7.6e-7.
With order 3 and a limit of 1e-4 or 1e-3: 1.2175e-6, 7.682e-7, the same for both CO2 values and limits. The
radiance is right in all cases to the digits printed. Today's expected file still has a small remainder of it (up
to 22% of those columns' largest value before `86cf2fad`).
Reproduce: `BH_CASE=low_streams BH_ROWS="1148 1150" [BH_TAYLOR="3 1e-4"] script/bug_hunt/lsi_bin_jump.sh 0 3e-6`.
LIDORT and VLIDORT: their limit is built in (1e-4) but the order is also left at 0 (constant term only); what that
costs isn't measured. Not checked on `maintain_1.12` beyond that nothing there sets the values either.

**gcc's `-fanalyzer`** took 6 to 8 GB for a file and made the machine swap from 10:02 to 10:14; stopped, both other
sessions told; `queue3.sh` runs it last with 3.5 GB a process.

What order 0 costs (`script/bug_hunt/taylor_order_scan.cc`, two layers, the secant stepped through the resonances in
steps of 5e-6 (two stream) and 5e-5): LIDORT and VLIDORT at most 4e-7 in the radiance and 1.1e-6 in the Jacobian against order 3, no change
needed for accuracy; two stream at most 1.6e-10 in the radiance and 1.6e-3 in the Jacobian at one secant of 20,000.
It is rare, but in a spectrum of thousands of wavenumbers and tens of layers it happens, and one wavenumber spoils
all the pixels its ILS reaches.

Static tools: gcc's extra warnings (`-Wfloat-equal` 25 read one by one, `-Wdouble-promotion` 64: float ABSCO tables,
`-Wuseless-cast`, `-Wextra-semi`, `-Wredundant-tags`: style) and cppcheck (45 lines: Blitz fills by comma, GSL
allocations not checked for null, the timer that shares a pointer): no defect.

clang's analyzer (157 warnings): no defect. 134 are padding in the generated interface types; 15 virtual calls in
constructors (meant: the class's own version); `absco_aer.cc:406/447/488` "garbage value" assumes `itype_` changes
between two lines; the two `strcpy` go to a buffer sized from the longest string. Left: gcc's analyzer (running since
10:25), then the argument probe in the asan build, then the list for the maintainer.

gcc's `-fanalyzer` with 3.5 GB a process: 226 of 318 files analyzed, 92 out of memory (clang's analyzer read those);
3 reports (`hdf_file.cc:328`, `logger.h:63`, `output.cc:36`), all false. The probe in the asan build started 10:52.

The probe in the asan build (17,174 calls, `typed_asan/`): 209 calls end the process, in 35 functions, all of them among the 59 above.
Not covered by the probe: the functions of `typed_*/never_called.txt`, observers, `PyObject*` arguments.

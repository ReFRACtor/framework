# ReFRACtor framework 1.12: release notes

## After 1.12.0 (not released yet)

Fixes brought back from the development of 2.0. The numbers in parentheses are rows of the bug list there
(`claude_notes/modernization_progress_log.md` on `develop_2_0`).

### Results that change

* **`DispersionFit`**: the search window was off by one point, so every fit can change (127).
* **`PCARt`** computes each point at its own wavenumber; it used the wavenumber cut to an integer. Results change
  where the ground or the thermal emission varies with wavenumber, for example an albedo with a slope (169).
  refractor-muses uses `PCARt` by default for OMI and TROPOMI: its retrievals change a little (ozone by at most 0.02%
  in its `test_two_tropomi`).
* `GroundLambertian`, `GroundEmissivityPolynomial`, `GroundRossLi` and the `GroundBrdf` classes take the right
  coefficients from a table in Fortran order, a slice or a reversed one. They read it as if it were in C order, with no
  error. `NonuniformSpectrumSampling` and `ErrorAnalysis.signal_level` no longer write outside of a reversed array (234).
* Lua: `ConnorSolverMAP.create` uses its initial gamma. It was taken as the `vrbs` argument, so the solver started from
  a gamma of 0 (232).
* Jacobians that were wrong: `VlidortRt` with respect to the aerosol (86), `TemperatureLevel` and
  `TemperatureLevelOffset` with respect to the surface pressure (85), the Raman effect for a spectrum that has no
  Jacobian yet (31), and `FdForwardModel` with more than one element perturbed (121).
* `VlidortRt` (and the VLIDORT driver) with a surface albedo of exactly 0: the Jacobian with respect to the albedo
  lacked the light scattered in the atmosphere before or after the surface. Radiances are unchanged (230).
* `VlidortRt` (and the VLIDORT driver) with a single layer: the Jacobian with respect to the second and later surface
  parameters was wrong, by more than 100% at an optical depth of 1 and by less than 0.01% at 0.01. Two or more layers
  were right (328).
* `TwostreamRt` (and `LsiRt`, `LRadRt` over it): the Jacobian was meaningless at a wavenumber where a layer's eigenvalue
  almost equals the secant of the solar zenith angle. 2stream now uses its Taylor series there (order 3, closer than
  1e-4). Radiances change by about 1e-10 (329).
* A `StateMapping` other than the linear one was ignored by the cloud fraction, the 3D cloud effect, the fluorescence,
  the Coxmunk ground and the Raman scale factor (117, 122), and by `DispersionPolynomial`'s constructor with a `Unit`
  (191). `GroundPiecewise` left out points with a mapping that changes the size (192).
* The averaging kernel is consistent with the a posteriori covariance when the measurement depends on the state (112).
* Stale values: `AtmosphereStandard`'s optical depths for one sensor right after another at the same wavenumber (39),
  the aerosol phase function moments for another number of moments (142, 162), and the average of `Level1bAverage`
  with a `Level1bCache` as its first input (215). An `AerosolOptical` also follows the extinctions and properties set
  with its setters after it was made: a state update of one left the old optical properties in place (136).
* The aerosol extinction and property classes' `aerosol_parameter_uncertainty()` is 0 until a covariance is set; it
  was whatever was in memory (159).
* With `skip_jacobian`, `radiance` returns a spectrum with a Jacobian when a Raman scale factor is in the state vector
  (31).
* `SolarAbsorptionGfitFile`'s values were one grid point off (24).
* `RamanSiorisEffect` uses the current temperature. When the temperature is retrieved it was one update behind, or
  never updated if the pressure isn't in the state vector: 0.5% at 752 nm for 20 K (29). refractor-muses' `MusesRaman`
  has its own temperatures and doesn't change. Its default for OMI is `RamanSiorisEffect` itself.
* The `AlbedoFromSignalLevel`, `BrdfWeightFromSignalVeg` and `BrdfWeightFromSignalSoil` creators convert the solar
  distance through its units. They took it as meters, so with `SolarDistanceFromL1b`, which gives AU, the initial
  albedo was about 5e-24 instead of 0.11 (36). A distance in meters gives the same values as before.
* `LRadRt`'s Jacobian with respect to the surface was transposed when the object's first call was one without Jacobians.
  It matters for more than one Stokes parameter over a Coxmunk or BRDF ground (242).
* The creators of the solvers for `MaxAPosteriori` problems start at the initial guess. The first model run was of the a
  priori when the two differ (255).
* A loaded or unpickled `PressureWithCloudHandling` with decreasing pressure had its grid the wrong way round (237), and
  a loaded `AbsorberXSec` didn't notice changes of the state (238). Old files work.
* `LsiRt::stokes` and `stokes_and_jacobian` return copies. A later call changed an earlier result (248).
* `SpectralWindowRange::spectral_bound` leaves out the microwindows of 0 to 0 that only fill the array. They made the
  lower bound 0. Results can change where the bound is used: the creators give it to `LRadRt` and to the scaling of ABSCO tables.
* `NLLSSolverLM`, `NLLSSolverGSL` and `NLLSSolverGSLSM` report `STALLED`, no longer `SUCCESS`, when no step from the
  starting point reduces the cost and the gradient isn't small. The two GSL solvers leave the problem at the last
  accepted point, and `NLLSSolverGSL` stops when the problem reports an error.

### Errors where there was none, or a crash

* `HdfFileGenerating`'s destructor (the output files) logs an error when it can't close the file or give it its final
  name. It threw, which ended the process; `close()` still throws (233).
* **`AbscoInterpolator` throws if it isn't given one broadener VMR for each broadener of the table**. With too many it
  read past the end of the array; with too few it treated the table as having one broadener (131).
* `PressureSigma` throws for a surface pressure or coefficient that isn't finite; it accepted a NaN (102).
* `MerraAerosol::add_aerosol` throws after `aerosol()` was called. The aerosol it added went into the initial guess
  only (120).
* The parts of `MaxAPosteriori` that need the parameters throw before they are set; they ended the process (59).
* `LsiRt` throws for an atmosphere without H2O and `FluorescenceEffect` for one without O2; they read out of bounds
  (99).
* After `MaxAPosterioriSqrtConstraint::set_state`, which refractor-muses uses, the residual has its measurement error
  again; it divided by an empty array (113).
* `write_shelve` and the `serialize_write` functions throw when the file can't be written; they said nothing, or never
  returned for a `.gz` file on a full disk (93, 227). Read errors name the file (94, 227), and a file that isn't there
  is "No such file or directory" (223).
* Sizes, indexes and wavenumbers that aren't valid throw, with the values in the message, where they read or wrote out
  of bounds or ended the process (4, 16, 17, 19, 91, 98 to 100, 103, 118, 134, 137, 139, 143, 146, 164, 219).
* `LRadRt` for one Stokes parameter over a Coxmunk or BRDF ground wrote past the end of an array (114), and two
  routines of the PCA eigensolver returned their flag in the wrong type (115).
* `Cloud3dEffect` in a state vector threw for a spectrum that has no Jacobian yet; it now gives it one (228).
* `NLLSSolverLM` stops on a cost that isn't finite; it never returned (101).
* `NLLSSolverLM` and `NLLSSolverGSLSM` try a shorter step when the residual is a NaN at the point tried. The first never
  returned, the second accepted the point and reported `SUCCESS`. A NaN at the start, in the residual or the Jacobian, is
  `ERROR` in all three solvers, and so is a failure to start the GSL solvers (it was `UNTRIED`).
* Reading a scalar with `HdfFile::read_field<T>(name)` throws unless the dataset has one element; a larger one was
  written over what is behind the value in memory.
  This includes a string, also through Lua, which gave the first element.
* `StateMappingGaussian` throws unless it has 3, 5, 7 ... coefficients.
* Removing a `GroundCoxmunkPlusLambertian` from its state vector read out of bounds.
* A LIDORT or VLIDORT failure's exception has the reason (96).
* Copying a LIDORT or VLIDORT type object from Python, e.g. `rf.Brdf_Sup_Inputs(other)`, is a `TypeError`. The copy
  shared the Fortran type with the original, both freed it, and the process ended. Make a new object and set its
  values instead (231).
* Saving, loading or pickling an object that holds a LIDORT or VLIDORT master ended the process when the current
  directory, or the archive's for a load, wasn't writable. The temporary file it uses is in the system's temporary
  directory now (`TMPDIR`) (224).

### Python

* The creators, directors and output classes that failed with an `AttributeError`, `NameError` or `TypeError` work
  (20, 26, 34, 40 to 44, 46 to 52, 54, 67, 168, 170, 172 to 174, 198, 199). The `GroundWithCloudHandling` creator (49)
  has three new required parameters; it failed on every call before.
* The `GroundPiecewise` creator raises a `ParamError` for a grid wholly outside the window; it gave wrong indexes
  (45). The `AerosolOptical` creator's `reference_wn` is a float; an int is a `ParamError` (168).
* `Time`, `FdForwardModel`, `SolarDopplerShiftDistanceVelocity` and `FmNLLSProblem` can be pickled (60 to 64), and a
  pickled `GroundPiecewise` or `StokesCoefficientFraction` works when read back (81, 82).
* `copy()` of the spectral types keeps the uncertainty and the sample index (18, 32).
* `IlsGrating` takes its half width with a unit only; a plain number failed later (108).
* The LsiRt creator can build its `LidortRt`, so the example configurations build (23).
* A `ConnorSolver` saved before `solve()` ran has its initial `gamma`, not whatever was in memory (38).
* An array of the wrong rank, or one numpy can't convert, is a `TypeError` where a function takes the array by value
  or a Python subclass returns it to C++; it ended the process (180).
* The example configurations use `ConnorSolverMAP`, so `run_rf_config.py` can run them. The executor doesn't see the
  solver `LegacyConnorSolver` makes (55).
* `OSSForwardModel` raises an error for a Jacobian without `jacobian_ids`; it returned uninitialized memory. Give the
  names, or use `skip_jacobian=True` (256).
* `PythonFpLogger` no longer leaks each message (257).

### Build and install

* **`ninja install` no longer downloads anything**: `pip` runs with `--no-deps --no-build-isolation`, so `setuptools`
  and the Python packages in `setup.py` have to be in the environment already (2). If `pip` fails, the install stops
  with an error; it said nothing.
* The Python install directory is found without `distutils`, which Python 3.12 removed (1).
* In an existing build directory that builds LIDORT, VLIDORT or 2stream from `thirdparty/` (`BUILD_VLIDORT=ON` etc.),
  a change to their source isn't picked up: the build copies it once. Use a new build directory, or delete
  `thirdparty/*-prefix` in the old one, to get the VLIDORT fix (230).
* The library loads in an unoptimized build (`-O0`, or the address sanitizer); `GroundRossLi::NUMBER_PARAMS` had no
  definition (6).
* The build with Lua (luabind) compiles again. `VlidortRt`'s constructor takes `LidortRt`'s nine arguments from Lua,
  and `VlidortRt.create(...)` the number of Stokes parameters as well.
* A change to an included SWIG file regenerates the wrappers that read it, with CMake 3.20 or later (179).

### Also fixed

Leaks, messages, and errors that need an unusual input or call: 7, 25, 77, 83, 92, 95, 105, 107, 111, 116, 123, 126,
128 to 130, 132, 133, 135, 138, 140, 141, 144, 145, 147 to 154, 160, 161, 175, 213, 214, 217, 221.

### Known problems

* A field of a packed record array (one whose stride isn't a multiple of the element size, `rec["a"]` for the type
  `[("a", "f8"), ("b", "i4")]`) given as an array argument ends the process (225). Pass a copy, `rec["a"].copy()`.
* A retrieval step that has only instrument parameters gets no Jacobian from `IlsInstrument` and the instrument
  corrections (dispersion, EOF, radiance scaling): they leave it out when the radiance itself has none. Fixed in 2.0.
* `clone()` can give a wrong copy, and 2.0 removes it. Classes whose state mapping isn't the linear one apply it twice
  or lose it, and `AtmosphereStandard::clone` loses the surface temperature (21, 190). The framework itself makes only
  one such copy, `Level1bCache`'s sample grid: its values are right, its mapping is lost.
* The Doppler effect's Jacobian doesn't reach the radiance: the column for a retrieved velocity is 0 (229).
* `VlidortRt` with 3 or 4 Stokes parameters: the Jacobian is slightly off when a layer has two nearly equal eigenvalues
  (closer than 1e-4), whose derivatives VLIDORT then takes as 0. For the aerosol in the example configuration, up to
  2.6e-4 relative for I and about 1% for the smallest derivatives of Q. Radiances are right (222).

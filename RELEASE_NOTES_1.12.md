# ReFRACtor framework 1.12: release notes

## After 1.12.0 (not released yet)

Fixes brought back from the development of 2.0. The numbers in parentheses are rows of the bug list there
(`claude_notes/modernization_progress_log.md` on `develop_2_0`).

### Results that change

* **`DispersionFit`**: the search window was off by one point, so every fit can change (127).
* **`PCARt`** computes each point at its own wavenumber; it used the wavenumber cut to an integer. Results change
  where the optical properties or the ground vary with wavenumber, for example an albedo with a slope (169).
  refractor-muses uses `PCARt` by default for OMI and TROPOMI.
* Jacobians that were wrong: `VlidortRt` with respect to the aerosol (86), `TemperatureLevel` and
  `TemperatureLevelOffset` with respect to the surface pressure (85), the Raman and Doppler effects for a spectrum
  that has no Jacobian yet (31), and `FdForwardModel` with more than one element perturbed (121).
* A `StateMapping` other than the linear one was ignored by the cloud fraction, the 3D cloud effect, the
  fluorescence, the Coxmunk ground and the Raman scale factor (117, 122), and by `DispersionPolynomial`'s
  constructor with a `Unit` (191). `GroundPiecewise` left out points with a mapping that changes the size (192).
* The averaging kernel is consistent with the a posteriori covariance when the measurement depends on the state
  (112).
* Stale values: `AtmosphereStandard`'s optical depths for one sensor right after another at the same wavenumber
  (39), the aerosol phase function moments for another number of moments (142, 162), and the average of
  `Level1bAverage` with a `Level1bCache` as its first input (215).
* `SolarAbsorptionGfitFile`'s values were one grid point off (24).
* `RamanSiorisEffect` uses the current temperature. When the temperature is retrieved it was one update behind, or
  never updated if the pressure isn't in the state vector: 0.5% at 752 nm for 20 K (29). refractor-muses' `MusesRaman`
  has its own temperatures and doesn't change.
* The `AlbedoFromSignalLevel`, `BrdfWeightFromSignalVeg` and `BrdfWeightFromSignalSoil` creators convert the solar
  distance through its units. They took it as meters, so with `SolarDistanceFromL1b`, which gives AU, the initial
  albedo was about 5e-24 instead of 0.11 (36). A distance in meters gives the same values as before.

### Errors where there was none, or a crash

* **`AbscoInterpolator` throws if it isn't given one broadener VMR for each broadener of the table**; it read past
  the end of the array (131).
* `write_shelve` and the `serialize_write` functions throw when the file can't be written; they said nothing, or
  never returned for a `.gz` file on a full disk (93). Read errors name the file (94).
* Sizes, indexes and wavenumbers that aren't valid throw, with the values in the message, where they read or wrote
  out of bounds or ended the process (4, 16, 17, 19, 91, 98 to 100, 103, 114, 115, 118, 134, 137, 139, 143, 146,
  164, 219 and others).
* `NLLSSolverLM` stops on a cost that isn't finite; it never returned (101).
* A LIDORT or VLIDORT failure's exception has the reason (96).

### Python

* The creators, directors and output classes that failed with an `AttributeError`, `NameError` or `TypeError` work
  (20, 26, 34, 40 to 52, 54, 67, 168, 170, 172 to 174, 198, 199). The `GroundWithCloudHandling` creator (49) has three new required
  parameters; it failed on every call before.
* `Time`, `FdForwardModel`, `SolarDopplerShiftDistanceVelocity` and `FmNLLSProblem` can be pickled (60 to 64), and
  a pickled `GroundPiecewise` or `StokesCoefficientFraction` works when read back (81, 82).
* `copy()` of the spectral types keeps the uncertainty and the sample index (18, 32).
* `IlsGrating` takes its half width with a unit only; a plain number failed later (108).
* The LsiRt creator can build its `LidortRt`, so the example configurations build (23).
* A `ConnorSolver` saved before `solve()` ran has its initial `gamma`, not whatever was in memory (38).
* An array of the wrong rank, or one numpy can't convert, is a `TypeError` where a function takes the array by value
  or a Python subclass returns it to C++; it ended the process (180).
* The example configurations use `ConnorSolverMAP`, so `run_rf_config.py` can run them. The executor doesn't see
  the solver `LegacyConnorSolver` makes (55).

### Build and install

* **`ninja install` no longer downloads anything**: `pip` runs with `--no-deps --no-build-isolation`, so
  `setuptools` and the Python packages in `setup.py` have to be in the environment already (2).
* The Python install directory is found without `distutils`, which Python 3.12 removed (1).
* The library loads in an unoptimized build (`-O0`, or the address sanitizer); `GroundRossLi::NUMBER_PARAMS` had
  no definition (6).
* A change to an included SWIG file regenerates the wrappers that read it, with CMake 3.20 or later (179).

### Known problems

* `clone()` can give a wrong copy, and 2.0 removes it. Classes whose state mapping isn't the linear one apply it
  twice or lose it, and `AtmosphereStandard::clone` loses the surface temperature (21, 190). Nothing in the framework
  uses these copies.

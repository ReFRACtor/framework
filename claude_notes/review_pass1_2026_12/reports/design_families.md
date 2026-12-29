# Design review: the concrete families and the layout of the library

Reviewer DF. Tree: `/data2/smythdata/refractor-framework`, `develop_2_0` at `8820685f`. Read only. "Verified" below says
how: by reading (file and line), by a search (which trees), or by a probe (the files are in
`review_pass1/scratch/DF/`, run with `probe.sh` against the installed debug build).

## Coverage

**Read in full**
- Build and layout: `CMakeLists.txt`, `lib/CMakeLists.txt`, the `CMakeLists.txt` of `Implementation`, `RadiativeTransfer`,
  `Heritage`, `Lua`, `Example`, `swig_rules`; `lib/README`, `lib/Heritage/README`; `cmake/Config/RefractorConfig.cmake.in`;
  `test/sdk_consumer/{CMakeLists.txt,main.cc}`; `script/check_heritage_includes.py`.
- `lib/RadiativeTransfer` (hand written): the five `radiative_transfer*.h`, `spurr_rt.{h,cc}`, `spurr_rt_driver.{h,cc}`,
  `spurr_brdf_driver.{h,cc}`, `spurr_brdf_types.h`, `spurr_failure_message.h`, `multiscatt_rt_driver.h`,
  `multiscatt_brdf_driver.h`, `lidort_rt_driver.h`, `vlidort_rt_driver.h`, `twostream_driver.h`, `first_order_driver.h`,
  `lidort_rt.{h,cc}`, `vlidort_rt.h`, `twostream_rt.h`, `first_order_rt.h`, `lsi_rt.h`, `pca_rt.h`, `l_rad_rt.h`,
  `hres_wrapper.h`, `raman_sioris.h`, `chapman_boa_rt.h`.
- The generator: five of the 22 templates in `script/rt_interface_generation/templates` (`interface_types_abstract.h`,
  `interface_types_concrete.h`, `interface_masters_abstract.h`, `interface_masters_concrete.h`,
  `interface_masters_serialization.cc`).
- `lib/Implementation`: `standard_forward_model.{h,cc}`, `atmosphere_standard.h`, `absorber_absco.h`, the nine ground
  headers, `ground_coxmunk.{cc,i}`, `ground_with_cloud_handling.h`, `lib/Example/example_level_1b.h`.
- Downstream: `refractor-muses` `muses_radiative_transfer_vlidort.py`, the object construction in
  `refractor_fm_object_creator.py` (lines 440-1080); framework's `factory/creator/rt.py` (`LsiRt`).

**Skimmed** (class lists, constructors, the parts a question led to): the other 120 headers of `lib/Implementation` (every
class and its base, the constructors of the solver family, `error_analysis`, `fluorescence_effect.cc`, the constructors in
`atmosphere_standard.cc`, `atmosphere_legacy.h`, `oss_forward_model.h`, `golden_archive.h`), `pca_rt.cc`, `lsi_rt.cc`,
`l_rad_rt.cc`, parts of `multiscatt_rt_driver.cc` and `twostream_driver.cc`, `spurr_interface_masters.h` (first 140
lines) and counts over the other generated headers, `register_lua.h`, the Lua part of `env/README.md`, which framework classes `refractor-muses` constructs and subclasses (a count over its Python).

**Not opened**: most `.cc` of `lib/Implementation` (ABSCO, aerosol, ILS, solar, Level 1b, the solvers' bodies), the bodies
of `first_order_driver.cc`, `l_rad_driver`, `pca_binning`, `pca_eigensolver`, `chapman_boa`, all Fortran, the generator's
Python, the sources of `lib/Lua` and `lib/Heritage` beyond their headers' class lists, `bindings/python`, `swig_rules`,
all `.i` files but two, the tests except where cited, `input/*.lua`. Nothing in `claude_notes/`.

## The big picture

The library is one shared object, `librefractor.so`, built from eight directories that the code itself calls a filing
system rather than layers (`lib/README`: "the division ... is pretty loose and in many cases somewhat arbitrary"). Headers
include each other by bare name and are installed flat into `include/refractor`, so a class can move between directories
for the price of two CMake lines. That is a real asset, and it also means the directory names promise more than they
enforce. At header level the promise is nearly kept: of several hundred cross-directory includes, 15 go "upward" and they
come from about ten files (table in the assessment).

In my area the design has three parts.

1. **A forward model as a composition of interfaces.** `StandardForwardModel` (136 lines of header) holds an
   `Instrument`, a `SpectralWindow`, a `RadiativeTransfer`, a `SpectrumSampling` and lists of `SpectrumEffect`; the
   atmosphere (`AtmosphereStandard`) is itself a composition of nine parts. `lib/Implementation` is 130 class headers
   that fill those slots, most of them small. This part works: `refractor-muses` builds its forward model from 32 framework classes
   (`refractor_fm_object_creator.py`) and derives 18 Python classes from 14 framework classes, two of them complete
   RT codes.

2. **The RT family.** `RadiativeTransfer` -> `RadiativeTransferFixedStokesCoefficient` -> `RadiativeTransferSingleWn` ->
   `SpurrRt` -> `LidortRt`, `VlidortRt`, `TwostreamRt`, `FirstOrderRt`; beside them the combinators `LsiRt`, `PCARt`,
   `LRadRt`, `HresWrapper`. Each `SpurrRt` owns a *driver* (`SpurrRtDriver`, `SpurrBrdfDriver`) that knows the Fortran code
   and nothing of the atmosphere. Below the drivers is a generated mirror of every Fortran type and master routine
   (about 90,000 generated lines, 39,400 of them installed headers).

3. **Side directories.** `Heritage` (kept code, with a rule and a script that enforces it), `Lua` (the old configuration
   language, compiled only in its own environment), `Example` (readers of the test data's file formats).

My judgement: the composition (1) and the driver split with its generated layer (2, lower half) are sound and should be
kept as they are. The weak place is the *seam between the RT classes and their callers*: how an RT is configured, what it
is told about the scene, and what it keeps when it is saved. Configuration is twelve positional arguments and then,
for everything else, writes into the generated Fortran mirror, which the default serialization drops (probe); the surface
is passed as an enum and an untyped parameter array interpreted by `switch` statements in the driver, whose
re-initialization appends instead of replacing (probe); the viewing geometry is three bare arrays of degrees handed
separately to each RT layer, in one order by the RT classes and another by the drivers. None of this is deep: it is the
kind of thing an API break is for, and most of it can be done additively. The second theme is that the production
library and the new SDK carry material that is not production API (optimization test problems, a superseded atmosphere,
test support headers, headers of classes that were not built), and 2.0 is when "installed" starts to mean "supported".

## Strengths

- **`StandardForwardModel` asks the RT for one thing.** The only call a forward model makes on a `RadiativeTransfer` is
  `reflectance(domain, sensor, skip_jacobian)` (`standard_forward_model.cc:72`; I searched `lib` for the other four
  virtuals called through the base and found none outside the RT classes). That is why a downstream RT is one Python class of 268 lines (`muses_radiative_transfer_vlidort.py`) and why `FdForwardModel`, `ForwardModelWithCloudHandling` and the OSS
  model coexist. Keep the forward model this narrow.
- **Drivers independent of the atmosphere.** `SpurrRtDriver` takes plain arrays (height grid, optical depth, single
  scattering albedo, phase function moments), so five driver test files exercise LIDORT, VLIDORT, 2stream and first order
  without building an atmosphere, and `MultiScattRtDriver` (713 lines) shares the whole LIDORT/VLIDORT set up through the
  generated abstract `Spurr_*_Base` classes. The chain rule from the RT's "intermediate variables" to the state vector is
  in one function, `SpurrRt::state_vector_jacobian`.
- **The generated Fortran layer.** One wrapper per Fortran type, Blitz arrays that reference Fortran memory (no copy), a
  byte size check per member, copying deleted because a copy would free the Fortran type twice, the full state saved by
  the Fortran's own unformatted I/O and checked on load (`check_fortran_record_image`), regenerated and compared by
  `check_rt_interface.sh`. A new LIDORT version is a regeneration, not a port. The names stay the Fortran's, so the
  LIDORT manual applies.
- **Decorators over interfaces are used for real.** `LRadRt` (polarization correction around any single-wavenumber RT),
  `LsiRt` (two RTs), `HresWrapper`, `GroundCoxmunkPlusLambertian`, `GroundWithCloudHandling`,
  `ForwardModelWithCloudHandling`: each adds one behaviour to whatever implements the interface.
- **The failure model of the RT codes.** Fortran status becomes an exception with the Fortran's own messages
  (`spurr_failure_message`), outputs are checked for NaN, angles are range checked with a message that says why
  (`check_view_zenith`), a geometry a driver refused is tried again (`geo_valid`, `spurr_rt.cc:154-168`), and the class
  comments say plainly what is not thread safe.
- **The build is target based and the SDK is tested.** Build options, sanitizers and third party libraries are private
  interface targets; `PUBLIC` is only what headers use. `test/sdk_consumer` compiles every installed header in one file
  from outside the tree, derives and serializes a class of its own, and fails if `Python.h` leaks in. Tests sit beside
  the code and sources are listed explicitly.
- **`Heritage` has a rule and a check** (`check_heritage_includes.py`), which is exactly what the other directory
  boundaries lack.
- **`NLLSSolverLM::Options`**: a small struct of named, defaulted settings given to the constructor. It is the pattern I
  recommend for the RT classes (DF1).

## Assessment

### 1. The abstractions

**`RadiativeTransfer` is wider than its use.** Five pure virtuals (`number_stokes`, `number_spectrometer`,
`reflectance`, `stokes`, `stokes_and_jacobian`); the forward model calls one. `stokes`, `stokes_and_jacobian` and
`number_stokes` are only called between classes of the fixed-Stokes family (`l_rad_rt.cc:597,611`, `lsi_rt.cc:87`);
`number_spectrometer()` of an RT is called by nothing but the RT classes' own constructors (search of `lib` without
tests, `python/refractor`, `refractor-muses`). Both downstream RTs override `stokes` and `stokes_and_jacobian` only to
raise `NotImplementedError` (`muses_radiative_transfer_vlidort.py:246-258`, `muses_radiative_transfer_oss.py:280-292`).
The base class also lives in `lib/RadiativeTransfer`, not `lib/Interface`, which is the single header `lib/Implementation`
needs from that directory.

**`RadiativeTransferRetrievable` and `RadiativeTransferImpBase` have no C++ subclass** (search of `lib`: only their own
files, a test and `serialize_all_instances.cc`). They exist as bases for Python classes; the two in `refractor-muses`
derive from `RadiativeTransferImpBase` and use none of what it adds (no coefficients: `super().__init__()`; they
override `reflectance`, not `reflectance_ptr`). SWIG-driven; named here because DF3 touches it.

**The driver protocol is a sequence the caller must know.** `setup_height_grid`, BRDF `setup_geometry`,
`setup_geometry`, `setup_thermal_inputs`, `setup_brdf_inputs`, `setup_optical_inputs`, `clear_linear_inputs` or
`setup_linear_inputs`, `calculate_rt`, `get_intensity`, `copy_jacobians`. It is written out twice: in `SpurrRt`
(`stokes_geometry`, `stokes_and_jacobian_geometry` and the two multi-view methods, each starting with the same 15-line
block that takes the optical properties from `Opt_prop` or the atmosphere) and in `SpurrRtDriver::reflectance_calculate`
and its three siblings, which only tests call (search: 104 lines in five `*_driver_test.cc`, `thermal_jacobian_check.h` and
two Python tests; none in library code). So the driver tests exercise a sequence production does not run.
`SpurrRtDriver`: 20 virtuals, 9 pure; `SpurrBrdfDriver`: 25 virtuals, 15 pure, 8 of them getter/setter pairs for four
counters.

**Const is nominal in the RT classes.** `stokes_single_wn` is `const` and rewrites the driver's inputs, the geometry
cache and (LSI, PCA) `mutable` result arrays. The comments say so and `SpurrRt` is `noncopyable`; I would not change it,
but a reader should not infer re-entrancy from the signatures.

**Ownership** is `boost::shared_ptr` throughout, with the atmosphere shared by every RT layer; observers are registered
by reference in constructors. Consistent in what I read.

### 2. Consistency of siblings

| Topic | What I found |
|---|---|
| Geometry argument order | RT classes: `(Sza, Zen, Azm)` (constructors, `stokes_single_wn_with_geometry`, `stokes_multi_view_single_wn`, `LRadDriver::setup_geometry(alt, sza, zen, azm)`). Spurr drivers: `(sza, azm, zen)` (`SpurrRtDriver::setup_geometry`, `reflectance_calculate`, `setup_multi_view_geometry`, `SpurrBrdfDriver::setup_geometry`). All `double`, so a swap compiles. `SpurrRt` converts by hand at each call (`spurr_rt.cc:162-163`). Verified in the headers and in the generated Python docstrings (probe `misc.py`). |
| Geometry type | RT classes and `ChapmanBoaRT`: bare `blitz::Array<double,1>` in degrees, one element per spectrometer. `RamanSiorisEffect`, `FluorescenceEffect`, `OssForwardModel`: `DoubleWithUnit` scalars (`OssForwardModel` in the order observation, solar). `Level1b` supplies `DoubleWithUnit`. |
| Geometry given how often | Once per RT layer. Framework's own `LsiRt` creator passes the same three arrays four times (`rt.py:144-176`) and `pure_nadir` four times; nothing can check they agree, since `RadiativeTransferSingleWn` has no accessor for them. `SpurrRt` now has three ways to receive geometry (constructor default, per call, multi-view per call); `FirstOrderRt` has no constructor without geometry while its three siblings do. |
| Composition | `LsiRt` is given its two RTs. `PCARt` constructs a `LidortRt`, a `TwostreamRt` and a `FirstOrderRt` itself with fixed flags (`pca_rt.cc:49-62`), although it calls only `stokes_single_wn` and `stokes_and_jacobian_single_wn` on them (search of `pca_rt.cc`: 17 calls, no other member). |
| Which atmosphere | `SpurrRt`, `LRadRt`, `HresWrapper` work with any `RtAtmosphere`. `PCARt`, `ChapmanBoaRT`, `RamanSiorisEffect` require `AtmosphereStandard` by type; `LsiRt` (`lsi_rt.cc:325`), `FluorescenceEffect` (`fluorescence_effect.cc:47`) and `ErrorAnalysis` (`error_analysis.cc:27,45`) take `RtAtmosphere` and downcast. What they need is `pressure_ptr`, `temperature_ptr`, `absorber_ptr`, `aerosol_ptr`; `RtAtmosphere` exposes only `ground()`. `FluorescenceEffect` needs only `column_optical_depth`, which *is* on the interface. `ErrorAnalysis` stores the cast pointer and never uses it (search of `error_analysis.{h,cc}`, `connor_error_analysis.{h,cc}`). |
| Accessor names | `RadiativeTransferSingleWn` has `atmosphere_ptr()` and `atmosphere()` returning the same pointer; `PCARt::atmosphere()` returns `AtmosphereStandard`; `AtmosphereStandard` has `pressure_ptr()`, `absorber_ptr()`, ... but `ground()`. The SWIG file renames them (`pressure`, `altitude_obj`), so the C++ and Python names differ. |
| Optional parts | `AtmosphereStandard` has six constructors that differ only in which of aerosol, ground and surface temperature are left out; the full one accepts null for all three (`atmosphere_standard.cc:94-109`; the header says so). A wrong argument gives SWIG's "Wrong number or type of arguments" with six prototypes (met while writing a probe). |
| Two enums, one name | `LRadRtBase::BrdfType { LAMBERTIAN = 1, COXMUNK = 2, ... }` and the namespace-level `SpurrBrdfType { LAMBERTIAN = 1, ..., COXMUNK = 9, ... }` are both unscoped: inside `LRadRtBase` an unqualified `COXMUNK` is 2, elsewhere 9. `LRadRtBase::surface_type()` qualifies every use, so it is right today. |
| Duplicated siblings | `GroundLambertian` and `GroundEmissivityPolynomial` are the same polynomial-per-band class twice (after renaming, 77 of about 320 lines differ); the piecewise pair shares a base, `GroundPiecewise`. `AtmosphereLegacy` (1,133 lines) is a near copy of `AtmosphereStandard`. |
| Extras outside the interface | `AbsorberAbsco` adds `xgas`, `pressure_weighting_function_layer`, `gas_total_column_thickness`, `average_vmr` and the sublayer accessors; `AbsorberXSec` has none of them, so code that wants a column amount must know which absorber it has. |
| Serialization | Of the class headers of `lib/Implementation` 20 have no `FP_SERIALIZABLE`, among them an active solver, `NLLSSolverLM`, whose GSL siblings have it. Saving one fails at run time with "unregistered class" (probe `misc.py`). It is the solver framework's creator and `refractor-muses`' OMI configuration construct (`retrieval.py:434`, `omi/config/base_config.py:366`). |
| Virtual inheritance | First base `virtual` in 73 class headers of `lib/Implementation`, not in 57, with siblings on both sides (`AerosolPropertyHdf` virtual, `AerosolPropertyRhHdf` not). I found no rule. Harmless. |

### 3. Composition and layering

Includes between directories, headers only (script `scratch/DF/deps.py h`; rows include columns):

| from \ to | Support | StateMapping | Interface | Implementation | RadiativeTransfer | Heritage | Lua | Example |
|---|---|---|---|---|---|---|---|---|
| Support | - | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| StateMapping | 13 | - | 2 | 0 | 0 | 0 | 0 | 0 |
| Interface | 144 | 3 | - | **2** | **1** | 0 | 0 | 0 |
| Implementation | 113 | 11 | 199 | - | **1** | 0 | 0 | 0 |
| RadiativeTransfer | 41 | 1 | 11 | **10** | - | 0 | 0 | 0 |
| Heritage | 15 | 0 | 13 | 1 | 0 | - | 0 | 1 |
| Lua | 5 | 0 | 0 | 0 | 0 | 1 | - | 0 |
| Example | 5 | 0 | 2 | 0 | 0 | 0 | 0 | - |

The bold cells are these files: `aerosol.h` and `aerosol_property.h` include `relative_humidity.h`; `ground.h` includes
`spurr_brdf_types.h`; `standard_forward_model.h` includes `radiative_transfer.h`; `pca_rt.h`, `chapman_boa_rt.h`,
`raman_sioris.h` include `atmosphere_standard.h`; `optical_properties_lsi.h`, `optical_properties_pca.h`, `pca_rt.h`
include `aerosol_optical.h` and `optical_properties_wrt_rt.h`; `chapman_boa.h` includes `refractive_index.h`. So
`Implementation` and `RadiativeTransfer` include each other, and `Interface` includes both, through about ten headers.

With the `.cc` files the picture changes for one reason only, Lua: 131 `.cc` files of `Support` (11), `Interface` (45),
`Implementation` (67) and `RadiativeTransfer` (8) include `register_lua.h` inside `#ifdef HAVE_LUA`, 2,564 lines of
registration in all. Some blocks hold functions, not just registrations: `Support/state_vector.cc` includes nine
`Interface` headers and `aerosol_optical.h` for Lua helper functions; `lsi_rt.cc:25-48`, `l_rad_rt.cc:52-76` and
`chapman_boa_rt.cc:51-61` hold Lua-only factory functions that downcast their arguments. None of this is compiled by the
default build (`HAVE_LUA` is on only in `env/lua`), so its warnings, the sanitizers and the coverage run do not see it.

**What a downstream project writes.** To add an *RT code* in Python: one class, one method (see strengths). To add an
*instrument*: `refractor-muses` subclasses `ObservationSvImpBase`, `SpectralWindow`, `SpectrumSampling`, `Altitude`,
`AbsorberXSec`, `RamanSiorisEffect`, `ForwardModel`, `StateMapping` and constructs the rest; that it subclasses the
concrete `AbsorberXSec`, `RamanSiorisEffect`, `StandardForwardModel` and `NLLSMaxAPosteriori` says those have useful
bodies and no narrower extension point. To add a *ground type*: not possible outside framework if it needs a new
combination of kernels (below). To add a *class in C++*: `.h`, `.cc`, `.i`, test, two CMake lines, four serialization
macros and `serialize()`, an entry in `serialize_all_instances_*.cc`, optionally a Lua block and a line in
`register_lua.cc`, a creator in the Python package. A class that forgets serialization builds and works until someone
saves an object graph that contains it.

**The surface contract.** `Ground` gives the RT an enum (`spurr_brdf_type()`, default `UNKNOWN`) and
`surface_parameter(wn, spec_index)`, an array whose meaning depends on the enum. The knowledge of one ground type is
spread over the ground class (order of the parameters; `GroundCoxmunk` returns `(windspeed, refractive index, 0, 0)`
and `GroundCoxmunkPlusLambertian` overwrites slot 2 with its albedo), three `switch` statements in `SpurrBrdfDriver`
(`initialize_brdf_inputs`: which kernels; `initialize_brdf_kernel`: how many parameters and weighting functions;
`setup_brdf_inputs`: which array slot feeds which kernel, and physics such as `0.003 + 0.00512 * windspeed`), an
if-chain in `LRadRtBase::surface_type()` and a type test in `RamanSiorisEffect` (`raman_sioris.cc:405`). The enum is defined in
`lib/RadiativeTransfer` and included by `lib/Interface/ground.h`. `refractor-muses` relies on the convention directly:
`self.ground.surface_parameter(wnv, sensor_index).value[0]` is "the albedo" (`muses_radiative_transfer_vlidort.py:105`).

### 4. The failure model

Good where the Fortran is concerned (strengths). Three places where the design fails silently:

- **Settings made on a driver are lost on a round trip.** `LidortRt::save` writes five values and `load` builds a new
  `LidortRtDriver` from them (`lidort_rt.cc:15-47`; the same in `VlidortRt`, `TwostreamRt`, `FirstOrderRt`), unless the
  process-wide static `SpurrRt::serialize_full_state` is true. Probe `rt_roundtrip.py`: a `LidortRt` with
  `ts_do_focorr`, `ts_do_deltam_scaling`, `ts_do_double_convtest`, `ts_earth_radius` changed through
  `rt.rt_driver.lidort_interface` and `rt_driver.set_downwelling(True)` comes back with all five at their constructor
  values and no message; with `serialize_full_state` they are kept and the archive is 11 MB. `refractor-muses` sets
  seven such values after constructing its `PCARt` and its `LidortRt` (`refractor_fm_object_creator.py:951-957,
  1001-1007`). `set_downwelling`, `set_plane_parallel` and the other sphericity setters are public driver API with the
  same fate.
- **A change of the ground's BRDF type appends kernels.** `MultiScattRtDriver::notify_update` and
  `TwostreamRtDriver::notify_update` call `initialize_brdf_inputs(new type)` on the existing BRDF driver, which adds
  kernels to the ones already there. Probe `brdf_reinit.py`: a `LidortRtDriver` built for Cox-Munk (kernels 9, 1) and
  notified of an atmosphere whose ground is Lambertian has three kernels (9, 1, 1) and four surface weighting functions,
  where a driver built for Lambertian has one and one; `setup_brdf_inputs(LAMBERTIAN)` then writes the albedo into
  kernel 0, which is still Cox-Munk. One more change indexes past the four kernel slots: Blitz aborts in the debug
  build. It is reachable through `GroundWithCloudHandling`, whose type is the cloud ground's or the clear ground's
  depending on `do_cloud`, when the two differ. `refractor-muses` uses Lambertian for both, so it is latent there.
  Related: nothing observes a `Ground` (`Observer<Ground>` is implemented only by `GroundWithCloudHandling` itself;
  `AtmosphereStandard` registers with absorber, pressure, temperature, altitude and aerosol, `atmosphere_standard.cc:
  217-242`), so the driver hears of a new type only when another part of the atmosphere changes.
- **A downcast without a check.** `FluorescenceEffect` keeps `dynamic_pointer_cast<AtmosphereStandard>(Atm)` without
  testing it and dereferences it in `apply_effect` (`fluorescence_effect.cc:47,84`). Probe `fluor.py`: given an
  `AtmosphereLegacy`, which is an `RtAtmosphere` and answers `column_optical_depth`, the constructor accepts it and
  `apply_effect` aborts the process on Boost's null pointer assertion (debug build; undefined behaviour in release).

### 5. Cross-cutting mechanisms in the families

- *Serialization*: uniform through the `FP_*` macros where present; the gaps are in the table above. The RT classes
  save their constructor arguments instead of their state, which is a reasonable economy (80 MB of Fortran state per
  the comment, 11 MB measured for one LIDORT) with the cost described in section 4.
- *Observers and caches*: `SpurrRt`, `LRadRtBase`, `PCARt` observe the atmosphere and reset their caches;
  `AtmosphereStandard` must also be attached to the state vector by the user, with a comment in `refractor-muses` to
  explain why (`refractor_fm_object_creator.py:860-863`), and there is `attach_children_to_sv` for the parts.
- *Units*: the families take `DoubleWithUnit` and `ArrayWithUnit` at their constructors in most places; the RT seam is
  the exception (degrees, cm^-1, km as bare numbers).
- *Two-phase construction*: `StandardForwardModel` needs `setup_grid()` before `radiance()`; its setters for instrument,
  window and sampling leave the grid built from the old ones (`standard_forward_model.h:35-46, 66-90`; by reading).

### 6. The API as a user meets it

**Task A, an LSI forward model with polarization correction** (what framework's creator does, `rt.py:134-181`, shortened):

```python
sza, zen, azm = (x.convert("deg").value for x in (solar_zenith, observation_zenith, relative_azimuth))
stokes = rf.StokesCoefficientConstant(coeff)
low  = rf.TwostreamRt(atm, stokes, sza, zen, azm, True)
high = rf.LidortRt(atm, stokes, sza, zen, azm, False, 8, rf.Lidort_Pars.instance().maxmoments_input(), True)
low  = rf.LRadRt(low,  spec_win.spectral_bound, sza, zen, azm, False, True, False)
high = rf.LRadRt(high, spec_win.spectral_bound, sza, zen, azm, False, True, True)
rt   = rf.LsiRt(low, rf.HresWrapper(high), rf.HdfFile(lsi_file), "LSI")
fm   = rf.StandardForwardModel(instrument, spec_win, rt, sampling, effects)
fm.setup_grid()
```

Eight classes, which is fair for what it does. What the reader cannot see: the geometry four times, `False, True,
False` against `False, True, True` (pure nadir, use first order, do second order), a constant fetched from a generated
singleton, and a second call to finish constructing the forward model.

**Task B, LIDORT configured the way `refractor-muses` needs it** (`refractor_fm_object_creator.py:984-1007`):

```python
rt = rf.LidortRt(atm, stokes, sza, zen, azm, pure_nadir, nstream, nmom, ms_only, solar, thermal, thermal_scatt)
b = rt.rt_driver.lidort_interface.lidort_modin.mbool()
b.ts_do_focorr(True); b.ts_do_focorr_nadir(True); b.ts_do_focorr_outgoing(False)
b.ts_do_rayleigh_only(True); b.ts_do_double_convtest(False); b.ts_do_deltam_scaling(False)
rt.rt_driver.lidort_interface.lidort_modin.mchapman().ts_earth_radius(6371.0)
```

Twelve positional arguments, then five levels of object and Fortran member names. For `PCARt`, which builds its own
`LidortRt`, the same lines go through `rt.lidort.rt_driver...`. In Python some links of that chain are attributes and
some are calls (`lidort_modin` and `mbool()`; `brdf_sup_inputs_base` and `ts_do_focorr()`), which I got wrong twice
while writing probes. The generated mirror is 174 of the 687 classes in `refractor.framework` (probe `misc.py`);
`refractor-muses` uses 7 of its member functions, framework's Python package none, the hand written drivers about 130
of about 400 per code.

**Task C, a new ground type** (say a Hapke kernel with a Lambertian term): a `Ground` subclass, a new enumerator in
`spurr_brdf_types.h`, new cases in three `switch` statements of `SpurrBrdfDriver`, a decision for `LRadRtBase` and
`RamanSiorisEffect`. Five places in two directories of framework; none of it can be done from a downstream project.

### 7. Size and shape

- `lib/Implementation` is 130 class headers in one directory; the families are visible in the names (9 `ground_*`, 8
  `solar_*`, 8 `nlls_*`, 7 `aerosol_*`, ...). I would not split it into subdirectories now: the names already group, and
  flat includes make a later split cheap.
- In the production library and its installed headers, but not production code: 13 sources of optimization test
  problems (`bard_*`, `brown_*`, `freudenstein_roth_*`, `helical_valley_*`, `jennrich_sampson_*`, `meyer_*`,
  `powell_*`, `rosenbrock2_*`, `model_measure_bard`, `model_measure_meyer`; 769 lines; exported by `librefractor.so`
  per `nm`; used only by tests: search of `lib` without tests, `python/refractor`, `input`, `lib/Lua`, `refractor-muses`);
  `AtmosphereLegacy` (used by four test files as the reference for `AtmosphereStandard` and listed in
  `register_lua.cc`; no test of its own, not serializable, not used by `python/refractor`, `input` or `refractor-muses`).
- Installed, but not usable: `golden_archive.h` (its source is only in `refractor_test_objects`; `nm` finds none of its
  functions in the installed library); `oss_forward_model.h`, `oss_interface.h`, `oss_retrieval_flags.h` in a build
  without `REFRACTOR_OSS` (no `Oss*` symbol in the library). The install rule is "every `*.h` except eleven patterns"
  (`lib/CMakeLists.txt:133-146`), so the next test support header with a new kind of name is installed too.
  `test/sdk_consumer` compiles all headers but links only what `main.cc` uses, so it does not notice.
- `lib/Example` is three readers that tests and Lua use; the name is fine and it is where the test problems could go.

## Recommendations

### DF1 RT settings as a value that is given, kept and saved
- **What and where**: `LidortRt`, `VlidortRt`, `TwostreamRt`, `FirstOrderRt`, `PCARt`, `LRadRt` (constructors);
  `SpurrRt::serialize_full_state`; `lidort_rt.cc:15-47` and its three siblings.
- **Why**: settings beyond the positional constructor arguments are made by writing into the driver or the generated
  mirror, and the default save drops them without a word (probe `rt_roundtrip.py`). The main downstream user configures
  LIDORT exactly this way. A saved forward model that is loaded again then computes with different LIDORT flags.
- **Proposal**: an options struct per code in the style of `NLLSSolverLM::Options` (streams, moments, pure nadir,
  multiple scattering only, sources, sphericity mode, downwelling, first order correction flags, delta-M, earth radius,
  and a short list of "set this Fortran flag" pairs for the rest), taken by the constructor, kept by the RT class,
  serialized, and applied whenever the driver is built, on load included. The existing constructors stay and fill the
  struct. Then `serialize_full_state` is only for debugging. Medium. Additive in C++ and Python. `refractor-muses`:
  replace about 14 lines in `refractor_fm_object_creator.py` by an options object, at its leisure.
  **Smaller version**: keep everything, and make `save` refuse (or log a warning) when the driver's sphericity,
  downwelling or the flags in the modified-inputs structures differ from what a freshly built driver would have. Small.
- **When**: before 2.0, at least the smaller version: it is a wrong answer without an error.

### DF2 The surface as a list of kernels; re-initialization that replaces
- **What and where**: `Ground::spurr_brdf_type` and `surface_parameter`; `SpurrBrdfDriver::initialize_brdf_inputs`,
  `initialize_brdf_kernel`, `setup_brdf_inputs`; `MultiScattRtDriver::notify_update`, `TwostreamRtDriver::notify_update`;
  `LRadRtBase::surface_type`.
- **Why**: one ground type is described in five places, a downstream project cannot add one, the array's meaning is a
  convention (section 3), and the one dynamic path, a type change on a live RT, corrupts the kernel set up (probe
  `brdf_reinit.py`).
- **Proposal**, in two steps. (a) Small, no API change: `initialize_brdf_inputs` resets the four counters before adding
  kernels, with a driver test that changes the type twice; `AtmosphereStandard` observes its ground, or `SpurrRt` asks
  the driver to check the type at each call (one integer comparison). (b) Medium, breaking for `Ground` subclasses:
  `Ground` returns kernel descriptions (kernel id, factor, parameters, which of them have weighting functions), and
  `SpurrBrdfDriver` becomes a loop over them; the composite grounds become data, `EMISSIVITY`, `ROSSLI`, `ROSSLI_SCALED`
  (the three enumerators that are "not a real index from the LIDORT family") disappear, and the kernel ids can live in
  `lib/Interface`. `surface_parameter` can stay as a derived convenience. Touches the nine ground classes, three drivers,
  `LRadRtBase`. `refractor-muses` constructs `GroundLambertian` and `GroundWithCloudHandling` and reads
  `surface_parameter(...)[0]`; unaffected if `surface_parameter` stays.
- **When**: (a) before 2.0; (b) in the design phase if a new surface type is on anyone's list, otherwise later.

### DF3 `RadiativeTransfer` reduced to what a forward model needs, in `lib/Interface`
- **What and where**: `radiative_transfer.h`; `radiative_transfer_fixed_stokes_coefficient.h`; `chapman_boa_rt.h`;
  `radiative_transfer_retrievable.h`, `radiative_transfer_imp_base.h`.
- **Why**: four of five pure virtuals are not part of the contract with the forward model (section 1); every RT
  outside the Stokes family has to stub them, as both downstream RTs do.
- **Proposal**: `RadiativeTransfer` keeps `reflectance` (and `print`, `subobject_list`); `number_stokes`, `stokes`,
  `stokes_and_jacobian` become the interface of `RadiativeTransferFixedStokesCoefficient`, where every caller already
  is; `number_spectrometer` goes there too or goes away. Move the base header (and the retrievable pair, if kept) to
  `lib/Interface`. Decide whether `RadiativeTransferRetrievable` and `RadiativeTransferImpBase` are wanted in C++ at all
  once nanobind lets a Python class derive from `RadiativeTransfer` directly. Small. Breaking only for C++ code that
  calls `stokes` through a `RadiativeTransfer` pointer (none found); `ChapmanBoaRT` loses three `override`s.
  `refractor-muses`: nothing to do; it may delete four stubs.
- **When**: before 2.0, it is cheap and narrows the contract every future RT has to meet.

### DF4 A geometry value type
- **What and where**: every RT constructor, `SpurrRtDriver`, `SpurrBrdfDriver`, `LRadDriver`, `RamanSiorisEffect`,
  `FluorescenceEffect`, `OssForwardModel`.
- **Why**: three bare doubles or arrays in degrees, in two orders (section 2), repeated per RT layer with no check
  that the layers agree. A swapped zenith and azimuth is a plausible result, not an error (both are valid angles).
- **Proposal**: `ViewGeometry` (solar zenith, viewing zenith, relative azimuth, with units; a vector of them per
  spectrometer), built once from `Level1b`. RT constructors and the per-call methods get overloads that take it;
  the drivers' `setup_geometry(double, double, double)` is *replaced*, not reordered, so that existing positional calls
  fail to compile instead of changing meaning. A wrapping RT (`LRadRt`) takes the geometry from the RT it wraps.
  Medium. Additive for the RT classes, breaking for direct driver calls (tests; `refractor-muses` has none).
- **When**: before 2.0 for the type and the drivers; migrating the RT constructors can follow.

### DF5 Stop requiring `AtmosphereStandard` where the interface would do
- **What and where**: `fluorescence_effect.{h,cc}`, `error_analysis.{h,cc}`, `lsi_rt.cc:325`, `pca_rt.h`,
  `chapman_boa_rt.h`, `raman_sioris.h`; `rt_atmosphere.h`.
- **Why**: six consumers are tied to one implementation of an interface, two of them for nothing.
- **Proposal**: small: `FluorescenceEffect` keeps the `RtAtmosphere` it is given (it calls only
  `column_optical_depth`); `ErrorAnalysis` drops the `Atm` argument's member and the include of
  `atmosphere_standard.h` (keep the constructor signature, or deprecate the argument). Medium: `RtAtmosphere` gets
  accessors for its parts (`pressure()`, `temperature()`, `absorber()`, `aerosol()`, null where absent), as it has
  `ground()`; then `PCARt`, `ChapmanBoaRT`, `RamanSiorisEffect` and `LsiRt` take any atmosphere and the three
  includes of `atmosphere_standard.h` from RT headers go. Breaking only for C++ subclasses of `RtAtmosphere`
  outside framework (none found; `refractor-muses` has none).
- **When**: the small part before 2.0; the accessors when a second atmosphere is wanted, or with DF8's check.

### DF6 `PCARt` is given its RTs, as `LsiRt` is
- **What and where**: `pca_rt.{h,cc}`.
- **Why**: it hard-wires LIDORT, 2stream and first order with fixed flags, although it uses only the
  single-wavenumber interface; users reach through it to configure the LIDORT inside
  (`rt.lidort.rt_driver.lidort_interface...`); VLIDORT or another pair cannot be used.
- **Proposal**: a constructor that takes the high accuracy, the low accuracy and the first order RT as
  `RadiativeTransferSingleWn`; the present constructor builds the three and delegates. Small to medium. Additive.
  `refractor-muses`: one call site, optional.
- **When**: with DF1 (the two together remove the reach-through); otherwise later.

### DF7 What is installed and exported is what is supported
- **What and where**: `lib/CMakeLists.txt:133-146` (install), `lib/Implementation/CMakeLists.txt` (test problems,
  `atmosphere_legacy.cc`), `test/sdk_consumer`.
- **Why**: 2.0 introduces the SDK; from then on an installed header is a promise. Today four installed headers declare
  what the library does not contain, and the library exports test problems and a superseded atmosphere (section 7).
- **Proposal**: (a) install rule: skip `golden_archive.h` now, and the three `oss_*.h` unless `OSS_FOUND`; better, name
  the test support headers so one pattern covers them. (b) Move the 13 test problem sources to `lib/Example` (they stay
  in the library and wrapped, since Python tests use `BardNLLSProblem` and the Meyer and Bard `ModelMeasure`s) or, for
  the nine that only C++ tests use, to `refractor_test_objects`. (c) `AtmosphereLegacy` to `lib/Heritage`, with the
  four tests that use it as a reference allowed to include it (the script's rule is about active *library* code), or to
  the test objects if Lua no longer needs it. (d) Optional: `sdk_consumer` checks that every installed header's
  non-inline functions resolve, by linking with `-Wl,--no-undefined` a file that takes the address of one symbol per
  header; or simply a script that every installed `x.h` with an `x.cc` has that `.cc` in the `refractor` target (my
  `scratch/DF/inst.py` is 20 lines). Small. Breaking only for someone who includes those headers (none found).
- **When**: before 2.0.

### DF8 Make the directory rules true and check them
- **What and where**: the bold cells of the table in section 3.
- **Why**: a new reader takes `Interface`, `Implementation`, `Support` for layers; they nearly are, and nothing keeps
  them so.
- **Proposal**: after DF3 (RT base to `Interface`) and DF2b or a move of `spurr_brdf_types.h`, what is left is
  `relative_humidity.h` (a concrete class the aerosol interfaces use: move it to `Interface` as is) and the
  RT-to-Implementation includes (DF5). Then a script beside `check_heritage_includes.py` with three rules: `Support`
  and `StateMapping` include nothing above them; `Interface` includes neither `Implementation` nor `RadiativeTransfer`;
  headers of `Implementation` include no RT header. Moves are `git mv` and CMake lines because includes are by bare
  name. Small. No API change (installed names stay).
- **When**: only if cheap, after DF3; otherwise rewrite `lib/README` to say which rules hold.

### DF9 Lua registrations out of the active sources
- **What and where**: the `#ifdef HAVE_LUA` blocks of 131 active `.cc` files (2,564 lines), `lib/Lua/register_lua.cc`.
- **Why**: every active class file depends on luabind in a build the default tool chain never compiles; the blocks
  carry functions and upward includes (section 3); and removing Lua one day means editing 142 files.
- **Proposal**: move the blocks to `lib/Lua/register_<directory>.cc`, one file per source directory, by script. The
  blocks I read use public constructors and members only (suspected for the rest; the Lua build would say). Then Lua
  depends on the library and not the reverse, and `HAVE_LUA` leaves the active code. Medium, mechanical. No API change.
- **When**: only if Lua stays and the move can be scripted; not before 2.0.

### DF10 Serialization of the active solver, and a check for the rest
- **What and where**: `nlls_solver_lm.{h,cc}`; the 20 class headers of `lib/Implementation` and 2 of
  `lib/RadiativeTransfer` without `FP_SERIALIZABLE` (`nlls_solver_lm`, `pca_binning`,
  `pca_eigensolver`, `error_analysis`, `dispersion_fit`, `gas_vmr_apriori`, `reference_vmr_apriori`,
  `solver_iteration_log`, `output_hdf`, `fp_logger`, `refractive_index`, `atmosphere_legacy`, the OSS three and seven
  test problems).
- **Why**: the gap shows only when an object graph is saved (probe: "unregistered class - derived class not registered
  or exported").
- **Proposal**: serialize `NLLSSolverLM` (its `Options` are plain numbers); add to `check_engine_names.py`, or beside it,
  a list of the classes that are deliberately not serializable, so a new class is either serializable or on the list.
  Small. Additive.
- **When**: before 2.0.

### DF11 The generated mirror: keep it, but out of the RT classes' headers and the top Python namespace
- **What and where**: `lidort_rt_driver.h`, `vlidort_rt_driver.h`, `twostream_driver.h`, `first_order_driver.h` include
  the generated headers, so `lidort_rt.h` brings in about 16,000 lines and `pca_rt.h` about 24,700 (sum of the
  generated headers each includes); 174 mirror classes sit beside the 513 others in `refractor.framework`.
- **Why**: the mirror is an expert interface to one Fortran version; as it stands it is indistinguishable from the
  supported API, and with DF1 the ordinary user no longer needs it.
- **Proposal**: the drivers forward declare the masters and return them from functions defined in the `.cc`; in the
  nanobind phase bind the mirror in a submodule (`refractor.framework.rt_interface`, say) loaded on demand. Medium.
  Breaking for Python code that names the mirror classes from the top namespace (`refractor-muses` only goes through
  attributes of the driver, so it is unaffected).
- **When**: later, with the nanobind phase.

### DF12 One copy of the driver call sequence
- **What and where**: `spurr_rt.cc:192-380, 489-607`; `spurr_rt_driver.cc:19-194`.
- **Why**: the sequence exists in `SpurrRt` and in `SpurrRtDriver::reflectance_*calculate`, the second copy used only
  by tests, and the block that fetches optical properties is repeated four times in `SpurrRt`.
- **Proposal**: a private helper in `SpurrRt` for the optical inputs; `SpurrRt` calls the driver's composed functions
  with "geometry and height grid already set" flags, or the composed functions take a small scene struct that both
  share. Small to medium, internal.
- **When**: only if cheap; do it when DF4 touches these functions anyway.

### DF13 Small things, each a few lines
- One constructor of `AtmosphereStandard` documented as accepting null for aerosol, ground and surface temperature;
  the five others deprecated (they stay for `refractor-muses`, which uses the "no aerosol, no surface temperature" one).
- `FirstOrderRt`: the constructor without geometry its siblings have.
- `LRadRtBase::BrdfType` as an `enum class`, so `COXMUNK` cannot mean two numbers.
- `atmosphere()` or `atmosphere_ptr()`, not both; the same choice for `AtmosphereStandard`'s part accessors.
- `StandardForwardModel`'s setters reset the grid (or rebuild it), so a stale grid cannot be used.
- A common base for `GroundLambertian` and `GroundEmissivityPolynomial`, as `GroundPiecewise` is for the other pair.
- **When**: only if cheap; the first and the fifth before 2.0 if anything.

## Not worth changing

- **One shared library** for the C++, the Fortran interfaces, Heritage and Example. Splitting it would buy a smaller
  link for a consumer that does not exist; Python loads it all anyway.
- **The Fortran names in the generated classes** (`Lidort_Fixed_Boolean`, `ts_do_focorr`). Odd in C++, right for a
  mirror: the vendor's documentation applies unchanged.
- **Each of the four Spurr RT classes repeating about 35 lines of `save`/`load`** to rebuild its driver. Once the
  options are a saved value (DF1) this is three lines each; not worth a template now.
- **`const` methods that mutate caches and the driver** in the RT classes. Documented, and the alternative (non-const
  `reflectance`) would ripple through `ForwardModel`.
- **`HresWrapper`**, a class that exists so a profiler shows two entries. 49 lines, used by the creator; leave it.
- **Virtual inheritance used by some siblings and not others.** No effect a user sees; the binding change will revisit
  the hierarchies anyway.
- **`Eigen3` as a public dependency for one header** (`nlls_solver_lm.h`). Could be hidden behind the `.cc`; the cost
  today is one `find_dependency`.
- **`AbsorberAbsco`'s extra public methods** (`xgas`, pressure weighting function). They are OCO products, not
  absorber behaviour, and would sit better in a free function over the `Absorber` interface, but callers exist and the
  gain is small.
- **Subdirectories inside `lib/Implementation`.** The file names group the families already.

## Bugs noticed in passing

1. `SpurrBrdfDriver::initialize_brdf_inputs` called a second time (from `MultiScattRtDriver::notify_update`,
   `TwostreamRtDriver::notify_update` when the ground's BRDF type changed) appends kernels to the existing ones; the
   third change indexes past the kernel arrays (Blitz abort in Debug). Probe `brdf_reinit.py`. See DF2a.
2. `LidortRt`, `VlidortRt`, `TwostreamRt`, `FirstOrderRt`: settings made on the driver after construction, including
   the public `set_downwelling` and sphericity setters, are silently lost by a save and load unless
   `SpurrRt::serialize_full_state` is set. Probe `rt_roundtrip.py`. See DF1.
3. `FluorescenceEffect` (`fluorescence_effect.cc:47,84`): dereferences an unchecked
   `dynamic_pointer_cast<AtmosphereStandard>`; the cast is not needed (it calls only `column_optical_depth`). With
   another `RtAtmosphere` the process aborts in `apply_effect`. Probe `fluor.py`.
4. `NLLSSolverLM` cannot be serialized ("unregistered class"); its GSL siblings can. Probe `misc.py`.
5. `lib/Example/example_level_1b.h:46,69-70`: the default unit of `altitude` and of `relative_velocity` is `units::deg`
   (used when the dataset has no unit attribute). By reading.
6. `lib/Support/scalar_with_unit.cc` is in no CMake target (search of every `CMakeLists.txt`), so
   `ScalarWithUnit<T>::convert_wave(const Unit&, const SpectralDomain&)`, declared in the installed header, is never
   compiled. Suspected link error if used; not tried.
7. Installed headers without their code: `golden_archive.h` always; `oss_forward_model.h`, `oss_interface.h`,
   `oss_retrieval_flags.h` in a build without OSS (`nm -D` on the installed library: no such symbols).
8. `python/refractor/framework/director/oss_forward_model.py:14,22`: `print("OSS python full constr")` and
   `print("OSS setup_grid")` in package code; and the class is `OSSForwardModel`, one letter case from the C++
   `OssForwardModel`, which is a different algorithm. By reading.
9. `LidortRt::print` (`lidort_rt.cc:132-134`) labels `do_multi_scatt_only` as "Use first order scattering calc" and
   prints `pure_nadir` after it with no label. By reading.
10. `ErrorAnalysis` stores a downcast atmosphere it never uses, and so includes `atmosphere_standard.h` for nothing.
    By reading and search.

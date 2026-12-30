# Several viewing geometries in one call, and changing geometry (VLIDORT, LIDORT, 2stream)

`SpurrRt` can compute the Stokes vector, and with `stokes_and_jacobian_multi_view_single_wn` its Jacobian, for many
viewing geometries that share one atmosphere and surface in a single VLIDORT call. This is faster than one call per
geometry because the atmosphere is solved once and applied to every view. It is available for `VlidortRt`, `LidortRt`
and `TwostreamRt`. The text below describes VLIDORT; the sections "LIDORT" and "2stream" at the end give the differences.

## Calling it

    Sza, Zen, Azm   one dimensional arrays in degrees
    rt.stokes_multi_view_single_wn(wn, sensor_index, Sza, Zen, Azm)
    rt.stokes_and_jacobian_multi_view_single_wn(wn, sensor_index, Sza, Zen, Azm)

The geometries are each solar zenith angle in `Sza` with each (view zenith, relative azimuth) pair taken one to one from
`Zen` and `Azm` (VLIDORT's doublet geometry mode), solar angle varying slowest. The results are
`(Sza.rows() * Zen.rows(), number_stokes())` and, for the Jacobian, `(geometry, number_stokes, state vector)`.
The geometry given to the constructor is used again by the single-geometry methods after the call. Thermal emission
is not allowed in a multi-view call (VLIDORT does not allow it in doublet mode) and raises an exception.

Values and Jacobians agree with one call per geometry to about 1e-12 relative (about 1e-15 in practice), provided the
Fourier convergence is not what limits the difference: VLIDORT tests convergence over all geometries of a call together,
so a call with several views can sum more Fourier terms than a single-view call. Differences at the Fourier accuracy
(default 1e-8) are expected; the tests set `ts_fourier_accuracy(0)` to compare at round-off.

## Limits

The numbers of geometries VLIDORT can hold are compile-time sizes, CMake options in the same way as `VLIDORT_MAXLAYER`:

| Option | Default | Meaning |
|---|---|---|
| `VLIDORT_MAX_SZANGLES` | 8 | solar zenith angles per call |
| `VLIDORT_MAX_USER_VZANGLES` | 1 | viewing zenith angles, and the doublet geometries |
| `VLIDORT_MAX_USER_RELAZMS` | 1 | relative azimuths |

With the defaults only one view fits per call. Set `-DVLIDORT_MAX_USER_VZANGLES=N -DVLIDORT_MAX_USER_RELAZMS=N`
(and `VLIDORT_MAX_SZANGLES` for several solar angles) at configure time to hold N views. A call with more geometries than
the build holds raises an exception. Changing an option in an existing build tree removes the compiled Fortran interface
objects so they are rebuilt with the new layout.

## Cost of the larger limits

The sizes set the size of VLIDORT's static arrays, and larger sizes make single-geometry calls slower, so the defaults were
left as they were. Measured for 15 single calls at one band (Release, one core, spread under 1.5%), relative to the defaults:

| Limits (solar x views x azimuths) | Stokes I | Stokes I, Q, U |
|---|---|---|
| 8 x 1 x 1 (default) | 1.00 | 1.00 |
| 1 x 16 x 16 | 1.15 to 1.18 | 1.04 |
| 1 x 24 x 24 | 1.40 to 1.42 | 1.06 to 1.08 |

With the larger limits, one multi-view call of 15 views is 10 to 13 times faster than 15 single calls at the same limits.
The first-order scattering code that VLIDORT calls zeroes and allocates only what the geometries in use need, so the cost
above is what remains; where it comes from is not analysed.

Observation-geometry mode (`N_USER_OBSGEOMS`, up to `MAX_USER_OBSGEOMS` = 8) is not used by the framework and needs the
solar and view limits to be at least that large.


## LIDORT

`LidortRt` has the same two methods with the same arguments and result shapes (`number_stokes()` is 1). It uses LIDORT's
doublet geometry mode, as VLIDORT does, so the geometry order, the Fourier-convergence note and the rule that thermal
emission raises an exception are the same. The compile-time sizes are CMake options, set at configure time; changing one
rebuilds the Fortran interface objects as for VLIDORT:

| Option | Default | Meaning |
|---|---|---|
| `LIDORT_MAXBEAMS` | 4 | solar zenith angles per call |
| `LIDORT_MAX_USER_STREAMS` | 4 | viewing zenith angles |
| `LIDORT_MAX_USER_RELAZMS` | 3 | relative azimuths |

The number of geometries one call can hold is the smaller of `LIDORT_MAX_USER_STREAMS` and `LIDORT_MAX_USER_RELAZMS`
(views) times `LIDORT_MAXBEAMS` (solar angles). A call with more raises an exception. Setting all three large
fails to link because the static data exceeds 2 GB (16 x 16 x 16 fails; 8 x 8 x 8 and 1 x 24 x 24 link).

Larger limits slow single-geometry calls much more than in VLIDORT. Measured for 15 single calls at one band (Release, one
core), relative to the defaults:

| Limits (solar x views x azimuths) | LIDORT, no Jacobian | LIDORT, Jacobian | 2stream, no Jacobian | 2stream, Jacobian |
|---|---|---|---|---|
| 4 x 4 x 3 (default) | 1.00 | 1.00 | 1.00 | 1.00 |
| 1 x 8 x 8 | 1.13 | 1.04 | 1.03 | 0.83 |
| 1 x 16 x 16 | 4.7 | 2.2 | 1.8 | 0.96 |
| 1 x 24 x 24 | 9.8 | 3.6 | 3.9 | 1.4 |

The defaults are unchanged, so single-view users see no difference. A build that needs many views per call should set the
limits to what it uses, not larger. With 15 views at 1 x 24 x 24 one LIDORT multi-view call is about 14 times faster than
15 single calls without a Jacobian and 12.6 times faster with one.

## 2stream

`TwostreamRt` uses 2stream's observation-geometry mode: each (solar zenith, view zenith, relative azimuth) triplet is its
own beam, so there is less sharing between geometries than in the doublet modes. Arguments and result shapes are as above,
with the geometry order solar angle slowest. 2stream has no size module of its own; `TwostreamRtDriver` takes its sizes from
the LIDORT options above, so the limits are LIDORT's. The number of geometries is at most the smallest of
`LIDORT_MAXBEAMS`, `LIDORT_MAX_USER_STREAMS`, `LIDORT_MAX_USER_RELAZMS` and 8 (`MAX_USER_OBSGEOMS`); a call with more
raises an exception. Thermal emission raises an exception. `MAX_USER_OBSGEOMS` stays 8 even if the LIDORT limits are set
larger, so the count of geometries never exceeds 8.

A 2stream call is cheap (about 0.3 ms per geometry), so the saving is smaller. With 8 views at 8 x 8 x 8, one multi-view
call is 5.2 to 5.6 times faster than 8 single calls without a Jacobian and 2.0 to 2.2 times faster with one. Values and
Jacobians agree with single calls to about 4e-15 relative. Single-call cost at larger limits is in the table above.

## Geometry given in the call

`SpurrRt` (so `VlidortRt`, `LidortRt` and `TwostreamRt`) can take the geometry of a call in two ways.

The constructor with `Sza`, `Zen` and `Azm` arrays sets a *default geometry*, one set of angles per spectrometer. These
arrays are indexed by `sensor_index`. `stokes_single_wn(wn, sensor_index)` and `stokes_and_jacobian_single_wn(wn, sensor_index)`
use the default geometry of that spectrometer, as before.

A caller that processes many targets, each with its own geometry and atmosphere, gives the geometry in the call instead and
keeps one RT object:

    rt.stokes_single_wn_with_geometry(wn, sensor_index, sza, zen, azm)
    rt.stokes_and_jacobian_single_wn_with_geometry(wn, sensor_index, sza, zen, azm)

Here the angles do not depend on `sensor_index`; `sensor_index` only picks the atmosphere and surface. The angles are in
degrees with the constructor's ranges (solar and view zenith 0 to 90, azimuth 0 to 360); an angle out of range raises an
exception. The result equals that of an object built with those angles, and does not depend on the order of the targets.
The geometry set-up is redone only when the angles differ from those of the previous call, so the wavenumbers of one target
share it; the layer heights, optical properties and surface set-up do not depend on the angles. The default geometry is not
changed by these calls.

An object for this use does not need a default geometry. The constructors without the `Sza`, `Zen` and `Azm` arguments
(for example `LidortRt(atm, stokes_coef, pure_nadir, number_streams, number_moments, do_multi_scatt_only)`) build one that
has none: `stokes_single_wn` and `stokes_and_jacobian_single_wn` without angles raise an exception on it, and the calls
above, and the multi-view calls, work.

The calls and the constructors without angles are available from C++ and Python; like the multi-view calls they are not registered for Lua.

Only this object is affected: a wrapper that holds its own angles, such as `LRadRt` or `PCARt`, does not see the angles
given here.

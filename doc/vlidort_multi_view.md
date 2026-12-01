# Several viewing geometries in one VLIDORT call

`SpurrRt` can compute the Stokes vector, and with `stokes_and_jacobian_multi_view_single_wn` its Jacobian, for many
viewing geometries that share one atmosphere and surface in a single VLIDORT call. This is faster than one call per
geometry because VLIDORT solves the atmosphere once and applies it to every view. It is available for `VlidortRt`;
`LidortRt` and `TwostreamRt` still compute one geometry per call.

## Calling it

    Sza, Zen, Azm   one dimensional arrays in degrees
    rt.stokes_multi_view_single_wn(wn, spec_index, Sza, Zen, Azm)
    rt.stokes_and_jacobian_multi_view_single_wn(wn, spec_index, Sza, Zen, Azm)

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


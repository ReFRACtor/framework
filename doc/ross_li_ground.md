# Ross-thick / Li-sparse ground (`GroundRossLi`)

`GroundRossLi` is the surface model of the MODIS BRDF/albedo product (MCD43). The reflectance
of the surface is

    BRDF = Kiso + Kvol * f_vol(geometry) + Kgeo * f_geo(geometry)

where `geometry` is the solar zenith angle, the view zenith angle and the relative azimuth.
`f_vol` is the Ross-thick kernel and `f_geo` is the Li-sparse kernel, with the shape
parameters h/b = 2 and b/r = 1 that the MODIS product uses. The kernels are in the BRDF
supplements of LIDORT and VLIDORT.

## What Kiso, Kvol and Kgeo are in the RT code

The ground has three parameters per band, in this order. Its surface type is
`SpurrBrdfType::ROSSLI` (101). It is not an index from the Spurr codes, it is a framework
value, like `EMISSIVITY`.

| Index | Name | Meaning | Where it goes in the Spurr BRDF supplement |
|---|---|---|---|
| 0 | `Kiso` | isotropic weight | the factor of kernel 0, a Lambertian kernel |
| 1 | `Kvol` | volumetric weight | the factor of kernel 1, `ROSSTHICK` (it has no parameters) |
| 2 | `Kgeo` | geometric weight | the factor of kernel 2, `LISPARSE` (h/b = 2 and b/r = 1, not changed) |

`SpurrBrdfDriver::setup_brdf_inputs` sets this up, in `setup_rossthick_inputs` and
`setup_lisparse_inputs`. The Spurr supplements need the Ross and Li kernels together, and
with a Lambertian or Cox-Munk kernel. This is why `Kiso` is a Lambertian kernel and not a
constant added later. The Jacobians of the surface are with respect to the three weights.

`surface_parameter()` returns the three weights. They are the same at every wavenumber of a
band, because a band of a BRDF product has one set of weights. If you have weights for other
wavelengths (the MODIS product has 7 spectral bands), interpolate them to your own bands
first.

## Which RT codes can use it

- **LIDORT, VLIDORT and First Order** can. They are tested against each other and against
  finite differences (`ross_li_driver_test.cc`, and the `ross_li` cases of
  `first_order_driver_test.cc`).
- **2stream** has its own set of BRDF kernels, and agrees with one-stream LIDORT for both
  surfaces, with all three weights on (`twostream_driver_test.cc`). We found a bug in the
  Li-sparse kernel of 2stream as of framework v1.12.0, and the scaled kernels are new, so this
  needs 2stream built from the source in `thirdparty/2stream` (`-DBUILD_TWOSTREAM=ON`) or a
  newer package. The framework uses an installed `libtwostream.so` if it finds one, so check
  that the one in your build is the one built.
- **`LRadRt`** has no implementation of these kernels, so it cannot use this surface and
  gives an error.

## Changes to the vendored Fortran

The Spurr and 2stream codes are under the GNU General Public License, and the changes are
marked in the code as local additions or local fixes.

- LIDORT 3.8, VLIDORT 2.8 and 2stream: two new kernels, the scaled Ross-thick and the scaled
  Li-sparse kernels, with the kernel indices 20 and 21 (`ROSSTHICK_SCALED_IDX`,
  `LISPARSE_SCALED_IDX`), the dispatch to them, the names in the input checks, and the check
  that Ross and Li kernels come together.
- 2stream: the Li-sparse and Li-dense kernels did not divide the `P` term by `X_INC` (the bug
  that LIDORT and VLIDORT fixed in 2012), and the derivative of `P` and the hot-spot return
  of their linearized versions are as in LIDORT now.

## Limits

- The surface is **not polarized**. With VLIDORT and more than one Stokes parameter, Q and U
  get nothing from the surface (a test checks this). A polarized surface for the vector bands
  needs separate work.
- The Li-sparse kernel has a sharp peak at the hot spot (relative azimuth 180 degrees and equal
  zenith angles) and is large at grazing angles. With 4 RT streams the kernel value there
  differs from the plain Ross-Li formula (Wanner et al. 1995) by up to about 0.07. For example
  at 30/30/180 degrees the kernel is 0.106, and the formula gives 0.179. The difference gets
  smaller with more streams. Elsewhere the two agree to better than 5e-3. See the comment in
  `kernel_values` in `ross_li_driver_test.cc`.

## Python

    from refractor.framework.factory.creator.ground import GroundRossLi

The creator takes `kernel_weights` (bands x 3, with columns Kiso, Kvol, Kgeo),
`band_reference` and `desc_band_name`, and optionally `which_retrieved` (the same shape as
`kernel_weights`) to say which weights are in the state vector.

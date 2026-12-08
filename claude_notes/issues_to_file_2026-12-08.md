# Issues to file on the JPL repository (drafted 2026-12-08, for the maintainer)

The maintainer ruled on 2026-12-08 (FT phase-end review, items 2 and 3): treat today's behaviour as correct for
the modernization (the snapshot tests keep it from changing), and file an issue so a scientist can look at the
underlying question after the plan. This session can't reach the JPL repository, so the texts are here to be
filed by hand. Bug list rows 87 and 156.

**Filed 2026-12-08** on `refractor/framework` (github.jpl.nasa.gov): issue 1 is #131, issue 2 is #132; bug 86
(James McDuffie's list, item 7) was filed as well, as #130.

## Issue 1: LRadRt's Jacobian with respect to the surface albedo disagrees with finite differences by 2 to 4%

`LRadRt` (the L_rad second-order polarization correction wrapping a scalar RT) returns a Jacobian with respect
to the Lambertian albedo that differs from a central finite difference by 4% when it wraps `TwostreamRt`
(0.04677 against 0.04883) and 1.6% when it wraps `LidortRt` (0.04763 against 0.04838); its Q with respect to an
ice aerosol differs by 1 to 2%. The RTs it wraps agree with finite differences to 2e-4, and LRadRt's value from
the Jacobian call equals its value-only call.

At the driver level (`LRadDriver`, a made-up 3-layer atmosphere) the second-order derivative with respect to
the layer optical depth differs from finite differences by about 0.26% (I, Q, U, top layer) in the regular and
enhanced (pseudo-spherical) modes, while the plane-parallel mode agrees to 1e-9, and the first order agrees to
1e-9 in every mode. That points at the second-order pseudo-spherical terms.

Question for a scientist: is this an approximation L_rad makes on purpose (and if so, is its size acceptable
for retrievals), or a bug in the second-order linearization?

Tests that hold today's numbers: `derivative_all_rt/l_rad_rt` (expected failures, against finite differences),
`l_rad_rt_lambertian/jac_second_order_quick`, `l_rad_rt_coxmunk/jac_second_order_quick` (snapshots),
`l_rad_driver` (the second-order d/dtau columns left out). Found by the framework 2.0 test expansion (FT3, FT4).

## Issue 2: PCARt's Jacobian leaves out the derivative of the PCA correction factor

`PCARt` computes the radiance as the two-stream (plus first-order) result times a correction factor from the
principal-component bins, and its Jacobian as corr x (J_2S + J_FO) (`lib/RadiativeTransfer/pca_rt.cc`, around
line 409): the derivative of the correction factor with respect to the state is not included. The PCA
correction routines do provide that derivative (`pca_correction_plus.f90`, now tested against the C++
`correction_3m`/`2m` derivatives to 3e-9).

Question for a scientist: is dropping d(corr)/dx a deliberate approximation (the correction is close to 1 and
varies slowly), and is its effect on retrievals acceptable, or should the Jacobian include it?

Found by the framework 2.0 test expansion (FT4). Today's behaviour is kept by the tests until this is decided.

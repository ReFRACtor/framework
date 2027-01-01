// Tests of the Ross-thick / Li-sparse (ROSSLI) surface in the Spurr drivers.
//
// The surface parameters of ROSSLI are Kiso, Kvol, Kgeo (see GroundRossLi).
// Tests:
//  - with Kvol = Kgeo = 0 the result equals a Lambertian surface of albedo Kiso;
//  - the radiance with only Kvol (or only Kgeo) differs from the Lambertian one
//    by what the kernel's value at the geometry says it should, which is
//    checked against kernel formulas written in this file;
//  - the surface Jacobians equal finite differences.
//
// The kernel formulas below are written from the published definitions (Wanner,
// Li and Strahler 1995; Lucht, Schaaf and Strahler 2000), a plain Ross-thick and
// a Li-sparse kernel. They cross-check the solver and the way the weights are
// passed through. They are not a validation against the MODIS product, whose
// Ross-thick kernel can include a hot-spot term that the plain kernel does not.

#include "lidort_rt_driver.h"
#include "vlidort_rt_driver.h"
#include "unit_test_support.h"
#include "lidort_fixture.h"
#include "vlidort_fixture.h"
#include "spurr_brdf_types.h"
#include <cmath>
#include <algorithm>
#include <numbers>

using namespace FullPhysics;
using namespace blitz;

namespace {
const double PI = std::numbers::pi;

// Ross-thick kernel, relative azimuth in radians (0 = forward scattering
// in the convention of the MODIS kernels, hot spot at phi = 0 and equal zeniths)
double ross_thick(double sza, double vza, double phi)
{
  double cxi = cos(sza) * cos(vza) + sin(sza) * sin(vza) * cos(phi);
  cxi = std::min(1.0, std::max(-1.0, cxi));
  double xi = acos(cxi);
  return ((PI / 2.0 - xi) * cxi + sin(xi)) / (cos(sza) + cos(vza)) - PI / 4.0;
}

// Li-sparse (reciprocal) kernel with h/b = 2 and b/r = 1
double li_sparse(double sza, double vza, double phi, double hb = 2.0,
                 double br = 1.0)
{
  double tp = br * tan(sza), tv = br * tan(vza);
  double sp = atan(tp), sv = atan(tv);
  double cp = cos(sp), cv = cos(sv);
  double cxi = cp * cv + sin(sp) * sin(sv) * cos(phi);
  double d = sqrt(tp * tp + tv * tv - 2.0 * tp * tv * cos(phi));
  double cost =
      hb * sqrt(d * d + pow(tp * tv * sin(phi), 2)) / (1.0 / cp + 1.0 / cv);
  cost = std::min(1.0, std::max(-1.0, cost));
  double t = acos(cost);
  double o = std::numbers::inv_pi * (t - sin(t) * cost) * (1.0 / cp + 1.0 / cv);
  return o - (1.0 / cp + 1.0 / cv) + 0.5 * (1.0 + cxi) / (cp * cv);
}

// The scaled RTLS (sRTLS) kernels of Lyapustin et al. 2025 (Front. Remote Sens. 6:1533803),
// Eqs. 2 to 4, with the hot spot at phi = 0 as in the paper.
double scaled_cosine(double mu)
{
  if(mu >= 0.5)
    return mu;
  double w = mu / 0.5;
  return w * mu + (1.0 - w) * sqrt(mu);
}

double ross_thick_scaled(double sza, double vza, double phi)
{
  double mu0 = cos(sza), mu = cos(vza);
  double cxi =
      mu0 * mu + sqrt(1.0 - mu0 * mu0) * sqrt(1.0 - mu * mu) * cos(phi);
  cxi = std::min(1.0, std::max(-1.0, cxi));
  double xi = acos(cxi);
  double xi0 = 1.5 * PI / 180.0;
  return ((PI / 2.0 - xi) * cxi + sin(xi)) /
             (scaled_cosine(mu) + scaled_cosine(mu0)) *
             (1.0 + 1.0 / (1.0 + xi / xi0)) -
         PI / 4.0;
}

double li_sparse_scaled(double sza, double vza, double phi)
{
  double mu0 = cos(sza), mu = cos(vza);
  double mub0 = scaled_cosine(mu0), mub = scaled_cosine(mu);
  double cxi =
      mu0 * mu + sqrt(1.0 - mu0 * mu0) * sqrt(1.0 - mu * mu) * cos(phi);
  cxi = std::min(1.0, std::max(-1.0, cxi));
  double m = 1.0 / mub + 1.0 / mub0;
  double t0 = tan(sza), t1 = tan(vza);
  double cost = 2.0 / m *
                sqrt(t0 * t0 + t1 * t1 - 2.0 * t0 * t1 * cos(phi) +
                     pow(t0 * t1 * sin(phi), 2));
  cost = std::min(1.0, std::max(-1.0, cost));
  double t = acos(cost);
  double delta = (t - sin(t) * cost - PI) * m / PI;
  return delta + (1.0 + cxi) / (2.0 * mub * mub0);
}

// The scaled RTLS kernels as in the C function kern_RTLS that A. Lyapustin published in January 2023
// for the MODIS MCD19 products (cosines of the zenith angles, relative azimuth in degrees with 180
// at the hot spot, as in the Spurr codes). Kept as written, apart from the names of the arguments.
// It is the same model as Eqs. 2 to 4 of the 2025 paper above, with one difference: the air mass
// term var2 of the Li-sparse kernel uses the unscaled cosines. The two agree when both zenith
// angles are 60 degrees or less, where the cosines are not scaled.
void lyapustin_2023_kernels(double cSZA, double cVZA, double rAZ, double& Fv,
                            double& Fg)
{
  double hb = 2; // h/b; b/r = 1
  double cos_i = cSZA, cos_v = cVZA;
  double cos_i1 = cos_i, cos_v1 = cos_v;
  if(cos_i < 0.5) {
    double w = cos_i / 0.5;
    cos_i1 = w * cos_i + (1 - w) * sqrt(cos_i);
  }
  if(cos_v < 0.5) {
    double w = cos_v / 0.5;
    cos_v1 = w * cos_v + (1 - w) * sqrt(cos_v);
  }
  double cos_ipv1 = cos_i1 + cos_v1;
  double cos_iv1 = cos_i1 * cos_v1;
  double sec_ipv1 = 1. / cos_i1 + 1. / cos_v1;
  double sin_i = sqrt(1 - cos_i * cos_i), tg_i = sin_i / cos_i;
  double sin_v = sqrt(1 - cos_v * cos_v), tg_v = sin_v / cos_v;
  double cos_iv = cos_i * cos_v, sin_iv = sin_i * sin_v;
  double var2 = 1. / cos_i + 1. / cos_v;
  double tg_iv = tg_i * tg_v, tg2_iv = tg_iv * tg_iv,
         tg2 = tg_i * tg_i + tg_v * tg_v;
  double cos_az = -cos(PI / 180.0 *
                       rAZ); // the published code has the hot spot at rAZ = 180
  // Ross-thick with the hot-spot factor
  double cDsita = std::min(1.0, std::max(-1.0, cos_iv + sin_iv * cos_az));
  double phaseAng = acos(cDsita) / (PI / 180.0);
  double rHS = 1 + 1. / (1 + phaseAng / 1.5);
  Fv = ((PI / 2 - acos(cDsita)) * cDsita + sqrt(1 - cDsita * cDsita)) /
           cos_ipv1 * rHS -
       PI / 4;
  // Li-sparse, reciprocal, with the scaled cosines
  double D2 = fabs(tg2 - 2 * tg_iv * cos_az);
  double cost = hb * sqrt(D2 + tg2_iv * (1 - cos_az * cos_az)) / var2;
  cost = std::min(1.0, std::max(-1.0, cost));
  double t = acos(cost);
  double O = (t - sqrt(1. - cost * cost) * cost) * var2 / PI;
  Fg = (1 + cDsita) / (2 * cos_iv1) - (sec_ipv1 - O);
}
}

// A thin, almost transparent atmosphere, so the reflectance is dominated by the
// surface term and the kernel value can be read from it.

BOOST_FIXTURE_TEST_SUITE(ross_li_lidort, GlobalFixture)

class RossLiLidort : public LidortDriverRossLiFixture {
public:
  explicit RossLiLidort(SpurrBrdfType stype = SpurrBrdfType::ROSSLI)
  {
    if(stype != SpurrBrdfType::ROSSLI) {
      surface_type = stype;
      lidort_driver.reset(new LidortRtDriver(nstreams, nmoms,
                                             do_multiple_scattering_only,
                                             surface_type, zen, pure_nadir));
      lidort_driver->lidort_interface()
          ->lidort_modin()
          .mbool()
          .ts_do_deltam_scaling(false);
      lidort_driver->set_plane_parallel();
    }
    taur = 1.0e-6 / nlayer;
    taug = 1.0e-6 / nlayer;
    od = taur + taug;
    ssa = 0;
    ssa.value() = taur / od.value();
    sza = 30.0;
    zen = 20.0;
    azm = 40.0;
  }
  double refl(const Array<double, 1>& sp)
  {
    Array<double, 1> r = lidort_driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, sp, od.value(),
        ssa.value(), pf.value());
    return r(0);
  }
};

BOOST_AUTO_TEST_CASE(reduces_to_lambertian)
{
  RossLiLidort t;
  // Kvol = Kgeo = 0: the same as a Lambertian surface of albedo Kiso
  LidortDriverLambertianFixture lam;
  lam.taur = t.taur;
  lam.taug = t.taug;
  lam.od = t.od;
  lam.ssa = t.ssa;
  Array<double, 1> lsp(1);
  lsp = 0.17;
  Array<double, 1> lr = lam.lidort_driver->reflectance_calculate(
      lam.heights, t.sza(0), t.azm(0), t.zen(0), lam.surface_type, lsp,
      lam.od.value(), lam.ssa.value(), lam.pf.value());

  t.surface_params = 0.17, 0.0, 0.0;
  BOOST_CHECK_CLOSE(t.refl(t.surface_params), lr(0), 1e-6);
}

BOOST_AUTO_TEST_CASE(kernel_values)
{
  // The reflectance is, to first order in the optical depth (2e-6), the surface
  // term: mu0/pi times the surface BRDF-weighted value. A unit Kiso gives the
  // Lambertian response R_lam(sza), and a unit Kvol (Kgeo) gives R_lam(sza) times
  // the kernel value. So (response to Kvol) / (response to Kiso) is the Ross-thick
  // kernel, and the same for Li-sparse, which are compared with the formulas
  // in this file.
  //
  // The framework's relative azimuth (view azimuth minus sun azimuth) is 180 degrees
  // at the hot spot, as in the Spurr codes. The formulas in this file take the
  // relative azimuth as 0 at the hot spot, found here by comparison with the
  // solver, so they are called with 180 degrees minus the azimuth.
  //
  // The Ross-thick kernel is smooth and agrees with the formula in this file to the
  // tolerance below everywhere. The Li-sparse kernel has a sharp feature at the hot
  // spot (relative azimuth 180 degrees with equal zenith angles) and is large at
  // grazing angles (about -4.6 at 70/70 degrees). The supplement integrates the BRDF
  // on a quadrature of 50 streams and, for the radiance, the RT streams (4 here),
  // which resolve those regions only approximately. At 30/30/170 degrees the kernel
  // is 0.046 at 4 RT streams and 0.030 at 10, against 0.0285 from the formula. At
  // 70/70/20 degrees it is -4.544 at 4 streams and -4.625 at 10, against -4.620.
  // So Li-sparse is held to a looser tolerance at the hot spot and at grazing angles,
  // and to 5e-3 elsewhere. A bigger miss means the solver's kernel and the formula
  // here disagree.
  struct Geom {
    double sza, vza, azm;
    bool near_hot_spot;
  };
  const Geom geoms[] = {
      {.sza = 30, .vza = 20, .azm = 40, .near_hot_spot = false},
      {.sza = 30, .vza = 20, .azm = 170, .near_hot_spot = false},
      {.sza = 30, .vza = 30, .azm = 180, .near_hot_spot = true} /* hot spot */,
      {.sza = 60, .vza = 45, .azm = 100, .near_hot_spot = false},
      {.sza = 10, .vza = 0.5, .azm = 0, .near_hot_spot = false},
      {.sza = 50, .vza = 65, .azm = 300, .near_hot_spot = false},
      {.sza = 70, .vza = 70, .azm = 20, .near_hot_spot = true},
      {.sza = 30, .vza = 30, .azm = 170, .near_hot_spot = true}};
  for(const Geom& g : geoms) {
    BOOST_TEST_CONTEXT("sza=" << g.sza << " vza=" << g.vza << " azm=" << g.azm)
    {
      RossLiLidort t;
      t.sza = g.sza;
      t.zen = g.vza;
      t.azm = g.azm;
      double s = g.sza * PI / 180.0, v = g.vza * PI / 180.0,
             phi = PI - g.azm * PI / 180.0;
      Array<double, 1> sp(3);
      sp = 0.0, 0.0, 0.0;
      double r0 = t.refl(sp);
      sp = 1.0, 0.0, 0.0;
      double rlam = t.refl(sp) - r0;
      sp = 0.0, 1.0, 0.0;
      double rvol = t.refl(sp) - r0;
      sp = 0.0, 0.0, 1.0;
      double rgeo = t.refl(sp) - r0;
      BOOST_CHECK_SMALL(rvol / rlam - ross_thick(s, v, phi), 2e-3);
      BOOST_CHECK_SMALL(rgeo / rlam - li_sparse(s, v, phi),
                        g.near_hot_spot ? 0.1 : 5e-3);
    }
  }
}

// Scaled RTLS (sRTLS) surface, Lyapustin et al. 2025. The same measurement as kernel_values,
// against Eqs. 2 to 4 of the paper written above.
//
// The hot-spot factor makes the scaled Ross-thick kernel peak sharply at the hot spot
// (1.03 at 30/30/180 degrees, against 0.12 for the standard kernel), and the quadrature of
// the supplement and the RT streams resolve a peak that narrow only approximately: at that
// geometry the solver gives 0.49, 0.63 and 0.67 at 4, 8 and 10 RT streams. The same holds
// for the Li-sparse kernel near the hot spot and at grazing angles, as in kernel_values.
// Away from the hot spot the solver agrees with the paper's formula to the tolerance below,
// and the miss falls as streams are added (at 58.5/60/222 degrees the Ross-thick kernel is
// 0.559, 0.571 and 0.603 against 0.589).
BOOST_AUTO_TEST_CASE(scaled_kernel_values)
{
  // tolerance per geometry: tight away from the hot spot, loose at it, intermediate at
  // large zenith angles where the kernels are large
  struct Geom {
    double sza, vza, azm, tol_vol, tol_geo;
  };
  const Geom geoms[] = {
      {.sza = 30, .vza = 20, .azm = 40, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 30, .vza = 20, .azm = 170, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 60, .vza = 45, .azm = 100, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 10, .vza = 0.5, .azm = 0, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 58.5, .vza = 45, .azm = 100, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 58.5, .vza = 70, .azm = 45, .tol_vol = 5e-3, .tol_geo = 5e-2},
      {.sza = 50, .vza = 65, .azm = 300, .tol_vol = 5e-3, .tol_geo = 5e-2},
      {.sza = 75, .vza = 40, .azm = 120, .tol_vol = 5e-3, .tol_geo = 5e-2},
      {.sza = 40, .vza = 72, .azm = 200, .tol_vol = 5e-3, .tol_geo = 5e-2},
      {.sza = 58.5,
       .vza = 60,
       .azm = 222,
       .tol_vol = 0.1,
       .tol_geo = 0.1}, // large angles and close to the principal plane
      {.sza = 30,
       .vza = 30,
       .azm = 170,
       .tol_vol = 0.1,
       .tol_geo = 0.1}, // 10 degrees from the hot spot
      {.sza = 30,
       .vza = 30,
       .azm = 180,
       .tol_vol = 0.6,
       .tol_geo = 0.1}, // the hot spot
      {.sza = 70, .vza = 70, .azm = 20, .tol_vol = 0.5, .tol_geo = 0.2}};
  for(const Geom& g : geoms) {
    BOOST_TEST_CONTEXT("sza=" << g.sza << " vza=" << g.vza << " azm=" << g.azm)
    {
      RossLiLidort t(SpurrBrdfType::ROSSLI_SCALED);
      t.sza = g.sza;
      t.zen = g.vza;
      t.azm = g.azm;
      double s = g.sza * PI / 180.0, v = g.vza * PI / 180.0,
             phi = PI - g.azm * PI / 180.0;
      Array<double, 1> sp(3);
      sp = 0.0, 0.0, 0.0;
      double r0 = t.refl(sp);
      sp = 1.0, 0.0, 0.0;
      double rlam = t.refl(sp) - r0;
      sp = 0.0, 1.0, 0.0;
      double rvol = t.refl(sp) - r0;
      sp = 0.0, 0.0, 1.0;
      double rgeo = t.refl(sp) - r0;
      BOOST_CHECK_SMALL(rvol / rlam - ross_thick_scaled(s, v, phi), g.tol_vol);
      BOOST_CHECK_SMALL(rgeo / rlam - li_sparse_scaled(s, v, phi), g.tol_geo);
    }
  }
}

// The published 2023 kernel code against the formulas of the 2025 paper, without the solver.
// Fv agrees everywhere. Fg agrees when both zenith angles are 60 degrees or less and differs above,
// where the 2023 code does not use the scaled cosines in var2.
BOOST_AUTO_TEST_CASE(lyapustin_2023_kernel_against_paper_formulas)
{
  double max_below = 0, max_above = 0, max_fv = 0;
  for(int sza = 0; sza <= 80; sza += 5)
    for(int vza = 0; vza <= 80; vza += 5)
      for(int azm = 0; azm <= 360; azm += 20) {
        double fv, fg;
        lyapustin_2023_kernels(cos(sza * PI / 180.0), cos(vza * PI / 180.0),
                               azm, fv, fg);
        double s = sza * PI / 180.0, v = vza * PI / 180.0,
               phi = PI - azm * PI / 180.0;
        max_fv = std::max(max_fv, fabs(fv - ross_thick_scaled(s, v, phi)));
        double dg = fabs(fg - li_sparse_scaled(s, v, phi));
        if(sza <= 60 && vza <= 60)
          max_below = std::max(max_below, dg);
        else
          max_above = std::max(max_above, dg);
      }
  BOOST_CHECK_SMALL(max_fv, 1e-9);
  BOOST_CHECK_SMALL(max_below, 1e-9);
  BOOST_CHECK(max_above > 0.1);
}

// The solver's scaled kernels against the 2023 code, by the measurement of kernel_values. Both zenith
// angles are 60 degrees or less, where the 2023 code and the paper are the same model. The tolerances
// are those of scaled_kernel_values at the same geometries.
BOOST_AUTO_TEST_CASE(scaled_kernel_values_lyapustin_2023)
{
  struct Geom {
    double sza, vza, azm, tol_vol, tol_geo;
  };
  const Geom geoms[] = {
      {.sza = 30, .vza = 20, .azm = 40, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 30, .vza = 20, .azm = 170, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 60, .vza = 45, .azm = 100, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 10, .vza = 0.5, .azm = 0, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 58.5, .vza = 45, .azm = 100, .tol_vol = 5e-3, .tol_geo = 5e-3},
      {.sza = 30, .vza = 30, .azm = 170, .tol_vol = 0.1, .tol_geo = 0.1},
      {.sza = 30,
       .vza = 30,
       .azm = 180,
       .tol_vol = 0.6,
       .tol_geo = 0.1} /* the hot spot */};
  for(const Geom& g : geoms) {
    BOOST_TEST_CONTEXT("sza=" << g.sza << " vza=" << g.vza << " azm=" << g.azm)
    {
      RossLiLidort t(SpurrBrdfType::ROSSLI_SCALED);
      t.sza = g.sza;
      t.zen = g.vza;
      t.azm = g.azm;
      double fv, fg;
      lyapustin_2023_kernels(cos(g.sza * PI / 180.0), cos(g.vza * PI / 180.0),
                             g.azm, fv, fg);
      Array<double, 1> sp(3);
      sp = 0.0, 0.0, 0.0;
      double r0 = t.refl(sp);
      sp = 1.0, 0.0, 0.0;
      double rlam = t.refl(sp) - r0;
      sp = 0.0, 1.0, 0.0;
      double rvol = t.refl(sp) - r0;
      sp = 0.0, 0.0, 1.0;
      double rgeo = t.refl(sp) - r0;
      BOOST_CHECK_SMALL(rvol / rlam - fv, g.tol_vol);
      BOOST_CHECK_SMALL(rgeo / rlam - fg, g.tol_geo);
    }
  }
}

BOOST_AUTO_TEST_CASE(scaled_equals_standard_li_sparse_below_60_degrees)
{
  // With both zenith angles at 60 degrees or less the cosines are not scaled, and the
  // scaled Li-sparse kernel is the standard one. (The scaled Ross-thick kernel always has the
  // hot-spot factor, so it differs from the standard one.) The two formulas agree to 1e-16
  // when evaluated directly. In the solver the reflectance differs by about 3e-6 percent,
  // from the different order of the operations before the quadrature.
  RossLiLidort std_(SpurrBrdfType::ROSSLI), scl(SpurrBrdfType::ROSSLI_SCALED);
  for(double azm : {20.0, 100.0, 250.0}) {
    std_.azm = azm;
    scl.azm = azm;
    Array<double, 1> sp(3);
    sp = 0.0, 0.0, 1.0;
    double a = std_.refl(sp);
    double b = scl.refl(sp);
    BOOST_CHECK_CLOSE(a, b, 1e-3);
  }
}

BOOST_AUTO_TEST_CASE(scaled_ross_thick_differs_from_standard)
{
  // The hot-spot factor is not small anywhere near the hot spot
  RossLiLidort std_(SpurrBrdfType::ROSSLI), scl(SpurrBrdfType::ROSSLI_SCALED);
  std_.zen = 30.0;
  scl.zen = 30.0;
  std_.azm = 175.0;
  scl.azm = 175.0;
  Array<double, 1> sp(3);
  sp = 0.0, 1.0, 0.0;
  double a = std_.refl(sp), b = scl.refl(sp);
  BOOST_CHECK(fabs(b - a) > 0.05);
}

BOOST_AUTO_TEST_CASE(scaled_surface_jacobian_fd)
{
  RossLiLidort t(SpurrBrdfType::ROSSLI_SCALED);
  t.sza = 58.5;
  t.zen = 65.0;
  t.azm = 100.0;
  t.surface_params = 0.17, 0.08, 0.03;
  ArrayAd<double, 1> surf(t.surface_params.shape(), 3);
  surf.value() = t.surface_params;
  surf.jacobian() = 0.0;
  for(int i = 0; i < 3; ++i)
    surf.jacobian()(i, i) = 1.0;
  Array<double, 1> refl(1);
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param;
  Array<double, 1> jac_surf_temp;
  Array<double, 2> jac_atm_temp;
  t.lidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surf, t.od,
      t.ssa, t.pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
  for(int p = 0; p < 3; ++p) {
    Array<double, 1> sp(t.surface_params.copy());
    double eps = 1e-6;
    sp(p) += eps;
    double fd = (t.refl(sp) - refl(0)) / eps;
    BOOST_CHECK_CLOSE(jac_surf_param(p, 0), fd, 1e-3);
  }
}

BOOST_AUTO_TEST_CASE(surface_jacobian_fd)
{
  RossLiLidort t;
  t.surface_params = 0.17, 0.08, 0.03;
  ArrayAd<double, 1> surf(t.surface_params.shape(), 3);
  surf.value() = t.surface_params;
  surf.jacobian() = 0.0;
  for(int i = 0; i < 3; ++i)
    surf.jacobian()(i, i) = 1.0;
  Array<double, 1> refl(1);
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param;
  Array<double, 1> jac_surf_temp;
  Array<double, 2> jac_atm_temp;
  t.lidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surf, t.od,
      t.ssa, t.pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
  BOOST_CHECK_CLOSE(refl(0), t.refl(t.surface_params), 1e-6);
  for(int p = 0; p < 3; ++p) {
    Array<double, 1> sp(t.surface_params.copy());
    double eps = 1e-6;
    sp(p) += eps;
    double fd = (t.refl(sp) - refl(0)) / eps;
    BOOST_CHECK_CLOSE(jac_surf_param(p, 0), fd, 1e-3);
  }
}

// The scalar VLIDORT and LIDORT see the same surface
class RossLiVlidortScalar : public VLidortDriverRossLiFixture {
public:
  RossLiVlidortScalar() : VLidortDriverRossLiFixture(1) {}
};

BOOST_AUTO_TEST_CASE(agrees_with_vlidort_scalar)
{
  RossLiLidort tl;
  RossLiVlidortScalar tv;
  tv.taur = tl.taur;
  tv.taug = tl.taug;
  tv.od = tl.od;
  tv.ssa = tl.ssa;
  tv.sza = 30.0;
  tv.zen = 20.0;
  tv.azm = 40.0;
  tl.surface_params = 0.17, 0.08, 0.03;
  tv.surface_params = 0.17, 0.08, 0.03;
  Array<double, 1> rv = tv.vlidort_driver->reflectance_calculate(
      tv.heights, tv.sza(0), tv.azm(0), tv.zen(0), tv.surface_type,
      tv.surface_params, tv.od.value(), tv.ssa.value(), tv.pf.value());
  BOOST_CHECK_CLOSE(rv(0), tl.refl(tl.surface_params), 1e-4);
}

// The scalar VLIDORT and LIDORT see the same scaled surface, at a geometry above 60 degrees
class RossLiVlidortScaled : public VLidortDriverRossLiFixture {
public:
  RossLiVlidortScaled() : VLidortDriverRossLiFixture(1)
  {
    surface_type = SpurrBrdfType::ROSSLI_SCALED;
    vlidort_driver.reset(
        new VLidortRtDriver(nstreams, nmoms, do_multiple_scattering_only,
                            surface_type, zen, pure_nadir, nstokes));
    vlidort_driver->vlidort_interface()
        ->vlidort_modin()
        .mbool()
        .ts_do_deltam_scaling(false);
    vlidort_driver->set_plane_parallel();
    taur = 1.0e-6 / nlayer;
    taug = 1.0e-6 / nlayer;
    od = taur + taug;
    ssa = 0;
    ssa.value() = taur / od.value();
  }
};

BOOST_AUTO_TEST_CASE(scaled_agrees_with_vlidort)
{
  RossLiVlidortScaled tv;
  RossLiLidort tl(SpurrBrdfType::ROSSLI_SCALED);
  for(int i = 0; i < 2; ++i) {
    double sza = i == 0 ? 30.0 : 58.5, vza = i == 0 ? 20.0 : 68.0,
           azm = i == 0 ? 40.0 : 222.0;
    tl.sza = sza;
    tl.zen = vza;
    tl.azm = azm;
    tv.sza = sza;
    tv.zen = vza;
    tv.azm = azm;
    Array<double, 1> sp(3);
    sp = 0.17, 0.08, 0.03;
    Array<double, 1> rv = tv.vlidort_driver->reflectance_calculate(
        tv.heights, tv.sza(0), tv.azm(0), tv.zen(0), tv.surface_type, sp,
        tv.od.value(), tv.ssa.value(), tv.pf.value());
    BOOST_CHECK_CLOSE(rv(0), tl.refl(sp), 1e-3);
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ross_li_vlidort, GlobalFixture)

class RossLiVlidort : public VLidortDriverRossLiFixture {
public:
  explicit RossLiVlidort(int ns = 1,
                         SpurrBrdfType stype = SpurrBrdfType::ROSSLI)
    : VLidortDriverRossLiFixture(ns)
  {
    if(stype != SpurrBrdfType::ROSSLI) {
      surface_type = stype;
      vlidort_driver.reset(
          new VLidortRtDriver(nstreams, nmoms, do_multiple_scattering_only,
                              surface_type, zen, pure_nadir, nstokes));
      vlidort_driver->vlidort_interface()
          ->vlidort_modin()
          .mbool()
          .ts_do_deltam_scaling(false);
      vlidort_driver->set_plane_parallel();
    }
    taur = 1.0e-6 / nlayer;
    taug = 1.0e-6 / nlayer;
    od = taur + taug;
    ssa = 0;
    ssa.value() = taur / od.value();
    sza = 30.0;
    zen = 20.0;
    azm = 40.0;
  }
  double refl(const Array<double, 1>& sp)
  {
    Array<double, 1> r = vlidort_driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, sp, od.value(),
        ssa.value(), pf.value());
    return r(0);
  }
};

BOOST_AUTO_TEST_CASE(reduces_to_lambertian)
{
  RossLiVlidort t;
  VLidortDriverLambertianFixture lam(1);
  lam.taur = t.taur;
  lam.taug = t.taug;
  lam.od = t.od;
  lam.ssa = t.ssa;
  Array<double, 1> lsp(1);
  lsp = 0.17;
  Array<double, 1> lr = lam.vlidort_driver->reflectance_calculate(
      lam.heights, t.sza(0), t.azm(0), t.zen(0), lam.surface_type, lsp,
      lam.od.value(), lam.ssa.value(), lam.pf.value());
  t.surface_params = 0.17, 0.0, 0.0;
  BOOST_CHECK_CLOSE(t.refl(t.surface_params), lr(0), 1e-6);
}

BOOST_AUTO_TEST_CASE(surface_jacobian_fd)
{
  RossLiVlidort t;
  t.surface_params = 0.17, 0.08, 0.03;
  ArrayAd<double, 1> surf(t.surface_params.shape(), 3);
  surf.value() = t.surface_params;
  surf.jacobian() = 0.0;
  for(int i = 0; i < 3; ++i)
    surf.jacobian()(i, i) = 1.0;
  Array<double, 1> refl(1);
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param;
  Array<double, 1> jac_surf_temp;
  Array<double, 2> jac_atm_temp;
  t.vlidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surf, t.od,
      t.ssa, t.pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
  BOOST_CHECK_CLOSE(refl(0), t.refl(t.surface_params), 1e-6);
  for(int p = 0; p < 3; ++p) {
    Array<double, 1> sp(t.surface_params.copy());
    double eps = 1e-6;
    sp(p) += eps;
    double fd = (t.refl(sp) - refl(0)) / eps;
    BOOST_CHECK_CLOSE(jac_surf_param(p, 0), fd, 1e-3);
  }
}

BOOST_AUTO_TEST_CASE(intensity_unchanged_with_stokes_3)
{
  // With nstokes = 3 the surface is unpolarized (see GroundRossLi): the intensity
  // is the same as for nstokes = 1 and Q and U get no contribution from the surface.
  RossLiVlidort t1(1);
  RossLiVlidort t3(3);
  t1.surface_params = 0.17, 0.08, 0.03;
  t3.surface_params = 0.17, 0.08, 0.03;
  double i1 = t1.refl(t1.surface_params);
  Array<double, 1> r3 = t3.vlidort_driver->reflectance_calculate(
      t3.heights, t3.sza(0), t3.azm(0), t3.zen(0), t3.surface_type,
      t3.surface_params, t3.od.value(), t3.ssa.value(), t3.pf.value());
  BOOST_CHECK_CLOSE(r3(0), i1, 1e-4);
  BOOST_CHECK_SMALL(r3(1), 1e-6);
  BOOST_CHECK_SMALL(r3(2), 1e-6);
}

// Origin: bug hunt round 1, bug list row 328
// Checks the Jacobian by the three surface parameters against the finite
// difference, for an atmosphere where the surface sees the scattering. Of
// the nl layers the first Nlayer_no_scat don't scatter, which makes VLIDORT
// solve the boundary value problem of the others only ("telescoped").
void check_thick_surface_jacobian(int nl, int Nstokes, int Nlayer_no_scat = 0)
{
  const int nmom = 8;
  const double zen = 60, sza = 65, azm = 20;
  Array<double, 1> zen_a(1);
  zen_a = zen;
  VLidortRtDriver d(4, nmom, false, SpurrBrdfType::ROSSLI, zen_a, false,
                    Nstokes);
  auto& mbool = d.vlidort_interface()->vlidort_modin().mbool();
  mbool.ts_do_deltam_scaling(false);
  d.set_plane_parallel();
  if(Nlayer_no_scat > 0) {
    auto& fixin = d.vlidort_interface()->vlidort_fixin();
    fixin.f_bool().ts_do_specialist_option_2(true);
    fixin.cont().ts_nlayers_noms(Nlayer_no_scat);
  }
  Array<double, 1> heights(nl + 1);
  for(int i = 0; i <= nl; ++i)
    heights(i) = 100.0 * (nl - i) / nl;
  ArrayAd<double, 1> od(nl, 1), ssa(nl, 1), surf(3, 3);
  ArrayAd<double, 3> pf(nmom, nl, 6, 1);
  od.value() = 1.0 / nl;
  od.jacobian() = 0;
  ssa.value() = 0.9;
  ssa.jacobian() = 0;
  pf.value() = 0;
  pf.jacobian() = 0;
  pf.value()(0, Range::all(), 0) = 1;
  for(int m = 1; m < nmom; ++m)
    pf.value()(m, Range::all(), 0) = (2 * m + 1) * std::pow(0.7, m);
  surf.value() = 0.17, 0.08, 0.03;
  surf.jacobian() = 0;
  for(int i = 0; i < 3; ++i)
    surf.jacobian()(i, i) = 1;
  const auto refl = [&](const Array<double, 1>& s) {
    return d.reflectance_calculate(heights, sza, azm, zen,
                                   SpurrBrdfType::ROSSLI, s, od.value(),
                                   ssa.value(), pf.value())(0);
  };
  Array<double, 1> r, jt;
  Array<double, 3> ja;
  Array<double, 2> js, jat;
  d.reflectance_and_jacobian_calculate(heights, sza, azm, zen,
                                       SpurrBrdfType::ROSSLI, surf, od, ssa, pf,
                                       r, ja, js, jt, jat);
  js.reference(js.copy());
  for(int p = 0; p < 3; ++p) {
    const double eps = 1e-4;
    Array<double, 1> up(surf.value().copy()), down(surf.value().copy());
    up(p) += eps;
    down(p) -= eps;
    BOOST_CHECK_CLOSE(js(p, 0), (refl(up) - refl(down)) / (2 * eps), 1e-3);
  }
}

BOOST_AUTO_TEST_CASE(surface_jacobian_fd_single_layer)
{
  for(int nstokes : {1, 3}) {
    check_thick_surface_jacobian(1, nstokes);
    check_thick_surface_jacobian(2, nstokes);
  }
}

BOOST_AUTO_TEST_CASE(surface_jacobian_fd_single_active_layer)
{
  for(int nstokes : {1, 3}) {
    check_thick_surface_jacobian(3, nstokes, 2); // one layer scatters
    check_thick_surface_jacobian(3, nstokes, 1); // two do
  }
}

BOOST_AUTO_TEST_SUITE_END()

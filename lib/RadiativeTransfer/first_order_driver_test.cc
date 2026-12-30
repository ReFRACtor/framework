#include "first_order_driver.h"
#include "unit_test_support.h"
#include "thermal_jacobian_check.h"

#include "spurr_brdf_types.h"
#include "planck.h"
#include "lidort_rt_driver.h"
#include "old_constant.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(first_order_driver, GlobalFixture)

void test_first_order(SpurrBrdfType surface_type,
                      ArrayAd<double, 1>& surface_params,
                      ArrayAd<double, 1>& taug, ArrayAd<double, 1>& taur,
                      ArrayAd<double, 1> taua, Array<double, 1>& pert_atm,
                      Array<double, 1>& pert_surf, bool do_solar,
                      bool do_thermal, int sphericity_mode,
                      bool do_deltam_scaling, bool debug_output,
                      bool downwelling = false)
{
  blitz::Array<double, 1> sza, zen, azm;
  sza.resize(1);
  zen.resize(1);
  azm.resize(1);
  sza = 1.0e-5;
  zen = 1.0e-5;
  azm = 1.0e-5;
  bool pure_nadir = false;
  int nstreams = 1;
  int nmoms = 2;

  // Aerosol properties
  double aer_prop_ssa = 0.9;
  double aer_prop_asym = 0.7;
  double depol = 0.0;

  int nlayer = taug.rows();
  int nparam = taug.number_variable();

  // Set up convenience ranges
  Range all = Range::all();
  Range rjac(0, nparam - 1);
  Range rlay(0, nlayer - 1);
  Range rsurf(0, surface_params.number_variable() - 1);
  Array<double, 1> refl_fo(1);
  Array<double, 1> refl_lid(1);

  blitz::Array<double, 3> jac_atm_fo;
  blitz::Array<double, 2> jac_surf_param_fo;
  blitz::Array<double, 1> jac_surf_temp_fo;
  blitz::Array<double, 2> jac_atm_temp_fo;

  blitz::Array<double, 3> jac_atm_lid;
  blitz::Array<double, 2> jac_surf_param_lid;
  blitz::Array<double, 1> jac_surf_temp_lid;
  blitz::Array<double, 2> jac_atm_temp_lid;

  FirstOrderDriver fo_driver = FirstOrderDriver(nlayer, surface_type, nstreams,
                                                nmoms, do_solar, do_thermal);

  // Configure sphericity and phase function affecting options
  switch(sphericity_mode) {
  case 0:
    if(debug_output)
      std::cerr << "Plane Parallel" << '\n';
    fo_driver.set_plane_parallel();
    break;
  case 1:
    if(debug_output)
      std::cerr << "Psuedo-Spherical" << '\n';
    fo_driver.set_pseudo_spherical();
    break;
  case 2:
    if(debug_output)
      std::cerr << "Line of Sight" << '\n';
    fo_driver.set_line_of_sight();
    break;
  default:
    throw Exception("Unknown sphericity_mode value");
  }

  if(debug_output) {
    std::cerr << "Do Delta-M Scaling: "
              << (do_deltam_scaling ? "True" : "False") << '\n'
              << "--------------------" << '\n';
  }

  fo_driver.do_deltam_scaling(do_deltam_scaling);
  fo_driver.set_downwelling(downwelling);

  // Use LIDORT for comparison
  bool do_multiple_scattering_only = false;
  LidortRtDriver lidort_driver =
      LidortRtDriver(nstreams, nmoms, do_multiple_scattering_only, surface_type,
                     zen, pure_nadir, do_solar, do_thermal);

  // Configured delta-m scaling flag to match
  auto& mbool = lidort_driver.lidort_interface()->lidort_modin().mbool();
  mbool.ts_do_deltam_scaling(do_deltam_scaling);

  // Configure sphericity and phase function affecting options
  switch(sphericity_mode) {
  case 0:
    lidort_driver.set_plane_parallel();

    // This is important for getting agreement.
    mbool.ts_do_focorr_nadir(true);

    break;
  case 1:
    lidort_driver.set_pseudo_spherical();
    break;
  case 2:
    lidort_driver.set_line_of_sight();
    break;
  default:
    throw Exception("Unknown sphericity_mode value");
  }

  // Set up LIDORT to only perform single scattering calculations
  // Do this after sphericity mode since plane-parallel in LIDORT turns off do_focorr
  auto& fbool = lidort_driver.lidort_interface()->lidort_fixin().f_bool();
  fbool.ts_do_fullrad_mode(false);
  mbool.ts_do_focorr(true);
  mbool.ts_do_no_azimuth(false);
  lidort_driver.set_downwelling(downwelling);

  // Simple height grid evenly spaced
  Array<double, 1> heights(nlayer + 1);
  heights(0) = 100;
  for(int hidx = 1; hidx < nlayer + 1; hidx++) {
    heights(hidx) = heights(hidx - 1) - heights(0) / nlayer;
  }

  // Set up atmosphere jacobians to be one for taug and the other for taur
  Array<double, 2> jac_normalization(nparam, nlayer);
  jac_normalization = 1;

  if(pert_atm.rows() > 0) {
    taug.jacobian()(all, 0) = taug.value();
    jac_normalization(0, all) = taug.value();
  }

  if(pert_atm.rows() > 1) {
    taur.jacobian()(all, 1) = taur.value();
    jac_normalization(1, all) = taur.value();
  }

  if(pert_atm.rows() > 2) {
    taua.jacobian()(all, 2) = taua.value();
    jac_normalization(2, all) = taua.value();
  }

  ArrayAd<double, 1> od(nlayer, nparam);
  ArrayAd<double, 1> ssa(nlayer, nparam);

  ArrayAd<double, 1> ray_wt(nlayer, nparam);
  ArrayAd<double, 1> aer_wt(nlayer, nparam);

  for(int lay_idx = 0; lay_idx < nlayer; lay_idx++) {
    od(lay_idx) = taur(lay_idx) + taug(lay_idx) + taua(lay_idx);
    ssa(lay_idx) = (taur(lay_idx) + aer_prop_ssa * taua(lay_idx)) / od(lay_idx);

    ray_wt(lay_idx) =
        taur(lay_idx) / (taur(lay_idx) + aer_prop_ssa * taua(lay_idx));
    aer_wt(lay_idx) = 1.0 - ray_wt(lay_idx);
  }

  // No aerosols, and depolization factor = 0
  // so simplified phase function moments:
  ArrayAd<double, 3> pf(nmoms + 1, nlayer, 1, nparam);
  pf = 0.0;

  for(int lay_idx = 0; lay_idx < nlayer; lay_idx++) {
    pf(0, lay_idx, 0) = 1.0;
    pf(2, lay_idx, 0) = ray_wt(lay_idx) * ((1.0 - depol) / (2.0 - depol));

    for(int mom_idx = 1; mom_idx <= nmoms; mom_idx++) {
      pf(mom_idx, lay_idx, 0) =
          pf(mom_idx, lay_idx, 0) +
          aer_wt(lay_idx) * (2 * mom_idx + 1) * pow(aer_prop_asym, mom_idx);
    }
  }

  // Set up thermal inputs if enabled
  double bb_surface = 0.0;
  Array<double, 1> bb_atm(nlayer + 1);
  if(do_thermal) {
    // Just some nominal values to calculate the planck function
    double wn = 568.69;
    double temperature = 290.0;
    bb_surface = planck(wn, temperature);
    bb_atm = planck(wn, temperature);
  }

  // Set up jacobians
  surface_params.jacobian() = 1.0;

  // Make copies of surface params as it will be modified
  // internally by the routines
  ArrayAd<double, 1> lid_surface_params;
  lid_surface_params = surface_params;
  ArrayAd<double, 1> fo_surface_params;
  fo_surface_params = surface_params;

  // Run lidort and first order to generate values for comparison
  lidort_driver.reflectance_and_jacobian_calculate(
      heights, sza(0), azm(0), zen(0), surface_type, lid_surface_params, od,
      ssa, pf, refl_lid, jac_atm_lid, jac_surf_param_lid, jac_surf_temp_lid,
      jac_atm_temp_lid, bb_surface, bb_atm);
  fo_driver.reflectance_and_jacobian_calculate(
      heights, sza(0), azm(0), zen(0), surface_type, fo_surface_params, od, ssa,
      pf, refl_fo, jac_atm_fo, jac_surf_param_fo, jac_surf_temp_fo,
      jac_atm_temp_fo, bb_surface, bb_atm);

  // Unnormalize jacobians
  firstIndex lay_idx;
  secondIndex jac_idx;
  jac_atm_lid(rjac, rlay, 0) /= jac_normalization;
  jac_atm_fo(rjac, rlay, 0) /= jac_normalization;

  if(debug_output) {
    std::cerr << "refl_lid = " << refl_lid << '\n'
              << "refl_fo  = " << refl_fo << '\n';
  }

  // Neither first order term has an approximation relative to LIDORT's.
  // Origin: review pass 1, T2 (the solar tolerance was 6e-3, larger than the
  // reflectance of 2.3e-3 of the Rayleigh case)
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_lid, refl_fo,
                               (do_thermal && !do_solar) ? 1e-7 : 1e-9);

  blitz::Array<double, 2> jac_atm_fd(nparam, nlayer);
  jac_atm_fd = 0;
  Array<double, 1> refl_fd(refl_fo.rows());

  for(int l_idx = 0; l_idx < nlayer; l_idx++) {
    for(int p_idx = 0; p_idx < pert_atm.rows(); p_idx++) {
      blitz::Array<double, 1> taug_pert(taug.value().copy());
      blitz::Array<double, 1> taur_pert(taur.value().copy());
      blitz::Array<double, 1> taua_pert(taua.value().copy());

      blitz::Array<double, 1> od_pert(od.value().shape());
      blitz::Array<double, 1> ssa_pert(ssa.value().shape());
      blitz::Array<double, 3> pf_pert(pf.value().copy());

      switch(p_idx) {
      case 0:
        taug_pert(l_idx) += pert_atm(p_idx);
        break;
      case 1:
        taur_pert(l_idx) += pert_atm(p_idx);
        break;
      case 2:
        taua_pert(l_idx) += pert_atm(p_idx);
        break;
      default:
        BOOST_FAIL("More perturbations than cases");
      }

      od_pert = taur_pert + taug_pert + taua_pert;
      ssa_pert = (taur_pert + aer_prop_ssa * taua_pert) / od_pert;

      double ray_wt_pert = taur_pert(l_idx) /
                           (taur_pert(l_idx) + aer_prop_ssa * taua_pert(l_idx));
      double aer_wt_pert = 1.0 - ray_wt_pert;

      pf_pert(all, l_idx, 0) = 0;
      pf_pert(0, l_idx, 0) = 1.0;
      pf_pert(2, l_idx, 0) = ray_wt_pert * ((1.0 - depol) / (2.0 - depol));

      for(int mom_idx = 1; mom_idx <= nmoms; mom_idx++) {
        pf_pert(mom_idx, l_idx, 0) =
            pf_pert(mom_idx, l_idx, 0) +
            aer_wt_pert * (2 * mom_idx + 1) * pow(aer_prop_asym, mom_idx);
      }

      refl_fd = fo_driver.reflectance_calculate(
          heights, sza(0), azm(0), zen(0), surface_type,
          surface_params.value().copy(), od_pert, ssa_pert, pf_pert, bb_surface,
          bb_atm);

      // Driver returns array of size 1
      jac_atm_fd(p_idx, l_idx) = (refl_fd(0) - refl_fo(0)) / pert_atm(p_idx);
    }
  }

  if(debug_output) {
    std::cerr << setprecision(8)
              << "jac_atm_lid = " << jac_atm_lid(rjac, rlay, 0).transpose(1, 0)
              << "jac_atm_fd = " << jac_atm_fd(rjac, rlay).transpose(1, 0)
              << "jac_atm_fo = " << jac_atm_fo(rjac, rlay, 0).transpose(1, 0)
              << '\n';
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_atm_lid(rjac, rlay, 0),
                               jac_atm_fo(rjac, rlay, 0), 3e-4);
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_atm_fo(rjac, rlay, 0),
                               jac_atm_fd(rjac, rlay), 5e-4);

  if(blitz::any(surface_params.value() > 0.0)) {
    // Check surface jacobians against finite difference
    blitz::Array<double, 1> jac_surf_param_fd(jac_surf_param_fo.rows());
    jac_surf_param_fd = 0.0;

    for(int p_idx = 0; p_idx < pert_surf.rows(); p_idx++) {
      blitz::Array<double, 1> surface_params_pert(surface_params.rows());
      surface_params_pert = surface_params.value();
      surface_params_pert(p_idx) += pert_surf(p_idx);

      refl_fd = fo_driver.reflectance_calculate(
          heights, sza(0), azm(0), zen(0), surface_type, surface_params_pert,
          od.value(), ssa.value(), pf.value(), bb_surface, bb_atm);

      jac_surf_param_fd(p_idx) = (refl_fd(0) - refl_fo(0)) / pert_surf(p_idx);

      // Adjust analytic jacobians to have same meaning as finite difference one
      jac_surf_param_lid(p_idx, 0) *= lid_surface_params.jacobian()(p_idx, 0);
      jac_surf_param_fo(p_idx, 0) *= fo_surface_params.jacobian()(p_idx, 0);
    }

    if(debug_output) {
      std::cerr << "jac_surf_param_lid = " << jac_surf_param_lid(rsurf, 0)
                << '\n'
                << "jac_surf_param_fd = " << jac_surf_param_fd << '\n'
                << "jac_surf_param_fo = " << jac_surf_param_fo(rsurf, 0)
                << '\n';
    }

    BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param_lid(rsurf, 0),
                                 jac_surf_param_fo(rsurf, 0), 1e-7);
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param_fo(all, 0), jac_surf_param_fd,
                                 1e-7);
  }
}

void test_first_order_surface_only(bool do_solar, bool do_thermal,
                                   bool debug_output)
{
  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(1, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(nparam);
  pert_atm = 0;

  // Perturbation value for surface fd checking
  Array<double, 1> pert_surf(1);

  ////////////////
  // Surface only
  if(do_thermal && !do_solar) {
    // Make emissivity a large number
    surface_params.value() = 1.0e-6;
  } else {
    surface_params.value() = 1.0;
  }

  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;

  if(debug_output) {
    std::cerr << "----------------------------" << '\n'
              << "Surface only" << '\n'
              << "----------------------------" << '\n';
  }
  pert_atm = 1e-4, 1e-4;
  pert_surf = 1e-8;

  // Each sphericity option, delta-m = false
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, false, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, false, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, false, debug_output);

  // Each sphericity option, delta-m = true
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, true, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, true, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, true, debug_output);
}

// Ross-thick / Li-sparse (ROSSLI) surface: First Order radiance and the Jacobians with
// respect to Kiso, Kvol and Kgeo against LIDORT's first-order term and finite differences.
void test_first_order_ross_li(bool debug_output)
{
  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(3, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);
  blitz::Array<double, 1> pert_atm(nparam);
  Array<double, 1> pert_surf(3);

  surface_params.value() = 0.17, 0.08, 0.03;
  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;
  pert_atm = 1e-4, 1e-4;
  pert_surf = 1e-6, 1e-6, 1e-6;

  for(int sphericity : {0, 1, 2})
    test_first_order(SpurrBrdfType::ROSSLI, surface_params, taug, taur, taua,
                     pert_atm, pert_surf, true, false, sphericity, false,
                     debug_output);
  // The scaled RTLS (sRTLS) kernels
  for(int sphericity : {0, 1, 2})
    test_first_order(SpurrBrdfType::ROSSLI_SCALED, surface_params, taug, taur,
                     taua, pert_atm, pert_surf, true, false, sphericity, false,
                     debug_output);
}

// Thermal emission over a Cox-Munk surface (gas absorbing atmosphere):
// FO radiance and surface-emissivity Jacobians vs LIDORT's first-order term
// and finite differences. Parameters: windspeed, refractive index,
// Lambertian component (shadowing flag not differentiated).
void test_first_order_coxmunk_thermal(bool debug_output)
{
  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(4, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);
  blitz::Array<double, 1> pert_atm(nparam);
  Array<double, 1> pert_surf(3);
  for(double lamb : {0.0, 0.05}) {
    surface_params.value() = 7.0, 1.334, lamb, 0.0;
    taur = 1.0e-6 / nlayer;
    taug = 0.5 / nlayer;
    taua = 0.0;
    pert_atm = 1e-4, 1e-4;
    pert_surf = 1e-6, 1e-7, 1e-7;
    for(int sph = 0; sph < 3; ++sph)
      test_first_order(SpurrBrdfType::COXMUNK, surface_params, taug, taur, taua,
                       pert_atm, pert_surf, false, true, sph, false,
                       debug_output);
  }
}

void test_first_order_rayleigh_only(bool do_solar, bool do_thermal,
                                    bool debug_output)
{
  int nlayer = 3;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(1, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(nparam);
  pert_atm = 0;

  // Perturbation value for surface fd checking
  Array<double, 1> pert_surf(1);

  ////////////////
  // Rayleigh only

  if(do_thermal && !do_solar) {
    // For thermal mode make the surface makes emissivity close to 0. Finite difference goes screwy if this is set == 1.0
    surface_params = 0.98;
  } else {
    // 2stream will divide by 0 in thermal mode if surface param is set to identically 0 for lambertian mode
    surface_params = 1.0e-6;
  }

  taur = 2.0e-2 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;

  if(debug_output) {
    std::cerr << "----------------------------" << '\n'
              << "Rayleigh only" << '\n'
              << "----------------------------" << '\n';
  }

  pert_atm = taug.value()(0) * 0.01, taur.value()(0) * 0.01;
  pert_surf = 1e-8;

  // Each sphericity option, delta-m = false
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, false, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, false, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, false, debug_output);

  // Each sphericity option, delta-m = true
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, true, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, true, debug_output);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, true, debug_output);
}

void test_first_order_gas_surface(bool do_solar, bool do_thermal,
                                  bool debug_output, bool downwelling = false)
{
  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(1, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(nparam);
  pert_atm = 0;

  // Perturbation value for surface fd checking
  Array<double, 1> pert_surf(1);

  ////////////////
  // Gas + Surface
  if(do_thermal && !do_solar) {
    surface_params = 1.0e-6;
  } else {
    surface_params = 1.0;
  }

  taur = 1.0e-6 / nlayer;
  taug = 1.0 / nlayer;
  taua = 0.0;

  if(debug_output) {
    std::cerr << "----------------------------" << '\n'
              << "Gas + Surface" << '\n'
              << "----------------------------" << '\n';
  }

  pert_atm = 1e-4, 1e-4;
  pert_surf = 1e-8;

  // Each sphericity option, delta-m = false
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, false, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, false, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, false, debug_output,
                   downwelling);

  // Each sphericity option, delta-m = true
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, true, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, true, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, true, debug_output,
                   downwelling);
}

void test_first_order_gas_surface_aerosol(bool do_solar, bool do_thermal,
                                          bool debug_output,
                                          bool downwelling = false)
{
  int nlayer = 2;
  int nparam = 3;
  ArrayAd<double, 1> surface_params(1, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(nparam);

  // Perturbation value for surface fd checking
  Array<double, 1> pert_surf(1);

  //////////////////////////
  // Gas + Surface + Aerosol
  if(do_thermal && !do_solar) {
    surface_params = 1.0e-6;
  } else {
    surface_params = 1.0;
  }

  taur = 1.0e-6 / nlayer;
  taug = 1.0 / nlayer;
  taua = 1.0e-2 / nlayer;

  if(debug_output) {
    std::cerr << "----------------------------" << '\n'
              << "Gas + Surface + Aerosol" << '\n'
              << "----------------------------" << '\n';
  }

  pert_atm.resize(3);
  pert_atm = 1e-4, 1e-8, 1e-4;
  pert_surf = 1e-8;

  // Each sphericity option, delta-m = false
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, false, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, false, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, false, debug_output,
                   downwelling);

  // Each sphericity option, delta-m = true
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 0, true, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 1, true, debug_output,
                   downwelling);
  test_first_order(surface_type, surface_params, taug, taur, taua, pert_atm,
                   pert_surf, do_solar, do_thermal, 2, true, debug_output,
                   downwelling);
}

BOOST_AUTO_TEST_CASE(surface_only)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  test_first_order_surface_only(do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(ross_li)
{
  test_first_order_ross_li(false);
}

BOOST_AUTO_TEST_CASE(rayleigh_only)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  test_first_order_rayleigh_only(do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(gas_surface)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  test_first_order_gas_surface(do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(gas_surface_aerosol)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  test_first_order_gas_surface_aerosol(do_solar, do_thermal, debug_output);
}

// Thermal-emission-only cases. The First Order direct-thermal path
// (DTE_Integral_ILPS_UP) is compared against LIDORT for radiance and the
// atmospheric/surface parameter Jacobians, the same way the solar cases are.

BOOST_AUTO_TEST_CASE(thermal_surface_only)
{
  bool do_solar = false;
  bool do_thermal = true;
  bool debug_output = false;

  test_first_order_surface_only(do_solar, do_thermal, debug_output);
}

// NOTE: a pure-Rayleigh-scattering thermal case is intentionally omitted. For a
// conservative-scattering layer the first-order direct-thermal source is
// proportional to (1 - single-scatter-albedo) ~ 0, so the First Order result
// (surface emission only) cannot match LIDORT's multiply-scattered thermal
// field. The First Order driver models the direct-thermal (first-order) term.

BOOST_AUTO_TEST_CASE(thermal_gas_surface)
{
  bool do_solar = false;
  bool do_thermal = true;
  bool debug_output = false;

  test_first_order_gas_surface(do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(thermal_gas_surface_aerosol)
{
  bool do_solar = false;
  bool do_thermal = true;
  bool debug_output = false;

  test_first_order_gas_surface_aerosol(do_solar, do_thermal, debug_output);
}

// Surface-only thermal radiance over a Cox-Munk surface gives the
// Kirchhoff emissivity directly. FirstOrderDriver must agree with LIDORT
// (both its first-order term and the full calculation). Regression: with the
// BRDF supplement in direct-bounce-only mode the FO emissivity was 1.
BOOST_AUTO_TEST_CASE(thermal_coxmunk_emissivity)
{
  Array<double, 1> heights(3);
  heights = 100, 50, 0;
  double bb = planck(568.69, 290.0);
  Array<double, 1> bb_atm(3);
  bb_atm = bb;
  Array<double, 1> od(2), ssa(2);
  od = 1e-8;
  ssa = 1e-6;
  Array<double, 3> pf(3, 2, 1);
  pf = 0;
  pf(0, Range::all(), 0) = 1;
  pf(2, Range::all(), 0) = 0.5;
  Array<double, 1> zen(1);
  zen = 1e-5;
  for(double lamb : {0.0, 0.05}) {
    Array<double, 1> sp(4);
    sp = 7.0, 1.334, lamb, 0.0;
    FirstOrderDriver fo(2, SpurrBrdfType::COXMUNK, 4, 8, false, true);
    LidortRtDriver full(4, 8, false, SpurrBrdfType::COXMUNK, zen, false, false,
                        true);
    LidortRtDriver fo_only(4, 8, false, SpurrBrdfType::COXMUNK, zen, false,
                           false, true);
    fo.set_plane_parallel();
    full.set_plane_parallel();
    fo_only.set_plane_parallel();
    fo_only.lidort_interface()->lidort_modin().mbool().ts_do_focorr_nadir(true);
    fo_only.lidort_interface()->lidort_fixin().f_bool().ts_do_fullrad_mode(
        false);
    fo_only.lidort_interface()->lidort_modin().mbool().ts_do_focorr(true);
    fo_only.lidort_interface()->lidort_modin().mbool().ts_do_no_azimuth(false);
    double e_fo = fo.reflectance_calculate(heights, 1e-5, 1e-5, 1e-5,
                                           SpurrBrdfType::COXMUNK, sp, od, ssa,
                                           pf, bb, bb_atm)(0) /
                  bb;
    double e_full = full.reflectance_calculate(heights, 1e-5, 1e-5, 1e-5,
                                               SpurrBrdfType::COXMUNK, sp, od,
                                               ssa, pf, bb, bb_atm)(0) /
                    bb;
    double e_lfo = fo_only.reflectance_calculate(heights, 1e-5, 1e-5, 1e-5,
                                                 SpurrBrdfType::COXMUNK, sp, od,
                                                 ssa, pf, bb, bb_atm)(0) /
                   bb;
    BOOST_CHECK_CLOSE(e_fo, e_lfo, 1e-6);
    BOOST_CHECK_CLOSE(e_fo, e_full, 1e-5);
    // Nadir water emissivity ~0.98, reduced by the Lambertian component
    BOOST_CHECK_CLOSE(e_fo, 0.9794901623 - lamb, 1e-5);
  }
}

BOOST_AUTO_TEST_CASE(thermal_coxmunk)
{
  test_first_order_coxmunk_thermal(false);
}

// Downwelling (up-looking observer at the surface) direct-thermal radiance and
// atmospheric Jacobians (DTE_Integral_ILPS_DN), compared against LIDORT's
// first-order downwelling thermal term and finite differences.
BOOST_AUTO_TEST_CASE(thermal_gas_surface_downwelling)
{
  test_first_order_gas_surface(false, true, false, true);
}

BOOST_AUTO_TEST_CASE(thermal_gas_surface_aerosol_downwelling)
{
  test_first_order_gas_surface_aerosol(false, true, false, true);
}

// Direct-thermal radiance and atmospheric/surface/blackbody Jacobians vs
// finite differences over Lambertian and Cox-Munk surfaces (non-isothermal,
// two layers, up and downwelling). For Cox-Munk the surface-emissivity Jacobian
// comes from the LIDORT BRDF supplement's linearized Kirchhoff emissivity.
BOOST_AUTO_TEST_CASE(thermal_jacobian_matrix_fd)
{
  Array<double, 3> pf(3, 1, 1);
  pf = 0;
  pf(0, 0, 0) = 1.0;
  pf(2, 0, 0) = 0.5;
  for(SpurrBrdfType stype :
      {SpurrBrdfType::LAMBERTIAN, SpurrBrdfType::COXMUNK}) {
    BOOST_TEST_CONTEXT("surface type " << std::to_underlying(stype))
    {
      FirstOrderDriver fo(2, stype, 1, 2, false, true);
      fo.do_deltam_scaling(false);
      check_thermal_jacobians_fd(
          fo, pf, stype,
          stype == SpurrBrdfType::LAMBERTIAN ? lambertian_test_surfaces()
                                             : coxmunk_test_surfaces(),
          stype == SpurrBrdfType::LAMBERTIAN ? std::vector<int>{0}
                                             : std::vector<int>{0, 1, 2});
    }
  }
}

BOOST_AUTO_TEST_CASE(downwelling_requires_thermal_only)
{
  FirstOrderDriver solar_driver(2, SpurrBrdfType::LAMBERTIAN, 1, 2, true,
                                false);
  BOOST_CHECK_THROW(solar_driver.set_downwelling(true), Exception);
  FirstOrderDriver thermal_driver(2, SpurrBrdfType::LAMBERTIAN, 1, 2, false,
                                  true);
  BOOST_CHECK(!thermal_driver.downwelling());
  thermal_driver.set_downwelling(true);
  BOOST_CHECK(thermal_driver.downwelling());
}

// Origin: plan FT9 step 4f, bug list row 152 (the sibling of the LIDORT
// and 2stream drivers, which had the checks after the flags)
BOOST_AUTO_TEST_CASE(too_many_layers_leaves_linearization)
{
  FirstOrderDriver d(3, SpurrBrdfType::LAMBERTIAN, 4, 8, true, false);
  bool profile0 = d.solar_interface()->do_profilewfs();
  int nlay = d.solar_interface()->l_deltaus().rows() + 1;
  ArrayAd<double, 1> od(nlay, 1), ssa(nlay, 1);
  od = 0.1;
  ssa = 0.5;
  ArrayAd<double, 3> pf(9, nlay, 1, 1);
  pf = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      d.setup_linear_inputs(od, ssa, pf, false),
      "The number of layers requested, " + std::to_string(nlay) +
          ", exceeds the maximum " + std::to_string(nlay - 1));
  BOOST_CHECK_EQUAL(d.solar_interface()->do_profilewfs(), profile0);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(interfaces)
{
  FirstOrderDriver d(3, SpurrBrdfType::LAMBERTIAN, 4, 8, true, true);
  BOOST_CHECK(d.geometry_interface());
  BOOST_CHECK(d.solar_interface());
  BOOST_CHECK(d.thermal_geometry_interface());
  BOOST_CHECK(d.thermal_interface());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(geometry_failure)
{
  // The geometry code of first order refuses a Sun below the horizon
  FirstOrderDriver d(3, SpurrBrdfType::LAMBERTIAN, 4, 8, true, false);
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_geometry(120.0, 0.0, 20.0),
                                 "Error in first order geometry calculation");
}

// Origin: F0 step 9, bug 98
BOOST_AUTO_TEST_CASE(layers_out_of_range)
{
  // The number of layers must be 1 to the maxlayers LIDORT was built
  // with, at construction and when an atmosphere changes it
  int maxlayers = Lidort_Pars::instance().maxlayers();
  for(int n : {maxlayers + 1, 0, -3})
    CHECK_THROW_EXCEPTION_CONTAINS(
        FirstOrderDriver(n, SpurrBrdfType::LAMBERTIAN, 1, 2),
        "number of layers " + std::to_string(n) + " is outside 1 to " +
            std::to_string(maxlayers));
  FirstOrderDriver d(maxlayers, SpurrBrdfType::LAMBERTIAN, 1, 2);
  BOOST_CHECK_EQUAL(d.number_layers(), maxlayers);
  Array<double, 1> heights(maxlayers + 2);
  heights = 1;
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_height_grid(heights),
                                 "number of layers " +
                                     std::to_string(maxlayers + 1));
}

// Origin: review pass 1, R7 (bug 240)
BOOST_AUTO_TEST_CASE(deltam_scaling_after_a_load)
{
  for(bool scaling : {true, false}) {
    auto fo = boost::make_shared<FirstOrderDriver>(3, SpurrBrdfType::LAMBERTIAN,
                                                   2, 4);
    BOOST_CHECK(fo->do_deltam_scaling());
    fo->do_deltam_scaling(scaling);
    auto r = serialize_read_binary_string<FirstOrderDriver>(
        serialize_write_binary(fo));
    BOOST_CHECK_EQUAL(r->do_deltam_scaling(), scaling);
  }
}
// Origin: review pass 1, R10 (bug 249)
BOOST_AUTO_TEST_CASE(size_limits)
{
  BOOST_CHECK_THROW(FirstOrderDriver(3, SpurrBrdfType::LAMBERTIAN, 2, 5000),
                    Exception);
  BOOST_CHECK_THROW(FirstOrderDriver(3, SpurrBrdfType::LAMBERTIAN, 5000, 16),
                    Exception);
}

BOOST_AUTO_TEST_SUITE_END()

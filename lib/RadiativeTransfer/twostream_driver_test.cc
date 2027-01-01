#include <algorithm>

#include "twostream_driver.h"
#include "unit_test_support.h"
#include "ground.h"
#include "old_constant.h"
#include "lidort_rt_driver.h"
#include "spurr_brdf_types.h"
#include "planck.h"
#include "fe_disable_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(twostream_driver, GlobalFixture)

void test_twostream(boost::shared_ptr<TwostreamRtDriver>& twostream_driver,
                    ArrayAd<double, 1>& surface_params,
                    ArrayAd<double, 1>& taug, ArrayAd<double, 1>& taur,
                    ArrayAd<double, 1>& taua, Array<double, 1>& pert_atm,
                    Array<double, 1>& pert_surf, bool do_solar, bool do_thermal,
                    bool debug_output)
{
  blitz::Array<double, 1> sza, zen, azm;
  sza.resize(1);
  zen.resize(1);
  azm.resize(1);
  sza = 30.0;
  zen = 20.0;
  azm = 0.0;
  bool pure_nadir = false;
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
  Array<double, 1> refl_ts(1);
  Array<double, 1> refl_lid(1);

  blitz::Array<double, 3> jac_atm_ts;
  blitz::Array<double, 2> jac_surf_param_ts;
  blitz::Array<double, 1> jac_surf_temp_ts;
  blitz::Array<double, 2> jac_atm_temp_ts;

  blitz::Array<double, 3> jac_atm_lid;
  blitz::Array<double, 2> jac_surf_param_lid;
  blitz::Array<double, 1> jac_surf_temp_lid;
  blitz::Array<double, 2> jac_atm_temp_lid;

  // Use LIDORT for comparison
  int lid_nstreams = 1;
  int lid_nmoms = 2 * lid_nstreams;
  bool do_multiple_scattering_only = true;
  LidortRtDriver lidort_driver = LidortRtDriver(
      lid_nstreams, lid_nmoms, do_multiple_scattering_only,
      twostream_driver->surface_type(), zen, pure_nadir, do_solar, do_thermal);

  // Plane-parallel
  lidort_driver.set_plane_parallel();

  // Simple height grid evenly spaced
  Array<double, 1> heights(nlayer + 1);
  heights(0) = 100;
  for(int hidx = 1; hidx < nlayer + 1; hidx++) {
    heights(hidx) = heights(hidx - 1) - heights(0) / nlayer;
  }

  // Set up atmosphere jacobians to be one for taug and the other for taur
  taug.jacobian()(all, 0) = 1;
  taur.jacobian()(all, 1) = 1;

  if(pert_atm.rows() > 2 && pert_atm(2) != 0.0) {
    taua.jacobian()(all, 2) = 1;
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

  // Compute phase function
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
  ArrayAd<double, 1> ts_surface_params;
  ts_surface_params = surface_params;

  // Run lidort and 2stream to generate values for comparison
  lidort_driver.reflectance_and_jacobian_calculate(
      heights, sza(0), azm(0), zen(0), twostream_driver->surface_type(),
      lid_surface_params, od, ssa, pf, refl_lid, jac_atm_lid,
      jac_surf_param_lid, jac_surf_temp_lid, jac_atm_temp_lid, bb_surface,
      bb_atm);
  twostream_driver->reflectance_and_jacobian_calculate(
      heights, sza(0), azm(0), zen(0), twostream_driver->surface_type(),
      ts_surface_params, od, ssa, pf, refl_ts, jac_atm_ts, jac_surf_param_ts,
      jac_surf_temp_ts, jac_atm_temp_ts, bb_surface, bb_atm);

  if(debug_output) {
    std::cerr << "refl_lid = " << refl_lid << '\n'
              << "refl_ts  = " << refl_ts << '\n';
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_lid, refl_ts, 7e-5);

  blitz::Array<double, 2> jac_atm_fd(nparam, nlayer);
  jac_atm_fd = 0.0;

  Array<double, 1> refl_fd(1);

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

      refl_fd = twostream_driver->reflectance_calculate(
          heights, sza(0), azm(0), zen(0), twostream_driver->surface_type(),
          surface_params.value().copy(), od_pert, ssa_pert, pf_pert, bb_surface,
          bb_atm);

      if(pert_atm(p_idx) != 0.0) {
        jac_atm_fd(p_idx, l_idx) = (refl_fd(0) - refl_ts(0)) / pert_atm(p_idx);
      }
    }
  }

  if(debug_output) {
    std::cerr << setprecision(8)
              << "jac_atm_lid = " << jac_atm_lid(rjac, rlay, 0).transpose(1, 0)
              << "jac_atm_fd = " << jac_atm_fd(rjac, rlay).transpose(1, 0)
              << "jac_atm_ts = " << jac_atm_ts(rjac, rlay, 0).transpose(1, 0)
              << '\n';
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_atm_lid(rjac, rlay, 0),
                               jac_atm_ts(rjac, rlay, 0), 1e-6);
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_atm_ts(rjac, rlay, 0),
                               jac_atm_fd(rjac, rlay), 5e-4);

  if(blitz::any(surface_params.value() > 0.0)) {
    // Check surface jacobians against finite difference
    blitz::Array<double, 1> jac_surf_param_fd(jac_surf_param_ts.rows());
    jac_surf_param_fd = 0.0;

    for(int p_idx = 0; p_idx < pert_surf.rows(); p_idx++) {
      blitz::Array<double, 1> surface_params_pert(surface_params.rows());
      surface_params_pert = surface_params.value();
      surface_params_pert(p_idx) += pert_surf(p_idx);

      refl_fd = twostream_driver->reflectance_calculate(
          heights, sza(0), azm(0), zen(0), twostream_driver->surface_type(),
          surface_params_pert, od.value(), ssa.value(), pf.value(), bb_surface,
          bb_atm);

      jac_surf_param_fd(p_idx) = (refl_fd(0) - refl_ts(0)) / pert_surf(p_idx);

      // Adjust analytic jacobians to have same meaning as finite difference one
      jac_surf_param_lid(p_idx, 0) *= lid_surface_params.jacobian()(p_idx, 0);
      jac_surf_param_ts(p_idx, 0) *= ts_surface_params.jacobian()(p_idx, 0);
    }

    if(debug_output) {
      std::cerr << "jac_surf_param_lid = " << jac_surf_param_lid(rsurf) << '\n'
                << "jac_surf_param_fd = " << jac_surf_param_fd << '\n'
                << "jac_surf_param_ts = " << jac_surf_param_ts << '\n';
    }

    BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param_lid(rsurf, 0),
                                 jac_surf_param_ts(rsurf, 0), 1e-7);
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param_ts(all, 0), jac_surf_param_fd,
                                 1e-7);
  }
}

void test_twostream_lambertian(
    boost::shared_ptr<TwostreamRtDriver>& twostream_driver, bool do_solar,
    bool do_thermal, bool debug_output)
{
  int nlayer = 2;
  int nparam = 3;
  ArrayAd<double, 1> surface_params(1, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(nparam);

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
  taua = 0;

  if(debug_output)
    std::cerr << "Surface only" << '\n'
              << "----------------------------" << '\n';
  pert_atm = 1e-4, 1e-4, 0;
  pert_surf = 1e-8;
  test_twostream(twostream_driver, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);

  ////////////////
  // Rayleigh only

  if(do_thermal && !do_solar) {
    // For thermal mode make the surface makes emissivity close to 0. Finite difference goes screwy if this is set == 1.0
    surface_params.value() = 0.98;
  } else {
    // 2stream will divide by 0 in thermal mode if surface param is set to identically 0 for lambertian mode
    surface_params.value() = 1.0e-6;
  }

  taur = 2.0e-2 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0;

  if(debug_output)
    std::cerr << "Rayleigh only" << '\n'
              << "----------------------------" << '\n';
  pert_atm = 1e-4, -1e-4, 0;
  pert_surf = 1e-8;
  test_twostream(twostream_driver, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);

  ////////////////
  // Gas + Surface
  if(do_thermal && !do_solar) {
    surface_params.value() = 1.0e-6;
  } else {
    surface_params.value() = 1.0;
  }

  taur = 1.0e-6 / nlayer;
  taug = 1.0 / nlayer;
  taua = 0;

  if(debug_output)
    std::cerr << "Gas + Surface" << '\n'
              << "----------------------------" << '\n';
  pert_atm = 1e-4, 1e-4, 0;
  pert_surf = 1e-8;
  test_twostream(twostream_driver, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);

  ////////////////////////////
  // Gas + Surface + Aerosol
  if(do_thermal && !do_solar) {
    surface_params.value() = 1.0e-6;
  } else {
    surface_params.value() = 1.0;
  }

  taur = 1.0e-6 / nlayer;
  taug = 1.0 / nlayer;
  taua = 1.0e-2 / nlayer;

  if(debug_output)
    std::cerr << "Gas + Surface + Aerosol" << '\n'
              << "----------------------------" << '\n';
  pert_atm = 1e-4, 1e-4, 1e-4;
  pert_surf = 1e-8;
  test_twostream(twostream_driver, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(lambertian_solar)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;
  int nlayer = 2;
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);

  test_twostream_lambertian(twostream_driver, do_solar, do_thermal,
                            debug_output);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(brdf_flags)
{
  // The flags of the 2stream BRDF supplement after the kernels are set up
  // (do_kparams_derivs is only set by 2stream itself, from the kernels)
  TwostreamRtDriver d(2, SpurrBrdfType::COXMUNK);
  boost::shared_ptr<SpurrBrdfDriver> b = d.brdf_driver();
  ArrayAd<double, 1> sp(4, 0);
  sp.value() = 1.0e-6, 1.334, 0.0, 0.0;
  b->setup_brdf_inputs(SpurrBrdfType::COXMUNK, sp);
  BOOST_CHECK(!b->do_shadow_effect());
  BOOST_CHECK_EQUAL(b->do_kparams_derivs(0), true);
  BOOST_CHECK_EQUAL(b->do_kparams_derivs(1), false);
}

BOOST_AUTO_TEST_CASE(lambertian_solar_serialization)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;
  int nlayer = 2;
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);

  std::string d = serialize_write_string(twostream_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<TwostreamRtDriver> tdriver_r =
      serialize_read_string<TwostreamRtDriver>(d);

  test_twostream_lambertian(tdriver_r, do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(lambertian_thermal)
{
  bool do_solar = false;
  bool do_thermal = true;
  bool debug_output = false;
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;
  int nlayer = 2;
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);

  test_twostream_lambertian(twostream_driver, do_solar, do_thermal,
                            debug_output);
}

BOOST_AUTO_TEST_CASE(lambertian_thermal_serialization)
{
  bool do_solar = false;
  bool do_thermal = true;
  bool debug_output = false;
  SpurrBrdfType surface_type = SpurrBrdfType::LAMBERTIAN;
  int nlayer = 2;
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);

  std::string d = serialize_write_string(twostream_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<TwostreamRtDriver> tdriver_r =
      serialize_read_string<TwostreamRtDriver>(d);

  test_twostream_lambertian(tdriver_r, do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(coxmunk)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(4, 3);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::COXMUNK;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(2);
  pert_atm = 1e-4, 1e-4;

  // Surface only
  surface_params(0) = 7;
  surface_params(1) = 1.334;
  surface_params(2) = 0.8;
  surface_params(3) = 0.0;

  // Surface perturbations
  blitz::Array<double, 1> pert_surf(surface_params.number_variable());
  pert_surf = 1e-4, 1e-4, 1e-4;
  //pert_surf(1) = sqrt(surface_params(1).value()*surface_params(1).value() + pert_surf(1)) - surface_params(1).value();

  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;

  if(debug_output)
    std::cerr << "Coxmunk" << '\n' << "----------------------------" << '\n';
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);
  test_twostream(twostream_driver, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(coxmunk_serialization)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(4, 3);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::COXMUNK;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(2);
  pert_atm = 1e-4, 1e-4;

  // Surface only
  surface_params(0) = 7;
  surface_params(1) = 1.334;
  surface_params(2) = 0.8;
  surface_params(3) = 0.0;

  // Surface perturbations
  blitz::Array<double, 1> pert_surf(surface_params.number_variable());
  pert_surf = 1e-4, 1e-4, 1e-4;
  //pert_surf(1) = sqrt(surface_params(1).value()*surface_params(1).value() + pert_surf(1)) - surface_params(1).value();

  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;

  if(debug_output)
    std::cerr << "Coxmunk" << '\n' << "----------------------------" << '\n';
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);

  std::string d = serialize_write_string(twostream_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<TwostreamRtDriver> tdriver_r =
      serialize_read_string<TwostreamRtDriver>(d);

  test_twostream(tdriver_r, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(brdf)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(5, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::BREONVEG;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(2);

  // Perturbation value for surface fd checking
  Array<double, 1> pert_surf(5);
  pert_surf = 1e-8;

  ////////////////
  // Surface only
  surface_params.value()(0) = 1.0; // rahman kernel factor
  surface_params.value()(1) = 0.1; // hotspot parameter
  surface_params.value()(2) = 0.3; // asymmetry
  surface_params.value()(3) = 1.5; // anisotropy_parameter
  surface_params.value()(4) = 1.0; // breon kernel factor

  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;

  pert_atm = 1e-4, 1e-4;
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);
  test_twostream(twostream_driver, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);
}

namespace {
// Ross-thick / Li-sparse surfaces (ROSSLI) and the scaled RTLS surface (ROSSLI_SCALED) in 2stream.
//
// 2stream has its own set of kernels, and these are compared with those of one-stream
// LIDORT, each weight on its own and all three together, at several geometries. Both run in
// the multiple-scattering-only mode with a thin atmosphere, so the reflectance is the diffuse
// field that the surface reflects. This compares the kernels, since Kvol and Kgeo scale only
// their own kernel.
//
// Needs the 2stream that is built from the source in thirdparty/2stream (-DBUILD_TWOSTREAM=ON):
// the Ross-thick / Li-sparse fixes (the division by X_INC in the Li-sparse kernel and its
// linearization, as LIDORT has had since 2012) and the scaled kernels are there. The 2stream
// of the conda package lidort-twostream does not have them, and gives an unscaled
// Lambertian surface for ROSSLI_SCALED.
void check_twostream_ross_li(SpurrBrdfType surface_type)
{
  Array<double, 1> heights(3);
  heights = 100.0, 50.0, 0.0;
  Array<double, 3> pf(3, 2, 1);
  pf = 0.0;
  pf(0, Range::all(), 0) = 1.0;
  pf(2, Range::all(), 0) = 0.5;
  Array<double, 1> od(2), ssa(2);
  od = 1.0e-6;
  ssa = 0.5;
  boost::shared_ptr<TwostreamRtDriver> ts =
      boost::make_shared<TwostreamRtDriver>(2, surface_type, false, true,
                                            false);
  ts->twostream_interface()->do_plane_parallel(true);
  Array<double, 1> zen(1);
  zen = 20.0;
  LidortRtDriver lid(1, 2, true, surface_type, zen, false, true, false);
  lid.set_plane_parallel();
  struct G {
    double sza, zen, azm;
  };
  const G geoms[] = {{.sza = 30, .zen = 20, .azm = 0},
                     {.sza = 30, .zen = 20, .azm = 170},
                     {.sza = 58.5, .zen = 45, .azm = 100},
                     {.sza = 58.5, .zen = 68, .azm = 222},
                     {.sza = 10, .zen = 5, .azm = 90},
                     {.sza = 70, .zen = 70, .azm = 20}};
  const double weights[][3] = {{0.17, 0.0, 0.0},
                               {0.17, 0.08, 0.0},
                               {0.17, 0.0, 0.03},
                               {0.17, 0.08, 0.03}};
  for(const G& g : geoms) {
    for(const auto& w : weights) {
      BOOST_TEST_CONTEXT("sza=" << g.sza << " zen=" << g.zen << " azm=" << g.azm
                                << " weights=" << w[0] << "," << w[1] << ","
                                << w[2])
      {
        Array<double, 1> sp(3);
        sp = w[0], w[1], w[2];
        double a = ts->reflectance_calculate(heights, g.sza, g.azm, g.zen,
                                             surface_type, sp, od, ssa, pf)(0);
        double b = lid.reflectance_calculate(heights, g.sza, g.azm, g.zen,
                                             surface_type, sp, od, ssa, pf)(0);
        BOOST_CHECK_CLOSE(a, b, 1e-4);
      }
    }
  }
}
}

BOOST_AUTO_TEST_CASE(ross_li)
{
  check_twostream_ross_li(SpurrBrdfType::ROSSLI);
}

BOOST_AUTO_TEST_CASE(ross_li_scaled)
{
  check_twostream_ross_li(SpurrBrdfType::ROSSLI_SCALED);
}

BOOST_AUTO_TEST_CASE(ross_li_jacobian)
{
  // The Jacobians with respect to Kiso, Kvol and Kgeo against LIDORT and finite differences,
  // all three weights on, for both surfaces
  for(SpurrBrdfType surface_type :
      {SpurrBrdfType::ROSSLI, SpurrBrdfType::ROSSLI_SCALED}) {
    BOOST_TEST_CONTEXT("surface type " << std::to_underlying(surface_type))
    {
      int nlayer = 2, nparam = 2;
      ArrayAd<double, 1> surface_params(3, 1);
      ArrayAd<double, 1> taug(nlayer, nparam), taur(nlayer, nparam),
          taua(nlayer, nparam);
      Array<double, 1> pert_atm(nparam), pert_surf(3);
      surface_params.value() = 0.17, 0.08, 0.03;
      pert_surf = 1e-6;
      taur = 1.0e-6 / nlayer;
      taug = 1.0e-6 / nlayer;
      taua = 0.0;
      pert_atm = 1e-4, 1e-4;
      boost::shared_ptr<TwostreamRtDriver> twostream_driver =
          boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                                true, false);
      twostream_driver->twostream_interface()->do_plane_parallel(true);
      test_twostream(twostream_driver, surface_params, taug, taur, taua,
                     pert_atm, pert_surf, true, false, false);
    }
  }
}

BOOST_AUTO_TEST_CASE(jacobian_follows_the_limited_albedo)
{
  // The single scattering albedo of a layer is limited before it is given to 2stream. A layer with an
  // albedo of 0.9995 is not limited, so the Jacobian with respect to a gas optical depth in it must
  // agree with a finite difference of the radiance.
  int nlayer = 2;
  double sza = 50.0, zen = 20.0, azm = 40.0;
  double taur = 0.2, taug = 1.0e-4, pert = 1.0e-5;
  boost::shared_ptr<TwostreamRtDriver> d =
      boost::make_shared<TwostreamRtDriver>(nlayer, SpurrBrdfType::LAMBERTIAN,
                                            false, true, false);
  d->twostream_interface()->do_plane_parallel(true);
  Array<double, 1> heights(nlayer + 1);
  heights = 100.0, 50.0, 0.0;
  Array<double, 3> pf(3, nlayer, 1);
  pf = 0.0;
  pf(0, Range::all(), 0) = 1.0;
  pf(2, Range::all(), 0) = 0.5;
  auto radiance = [&](double g) {
    Array<double, 1> od(nlayer), ssa(nlayer), sp(1);
    sp = 0.1;
    for(int i = 0; i < nlayer; ++i) {
      od(i) = taur + g;
      ssa(i) = taur / od(i);
    }
    return d->reflectance_calculate(
        heights, sza, azm, zen, SpurrBrdfType::LAMBERTIAN, sp, od, ssa, pf)(0);
  };
  BOOST_CHECK(taur / (taur + taug) > 0.999);
  ArrayAd<double, 1> od(nlayer, 1), ssa(nlayer, 1), surf(1, 1);
  ArrayAd<double, 3> pfad(3, nlayer, 1, 1);
  pfad.value() = pf;
  pfad.jacobian() = 0.0;
  for(int i = 0; i < nlayer; ++i) {
    od.value()(i) = taur + taug;
    od.jacobian()(i, 0) = 1.0;
    ssa.value()(i) = taur / od.value()(i);
    ssa.jacobian()(i, 0) = -taur / (od.value()(i) * od.value()(i));
  }
  surf.value() = 0.1;
  surf.jacobian() = 0.0;
  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param, jac_atm_temp;
  Array<double, 1> jac_surf_temp;
  d->reflectance_and_jacobian_calculate(
      heights, sza, azm, zen, SpurrBrdfType::LAMBERTIAN, surf, od, ssa, pfad,
      refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
  double fd = (radiance(taug + pert) - radiance(taug - pert)) / (2 * pert);
  BOOST_CHECK_CLOSE(jac_atm(0, 0, 0) + jac_atm(0, 1, 0), fd, 1.0);
}

BOOST_AUTO_TEST_CASE(brdf_serialization)
{
  bool do_solar = true;
  bool do_thermal = false;
  bool debug_output = false;

  int nlayer = 2;
  int nparam = 2;
  ArrayAd<double, 1> surface_params(5, 1);
  ArrayAd<double, 1> taug(nlayer, nparam);
  ArrayAd<double, 1> taur(nlayer, nparam);
  ArrayAd<double, 1> taua(nlayer, nparam);

  // Use simple lambertian throughout
  SpurrBrdfType surface_type = SpurrBrdfType::BREONVEG;

  // Check jacobian using finite derivatives
  // od, ssa
  blitz::Array<double, 1> pert_atm(2);

  // Perturbation value for surface fd checking
  Array<double, 1> pert_surf(5);
  pert_surf = 1e-8;

  ////////////////
  // Surface only
  surface_params.value()(0) = 1.0; // rahman kernel factor
  surface_params.value()(1) = 0.1; // hotspot parameter
  surface_params.value()(2) = 0.3; // asymmetry
  surface_params.value()(3) = 1.5; // anisotropy_parameter
  surface_params.value()(4) = 1.0; // breon kernel factor

  taur = 1.0e-6 / nlayer;
  taug = 1.0e-6 / nlayer;
  taua = 0.0;

  pert_atm = 1e-4, 1e-4;
  boost::shared_ptr<TwostreamRtDriver> twostream_driver =
      boost::make_shared<TwostreamRtDriver>(nlayer, surface_type, false,
                                            do_solar, do_thermal);

  // Plane-parallel
  twostream_driver->twostream_interface()->do_plane_parallel(true);

  std::string d = serialize_write_string(twostream_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<TwostreamRtDriver> tdriver_r =
      serialize_read_string<TwostreamRtDriver>(d);

  test_twostream(tdriver_r, surface_params, taug, taur, taua, pert_atm,
                 pert_surf, do_solar, do_thermal, debug_output);
}

BOOST_AUTO_TEST_CASE(valgrind_problem)
{
  // This catchs a particular valgrind problem we encountered in the
  // full physics code. This originally came from wavenumber
  // 13050.47 in the first iteration of tccon_sounding_1. There are
  // other valgrind errors there, but the hope is fixing this one will
  // fix all of them.

  // Note this has been fixed, but we'll leave this test in place
  // for now.

  IfstreamCs captured_input(test_data_dir() +
                            "expected/twostream/valgrind_problem");
  int nlayer, nparm, surface_type_number, do_fullquadrature;
  captured_input >> nlayer >> nparm >> surface_type_number >> do_fullquadrature;
  const auto surface_type = static_cast<SpurrBrdfType>(surface_type_number);
  TwostreamRtDriver d(nlayer, surface_type, (do_fullquadrature == 1));

  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param;
  Array<double, 1> jac_surf_temp;
  Array<double, 2> jac_atm_temp;
  Array<double, 1> height;
  ArrayAd<double, 1> surface_param, od, ssa;
  ArrayAd<double, 2> pf_in;
  double sza, zen, azm;

  captured_input >> height >> sza >> azm >> zen >> surface_type_number >>
      surface_param >> od >> ssa >> pf_in;

  // Resize pf data for interface
  ArrayAd<double, 3> pf_full;
  pf_full.resize(pf_in.rows(), pf_in.cols(), 1, pf_in.number_variable());
  pf_full(Range::all(), Range::all(), 0) = pf_in;

  d.reflectance_and_jacobian_calculate(
      height, sza, azm, zen, surface_type, surface_param, od, ssa, pf_full,
      refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  // This will trigger an error when we run with valgrind. Note that
  // we *don't* actually see a NaN here, rather this conditional
  // triggers the unitialized value error
  for(int i = 0; i < od.jacobian().rows(); ++i)
    for(int j = 0; j < od.jacobian().cols(); ++j) {
      if(std::isnan(jac_atm(j, i, 0)))
        std::cerr << "Nan at jac_atm(" << j << ", " << i << ")\n";
    }
  for(int i = 0; i < jac_surf_param.rows(); ++i)
    if(std::isnan(jac_surf_param(i, 0)))
      std::cerr << "Nan at jac_surf_param(" << i << ")\n";
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_kernel_index)
{
  TwostreamRtDriver d(2, SpurrBrdfType::COXMUNK);
  for(int i : {-1, 100})
    CHECK_THROW_EXCEPTION_CONTAINS(d.brdf_driver()->do_kparams_derivs(i),
                                   "Value:           " + std::to_string(i));
}

// Origin: bug hunt round 1, bug list row 329
BOOST_AUTO_TEST_CASE(jacobian_near_resonance)
{
  // With the secant of the solar zenith angle almost equal to a layer's
  // eigenvalue the closed formulas subtract almost equal numbers, and
  // 2stream has to use its Taylor series. Compare the Jacobian with the
  // finite difference of the radiance, which has no such problem.
  const int nlayer = 2;
  TwostreamRtDriver d(nlayer, SpurrBrdfType::LAMBERTIAN, false);
  d.twostream_interface()->do_plane_parallel(true);
  Range all = Range::all();
  Array<double, 1> heights(nlayer + 1);
  heights = 100, 50, 0;
  ArrayAd<double, 1> od(nlayer, 2), ssa(nlayer, 2), surf(1, 2);
  ArrayAd<double, 3> pf(3, nlayer, 1, 2);
  od.value() = 0.3, 0.5;
  ssa.value() = 0.5, 0.45;
  od.jacobian() = 0;
  ssa.jacobian() = 0;
  od.jacobian()(all, 0) = 1;
  ssa.jacobian()(all, 1) = 1;
  surf.value() = 0.2;
  surf.jacobian() = 0;
  pf.value() = 0;
  pf.jacobian() = 0;
  pf.value()(0, all, 0) = 1;
  pf.value()(1, all, 0) = 0.9;
  // The first layer's eigenvalue for the stream at 0.5, azimuth average
  const double w = 0.5, mu = 0.5;
  const double eigenvalue =
      std::sqrt((1 - w) * (1 - w * 0.9 * mu * mu)) / mu;
  for(double delta : {1e-12, 1e-10, 1e-8, 1e-6, 1e-5}) {
    const double sza =
        std::acos(1 / (eigenvalue * (1 + delta))) * 180 / OldConstant::pi;
    const auto refl = [&](const Array<double, 1>& o, const Array<double, 1>& s) {
      return d.reflectance_calculate(heights, sza, 10, 20,
                                     SpurrBrdfType::LAMBERTIAN, surf.value(), o,
                                     s, pf.value())(0);
    };
    Array<double, 1> r, jt;
    Array<double, 3> ja;
    Array<double, 2> js, jat;
    d.reflectance_and_jacobian_calculate(heights, sza, 10, 20,
                                         SpurrBrdfType::LAMBERTIAN, surf, od,
                                         ssa, pf, r, ja, js, jt, jat);
    ja.reference(ja.copy());
    const double eps = 1e-4;
    for(int i = 0; i < nlayer; ++i) {
      Array<double, 1> up(od.value().copy()), down(od.value().copy());
      up(i) += eps;
      down(i) -= eps;
      BOOST_CHECK_CLOSE(
          ja(0, i, 0),
          (refl(up, ssa.value()) - refl(down, ssa.value())) / (2 * eps), 1e-3);
      up = ssa.value();
      down = ssa.value();
      up(i) += eps;
      down(i) -= eps;
      BOOST_CHECK_CLOSE(
          ja(1, i, 0),
          (refl(od.value(), up) - refl(od.value(), down)) / (2 * eps), 1e-3);
    }
  }
}

// Origin: bug hunt round 1, bug list row 329
BOOST_AUTO_TEST_CASE(old_archive_gets_taylor_limits)
{
  // An archive from before the limits were set has 0 and 0
  auto d = boost::make_shared<TwostreamRtDriver>(2, SpurrBrdfType::LAMBERTIAN, false);
  d->twostream_interface()->taylor_order(0);
  d->twostream_interface()->taylor_small(0);
  auto r = serialize_read_string<TwostreamRtDriver>(serialize_write_string(d));
  BOOST_CHECK_EQUAL(r->twostream_interface()->taylor_order(), 3);
  BOOST_CHECK_EQUAL(r->twostream_interface()->taylor_small(), 1e-4);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// Several viewing geometries in one call (observation geometry mode),
// against one call per geometry
//=======================================================================

namespace {

// 2stream sets the number of beams, viewing angles and azimuths all to the
// number of triplets in observation geometry mode, so the smallest of the
// compiled maxima limits the number of geometries
int twostream_multi_view_max()
{
  Lidort_Pars p = Lidort_Pars::instance();
  return std::min({p.maxbeams(), p.max_user_streams(), p.max_user_relazms(),
                   p.max_user_obsgeoms()});
}

// Compare one multi-view call with one call per geometry
void check_twostream_multi_view(SpurrBrdfType surface_type, bool plane_parallel,
                                int nsza)
{
  FeDisableException disable_fp;
  int nlay = 3;
  boost::shared_ptr<TwostreamRtDriver> d =
      boost::make_shared<TwostreamRtDriver>(nlay, surface_type, false, true,
                                            false);
  d->twostream_interface()->do_plane_parallel(plane_parallel);

  Array<double, 1> heights(nlay + 1);
  heights = 60.0, 20.0, 5.0, 0.0;
  int nvar = 2;
  ArrayAd<double, 1> od(nlay, nvar), ssa(nlay, nvar);
  od.value() = 0.01, 0.05, 0.2;
  ssa.value() = 0.99, 0.95, 0.9;
  od.jacobian() = 0.0;
  ssa.jacobian() = 0.0;
  for(int i = 0; i < nlay; ++i) {
    od.jacobian()(i, 0) = 1.0;
    ssa.jacobian()(i, 1) = 1.0;
  }
  ArrayAd<double, 3> pf(3, nlay, 1, nvar);
  pf = 0.0;
  pf.value()(0, Range::all(), 0) = 1.0;
  pf.value()(1, Range::all(), 0) = 0.9;
  pf.value()(2, Range::all(), 0) = 0.5;

  ArrayAd<double, 1> surface;
  if(surface_type == SpurrBrdfType::COXMUNK) {
    surface.resize(4, 4);
    surface.value() = 7.0, 1.334, 0.02, 1.0;
  } else {
    surface.resize(1, 1);
    surface.value() = 0.1;
  }
  surface.jacobian() = 0.0;
  for(int i = 0; i < surface.rows(); ++i)
    surface.jacobian()(i, i) = 1.0;

  int nview = std::min(5, twostream_multi_view_max() / nsza);
  Array<double, 1> sza_all(2), zen_all(5), azm_all(5);
  sza_all = 45.0, 25.0;
  zen_all = 2.0, 19.0, 36.0, 53.0, 70.0;
  azm_all = 10.0, 82.5, 155.0, 227.5, 300.0;
  Array<double, 1> sza(sza_all(Range(0, nsza - 1)).copy());
  Array<double, 1> zen(zen_all(Range(0, nview - 1)).copy());
  Array<double, 1> azm(azm_all(Range(0, nview - 1)).copy());

  Array<double, 2> refl_mv;
  Array<double, 4> jac_atm_mv;
  Array<double, 3> jac_surf_mv, jac_atm_temp_mv;
  Array<double, 2> jac_surf_temp_mv;
  ArrayAd<double, 1> surf_mv(surface.copy());
  d->reflectance_and_jacobian_multi_view_calculate(
      heights, sza, azm, zen, surface_type, surf_mv, od, ssa, pf, refl_mv,
      jac_atm_mv, jac_surf_mv, jac_surf_temp_mv, jac_atm_temp_mv);
  BOOST_CHECK_EQUAL(d->number_geometry(), nsza * nview);
  BOOST_CHECK_EQUAL(refl_mv.rows(), nsza * nview);
  Array<double, 2> refl_value_mv(d->reflectance_multi_view_calculate(
      heights, sza, azm, zen, surface_type, surface.value(), od.value(),
      ssa.value(), pf.value()));

  Range ra = Range::all();
  const double tol = 1e-12;
  for(int i = 0; i < nsza; ++i)
    for(int v = 0; v < nview; ++v) {
      int g = i * nview + v;
      Array<double, 1> refl;
      Array<double, 3> jac_atm;
      Array<double, 2> jac_surf, jac_atm_temp;
      Array<double, 1> jac_surf_temp;
      ArrayAd<double, 1> surf(surface.copy());
      d->reflectance_and_jacobian_calculate(
          heights, sza(i), azm(v), zen(v), surface_type, surf, od, ssa, pf,
          refl, jac_atm, jac_surf, jac_surf_temp, jac_atm_temp);
      BOOST_CHECK_EQUAL(d->number_geometry(), 1);
      double scale = max(abs(refl));
      BOOST_CHECK_MATRIX_CLOSE_TOL(refl, refl_mv(g, ra), tol * scale);
      BOOST_CHECK_MATRIX_CLOSE_TOL(refl, refl_value_mv(g, ra), tol * scale);
      Array<double, 3> ja(jac_atm_mv(g, ra, ra, ra));
      BOOST_CHECK_MATRIX_CLOSE_TOL(jac_atm, ja, tol * max(abs(jac_atm)));
      Array<double, 2> js(jac_surf_mv(g, ra, ra));
      BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf, js, tol * max(abs(jac_surf)));
      BOOST_CHECK(max(abs(jac_atm(ra, ra, 0))) > 0);
      BOOST_CHECK(max(abs(jac_surf(ra, 0))) > 0);
    }
}

}

BOOST_FIXTURE_TEST_SUITE(twostream_driver_multi_view, GlobalFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  check_twostream_multi_view(SpurrBrdfType::LAMBERTIAN, true, 1);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  check_twostream_multi_view(SpurrBrdfType::LAMBERTIAN, false, 1);
}

BOOST_AUTO_TEST_CASE(coxmunk)
{
  check_twostream_multi_view(SpurrBrdfType::COXMUNK, false, 1);
}

BOOST_AUTO_TEST_CASE(two_solar_angles)
{
  REFRACTOR_SKIP_UNLESS(
      twostream_multi_view_max() >= 2,
      "2stream built for fewer than 2 geometries (smallest of LIDORT_MAXBEAMS, "
      "LIDORT_MAX_USER_STREAMS, LIDORT_MAX_USER_RELAZMS, "
      "LIDORT_MAX_USER_OBSGEOMS < 2)");
  check_twostream_multi_view(SpurrBrdfType::LAMBERTIAN, false, 2);
}

// A multi-view call, then a single geometry call: it gives its own geometry
BOOST_AUTO_TEST_CASE(single_geometry_after_multi_view)
{
  int nlay = 2;
  boost::shared_ptr<TwostreamRtDriver> d =
      boost::make_shared<TwostreamRtDriver>(nlay, SpurrBrdfType::LAMBERTIAN,
                                            false, true, false);
  d->twostream_interface()->do_plane_parallel(false);
  Array<double, 1> heights(nlay + 1), od(nlay), ssa(nlay), sp(1);
  heights = 100.0, 50.0, 0.0;
  od = 0.1, 0.2;
  ssa = 0.9, 0.8;
  sp = 0.1;
  Array<double, 3> pf(3, nlay, 1);
  pf = 0.0;
  pf(0, Range::all(), 0) = 1.0;
  pf(2, Range::all(), 0) = 0.5;
  Array<double, 1> r1(d->reflectance_calculate(
      heights, 45.0, 82.5, 19.0, SpurrBrdfType::LAMBERTIAN, sp, od, ssa, pf));
  int n = std::min(3, twostream_multi_view_max());
  Array<double, 1> sza(1), zen_all(3), azm_all(3);
  sza = 45.0;
  zen_all = 2.0, 19.0, 36.0;
  azm_all = 10.0, 82.5, 155.0;
  Array<double, 1> zen(zen_all(Range(0, n - 1)).copy()),
      azm(azm_all(Range(0, n - 1)).copy());
  Array<double, 2> rmv(d->reflectance_multi_view_calculate(
      heights, sza, azm, zen, SpurrBrdfType::LAMBERTIAN, sp, od, ssa, pf));
  BOOST_CHECK_EQUAL(d->number_geometry(), n);
  Array<double, 1> r2(d->reflectance_calculate(
      heights, 45.0, 82.5, 19.0, SpurrBrdfType::LAMBERTIAN, sp, od, ssa, pf));
  BOOST_CHECK_EQUAL(d->number_geometry(), 1);
  // The counts set for the multi-view call are back to one geometry
  BOOST_CHECK_EQUAL(d->twostream_interface()->nbeams(), 1);
  BOOST_CHECK_EQUAL(d->twostream_interface()->n_user_streams(), 1);
  BOOST_CHECK_EQUAL(d->twostream_interface()->n_user_relazms(), 1);
  BOOST_CHECK(all(r1 == r2));
}

namespace {
// 2stream is a solar-only code here; thermal emission is rejected
// True if the exception message contains the text, so a test cannot pass on some other exception
bool message_has(const std::exception& e, const char* text)
{
  return std::string(e.what()).contains(text);
}
}

BOOST_AUTO_TEST_CASE(thermal_not_allowed)
{
  boost::shared_ptr<TwostreamRtDriver> d =
      boost::make_shared<TwostreamRtDriver>(2, SpurrBrdfType::LAMBERTIAN, false,
                                            true, true);
  Array<double, 1> sza(1), zen(2), azm(2);
  sza = 30.0;
  zen = 10.0, 20.0;
  azm = 0.0, 90.0;
  BOOST_CHECK_EXCEPTION(
      d->setup_multi_view_geometry(sza, azm, zen), Exception,
      [](const Exception& e) { return message_has(e, "thermal emission"); });
}

// More geometries than 2stream was built for
BOOST_AUTO_TEST_CASE(too_many_views)
{
  boost::shared_ptr<TwostreamRtDriver> d =
      boost::make_shared<TwostreamRtDriver>(2, SpurrBrdfType::LAMBERTIAN, false,
                                            true, false);
  int n = twostream_multi_view_max() + 1;
  Array<double, 1> sza(1), zen(n), azm(n);
  sza = 30.0;
  zen = 10.0;
  azm = 0.0;
  BOOST_CHECK_EXCEPTION(
      d->setup_multi_view_geometry(sza, azm, zen), Exception,
      [](const Exception& e) { return message_has(e, "compiled to allow"); });
}

// Origin: plan FT9 step 4f, bug list rows 152 and 149
BOOST_AUTO_TEST_CASE(too_many_layers_leaves_linearization)
{
  // More layers than the driver was set up for is refused before the
  // linearization is turned on
  TwostreamRtDriver d(3, SpurrBrdfType::LAMBERTIAN, false, true, false);
  boost::shared_ptr<Twostream_Lps_Master> t = d.twostream_interface();
  bool profile0 = t->do_profile_wfs();
  bool surface0 = t->do_surface_wfs();
  Array<int, 1> vary0(t->layer_vary_number().copy());
  int nlay = t->l_deltau_input().rows() + 1;
  ArrayAd<double, 1> od(nlay, 1), ssa(nlay, 1);
  od = 0.1;
  ssa = 0.5;
  ArrayAd<double, 3> pf(3, nlay, 1, 1);
  pf = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      d.setup_linear_inputs(od, ssa, pf, !surface0),
      "The number of layers requested, " + std::to_string(nlay) +
          ", exceeds the maximum " + std::to_string(nlay - 1));
  BOOST_CHECK_EQUAL(t->do_profile_wfs(), profile0);
  BOOST_CHECK_EQUAL(t->do_surface_wfs(), surface0);
  BOOST_CHECK(all(t->layer_vary_number() == vary0));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(multi_view_argument_checks)
{
  // Both the surface and the RT part check the sizes of the angles
  TwostreamBrdfDriver b(SpurrBrdfType::LAMBERTIAN);
  TwostreamRtDriver d(2, SpurrBrdfType::LAMBERTIAN, false, true, false);
  Array<double, 1> sza(1), zen(2), azm(1), none(0);
  sza = 30.0;
  zen = 10.0, 20.0;
  azm = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(b.setup_multi_view_geometry(sza, azm, zen),
                                 "azm and zen need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_multi_view_geometry(sza, azm, zen),
                                 "azm and zen need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(
      b.setup_multi_view_geometry(none, azm, azm),
      "Need at least one solar and one viewing geometry");
  CHECK_THROW_EXCEPTION_CONTAINS(
      d.setup_multi_view_geometry(sza, none, none),
      "Need at least one solar and one viewing geometry");
  // More triplets than the surface part was built for
  boost::shared_ptr<Twostream_Ls_Brdf_Supplement> bi = b.brdf_interface();
  int maxn = std::min(
      {bi->maxbeams(), bi->max_user_streams(), bi->max_user_obsgeoms()});
  int n = maxn + 1;
  Array<double, 1> zen_n(n), azm_n(n);
  zen_n = 10.0;
  azm_n = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      b.setup_multi_view_geometry(sza, azm_n, zen_n),
      "2stream has been compiled to allow at most " + std::to_string(maxn) +
          " geometries in one call. We are trying to use " + std::to_string(n));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(height_grid_and_jacobian_count)
{
  TwostreamRtDriver d(3, SpurrBrdfType::LAMBERTIAN, false, true, false);
  Array<double, 1> heights(3);
  heights = 100.0, 50.0, 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_height_grid(heights),
                                 "TwostreamDriver does not support the number "
                                 "of layers changing during the retrieval");
  // More jacobians than the build of 2stream has
  boost::shared_ptr<Twostream_Lps_Master> t = d.twostream_interface();
  int nlay = 3;
  int njac = t->l_deltau_input().cols() + 1;
  ArrayAd<double, 1> od(nlay, njac), ssa(nlay, njac);
  od = 0.1;
  ssa = 0.5;
  ArrayAd<double, 3> pf(3, nlay, 1, njac);
  pf = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      d.setup_linear_inputs(od, ssa, pf, false),
      "The number of jacobians requested, " + std::to_string(njac) +
          ", exceeds the maximum " + std::to_string(njac - 1));
}

BOOST_AUTO_TEST_SUITE_END()

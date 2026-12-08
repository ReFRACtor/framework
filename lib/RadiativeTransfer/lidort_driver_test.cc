#include "lidort_rt_driver.h"
#include "unit_test_support.h"
#include "lidort_fixture.h"
#include "old_constant.h"
#include "planck.h"
#include "fe_disable_exception.h"
#include "thermal_jacobian_check.h"

#include "spurr_brdf_types.h"

using namespace FullPhysics;
using namespace blitz;

bool check_brdf_inputs(boost::shared_ptr<LidortRtDriver>& lidort_driver) {
  Lidort_Brdf_Sup_Accessories brdf_check = Lidort_Brdf_Sup_Accessories(lidort_driver->lidort_brdf_interface()->brdf_sup_in_ptr(),
      lidort_driver->lidort_interface()->lidort_fixin_ptr(),
      lidort_driver->lidort_interface()->lidort_modin_ptr());
  brdf_check.brdf_input_check();

  Lidort_Exception_Handling& brdf_check_status = brdf_check.lidort_brdfcheck_status();
  Lidort_Pars lid_pars = Lidort_Pars::instance();

  if (brdf_check_status.ts_status_inputcheck() != lid_pars.lidort_success())
    std::cerr << brdf_check_status << std::endl;

  return brdf_check_status.ts_status_inputcheck() == lid_pars.lidort_success();
}

BOOST_FIXTURE_TEST_SUITE(lidort_driver_lambertian_solar, GlobalFixture)

class Fixture1 : public LidortDriverLambertianFixture
{
public:
void run_test(boost::shared_ptr<LidortRtDriver>& ldriver) {
  Array<double, 1> refl_calc(1);
  Array<double, 1> refl_expected(1);

  ////////////////
  // Surface only
  surface_params(0) = 1.0;

  taur = 1.0e-6/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                             surface_type, surface_params,
                                             od.value(), ssa.value(), pf.value());
  
  // Surface only = 1/pi
  // This checks % differerence, so tol is % diff
  refl_expected = 1/OldConstant::pi * surface_params(0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-3);

  ////////////////
  // Gas + Surface
  surface_params(0) = 1.0;

  taur = 1.0e-6/nlayer;
  taug = 1.0/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params,
                                                   od.value(), ssa.value(), pf.value());

  refl_expected = 1/OldConstant::pi * exp(-1/cos(sza(0))) * exp(-1/cos(zen(0)));
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-3);

  ////////////////
  // Rayleigh only
  surface_params(0) = 0.0;

  taur = 2.0e-2/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params,
                                                   od.value(), ssa.value(), pf.value());


  // Expected value from VLIDORT, this is
  // not going to agree to infinite precision
  // Note the tolerance here is in %
  refl_expected = 2.387246757232095E-003;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 6e-3);
}
};

BOOST_AUTO_TEST_CASE(solar_sources)
{
  Fixture1 t;
  t.run_test(t.lidort_driver);
  t.lidort_driver->lidort_brdf_interface()->write_fortran_file("test.txt");
  add_file_to_cleanup("test.txt");
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  Fixture1 t;
  std::string d = serialize_write_string(t.lidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LidortRtDriver> ldriver_r =
    serialize_read_string<LidortRtDriver>(d);
  t.run_test(ldriver_r);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(lidort_driver_lambertian_thermal, GlobalFixture)

class Fixture1 : public LidortDriverLambertianThermalFixture
{
public:
void run_test(boost::shared_ptr<LidortRtDriver>& ldriver) {
  Array<double, 1> refl_calc(1);
  Array<double, 1> refl_expt(1);

  /////////////////////////////////////////////
  // Thermal setup

  // Just some nominal values to calculate the planck function
  double wn = 568.69;
  double temperature = 290.0;
  double bb_surface = planck(wn, temperature);
  Array<double, 1> bb_atm(nlayer + 1);
  bb_atm = planck(wn, temperature);

  ////////////////////////
  // Thermal surface only
  surface_params(0) = 0.1;

  taur = 1.0e-6/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params,
                                                   od.value(), ssa.value(), pf.value(),
                                                   bb_surface, bb_atm);

  // Expected values calculated offline in VLIDORT
  refl_expt = 0.12476970639470732;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-5);

  ////////////////////////
  // Thermal gas + surface
  surface_params(0) = 0.1;

  taur = 1.0e-6/nlayer;
  taug = 1.0/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params,
                                                   od.value(), ssa.value(), pf.value(),
                                                   bb_surface, bb_atm);

  refl_expt = 0.13751414471789294;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-5);

  /////////////////////////////////////////////
  // Thermal rayleigh only, no surface, no gas
  surface_params(0) = 0.9;

  taur = 2.0e-2/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params,
                                                   od.value(), ssa.value(), pf.value(),
                                                   bb_surface, bb_atm);

  refl_expt = 1.3966249402729437e-2;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-5);

}
};

BOOST_AUTO_TEST_CASE(thermal_emission)
{
  Fixture1 t;
  t.run_test(t.lidort_driver);
}

// Blackbody weighting-function Jacobians (jac_surf_temp = d(refl)/d(surface
// blackbody), jac_atm_temp = d(refl)/d(per-level atmosphere blackbody))
// versus finite differences. Thermal emission is linear in the blackbody
// inputs, so the finite differences are effectively exact.
BOOST_AUTO_TEST_CASE(blackbody_jacobian_fd)
{
  FeDisableException disable_fp;
  Fixture1 t;

  double wn = 568.69;
  double temperature = 290.0;
  double bb_surface = planck(wn, temperature);
  Array<double, 1> bb_atm(t.nlayer + 1);
  bb_atm = planck(wn, temperature);

  // Gas + (near-black, fully emitting) surface. The surface albedo is set
  // ~0 so its emissivity is ~1 and there is no reflection of downwelling
  // atmospheric emission back up: this isolates the surface and atmospheric
  // blackbody weighting functions so each analytic Jacobian can be compared
  // against a clean finite difference.
  double taur = 1.0e-6/t.nlayer;
  double taug = 1.0/t.nlayer;

  ArrayAd<double, 1> od(t.nlayer, 1), ssa(t.nlayer, 1);
  od.value() = taur + taug;
  od.jacobian() = 0.0;
  ssa.value() = taur / od.value();
  ssa.jacobian() = 0.0;

  ArrayAd<double, 3> pf(t.pf);
  pf.jacobian() = 0.0;

  ArrayAd<double, 1> surface(1, 1);
  surface.value()(0) = 1.0e-6;
  surface.jacobian()(0, 0) = 0.0;

  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param, jac_atm_temp;
  Array<double, 1> jac_surf_temp;

  t.lidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface,
      od, ssa, pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp,
      bb_surface, bb_atm);

  double pert = 1e-3;

  // Surface blackbody jacobian
  {
    Array<double, 1> refl_pert(t.lidort_driver->reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface.value(),
        od.value(), ssa.value(), pf.value(), bb_surface + pert, bb_atm));
    double jac_fd = (refl_pert(0) - refl(0)) / pert;
    BOOST_CHECK_CLOSE(jac_surf_temp(0), jac_fd, 1e-2);
  }

  // Per-level atmosphere blackbody jacobian
  for(int lev = 0; lev < bb_atm.rows(); ++lev) {
    Array<double, 1> bb_atm_pert(bb_atm.copy());
    bb_atm_pert(lev) += pert;
    Array<double, 1> refl_pert(t.lidort_driver->reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface.value(),
        od.value(), ssa.value(), pf.value(), bb_surface, bb_atm_pert));
    double jac_fd = (refl_pert(0) - refl(0)) / pert;
    BOOST_CHECK_CLOSE(jac_atm_temp(lev, 0), jac_fd, 1e-2);
  }
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  Fixture1 t;
  std::string d = serialize_write_string(t.lidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LidortRtDriver> ldriver_r =
    serialize_read_string<LidortRtDriver>(d);
  t.run_test(ldriver_r);
}

//-----------------------------------------------------------------------
// Downwelling thermal radiance at the bottom of the atmosphere (an
// up-looking observer at the surface, nadir-zenith view). Expected values
// are from the independent successive-orders solution
// (reference/rt/vlidort_thermal_test/sos_thermal_check.py). The gas case is
// also analytic: B (1 - exp(-tau)). The Rayleigh case is purely the
// multiply-scattered surface emission, so it directly tests the diffuse
// thermal field.
//-----------------------------------------------------------------------

void check_lidort_thermal_downwelling(boost::shared_ptr<LidortRtDriver>& ldriver,
                                      LidortDriverLambertianThermalFixture& t)
{
  BOOST_CHECK(ldriver->downwelling());
  double bb = planck(568.69, 290.0);
  Array<double, 1> bb_atm(t.nlayer + 1);
  bb_atm = bb;

  // (albedo, taur, taug, I_expected)
  double scen[3][4] = {
    {0.1, 1.0e-6, 1.0e-6, 2.0101793968e-07},
    {0.1, 1.0e-6, 1.0,    8.7632813980e-02},
    {0.9, 2.0e-2, 1.0e-6, 1.3981092762e-04} };
  for(int i = 0; i < 3; ++i) {
    t.surface_params(0) = scen[i][0];
    t.od = (scen[i][1] + scen[i][2]) / t.nlayer;
    t.ssa.value() = scen[i][1] / (scen[i][1] + scen[i][2]);
    Array<double, 1> refl(ldriver->reflectance_calculate(
        t.heights, t.sza(0), t.zen(0), t.azm(0), t.surface_type,
        t.surface_params, t.od.value(), t.ssa.value(), t.pf.value(), bb, bb_atm));
    BOOST_CHECK_CLOSE(refl(0), scen[i][3], 0.5);
  }
  // Gas case against the closed form as well
  BOOST_CHECK_CLOSE(scen[1][3], bb * (1 - exp(-1.0 - 1.0e-6)), 1e-4);
}

BOOST_AUTO_TEST_CASE(thermal_downwelling)
{
  Fixture1 t;
  BOOST_CHECK(!t.lidort_driver->downwelling());
  t.lidort_driver->set_downwelling(true);
  check_lidort_thermal_downwelling(t.lidort_driver, t);

  // The direction is carried in the serialized RT interface
  if(have_serialize_supported()) {
    boost::shared_ptr<LidortRtDriver> ldriver_r =
      serialize_read_string<LidortRtDriver>(serialize_write_string(t.lidort_driver));
    check_lidort_thermal_downwelling(ldriver_r, t);
  }

  // Switching back restores the upwelling (TOA) result
  t.lidort_driver->set_downwelling(false);
  t.run_test(t.lidort_driver);
}

// Atmospheric/surface blackbody, optical-depth and surface Jacobians vs
// finite differences for up/downwelling, black/reflecting surface and
// absorbing/scattering atmosphere. Regression test for two LIDORT LBBF bugs:
// the user-stream BRDF array was declared with transposed dimensions
// (missing most of the surface-reflected term in upwelling atmospheric BB
// Jacobians), and the 2-layer BVP used the wrong (upper) linear coefficient
// for the BOA level.
BOOST_AUTO_TEST_CASE(thermal_jacobian_matrix_fd)
{
  Fixture1 t;
  check_thermal_jacobians_fd(*t.lidort_driver, t.pf.value(), t.surface_type,
                             lambertian_test_surfaces(), {0});
  // nlayers > 2 takes the general-case BVP setup paths
  check_thermal_jacobians_fd(*t.lidort_driver, t.pf.value(), t.surface_type,
                             lambertian_test_surfaces(), {0}, true, true,
                             1e-2, 1e-6, 1e-6, 5);
  // Anisotropic scattering exercises the higher moments in the thermal
  // particular solution (VLIDORT was passed the wrong Pi matrix there)
  check_thermal_jacobians_fd(*t.lidort_driver, hg_phase_function(t.pf.value()), t.surface_type,
                             lambertian_test_surfaces(), {0});
}

// Thermal emission over a Cox-Munk surface: the emissivity (and its
// Jacobian) comes from Kirchhoff's law applied to the BRDF in the BRDF
// supplement, rather than 1 - albedo.
BOOST_AUTO_TEST_CASE(thermal_coxmunk_jacobian_fd)
{
  Fixture1 t;
  Array<double, 1> zen(1);
  zen = 0.0;
  LidortRtDriver d(t.nstreams, t.nmoms, false, COXMUNK, zen, false, false, true);
  d.lidort_interface()->lidort_modin().mbool().ts_do_deltam_scaling(false);
  d.set_plane_parallel();
  check_thermal_jacobians_fd(d, t.pf.value(), COXMUNK, coxmunk_test_surfaces(), {0, 1, 2});
}

BOOST_AUTO_TEST_SUITE_END()

///////////////////////////////////////////////////////////////////////////////////////

BOOST_FIXTURE_TEST_SUITE(lidort_driver_coxmunk_simple, GlobalFixture)

class Fixture1 : public LidortDriverCoxmunkFixture
{
public:
void run_test(boost::shared_ptr<LidortRtDriver>& ldriver) {
  Array<double, 1> refl_calc(1);
  Array<double, 1> refl_expected(1);

  ////////////////
  // Surface only
  surface_params(0) = 1.0e-6;
  surface_params(1) = 1.334;
  surface_params(2) = 0; // Not used
  surface_params(3) = 0; // Shadowing flag
  
  taur = 1.0e-6/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa.value() = taur / od.value();

  refl_calc = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params,
                                                   od.value(), ssa.value(), pf.value());

  BOOST_CHECK_EQUAL(check_brdf_inputs(lidort_driver), true);
  
  // Value for VLIDORT
  refl_expected = 0.54319850628416033;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-3);

}
};

BOOST_AUTO_TEST_CASE(simple)
{
  Fixture1 t;
  t.run_test(t.lidort_driver);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(brdf_flags)
{
  // The flags of the BRDF interface after the kernels are set up
  LidortDriverCoxmunkFixture f;
  boost::shared_ptr<SpurrBrdfDriver> b = f.lidort_driver->brdf_driver();
  ArrayAd<double, 1> sp(4, 0);
  sp.value() = 1.0e-6, 1.334, 0.0, 0.0;
  b->setup_brdf_inputs(COXMUNK, sp);
  BOOST_CHECK(!b->do_shadow_effect());
  // The Cox-Munk kernel has derivatives of its wind speed and refractive
  // index parameters, the Lambertian one has none
  BOOST_CHECK(b->do_kparams_derivs(0));
  BOOST_CHECK(!b->do_kparams_derivs(1));
  sp.value()(3) = 1.0;
  b->setup_brdf_inputs(COXMUNK, sp);
  BOOST_CHECK(b->do_shadow_effect());
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  Fixture1 t;
  std::string d = serialize_write_string(t.lidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LidortRtDriver> ldriver_r =
    serialize_read_string<LidortRtDriver>(d);
  t.run_test(ldriver_r);
}

BOOST_AUTO_TEST_SUITE_END()

///////////////////////////////////////////////////////////////////////////////////////

BOOST_FIXTURE_TEST_SUITE(lidort_driver_coxmunk_plus_lamb_simple, GlobalFixture)

class Fixture1 : public LidortDriverCoxmunkFixture
{
public:
void run_test(boost::shared_ptr<LidortRtDriver>& ldriver) {

  Range ra = Range::all();

  Array<double, 1> refl_calc(1);
  Array<double, 1> refl_expt(1);

  ////////////////
  // Surface only
  surface_params(0) = 1.0e-6;
  surface_params(1) = 1.334;
  surface_params(2) = 0.5;
  surface_params(3) = 0; // Shadowing flag

  taur = 1.0e-6/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa = 0;
  ssa.value() = taur / od.value();
  
  //////
  // Plane-parallel
  ldriver->set_plane_parallel();

  blitz::Array<double, 3> jac_atm;
  blitz::Array<double, 2> jac_surf_param;
  blitz::Array<double, 1> jac_surf_temp;
  blitz::Array<double, 2> jac_atm_temp;

  ArrayAd<double, 1> lidort_surface(surface_params.shape(), 1);

  lidort_surface.value() = surface_params;
  lidort_surface.jacobian() = 1.0;

  ldriver->reflectance_and_jacobian_calculate(heights, sza(0), zen(0), azm(0),
                                                    surface_type, lidort_surface,
                                                    od, ssa, pf, refl_calc, 
                                                    jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  BOOST_CHECK_EQUAL(check_brdf_inputs(lidort_driver), true);

  // Adjust analytic jacobians have same meaning as fd jacobians
  jac_surf_param(0, 0) *= lidort_surface.jacobian()(0,0);
  jac_surf_param(1, 0) *= lidort_surface.jacobian()(1,0);

  // Value for VLIDORT
  refl_expt = 0.70235315460259928;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-3);

  // Check surface jacobians against FD

  blitz::Array<double, 1> pert_values(surface_params.extent(firstDim)-1);
  pert_values = 1e-8, 1e-8, 1e-6;

  blitz::Array<double, 1> jac_surf_param_fd( jac_surf_param.rows() );
  Array<double, 1> refl_fd(1);

  jac_surf_param_fd = 0.0;
  refl_fd = 0.0;

  // First check PP mode against value just computed
  for(int p_idx = 0; p_idx < pert_values.extent(firstDim); p_idx++) {
    blitz::Array<double,1> surface_params_pert( surface_params.extent() );
    surface_params_pert = surface_params;
    surface_params_pert(p_idx) += pert_values(p_idx);

    refl_fd = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                             surface_type, surface_params_pert,
                                             od.value(), ssa.value(), pf.value());

    jac_surf_param_fd(p_idx) = (refl_fd(0) - refl_calc(0)) / pert_values(p_idx);
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param(ra, 0), jac_surf_param_fd, 1e-7);

  // Pseudo-spherical mode FD test
  ldriver->set_pseudo_spherical();
 
  lidort_surface.value() = surface_params;
  lidort_surface.jacobian() = 1.0;

  ldriver->reflectance_and_jacobian_calculate(heights, sza(0), zen(0), azm(0),
                                                    surface_type, lidort_surface,
                                                    od, ssa, pf, refl_calc,
                                                    jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  BOOST_CHECK_EQUAL(check_brdf_inputs(lidort_driver), true);

  // Adjust analytic jacobians have same meaning as fd jacobians
  jac_surf_param(0, 0) *= lidort_surface.jacobian()(0,0);
  jac_surf_param(1, 0) *= lidort_surface.jacobian()(1,0);

  for(int p_idx = 0; p_idx < pert_values.extent(firstDim); p_idx++) {
    blitz::Array<double,1> surface_params_pert( surface_params.extent() );
    surface_params_pert = surface_params;
    surface_params_pert(p_idx) += pert_values(p_idx);

    refl_fd = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                             surface_type, surface_params_pert,
                                             od.value(), ssa.value(), pf.value());

    jac_surf_param_fd(p_idx) = (refl_fd(0) - refl_calc(0)) / pert_values(p_idx);
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param(ra, 0), jac_surf_param_fd, 1e-7);

  // Line-of-site mode FD test
  sza = sza + 1e-3; // or else risk divide by zero
  azm = azm + 1e-3; // or else risk divide by zero
  zen = zen + 1e-3; // or else risk divide by zero

  ldriver->set_line_of_sight();

  lidort_surface.value() = surface_params;
  lidort_surface.jacobian() = 1.0;
  ldriver->reflectance_and_jacobian_calculate(heights, sza(0), zen(0), azm(0),
                                                 surface_type, lidort_surface,
                                                 od, ssa, pf, refl_calc,
                                                 jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  BOOST_CHECK_EQUAL(check_brdf_inputs(lidort_driver), true);

  // Adjust analytic jacobians have same meaning as fd jacobians
  jac_surf_param(0, 0) *= lidort_surface.jacobian()(0,0);
  jac_surf_param(1, 0) *= lidort_surface.jacobian()(1,0);

  for(int p_idx = 0; p_idx < pert_values.extent(firstDim); p_idx++) {
    blitz::Array<double,1> surface_params_pert( surface_params.extent() );
    surface_params_pert = surface_params;
    surface_params_pert(p_idx) += pert_values(p_idx);

    refl_fd = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                             surface_type, surface_params_pert,
                                             od.value(), ssa.value(), pf.value());

    jac_surf_param_fd(p_idx) = (refl_fd(0) - refl_calc(0)) / pert_values(p_idx);
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param(ra, 0), jac_surf_param_fd, 1e-7);

}
};

BOOST_AUTO_TEST_CASE(simple)
{
  Fixture1 t;
  t.run_test(t.lidort_driver);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  Fixture1 t;
  std::string d = serialize_write_string(t.lidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LidortRtDriver> ldriver_r =
    serialize_read_string<LidortRtDriver>(d);
  t.run_test(ldriver_r);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(lidort_driver_brdf_veg, GlobalFixture)

class Fixture1 : public LidortDriverBrdfVegFixture
{
public:
void run_test(boost::shared_ptr<LidortRtDriver>& ldriver) {

  Range ra = Range::all();

  Array<double, 1> refl_calc(1);
  blitz::Array<double, 3> jac_atm;
  blitz::Array<double, 2> jac_surf_param;
  blitz::Array<double, 1> jac_surf_temp;
  blitz::Array<double, 2> jac_atm_temp;

  ////////////////
  // Surface only

  surface_params(0) = 1.0; // rahman kernel factor
  surface_params(1) = 0.1; // hotspot parameter
  surface_params(2) = 0.3; // asymmetry
  surface_params(3) = 1.5; // anisotropy_parameter
  surface_params(4) = 1.0; // breon kernel factor

  ArrayAd<double, 1> lidort_surface(surface_params.shape(), 1);

  lidort_surface.value() = surface_params;
  lidort_surface.jacobian() = 1.0;

  taur = 1.0e-6/nlayer;
  taug = 1.0e-6/nlayer;

  od = taur + taug;
  ssa = 0;
  ssa.value() = taur / od.value();

  // Set sza to compare with that used in the l_rad test we compare against
  sza = 0.1;

  ldriver->reflectance_and_jacobian_calculate(heights, sza(0), zen(0), azm(0),
                                                    surface_type, lidort_surface,
                                                    od, ssa, pf, refl_calc, 
                                                    jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  // Compare against an offline calculated value, or could compare against value from l_rad
  Array<double, 1> refl_expected(1); 
  refl_expected = 0.035435854422713485;
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-3);

  // Check surface jacobians against FD

  blitz::Array<double, 1> pert_values(surface_params.rows());
  pert_values = 1e-8, 1e-8, 1e-6, 1e-6, 1e-6;

  blitz::Array<double, 1> jac_surf_param_fd( jac_surf_param.rows() );
  Array<double, 1> refl_fd(1);

  jac_surf_param_fd = 0.0;
  refl_fd = 0.0;

  // First check PP mode against value just computed
  for(int p_idx = 0; p_idx < pert_values.extent(firstDim); p_idx++) {
    blitz::Array<double,1> surface_params_pert( surface_params.rows() );
    surface_params_pert = surface_params;
    surface_params_pert(p_idx) += pert_values(p_idx);

    refl_fd = ldriver->reflectance_calculate(heights, sza(0), zen(0), azm(0),
                                                   surface_type, surface_params_pert,
                                                   od.value(), ssa.value(), pf.value());

    jac_surf_param_fd(p_idx) = (refl_fd(0) - refl_calc(0)) / pert_values(p_idx);
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf_param(ra, 0), jac_surf_param_fd, 2e-7);

}
};

BOOST_AUTO_TEST_CASE(simple)
{
  Fixture1 t;
  t.run_test(t.lidort_driver);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  Fixture1 t;
  std::string d = serialize_write_string(t.lidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LidortRtDriver> ldriver_r =
    serialize_read_string<LidortRtDriver>(d);
  t.run_test(ldriver_r);
}

BOOST_AUTO_TEST_SUITE_END()

// The RT drivers limit the single scattering albedo of a layer to 0.999999 when it is above 0.999.
// A layer where the limit applies has a constant albedo to the RT, so the derivative with respect to
// anything that changes only that albedo is zero. The Jacobian here is with respect to a gas optical
// depth, which changes the albedo of a mostly scattering layer by a few 1e-5, and is compared with a
// finite difference of the radiance.
BOOST_FIXTURE_TEST_SUITE(lidort_driver_ssa_limit, GlobalFixture)

BOOST_AUTO_TEST_CASE(jacobian_follows_the_limited_albedo)
{
  LidortDriverLambertianFixture t;
  t.nlayer = 2;
  t.heights.resize(t.nlayer + 1);
  t.heights = 100.0, 50.0, 0.0;
  t.pf.resize(t.nmoms, t.nlayer, 1, 1);
  t.pf = 0.0;
  t.pf(0, Range::all(), 0) = 1.0;
  t.pf(2, Range::all(), 0) = 0.5;
  t.sza = 50.0; t.zen = 20.0; t.azm = 40.0;
  double taur = 0.2, taug = 1.0e-4;
  double pert = 1.0e-5;
  auto radiance = [&](double g) {
    Array<double, 1> od(t.nlayer), ssa(t.nlayer);
    od = taur + g;
    for(int i = 0; i < t.nlayer; ++i)
      ssa(i) = taur / od(i);
    Array<double, 1> sp(1);
    sp = 0.1;
    return t.lidort_driver->reflectance_calculate(t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, sp,
                                                  od, ssa, t.pf.value())(0);
  };
  // the layer albedo is 0.9995 here, above the 0.999 limit
  BOOST_CHECK(taur / (taur + taug) > 0.999);
  ArrayAd<double, 1> od(t.nlayer, 1), ssa(t.nlayer, 1), surf(1, 1);
  od.value() = taur + taug;
  od.jacobian() = 1.0;                                    // d od / d taug
  for(int i = 0; i < t.nlayer; ++i) {
    ssa.value()(i) = taur / od.value()(i);
    ssa.jacobian()(i, 0) = -taur / (od.value()(i) * od.value()(i));     // d ssa / d taug
  }
  ArrayAd<double, 3> pf(t.pf);
  pf.jacobian() = 0.0;
  surf.value() = 0.1;
  surf.jacobian() = 0.0;
  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param, jac_atm_temp;
  Array<double, 1> jac_surf_temp;
  t.lidort_driver->reflectance_and_jacobian_calculate(t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surf,
                                                      od, ssa, pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
  double fd = (radiance(taug + pert) - radiance(taug - pert)) / (2 * pert);
  // the derivative per layer summed over layers is the derivative of the radiance with respect to
  // a gas optical depth that is the same in both layers
  double analytic = jac_atm(0, 0, 0) + jac_atm(0, 1, 0);
  BOOST_CHECK_CLOSE(analytic, fd, 1.0);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// Several viewing geometries in one call (doublet geometry), against one
// call per geometry. The Fourier accuracy is set to zero so every call uses
// all the Fourier terms: LIDORT tests the convergence over all the
// geometries of a call together, so otherwise a multi-view call can use
// more terms than a single call and differ from it by about the accuracy.
//=======================================================================

namespace {

// Views used by the tests: up to 5, as many as LIDORT was built for
// (the number of doublets is limited by LIDORT_MAX_USER_STREAMS and
// LIDORT_MAX_USER_RELAZMS)
int multi_view_count()
{
  Lidort_Pars p = Lidort_Pars::instance();
  return std::min(5, std::min(p.max_user_streams(), p.max_user_relazms()));
}

class MultiViewScene {
public:
  MultiViewScene(int Surface_type)
    : surface_type(Surface_type), nstream(8), nmom(16), nlay(3)
  {
    Array<double, 1> zen0(1);
    zen0 = 35.0;
    driver.reset(new LidortRtDriver(nstream, nmom, false, surface_type, zen0, false));
    driver->lidort_interface()->lidort_fixin().cont().ts_fourier_accuracy(0.0);

    heights.resize(nlay + 1);
    heights = 60.0, 20.0, 5.0, 0.0;

    // Jacobians with respect to the optical depth of each layer (a gas
    // absorber) and to the single scattering albedo of each layer
    int nvar = 2;
    od.resize(nlay, nvar);
    ssa.resize(nlay, nvar);
    od.value() = 0.01, 0.05, 0.2;
    ssa.value() = 0.99, 0.95, 0.9;
    od.jacobian() = 0.0;
    ssa.jacobian() = 0.0;
    for(int i = 0; i < nlay; ++i) {
      od.jacobian()(i, 0) = 1.0;
      ssa.jacobian()(i, 1) = 1.0;
    }

    pf.resize(nmom, nlay, 1, nvar);
    pf = 0.0;
    Range all = Range::all();
    pf.value()(0, all, 0) = 1.0;
    pf.value()(2, all, 0) = 0.5;
    double g = 0.7;
    for(int l = 1; l < nmom; ++l)
      pf.value()(l, nlay - 1, 0) = (2 * l + 1) * pow(g, l);

    if(surface_type == COXMUNK) {
      // windspeed, refractive index, Lambertian weight, shadowing
      surface.resize(4, 4);
      surface.value() = 7.0, 1.334, 0.02, 1.0;
    } else {
      surface.resize(1, 1);
      surface.value() = 0.1;
    }
    surface.jacobian() = 0.0;
    for(int i = 0; i < surface.rows(); ++i)
      surface.jacobian()(i, i) = 1.0;

    sza.resize(1);
    sza = 45.0;
    int nview = multi_view_count();
    Array<double, 1> zen_all(5), azm_all(5);
    zen_all = 2.0, 19.0, 36.0, 53.0, 70.0;
    azm_all = 10.0, 82.5, 155.0, 227.5, 300.0;
    zen.reference(zen_all(Range(0, nview - 1)).copy());
    azm.reference(azm_all(Range(0, nview - 1)).copy());
  }

  // Compare one multi-view call with one call per geometry
  void check(double tol)
  {
    FeDisableException disable_fp;
    Array<double, 2> refl_mv;
    Array<double, 4> jac_atm_mv;
    Array<double, 3> jac_surf_mv, jac_atm_temp_mv;
    Array<double, 2> jac_surf_temp_mv;
    ArrayAd<double, 1> surf_mv(surface.copy());
    driver->reflectance_and_jacobian_multi_view_calculate
      (heights, sza, azm, zen, surface_type, surf_mv, od, ssa, pf,
       refl_mv, jac_atm_mv, jac_surf_mv, jac_surf_temp_mv, jac_atm_temp_mv);
    BOOST_CHECK_EQUAL(driver->number_geometry(), zen.rows());
    BOOST_CHECK_EQUAL(refl_mv.rows(), zen.rows());
    BOOST_CHECK_EQUAL(refl_mv.cols(), 1);

    Array<double, 2> refl_value_mv(driver->reflectance_multi_view_calculate
       (heights, sza, azm, zen, surface_type, surface.value(), od.value(), ssa.value(), pf.value()));

    Range ra = Range::all();
    for(int v = 0; v < zen.rows(); ++v) {
      Array<double, 1> refl;
      Array<double, 3> jac_atm;
      Array<double, 2> jac_surf, jac_atm_temp;
      Array<double, 1> jac_surf_temp;
      ArrayAd<double, 1> surf(surface.copy());
      driver->reflectance_and_jacobian_calculate
        (heights, sza(0), azm(v), zen(v), surface_type, surf, od, ssa, pf,
         refl, jac_atm, jac_surf, jac_surf_temp, jac_atm_temp);
      BOOST_CHECK_EQUAL(driver->number_geometry(), 1);
      double scale = max(abs(refl));
      BOOST_CHECK_MATRIX_CLOSE_TOL(refl, refl_mv(v, ra), tol * scale);
      BOOST_CHECK_MATRIX_CLOSE_TOL(refl, refl_value_mv(v, ra), tol * scale);
      Array<double, 3> ja(jac_atm_mv(v, ra, ra, ra));
      BOOST_CHECK_MATRIX_CLOSE_TOL(jac_atm, ja, tol * max(abs(jac_atm)));
      Array<double, 2> js(jac_surf_mv(v, ra, ra));
      BOOST_CHECK_MATRIX_CLOSE_TOL(jac_surf, js, tol * max(abs(jac_surf)));
      // The Jacobians are not trivially zero
      BOOST_CHECK(max(abs(jac_atm(Range::all(), Range::all(), 0))) > 0);
      BOOST_CHECK(max(abs(jac_surf(Range::all(), 0))) > 0);
    }
  }

  int surface_type, nstream, nmom, nlay;
  boost::shared_ptr<LidortRtDriver> driver;
  Array<double, 1> heights, sza, zen, azm;
  ArrayAd<double, 1> od, ssa, surface;
  ArrayAd<double, 3> pf;
};

// Round off: relative to the largest value of the compared array
const double multi_view_tol = 1e-12;

}

BOOST_FIXTURE_TEST_SUITE(lidort_driver_multi_view, GlobalFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  MultiViewScene s(LAMBERTIAN);
  s.driver->set_plane_parallel();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  MultiViewScene s(LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(line_of_sight)
{
  MultiViewScene s(LAMBERTIAN);
  s.driver->set_line_of_sight();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(coxmunk_pseudo_spherical)
{
  MultiViewScene s(COXMUNK);
  s.driver->set_pseudo_spherical();
  s.check(multi_view_tol);
}

// A multi-view call, then a single geometry call: it gives its own
// geometry again
BOOST_AUTO_TEST_CASE(single_geometry_after_multi_view)
{
  MultiViewScene s(LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  Array<double, 1> r1(s.driver->reflectance_calculate(s.heights, s.sza(0), s.azm(1), s.zen(1), s.surface_type,
                      s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  Array<double, 2> rmv(s.driver->reflectance_multi_view_calculate(s.heights, s.sza, s.azm, s.zen, s.surface_type,
                      s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  Array<double, 1> r2(s.driver->reflectance_calculate(s.heights, s.sza(0), s.azm(1), s.zen(1), s.surface_type,
                      s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  BOOST_CHECK_EQUAL(s.driver->number_geometry(), 1);
  BOOST_CHECK(all(r1 == r2));
  // One geometry through the multi-view call is the single geometry result
  Array<double, 1> sza1(1), zen1(1), azm1(1);
  sza1 = s.sza(0); zen1 = s.zen(1); azm1 = s.azm(1);
  Array<double, 2> r3(s.driver->reflectance_multi_view_calculate(s.heights, sza1, azm1, zen1, s.surface_type,
                      s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(r1, r3(0, Range::all()), multi_view_tol * max(abs(r1)));
}

// More than one solar zenith angle: each with every view
BOOST_AUTO_TEST_CASE(two_solar_angles)
{
  REFRACTOR_SKIP_UNLESS(Lidort_Pars::instance().maxbeams() >= 2,
                        "LIDORT built with one solar zenith angle (LIDORT_MAXBEAMS < 2)");
  MultiViewScene s(LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  Array<double, 1> sza(2);
  sza = 30.0, 60.0;
  Array<double, 2> rmv(s.driver->reflectance_multi_view_calculate(s.heights, sza, s.azm, s.zen, s.surface_type,
                       s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  int nv = s.zen.rows();
  BOOST_CHECK_EQUAL(rmv.rows(), 2 * nv);
  for(int i = 0; i < 2; ++i)
    for(int v = 0; v < nv; ++v) {
      Array<double, 1> r(s.driver->reflectance_calculate(s.heights, sza(i), s.azm(v), s.zen(v), s.surface_type,
                         s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
      BOOST_CHECK_MATRIX_CLOSE_TOL(r, rmv(i * nv + v, Range::all()), multi_view_tol * max(abs(r)));
    }
}

// LIDORT does not allow thermal emission with doublet geometry
// True if the exception message contains the text, so a test cannot pass on some other exception
static bool message_has(const std::exception& e, const char* text)
{
  return std::string(e.what()).find(text) != std::string::npos;
}

BOOST_AUTO_TEST_CASE(thermal_not_allowed)
{
  Array<double, 1> zen0(1);
  zen0 = 35.0;
  LidortRtDriver d(4, 8, false, LAMBERTIAN, zen0, false, false, true);
  Array<double, 1> sza(1), zen(2), azm(2);
  sza = 30.0; zen = 10.0, 20.0; azm = 0.0, 90.0;
  BOOST_CHECK_EXCEPTION(d.setup_multi_view_geometry(sza, azm, zen), Exception,
                        [](const Exception& e) { return message_has(e, "thermal emission"); });
}

// More geometries than LIDORT was built for
BOOST_AUTO_TEST_CASE(too_many_views)
{
  MultiViewScene s(LAMBERTIAN);
  Lidort_Pars p = Lidort_Pars::instance();
  int n = std::min(p.max_user_streams(), p.max_user_relazms()) + 1;
  Array<double, 1> zen(n), azm(n);
  zen = 10.0; azm = 0.0;
  BOOST_CHECK_EXCEPTION(s.driver->setup_multi_view_geometry(s.sza, azm, zen), Exception,
                        [](const Exception& e) { return message_has(e, "compiled to allow"); });
}

// Origin: plan FT9 step 4f, bug list rows 152 and 149
BOOST_AUTO_TEST_CASE(too_many_layers_leaves_linearization)
{
  // More layers than LIDORT was built for is refused before the
  // linearization is turned on
  Array<double, 1> zen0(1);
  zen0 = 35.0;
  LidortRtDriver d(4, 8, false, LAMBERTIAN, zen0, false);
  Spurr_Modified_Lincontrol_Base& mlin =
    d.rt_interface()->modified_lininputs_base().modified_lincontrol_base();
  Spurr_Fixed_Lincontrol_Base& lin =
    d.rt_interface()->fixed_lininputs_base().fixed_lincontrol_base();
  bool profile0 = mlin.ts_do_profile_linearization();
  bool surface0 = mlin.ts_do_surface_linearization();
  Array<int, 1> vary0(lin.ts_layer_vary_number().copy());
  int nlay = Lidort_Pars::instance().maxlayers() + 1;
  ArrayAd<double, 1> od(nlay, 1), ssa(nlay, 1);
  od = 0.1;
  ssa = 0.5;
  ArrayAd<double, 3> pf(9, nlay, 1, 1);
  pf = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_linear_inputs(od, ssa, pf, !surface0),
     "The number of layers requested, " + std::to_string(nlay) + ", exceeds the maximum "
     + std::to_string(nlay - 1));
  BOOST_CHECK_EQUAL(mlin.ts_do_profile_linearization(), profile0);
  BOOST_CHECK_EQUAL(mlin.ts_do_surface_linearization(), surface0);
  BOOST_CHECK(all(lin.ts_layer_vary_number() == vary0));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(multi_view_argument_checks)
{
  // The surface and the RT part both check the sizes of the angles
  LidortBrdfDriver b(4, 8);
  Array<double, 1> zen0(1);
  zen0 = 35.0;
  LidortRtDriver d(4, 8, false, LAMBERTIAN, zen0, false);
  Array<double, 1> sza(1), zen(2), azm(1), none(0);
  sza = 30.0; zen = 10.0, 20.0; azm = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(b.setup_multi_view_geometry(sza, azm, zen),
                                 "azm and zen need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_multi_view_geometry(sza, azm, zen),
                                 "azm and zen need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(b.setup_multi_view_geometry(none, azm, azm),
                                 "Need at least one solar and one viewing geometry");
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_multi_view_geometry(sza, none, none),
                                 "Need at least one solar and one viewing geometry");
  // More views than LIDORT was built for
  Lidort_Pars p = Lidort_Pars::instance();
  int n = std::min(p.max_user_streams(), p.max_user_relazms()) + 1;
  Array<double, 1> zen_n(n), azm_n(n);
  zen_n = 10.0; azm_n = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(b.setup_multi_view_geometry(sza, azm_n, zen_n),
                                 "compiled to allow");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(too_many_jacobians)
{
  Array<double, 1> zen0(1);
  zen0 = 35.0;
  LidortRtDriver d(4, 8, false, LAMBERTIAN, zen0, false);
  int nlay = 2;
  int njac = Lidort_Pars::instance().max_atmoswfs() + 1;
  ArrayAd<double, 1> od(nlay, njac), ssa(nlay, njac);
  od = 0.1;
  ssa = 0.5;
  ArrayAd<double, 3> pf(9, nlay, 1, njac);
  pf = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_linear_inputs(od, ssa, pf, false),
     "allow a maximum of " + std::to_string(njac - 1)
     + " atmosphere derivatives to be calculated. We are trying to calculate "
     + std::to_string(njac) + " atmosphere derivatives");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(unhandled_brdf_types)
{
  // The BRDF driver refuses surface types and kernels it doesn't know
  LidortBrdfDriver b(4, 8);
  CHECK_THROW_EXCEPTION_CONTAINS(b.initialize_brdf_inputs(999),
                                 "Unhandled BRDF type index: 999");
  ArrayAd<double, 1> sp(1, 0);
  sp.value() = 0.1;
  CHECK_THROW_EXCEPTION_CONTAINS(b.setup_brdf_inputs(999, sp),
                                 "Unhandled BRDF type index: 999");
}

BOOST_AUTO_TEST_SUITE_END()

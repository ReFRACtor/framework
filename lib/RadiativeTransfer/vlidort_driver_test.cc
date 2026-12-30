#include "vlidort_rt_driver.h"
#include "unit_test_support.h"
#include "vlidort_fixture.h"
#include "lidort_rt_driver.h"
#include "lidort_fixture.h"
#include "old_constant.h"
#include "fe_disable_exception.h"
#include "planck.h"
#include "thermal_jacobian_check.h"

#include "spurr_brdf_types.h"

using namespace FullPhysics;
using namespace blitz;

bool check_brdf_inputs(boost::shared_ptr<VLidortRtDriver>& vlidort_driver)
{
  VLidort_Vbrdf_Sup_Accessories vbrdf_check = VLidort_Vbrdf_Sup_Accessories(
      vlidort_driver->vlidort_interface()->vlidort_fixin_ptr(),
      vlidort_driver->vlidort_interface()->vlidort_modin_ptr(),
      vlidort_driver->vlidort_brdf_interface()->vbrdf_sup_in_ptr());
  vbrdf_check.vbrdf_input_check();

  VLidort_Exception_Handling& vbrdf_check_status =
      vbrdf_check.vlidort_vbrdfcheck_status();
  VLidort_Pars vlid_pars = VLidort_Pars::instance();

  if(vbrdf_check_status.ts_status_inputcheck() != vlid_pars.vlidort_success())
    std::cerr << vbrdf_check_status << '\n';

  return vbrdf_check_status.ts_status_inputcheck() ==
         vlid_pars.vlidort_success();
}

//=======================================================================
// nstokes = 1 (scalar). The intensity should match the values computed
// by LIDORT for the equivalent scalar problem.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(vlidort_driver_lambertian_solar, GlobalFixture)

class Fixture1 : public VLidortDriverLambertianFixture {
public:
  Fixture1() : VLidortDriverLambertianFixture(1) {}

  void run_test(boost::shared_ptr<VLidortRtDriver>& driver)
  {
    Array<double, 1> refl_calc;
    Array<double, 1> refl_expected(1);

    ////////////////
    // Surface only
    surface_params(0) = 1.0;

    taur = 1.0e-6 / nlayer;
    taug = 1.0e-6 / nlayer;

    od = taur + taug;
    ssa.value() = taur / od.value();

    refl_calc.reference(driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, surface_params,
        od.value(), ssa.value(), pf.value()));

    // Surface only = 1/pi. The tolerances here are absolute. This one is
    // not zero because of the two optical depths of 1e-6.
    refl_expected = 1 / OldConstant::pi * surface_params(0);
    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-6);

    ////////////////
    // Gas + Surface
    surface_params(0) = 1.0;

    taur = 1.0e-6 / nlayer;
    taug = 1.0 / nlayer;

    od = taur + taug;
    ssa.value() = taur / od.value();

    refl_calc.reference(driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, surface_params,
        od.value(), ssa.value(), pf.value()));

    refl_expected =
        1 / OldConstant::pi * exp(-1 / cos(sza(0))) * exp(-1 / cos(zen(0)));
    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-7);

    ////////////////
    // Rayleigh only
    surface_params(0) = 0.0;

    taur = 2.0e-2 / nlayer;
    taug = 1.0e-6 / nlayer;

    od = taur + taug;
    ssa.value() = taur / od.value();

    refl_calc.reference(driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, surface_params,
        od.value(), ssa.value(), pf.value()));

    // Expected value from VLIDORT. The only check of scattering in this
    // test, so the tolerance has to be well below the value.
    // Origin: review pass 1, T2 (it was 6e-3: no scattering at all passed)
    refl_expected = 2.387246757232095E-003;
    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expected, refl_calc, 1e-9);
  }
};

BOOST_AUTO_TEST_CASE(solar_sources)
{
  Fixture1 t;
  t.run_test(t.vlidort_driver);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(unsupported_number_of_stokes)
{
  Array<double, 1> zen0(1);
  zen0 = 35.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      VLidortRtDriver(4, 8, false, SpurrBrdfType::LAMBERTIAN, zen0, false, 2),
      "VLIDORT nstokes must be 1, 3 or 4");
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Fixture1 t;
  std::string d = serialize_write_string(t.vlidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<VLidortRtDriver> driver_r =
      serialize_read_string<VLidortRtDriver>(d);
  t.run_test(driver_r);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// Thermal emission only (no solar source), nstokes = 1. The Stokes-I
// radiance is checked against the offline VLIDORT thermal reference
// (reference/rt/vlidort_thermal_test, results.1.log) for the same three
// scenarios used by the scalar LIDORT thermal test. The blackbody
// weighting-function Jacobians (jac_surf_temp, jac_atm_temp) are checked
// against finite differences.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(vlidort_driver_lambertian_thermal, GlobalFixture)

class Fixture1 : public VLidortDriverLambertianThermalFixture {
public:
  Fixture1() : VLidortDriverLambertianThermalFixture(1) {}

  void run_test(boost::shared_ptr<VLidortRtDriver>& driver)
  {
    Array<double, 1> refl_calc(1);
    Array<double, 1> refl_expt(1);

    /////////////////////////////////////////////
    // Thermal setup

    // Just some nominal values to calculate the planck function. These
    // match the scalar LIDORT thermal test and the offline VLIDORT
    // reference driver.
    double wn = 568.69;
    double temperature = 290.0;
    double bb_surface = planck(wn, temperature);
    Array<double, 1> bb_atm(nlayer + 1);
    bb_atm = planck(wn, temperature);

    ////////////////////////
    // Thermal surface only
    surface_params(0) = 0.1;

    taur = 1.0e-6 / nlayer;
    taug = 1.0e-6 / nlayer;

    od = taur + taug;
    ssa.value() = taur / od.value();

    refl_calc = driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, surface_params,
        od.value(), ssa.value(), pf.value(), bb_surface, bb_atm);

    // Expected values calculated offline in VLIDORT (results.1.log)
    refl_expt = 0.12476970639470732;
    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-5);

    ////////////////////////
    // Thermal gas + surface
    surface_params(0) = 0.1;

    taur = 1.0e-6 / nlayer;
    taug = 1.0 / nlayer;

    od = taur + taug;
    ssa.value() = taur / od.value();

    refl_calc = driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, surface_params,
        od.value(), ssa.value(), pf.value(), bb_surface, bb_atm);

    refl_expt = 0.13751414471789294;
    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-5);

    /////////////////////////////////////////////
    // Thermal rayleigh only, no surface, no gas
    surface_params(0) = 0.9;

    taur = 2.0e-2 / nlayer;
    taug = 1.0e-6 / nlayer;

    od = taur + taug;
    ssa.value() = taur / od.value();

    refl_calc = driver->reflectance_calculate(
        heights, sza(0), azm(0), zen(0), surface_type, surface_params,
        od.value(), ssa.value(), pf.value(), bb_surface, bb_atm);

    refl_expt = 1.3966249402729437e-2;
    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_expt, refl_calc, 1e-5);
  }
};

BOOST_AUTO_TEST_CASE(thermal_emission)
{
  Fixture1 t;
  t.run_test(t.vlidort_driver);
}

// Blackbody weighting-function Jacobians (jac_surf_temp = d(stokes)/d(surface
// blackbody), jac_atm_temp = d(stokes)/d(per-level atmosphere blackbody))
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
  double taur = 1.0e-6 / t.nlayer;
  double taug = 1.0 / t.nlayer;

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

  t.vlidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface, od, ssa,
      pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp,
      bb_surface, bb_atm);

  double pert = 1e-3;

  // Surface blackbody jacobian
  {
    Array<double, 1> refl_pert(t.vlidort_driver->reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type,
        surface.value(), od.value(), ssa.value(), pf.value(), bb_surface + pert,
        bb_atm));
    for(int s = 0; s < refl.rows(); ++s) {
      double jac_fd = (refl_pert(s) - refl(s)) / pert;
      BOOST_CHECK_CLOSE(jac_surf_temp(s), jac_fd, 1e-2);
    }
  }

  // Per-level atmosphere blackbody jacobian
  for(int lev = 0; lev < bb_atm.rows(); ++lev) {
    Array<double, 1> bb_atm_pert(bb_atm.copy());
    bb_atm_pert(lev) += pert;
    Array<double, 1> refl_pert(t.vlidort_driver->reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type,
        surface.value(), od.value(), ssa.value(), pf.value(), bb_surface,
        bb_atm_pert));
    for(int s = 0; s < refl.rows(); ++s) {
      double jac_fd = (refl_pert(s) - refl(s)) / pert;
      BOOST_CHECK_CLOSE(jac_atm_temp(lev, s), jac_fd, 1e-2);
    }
  }
}

// Cross-solver consistency: for the scalar (nstokes = 1) thermal problem
// VLIDORT and LIDORT wrap equivalent discrete-ordinate physics, so the VLIDORT
// Stokes-I radiance must match the LIDORT reflectance for the same
// configuration. Both fixtures share geometry, streams, layering and surface.
BOOST_AUTO_TEST_CASE(lidort_consistency)
{
  Fixture1 vt;                             // VLIDORT nstokes=1 thermal
  LidortDriverLambertianThermalFixture lt; // LIDORT thermal, same config

  double wn = 568.69;
  double temperature = 290.0;
  double bb_surface = planck(wn, temperature);
  Array<double, 1> bb_atm(vt.nlayer + 1);
  bb_atm = planck(wn, temperature);

  // (surface albedo, taur, taug) for the three thermal scenarios.
  double scen[3][3] = {
      {0.1, 1.0e-6, 1.0e-6}, {0.1, 1.0e-6, 1.0}, {0.9, 2.0e-2, 1.0e-6}};

  for(auto& i : scen) {
    double albedo = i[0];
    double taur = i[1] / vt.nlayer;
    double taug = i[2] / vt.nlayer;
    double od_v = taur + taug;
    double ssa_v = taur / od_v;

    Array<double, 1> od1(1), ssa1(1);
    od1 = od_v;
    ssa1 = ssa_v;

    vt.surface_params(0) = albedo;
    Array<double, 1> refl_v(vt.vlidort_driver->reflectance_calculate(
        vt.heights, vt.sza(0), vt.azm(0), vt.zen(0), vt.surface_type,
        vt.surface_params, od1, ssa1, vt.pf.value(), bb_surface, bb_atm));

    lt.surface_params(0) = albedo;
    Array<double, 1> refl_l(lt.lidort_driver->reflectance_calculate(
        lt.heights, lt.sza(0), lt.azm(0), lt.zen(0), lt.surface_type,
        lt.surface_params, od1, ssa1, lt.pf.value(), bb_surface, bb_atm));

    BOOST_CHECK_MATRIX_CLOSE_TOL(refl_l, refl_v, 1e-7);
  }
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Fixture1 t;
  std::string d = serialize_write_string(t.vlidort_driver);
  if(false)
    std::cerr << d;
  boost::shared_ptr<VLidortRtDriver> driver_r =
      serialize_read_string<VLidortRtDriver>(d);
  t.run_test(driver_r);
}

// Downwelling (BOA, up-looking) thermal radiance at nadir zenith; expected
// values from the independent successive-orders solution, see the LIDORT
// thermal_downwelling test. Also must match LIDORT.
BOOST_AUTO_TEST_CASE(thermal_downwelling)
{
  Fixture1 vt;
  LidortDriverLambertianThermalFixture lt;
  vt.vlidort_driver->set_downwelling(true);
  lt.lidort_driver->set_downwelling(true);
  BOOST_CHECK(vt.vlidort_driver->downwelling());

  double bb = planck(568.69, 290.0);
  Array<double, 1> bb_atm(vt.nlayer + 1);
  bb_atm = bb;
  double scen[3][4] = {{0.1, 1.0e-6, 1.0e-6, 2.0101793968e-07},
                       {0.1, 1.0e-6, 1.0, 8.7632813980e-02},
                       {0.9, 2.0e-2, 1.0e-6, 1.3981092762e-04}};
  for(auto& i : scen) {
    Array<double, 1> od1(1), ssa1(1);
    od1 = i[1] + i[2];
    ssa1 = i[1] / od1(0);
    vt.surface_params(0) = i[0];
    lt.surface_params(0) = i[0];
    Array<double, 1> refl_v(vt.vlidort_driver->reflectance_calculate(
        vt.heights, vt.sza(0), vt.azm(0), vt.zen(0), vt.surface_type,
        vt.surface_params, od1, ssa1, vt.pf.value(), bb, bb_atm));
    Array<double, 1> refl_l(lt.lidort_driver->reflectance_calculate(
        lt.heights, lt.sza(0), lt.azm(0), lt.zen(0), lt.surface_type,
        lt.surface_params, od1, ssa1, lt.pf.value(), bb, bb_atm));
    BOOST_CHECK_CLOSE(refl_v(0), i[3], 0.5);
    BOOST_CHECK_CLOSE(refl_v(0), refl_l(0), 1e-4);
  }
}

// See the LIDORT thermal_jacobian_matrix_fd test; the 2-layer BOA-level BVP
// fix applies to VLIDORT's LBBF code as well.
BOOST_AUTO_TEST_CASE(thermal_jacobian_matrix_fd)
{
  Fixture1 t;
  check_thermal_jacobians_fd(*t.vlidort_driver, t.pf.value(), t.surface_type,
                             lambertian_test_surfaces(), {0});
  // nlayers > 2 takes the general-case BVP setup paths
  check_thermal_jacobians_fd(*t.vlidort_driver, t.pf.value(), t.surface_type,
                             lambertian_test_surfaces(), {0}, true, true, 1e-2,
                             1e-6, 1e-6, 5);
  // Anisotropic scattering exercises the higher moments in the thermal
  // particular solution (VLIDORT was passed the wrong Pi matrix there)
  check_thermal_jacobians_fd(*t.vlidort_driver, hg_phase_function(t.pf.value()),
                             t.surface_type, lambertian_test_surfaces(), {0});
}

// Thermal emission over a Cox-Munk surface, and LIDORT/VLIDORT agreement
// for it; see the LIDORT thermal_coxmunk_jacobian_fd test.
BOOST_AUTO_TEST_CASE(thermal_coxmunk_jacobian_fd)
{
  Fixture1 t;
  Array<double, 1> zen(1);
  zen = 0.0;
  VLidortRtDriver d(t.nstreams, t.nmoms, false, SpurrBrdfType::COXMUNK, zen,
                    false, 1, false, true);
  d.vlidort_interface()->vlidort_modin().mbool().ts_do_deltam_scaling(false);
  d.set_plane_parallel();
  check_thermal_jacobians_fd(d, t.pf.value(), SpurrBrdfType::COXMUNK,
                             coxmunk_test_surfaces(), {0, 1, 2});

  LidortDriverLambertianThermalFixture lt;
  LidortRtDriver l(lt.nstreams, lt.nmoms, false, SpurrBrdfType::COXMUNK, zen,
                   false, false, true);
  l.lidort_interface()->lidort_modin().mbool().ts_do_deltam_scaling(false);
  l.set_plane_parallel();
  double bb = planck(568.69, 290.0);
  Array<double, 1> bb_atm(2);
  bb_atm = bb;
  Array<double, 1> od(1), ssa(1);
  od = 0.5;
  ssa = 0.02;
  for(auto& sp : coxmunk_test_surfaces()) {
    Array<double, 1> rv(d.reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), SpurrBrdfType::COXMUNK, sp, od,
        ssa, t.pf.value(), bb, bb_atm));
    Array<double, 1> rl(l.reflectance_calculate(
        lt.heights, lt.sza(0), lt.azm(0), lt.zen(0), SpurrBrdfType::COXMUNK, sp,
        od, ssa, lt.pf.value(), bb, bb_atm));
    BOOST_CHECK_CLOSE(rv(0), rl(0), 1e-4);
    // Thermal radiance must lie between the black-surface limits
    BOOST_CHECK(rv(0) > 0 && rv(0) < bb);
  }
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// Vector (nstokes = 3) thermal emission at an off-nadir viewing zenith of
// 35 deg. Thermal emission is azimuthally symmetric (Fourier m = 0 only), so
// U is identically zero and Q is non-zero only where Rayleigh multiple
// scattering redistributes the thermal field. The full Stokes vector is
// checked against an independent successive-orders solution (see below).
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(vlidort_driver_vector_thermal, GlobalFixture)

class Fixture1 : public VLidortDriverVectorThermalFixture {
public:
  Fixture1() : VLidortDriverVectorThermalFixture(3) {}

  void run_test(boost::shared_ptr<VLidortRtDriver>& driver)
  {
    double wn = 568.69;
    double temperature = 290.0;
    double bb_surface = planck(wn, temperature);
    Array<double, 1> bb_atm(nlayer + 1);
    bb_atm = planck(wn, temperature);

    // (albedo, taur, taug, I_expected) per scenario. I_expected comes from an
    // independent vector (I,Q) successive-orders-of-scattering solution
    // (reference/rt/vlidort_thermal_test/sos_thermal_check.py: m=0 Rayleigh
    // Chandrasekhar matrix, 24 Gauss angles/hemisphere, 4000 sublayers).
    //
    // The older offline 2.7-based vector tester (TIQU_Tester) gives
    // I=0.014753, Q=-8.15e-4 for the Rayleigh scenario. That value is
    // unphysical: the same tester at nstokes=1 gives I=0.0139377, a
    // conservative thin layer cannot brighten the surface emission by 6%, and
    // single scattering of a hemispherically isotropic field produces zero Q
    // at m=0. The SOS solution agrees with refractor to ~1e-4 relative in I
    // (residual is the 4-stream discretization) and gives |Q| ~ 1e-9.
    double scen[3][4] = {{0.1, 1.0e-6, 1.0e-6, 1.2476969568e-01},
                         {0.1, 1.0e-6, 1.0, 1.3773578071e-01},
                         {0.9, 2.0e-2, 1.0e-6, 1.3935331446e-02}};

    for(auto& i : scen) {
      surface_params(0) = i[0];
      double taur_i = i[1] / nlayer;
      double taug_i = i[2] / nlayer;
      od = taur_i + taug_i;
      ssa.value() = taur_i / od.value();

      Array<double, 1> s(driver->reflectance_calculate(
          heights, sza(0), azm(0), zen(0), surface_type, surface_params,
          od.value(), ssa.value(), pf.value(), bb_surface, bb_atm));

      BOOST_CHECK_EQUAL(s.rows(), 3);

      // U must be identically zero for an azimuthally symmetric thermal field
      // (Fourier m = 0 only), in every scenario.
      BOOST_CHECK_SMALL(s(2), 1e-8);

      // I includes the multiply-scattered thermal field in the Rayleigh
      // scenario (~3% above direct transmission alone).
      BOOST_CHECK_CLOSE(s(0), i[3], 0.05); // I, percent
      BOOST_CHECK_SMALL(s(1), 1e-8);       // Q ~ 0 (see above)
    }
  }
};

BOOST_AUTO_TEST_CASE(thermal_emission_iqu)
{
  Fixture1 t;
  t.run_test(t.vlidort_driver);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Fixture1 t;
  std::string d = serialize_write_string(t.vlidort_driver);
  boost::shared_ptr<VLidortRtDriver> driver_r =
      serialize_read_string<VLidortRtDriver>(d);
  t.run_test(driver_r);
}

// Downwelling (BOA, up-looking) Stokes vector at 35 deg zenith. Expected I
// from the independent successive-orders solution; Q is ~1e-9 there and U
// is zero by azimuthal symmetry.
BOOST_AUTO_TEST_CASE(thermal_downwelling_iqu)
{
  Fixture1 t;
  t.vlidort_driver->set_downwelling(true);
  double bb = planck(568.69, 290.0);
  Array<double, 1> bb_atm(t.nlayer + 1);
  bb_atm = bb;
  double scen[3][4] = {{0.1, 1.0e-6, 1.0e-6, 2.4539755368e-07},
                       {0.1, 1.0e-6, 1.0, 9.7736091015e-02},
                       {0.9, 2.0e-2, 1.0e-6, 1.7031009666e-04}};
  for(auto& i : scen) {
    t.surface_params(0) = i[0];
    t.od = (i[1] + i[2]) / t.nlayer;
    t.ssa.value() = i[1] / (i[1] + i[2]);
    Array<double, 1> s(t.vlidort_driver->reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type,
        t.surface_params, t.od.value(), t.ssa.value(), t.pf.value(), bb,
        bb_atm));
    BOOST_CHECK_CLOSE(s(0), i[3], 0.5);
    BOOST_CHECK_SMALL(s(1), 1e-8);
    BOOST_CHECK_SMALL(s(2), 1e-8);
  }
}

// Stokes-I thermal Jacobians for the vector (nstokes = 3) solver; see
// vlidort_driver_lambertian_thermal/thermal_jacobian_matrix_fd.
BOOST_AUTO_TEST_CASE(thermal_jacobian_matrix_fd)
{
  Fixture1 t;
  check_thermal_jacobians_fd(*t.vlidort_driver, t.pf.value(), t.surface_type,
                             lambertian_test_surfaces(), {0});
  // nlayers > 2 takes the general-case BVP setup paths
  check_thermal_jacobians_fd(*t.vlidort_driver, t.pf.value(), t.surface_type,
                             lambertian_test_surfaces(), {0}, true, true, 1e-2,
                             1e-6, 1e-6, 5);
  // Anisotropic scattering exercises the higher moments in the thermal
  // particular solution (VLIDORT was passed the wrong Pi matrix there)
  check_thermal_jacobians_fd(*t.vlidort_driver, hg_phase_function(t.pf.value()),
                             t.surface_type, lambertian_test_surfaces(), {0});
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// nstokes = 1, 3 and 4 (vector) in an off-nadir polarizing geometry. The
// full Stokes vector is checked against the offline VLIDORT reference
// driver (test_vlidort_refractor.f90 in
// reference/rt/vlidort_2p8p3_lin_tester), for each sphericity mode
// (plane-parallel, pseudo-spherical, line-of-sight). Pure Rayleigh over a
// black surface so the comparison isolates the vector scattering /
// greek-matrix mapping.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(vlidort_driver_vector, GlobalFixture)

enum Sphericity { PLANE_PARALLEL, PSEUDO_SPHERICAL, LINE_OF_SIGHT };

void set_sphericity(boost::shared_ptr<VLidortRtDriver>& driver, Sphericity mode)
{
  switch(mode) {
  case PLANE_PARALLEL:
    driver->set_plane_parallel();
    break;
  case PSEUDO_SPHERICAL:
    driver->set_pseudo_spherical();
    break;
  case LINE_OF_SIGHT:
    driver->set_line_of_sight();
    break;
  }
}

void run_vector_test(VLidortDriverVectorFixture& t, Sphericity mode,
                     const blitz::Array<double, 1>& stokes_expected, double tol)
{
  set_sphericity(t.vlidort_driver, mode);

  // Pure Rayleigh atmosphere, black surface (albedo 0).
  t.surface_params(0) = 0.0;

  t.taur = 2.0e-2 / t.nlayer;
  t.taug = 1.0e-6 / t.nlayer;

  t.od = t.taur + t.taug;
  t.ssa.value() = t.taur / t.od.value();

  // reflectance_calculate signature is (height, sza, azm, zen, ...)
  Array<double, 1> stokes_calc(t.vlidort_driver->reflectance_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, t.surface_params,
      t.od.value(), t.ssa.value(), t.pf.value()));

  BOOST_CHECK_EQUAL(stokes_calc.rows(), stokes_expected.rows());
  BOOST_CHECK_MATRIX_CLOSE_TOL(stokes_expected, stokes_calc, tol);
}

// ---- Plane-parallel (reference mode 0) ----

BOOST_AUTO_TEST_CASE(plane_parallel_nstokes_1)
{
  VLidortDriverVectorFixture t(1);
  Array<double, 1> e(1);
  e = 1.6883136744104341e-03;
  run_vector_test(t, PLANE_PARALLEL, e, 1e-7);
}

BOOST_AUTO_TEST_CASE(plane_parallel_nstokes_3)
{
  VLidortDriverVectorFixture t(3);
  Array<double, 1> e(3);
  e = 1.6821888550733900e-03, -1.5663936555950202e-04, -1.2398207619582417e-03;
  run_vector_test(t, PLANE_PARALLEL, e, 1e-7);
}

BOOST_AUTO_TEST_CASE(plane_parallel_nstokes_4)
{
  VLidortDriverVectorFixture t(4);
  Array<double, 1> e(4);
  e = 1.6821888550731530e-03, -1.5663936556101861e-04, -1.2398207619582389e-03,
  0.0;
  run_vector_test(t, PLANE_PARALLEL, e, 1e-7);
}

// The slots of VLIDORT's Greek matrix and their signs, as VLIDORT's
// F-matrix supplement documents them (vfzmat_Master.f90). b2 is 0 for
// Rayleigh, so the reference values above don't see its signs.
// Origin: bug 193; script/bug_hunt/vlidort_greek_sign_probe.py compares with
// the supplement itself
BOOST_AUTO_TEST_CASE(greek_matrix_convention)
{
  VLidortDriverVectorFixture t(4);
  t.surface_params(0) = 0.0;
  t.taur = 2.0e-2 / t.nlayer;
  t.taug = 1.0e-6 / t.nlayer;
  t.od = t.taur + t.taug;
  t.ssa.value() = t.taur / t.od.value();
  Array<double, 3> pf(t.pf.value().copy());
  pf(2, Range::all(), 5) = 0.01; // b2
  Array<double, 1> iquv(t.vlidort_driver->reflectance_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, t.surface_params,
      t.od.value(), t.ssa.value(), pf));
  BOOST_CHECK_EQUAL(iquv.rows(), 4);
  Array<double, 3> greek(t.vlidort_driver->vlidort_interface()
                             ->vlidort_fixin()
                             .optical()
                             .ts_phasmoms_total_input());
  const int l = 2, lay = 0;
  // Row by row, a1, a2, a3, a4, b1, b2 = pf(l, lay, 0 to 5)
  Array<double, 1> expect(16);
  expect = pf(l, lay, 0), -pf(l, lay, 4), 0, 0, -pf(l, lay, 4), pf(l, lay, 1),
  0, 0, 0, 0, pf(l, lay, 2), -pf(l, lay, 5), 0, 0, pf(l, lay, 5), pf(l, lay, 3);
  BOOST_CHECK_MATRIX_CLOSE(greek(l, lay, Range(0, 15)), expect);
}

// ---- Pseudo-spherical (reference mode 1) ----

BOOST_AUTO_TEST_CASE(pseudo_spherical_nstokes_1)
{
  VLidortDriverVectorFixture t(1);
  Array<double, 1> e(1);
  e = 1.6884936368769267e-03;
  run_vector_test(t, PSEUDO_SPHERICAL, e, 1e-7);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical_nstokes_3)
{
  VLidortDriverVectorFixture t(3);
  Array<double, 1> e(3);
  e = 1.6823681621588628e-03, -1.5665606058624514e-04, -1.2399529087074581e-03;
  run_vector_test(t, PSEUDO_SPHERICAL, e, 1e-7);
}

// ---- Line-of-sight / outgoing (reference mode 2) ----

BOOST_AUTO_TEST_CASE(line_of_sight_nstokes_1)
{
  VLidortDriverVectorFixture t(1);
  Array<double, 1> e(1);
  e = 1.6823529986010875e-03;
  run_vector_test(t, LINE_OF_SIGHT, e, 1e-7);
}

BOOST_AUTO_TEST_CASE(line_of_sight_nstokes_3)
{
  VLidortDriverVectorFixture t(3);
  Array<double, 1> e(3);
  e = 1.6762275238830235e-03, -1.5607360168268711e-04, -1.2353734844838193e-03;
  run_vector_test(t, LINE_OF_SIGHT, e, 1e-7);
}

// A layer with single scattering albedo 0.972 and optical depth 0.009 (Rayleigh scattering plus
// gas absorption), 8 streams, 3 Stokes elements. With the ASYMTX tolerance set to 1e-20 VLIDORT
// stops with "eigenvalue 20 has not converged" for this layer. Plane parallel, black surface.
BOOST_AUTO_TEST_CASE(eigensolver_converges_for_absorbing_layer)
{
  const int nstream = 8, nmoms = 16;
  Array<double, 1> zen(1);
  zen = 35.0;
  boost::shared_ptr<VLidortRtDriver> driver(new VLidortRtDriver(
      nstream, nmoms, false, SpurrBrdfType::LAMBERTIAN, zen, false, 3));
  driver->vlidort_interface()->vlidort_modin().mbool().ts_do_deltam_scaling(
      false);
  driver->set_plane_parallel();

  Array<double, 1> heights(2);
  heights = 100.0, 0.0;
  Array<double, 1> surface_params(1);
  surface_params = 0.0;
  Array<double, 1> od(1), ssa(1);
  od = 0.009014126486406357;
  ssa = 0.9719169161634205;
  // De Rooij moments, l = 0, 1, 2, of the scene's Rayleigh scattering
  Array<double, 3> pf(3, 1, 6);
  pf = 0.0;
  pf(0, 0, 0) = 1.0;
  pf(1, 0, 0) = 9.9999999999999994e-12;
  pf(1, 0, 3) = 1.3968144385817844e+00;
  pf(2, 0, 0) = 4.7936288771635682e-01;
  pf(2, 0, 1) = 2.8761773262981407e+00;
  pf(2, 0, 4) = 1.1741944765321404e+00;

  Array<double, 1> stokes(driver->reflectance_calculate(
      heights, 45.0, 60.0, 35.0, SpurrBrdfType::LAMBERTIAN, surface_params, od,
      ssa, pf));
  BOOST_CHECK_EQUAL(stokes.rows(), 3);
  Array<double, 1> expected(3);
  expected = 7.403625140295395e-04, -6.605276620484950e-05,
  -5.219118491278733e-04;
  BOOST_CHECK_MATRIX_CLOSE_TOL(expected, stokes, 1e-7);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// Analytic jacobians (the linearized greek / copy_jacobians path) checked
// against finite differences of the intensity for the full Stokes vector.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(vlidort_driver_vector_jacobian, GlobalFixture)

// Atmospheric (optical depth) profile jacobian versus finite difference.
BOOST_AUTO_TEST_CASE(atmospheric_jacobian_fd)
{
  FeDisableException disable_fp;
  VLidortDriverVectorFixture t(3);
  t.vlidort_driver->set_plane_parallel();

  double taur = 2.0e-2, taug = 1.0e-6;

  // od carries a single derivative d(od)/dx = 1; ssa and pf held fixed so
  // the analytic jacobian is d(stokes)/d(od).
  ArrayAd<double, 1> od(1, 1), ssa(1, 1);
  od.value()(0) = taur + taug;
  od.jacobian()(0, 0) = 1.0;
  ssa.value()(0) = taur / od.value()(0);
  ssa.jacobian()(0, 0) = 0.0;

  ArrayAd<double, 3> pf(t.pf);
  pf.jacobian() = 0.0;

  ArrayAd<double, 1> surface(1, 1);
  surface.value()(0) = 0.0; // black surface
  surface.jacobian()(0, 0) = 0.0;

  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param, jac_atm_temp;
  Array<double, 1> jac_surf_temp;

  t.vlidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface, od, ssa,
      pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  // Finite difference: perturb od value only.
  double pert = 1e-7;
  Array<double, 1> od_pert(od.value().copy());
  od_pert(0) += pert;
  Array<double, 1> refl_pert(t.vlidort_driver->reflectance_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface.value(),
      od_pert, ssa.value(), pf.value()));

  for(int s = 0; s < refl.rows(); ++s) {
    double jac_fd = (refl_pert(s) - refl(s)) / pert;
    // Absolute tolerance: the tiny Q/U components sit near finite-difference
    // roundoff, where a relative check is meaningless.
    BOOST_CHECK_SMALL(jac_atm(0, 0, s) - jac_fd, 1e-5);
  }
}

// Surface (Lambertian albedo) jacobian versus finite difference.
void check_surface_jacobian(double albedo)
{
  FeDisableException disable_fp;
  VLidortDriverVectorFixture t(3);
  t.vlidort_driver->set_plane_parallel();

  double taur = 2.0e-2, taug = 1.0e-6;
  t.od = taur + taug;
  t.ssa.value() = taur / t.od.value();

  ArrayAd<double, 1> surface(1, 1);
  surface.value()(0) = albedo;
  surface.jacobian()(0, 0) = 1.0;

  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param, jac_atm_temp;
  Array<double, 1> jac_surf_temp;

  t.vlidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface, t.od,
      t.ssa, t.pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);

  // Finite difference: perturb the albedo.
  double pert = 1e-7;
  Array<double, 1> surface_pert(surface.value().copy());
  surface_pert(0) += pert;
  Array<double, 1> refl_pert(t.vlidort_driver->reflectance_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surface_pert,
      t.od.value(), t.ssa.value(), t.pf.value()));

  for(int s = 0; s < refl.rows(); ++s) {
    double jac_fd = (refl_pert(s) - refl(s)) / pert;
    BOOST_CHECK_SMALL(jac_surf_param(0, s) - jac_fd, 1e-5);
  }
}

BOOST_AUTO_TEST_CASE(surface_jacobian_fd)
{
  check_surface_jacobian(0.1);
}

// VLIDORT's BRDF supplement took an albedo of 0 for an error and returned
// without the derivatives of the BRDF's Fourier components.
// Origin: F1 step 2a, bug 230
BOOST_AUTO_TEST_CASE(surface_jacobian_fd_black_surface)
{
  check_surface_jacobian(0.0);
}

BOOST_AUTO_TEST_SUITE_END()

// The RT drivers limit the single scattering albedo of a layer to 0.999999 when it is above 0.999.
// The Jacobian with respect to a gas optical depth in such a layer must be that of a constant albedo,
// checked against a finite difference of the radiance (see the same test for LIDORT).
BOOST_FIXTURE_TEST_SUITE(vlidort_driver_ssa_limit, GlobalFixture)

BOOST_AUTO_TEST_CASE(jacobian_follows_the_limited_albedo)
{
  VLidortDriverLambertianFixture t(1);
  t.nlayer = 2;
  t.heights.resize(t.nlayer + 1);
  t.heights = 100.0, 50.0, 0.0;
  t.pf.resize(t.nmoms, t.nlayer, 1, 1);
  t.pf = 0.0;
  t.pf.value()(0, Range::all(), 0) = 1.0;
  t.pf.value()(2, Range::all(), 0) = 0.5;
  t.sza = 50.0;
  t.zen = 20.0;
  t.azm = 40.0;
  double taur = 0.2, taug = 1.0e-4, pert = 1.0e-5;
  auto radiance = [&](double g) {
    Array<double, 1> od(t.nlayer), ssa(t.nlayer), sp(1);
    sp = 0.1;
    for(int i = 0; i < t.nlayer; ++i) {
      od(i) = taur + g;
      ssa(i) = taur / od(i);
    }
    return t.vlidort_driver->reflectance_calculate(
        t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, sp, od, ssa,
        t.pf.value())(0);
  };
  BOOST_CHECK(taur / (taur + taug) > 0.999);
  ArrayAd<double, 1> od(t.nlayer, 1), ssa(t.nlayer, 1), surf(1, 1);
  for(int i = 0; i < t.nlayer; ++i) {
    od.value()(i) = taur + taug;
    od.jacobian()(i, 0) = 1.0;
    ssa.value()(i) = taur / od.value()(i);
    ssa.jacobian()(i, 0) = -taur / (od.value()(i) * od.value()(i));
  }
  t.pf.jacobian() = 0.0;
  surf.value() = 0.1;
  surf.jacobian() = 0.0;
  Array<double, 1> refl;
  Array<double, 3> jac_atm;
  Array<double, 2> jac_surf_param, jac_atm_temp;
  Array<double, 1> jac_surf_temp;
  t.vlidort_driver->reflectance_and_jacobian_calculate(
      t.heights, t.sza(0), t.azm(0), t.zen(0), t.surface_type, surf, od, ssa,
      t.pf, refl, jac_atm, jac_surf_param, jac_surf_temp, jac_atm_temp);
  double fd = (radiance(taug + pert) - radiance(taug - pert)) / (2 * pert);
  BOOST_CHECK_CLOSE(jac_atm(0, 0, 0) + jac_atm(0, 1, 0), fd, 1.0);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// Several viewing geometries in one call (VLIDORT doublet geometry)
// against one call per geometry, for the Stokes vector and the
// atmospheric and surface Jacobians. The scene has three layers with
// Rayleigh scattering and a forward scattering aerosol in the lowest
// one.
//
// VLIDORT tests the convergence of the Fourier series in azimuth over all
// the geometries of a call together, so a multi-view call can use more
// Fourier terms than a single geometry call and differ from it by about
// the Fourier accuracy (1e-8). To compare at round off, these tests make
// every call use all the Fourier terms by setting the accuracy to zero.
//=======================================================================

namespace {

// The tests use 5 views; VLIDORT may be built with fewer
// (VLIDORT_MAX_USER_VZANGLES, VLIDORT_MAX_USER_RELAZMS)
bool multi_view_built()
{
  VLidort_Pars p = VLidort_Pars::instance();
  return p.max_user_vzangles() >= 5 && p.max_user_relazms() >= 5;
}

const std::string multi_view_skip_reason =
    "VLIDORT built with fewer than 5 viewing geometries "
    "(VLIDORT_MAX_USER_VZANGLES, VLIDORT_MAX_USER_RELAZMS < 5)";

class MultiViewScene {
public:
  MultiViewScene(int Nstokes, SpurrBrdfType Surface_type)
    : nstokes(Nstokes), surface_type(Surface_type)

  {
    Array<double, 1> zen0(1);
    zen0 = 35.0;
    driver.reset(new VLidortRtDriver(nstream, nmom, false, surface_type, zen0,
                                     false, nstokes));
    driver->vlidort_interface()->vlidort_fixin().cont().ts_fourier_accuracy(
        0.0);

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

    pf.resize(nmom, nlay, 6, nvar);
    pf = 0.0;
    Range all = Range::all();
    double beta2 = 0.5;
    pf.value()(0, all, 0) = 1.0;
    pf.value()(2, all, 0) = beta2;
    pf.value()(2, all, 1) = 6.0 * beta2;
    pf.value()(1, all, 3) = 1.5;
    pf.value()(2, all, 4) = std::sqrt(6.0) * beta2;
    double g = 0.7;
    for(int l = 1; l < nmom; ++l)
      pf.value()(l, nlay - 1, 0) = (2 * l + 1) * pow(g, l);

    if(surface_type == SpurrBrdfType::COXMUNK) {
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
    int nview = 5;
    zen.resize(nview);
    azm.resize(nview);
    zen = 2.0, 19.0, 36.0, 53.0, 70.0;
    azm = 10.0, 82.5, 155.0, 227.5, 300.0;
  }

  // Compare one multi-view call with one call per geometry
  // The test cases calling this skip first unless multi_view_built()
  void check(double tol)
  {
    FeDisableException disable_fp;
    Array<double, 2> refl_mv;
    Array<double, 4> jac_atm_mv;
    Array<double, 3> jac_surf_mv, jac_atm_temp_mv;
    Array<double, 2> jac_surf_temp_mv;
    ArrayAd<double, 1> surf_mv(surface.copy());
    driver->reflectance_and_jacobian_multi_view_calculate(
        heights, sza, azm, zen, surface_type, surf_mv, od, ssa, pf, refl_mv,
        jac_atm_mv, jac_surf_mv, jac_surf_temp_mv, jac_atm_temp_mv);
    BOOST_CHECK_EQUAL(driver->number_geometry(), zen.rows());
    BOOST_CHECK_EQUAL(refl_mv.rows(), zen.rows());
    BOOST_CHECK_EQUAL(refl_mv.cols(), nstokes);

    Array<double, 2> refl_value_mv(driver->reflectance_multi_view_calculate(
        heights, sza, azm, zen, surface_type, surface.value(), od.value(),
        ssa.value(), pf.value()));

    Range ra = Range::all();
    for(int v = 0; v < zen.rows(); ++v) {
      Array<double, 1> refl;
      Array<double, 3> jac_atm;
      Array<double, 2> jac_surf, jac_atm_temp;
      Array<double, 1> jac_surf_temp;
      ArrayAd<double, 1> surf(surface.copy());
      driver->reflectance_and_jacobian_calculate(
          heights, sza(0), azm(v), zen(v), surface_type, surf, od, ssa, pf,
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

  int nstokes;
  SpurrBrdfType surface_type;
  int nstream{8}, nmom{16}, nlay{3};
  boost::shared_ptr<VLidortRtDriver> driver;
  Array<double, 1> heights, sza, zen, azm;
  ArrayAd<double, 1> od, ssa, surface;
  ArrayAd<double, 3> pf;
};

// Round off: relative to the largest value of the compared array
const double multi_view_tol = 1e-12;

}

BOOST_FIXTURE_TEST_SUITE(vlidort_driver_multi_view, GlobalFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(1, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_plane_parallel();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(1, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(line_of_sight)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(1, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_line_of_sight();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(coxmunk_pseudo_spherical)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(1, SpurrBrdfType::COXMUNK);
  s.driver->set_pseudo_spherical();
  s.check(multi_view_tol);
}

// A single geometry passed to the multi-view call gives the single
// geometry result, and a later single geometry call gives its own
// geometry again
BOOST_AUTO_TEST_CASE(single_geometry_after_multi_view)
{
  MultiViewScene s(1, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  Array<double, 1> r1(s.driver->reflectance_calculate(
      s.heights, s.sza(0), s.azm(1), s.zen(1), s.surface_type,
      s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  // With the default dimensions only one view fits
  int nv = multi_view_built() ? s.zen.rows() : 1;
  Array<double, 1> zen_v(s.zen(Range(0, nv - 1))),
      azm_v(s.azm(Range(0, nv - 1)));
  Array<double, 2> rmv(s.driver->reflectance_multi_view_calculate(
      s.heights, s.sza, azm_v, zen_v, s.surface_type, s.surface.value(),
      s.od.value(), s.ssa.value(), s.pf.value()));
  BOOST_CHECK_EQUAL(rmv.rows(), nv);
  Array<double, 1> r2(s.driver->reflectance_calculate(
      s.heights, s.sza(0), s.azm(1), s.zen(1), s.surface_type,
      s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
  BOOST_CHECK_EQUAL(s.driver->number_geometry(), 1);
  BOOST_CHECK(all(r1 == r2));
  Array<double, 1> sza1(1), zen1(1), azm1(1);
  sza1 = s.sza(0);
  zen1 = s.zen(1);
  azm1 = s.azm(1);
  Array<double, 2> r3(s.driver->reflectance_multi_view_calculate(
      s.heights, sza1, azm1, zen1, s.surface_type, s.surface.value(),
      s.od.value(), s.ssa.value(), s.pf.value()));
  BOOST_CHECK_MATRIX_CLOSE_TOL(r1, r3(0, Range::all()),
                               multi_view_tol * max(abs(r1)));
}

// More than one solar zenith angle: each with every view
BOOST_AUTO_TEST_CASE(two_solar_angles)
{
  REFRACTOR_SKIP_UNLESS(
      VLidort_Pars::instance().max_szangles() >= 2,
      "VLIDORT built with one solar zenith angle (VLIDORT_MAX_SZANGLES < 2)");
  MultiViewScene s(1, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  Array<double, 1> sza(2);
  sza = 30.0, 60.0;
  // With the default dimensions only one view fits
  int nv = multi_view_built() ? s.zen.rows() : 1;
  Array<double, 1> zen_v(s.zen(Range(0, nv - 1))),
      azm_v(s.azm(Range(0, nv - 1)));
  Array<double, 2> rmv(s.driver->reflectance_multi_view_calculate(
      s.heights, sza, azm_v, zen_v, s.surface_type, s.surface.value(),
      s.od.value(), s.ssa.value(), s.pf.value()));
  BOOST_CHECK_EQUAL(rmv.rows(), 2 * nv);
  for(int i = 0; i < 2; ++i)
    for(int v = 0; v < nv; ++v) {
      Array<double, 1> r(s.driver->reflectance_calculate(
          s.heights, sza(i), s.azm(v), s.zen(v), s.surface_type,
          s.surface.value(), s.od.value(), s.ssa.value(), s.pf.value()));
      BOOST_CHECK_MATRIX_CLOSE_TOL(r, rmv(i * nv + v, Range::all()),
                                   multi_view_tol * max(abs(r)));
    }
}

// VLIDORT does not allow thermal emission with doublet geometry
BOOST_AUTO_TEST_CASE(thermal_not_allowed)
{
  Array<double, 1> zen0(1);
  zen0 = 35.0;
  VLidortRtDriver d(4, 8, false, SpurrBrdfType::LAMBERTIAN, zen0, false, 1,
                    false, true);
  Array<double, 1> sza(1), zen(2), azm(2);
  sza = 30.0;
  zen = 10.0, 20.0;
  azm = 0.0, 90.0;
  BOOST_CHECK_THROW(d.setup_multi_view_geometry(sza, azm, zen), Exception);
}

// More geometries than VLIDORT was built for
BOOST_AUTO_TEST_CASE(too_many_views)
{
  MultiViewScene s(1, SpurrBrdfType::LAMBERTIAN);
  int n = VLidort_Pars::instance().max_user_vzangles() + 1;
  Array<double, 1> zen(n), azm(n);
  zen = 10.0;
  azm = 0.0;
  BOOST_CHECK_THROW(s.driver->setup_multi_view_geometry(s.sza, azm, zen),
                    Exception);
}

BOOST_AUTO_TEST_SUITE_END()

// Separate suite (and so a separate process) for three Stokes parameters,
// see the note in vlidort_rt_test.cc on mixing nstokes in one process
BOOST_FIXTURE_TEST_SUITE(vlidort_driver_multi_view_vector, GlobalFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(3, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_plane_parallel();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(3, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_pseudo_spherical();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(line_of_sight)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(3, SpurrBrdfType::LAMBERTIAN);
  s.driver->set_line_of_sight();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_CASE(coxmunk_pseudo_spherical)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  MultiViewScene s(3, SpurrBrdfType::COXMUNK);
  s.driver->set_pseudo_spherical();
  s.check(multi_view_tol);
}

BOOST_AUTO_TEST_SUITE_END()

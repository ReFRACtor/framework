#include <algorithm>

#include "lidort_rt.h"
#include "unit_test_support.h"
#include "lidort_fixture.h"
#include "old_constant.h"
#include "fe_disable_exception.h"
#include "derivative_test_support.h"

using namespace FullPhysics;
using namespace blitz;

void write_expected(std::string& filename, blitz::Array<double, 1>& wn,
                    ArrayAd<double, 1>& refl_jac)
{
  std::ofstream outfile(filename.c_str());
  outfile << std::scientific << std::setprecision(20) << "# wavenumbers" << '\n'
          << wn << '\n'
          << "# reflectance" << '\n'
          << refl_jac.value() << '\n'
          << "# jacobian" << '\n'
          << refl_jac.jacobian() << '\n';
  outfile.close();
}

BOOST_FIXTURE_TEST_SUITE(lidort_rt_lambertian_compare, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(compare_sphericity)
{
  blitz::Array<double, 1> wn_expect;
  blitz::Array<double, 1> reflectance_expect;
  blitz::Array<double, 2> jacobian_expect;
  ArrayAd<double, 1> refl_jac_calc;
  // Relative to the largest element of each column: the columns range from
  // the surface pressure's 1e-9 to the albedo's 0.1.
  // Origin: review pass 1, T1 (it was 1e-4 for the whole Jacobian)
  const double golden_jac_tol = 1e-7;

  // Turn off delta-m scaling
  lidort_rt->rt_driver()
      ->lidort_interface()
      ->lidort_modin()
      .mbool()
      .ts_do_deltam_scaling(false);

  //////////////////////
  // Plane parallel
  lidort_rt->rt_driver()->set_plane_parallel();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to true to update expected results
    write_expected(pp_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_pp(pp_expected_filename);
  expected_data_pp >> wn_expect >> reflectance_expect >> jacobian_expect;
  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-7);

  check_jacobian(refl_jac_calc.jacobian(), jacobian_expect, golden_jac_tol, 0,
                 "plane parallel");

  //////////////////////
  // Pseudo spherical
  lidort_rt->rt_driver()->set_pseudo_spherical();
  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to true to update expected results
    write_expected(ps_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_ps(ps_expected_filename);
  expected_data_ps >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE(refl_jac_calc.value(), reflectance_expect);

  check_jacobian(refl_jac_calc.jacobian(), jacobian_expect, golden_jac_tol, 0,
                 "pseudo spherical");

  //////////////////////
  // Plane parallel + sscorrection on
  lidort_rt->rt_driver()->set_plane_parallel_plus_ss_correction();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to true to update expected results
    write_expected(pp_and_ss_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_pp_and_ss(pp_and_ss_expected_filename);
  expected_data_pp_and_ss >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE(refl_jac_calc.value(), reflectance_expect);

  check_jacobian(refl_jac_calc.jacobian(), jacobian_expect, golden_jac_tol, 0,
                 "plane parallel, single scattering correction");
}

BOOST_AUTO_TEST_SUITE_END()

///////////////////////////////////////////////////////////////////////////////////////

BOOST_FIXTURE_TEST_SUITE(lidort_rt_sphericity, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(check_los)
{
  int nstreams = 8;
  int nmoms = 180;
  bool do_multiple_scattering_only = false;

  Array<double, 1> vza;
  Array<double, 1> stokes_ps;
  Array<double, 1> stokes_los;

  // Fix sza, azm, but we will vary zen
  sza = 60;
  azm = 0.0;

  // From 0 to 89 degrees
  int num_angles = 24;

  vza.resize(num_angles);
  stokes_ps.resize(num_angles);
  stokes_los.resize(num_angles);
  for(int ang_idx = 0; ang_idx < num_angles; ang_idx++) {
    zen = 1e-6 + ang_idx * (89.0 / (num_angles - 1));
    vza(ang_idx) = zen(0);

    if(zen(0) < 0.25) {
      pure_nadir = true;
    } else {
      pure_nadir = false;
    }

    // Set up PS driver
    boost::shared_ptr<LidortRt> lidort_ps;
    lidort_ps.reset(new LidortRt(config_atmosphere, stokes_coefs, sza, zen, azm,
                                 pure_nadir, nstreams, nmoms,
                                 do_multiple_scattering_only));

    // Pseudo spherical
    lidort_ps->rt_driver()->set_pseudo_spherical();

    // Set up LOS driver, LOS should be default
    boost::shared_ptr<LidortRt> lidort_los;
    lidort_los.reset(new LidortRt(config_atmosphere, stokes_coefs, sza, zen,
                                  azm, pure_nadir, nstreams, nmoms,
                                  do_multiple_scattering_only));

    // Run LIDORT drivers
    stokes_ps(ang_idx) = lidort_ps->stokes_single_wn(wn_arr(0), 0)(0);
    stokes_los(ang_idx) = lidort_los->stokes_single_wn(wn_arr(0), 0)(0);
  }

  // These two modes are similar up to a certain point
  Range similar_range = Range(0, last(vza < 60.0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(stokes_ps(similar_range),
                               stokes_los(similar_range), 2e-5);

  // The point closest to 0 vza should be almost exactly the same
  BOOST_CHECK_CLOSE(stokes_ps(0), stokes_los(0), 1e-9);

  /*
  std::ofstream outfile("los_compare.out");
  outfile << std::scientific
          << std::setprecision(20)
          << "# vza" << std::endl
          << vza << std::endl
          << "# ps" << std::endl
          << stokes_ps << std::endl
          << "# los" << std::endl
          << stokes_los <<std::endl;
  */
  // Python matplotlib code for plotting output above:
  // from matplotlib.pyplot import *
  // from Blitz_Array import Fast_Parser as Fpar
  // figure(1)
  // (vza, ps, los) = Fpar("los_compare.out").parse()
  // subplot(211);cla();plot(vza,ps);plot(vza,los);title("LIDORT 3.5 PS vs LOS - 8 streams, 180 moments");ylabel("Intensity");legend(["PS", "LOS"], "upper left")#;ylim([0.08,0.14])
  // subplot(212);cla();plot(vza,(ps-los)/los);title("LIDORT 3.5 (PS - LOS) / LOS for SZA = 60, AZM = 0");ylabel("Fractional difference");xlabel("Viewing Angle")#;ylim([0,0.0005])
  // show()
  //savefig("lidort_35_ps_los_compare.png")
}

BOOST_AUTO_TEST_CASE(check_ps)
{
  int nstreams = 8;
  int nmoms = 180;
  bool do_multiple_scattering_only = false;

  Array<double, 1> chk_sza;
  Array<double, 1> stokes_ps;
  Array<double, 1> stokes_pp;

  // Fix zen, azm, but we will vary zen
  zen = 0.0001;
  azm = 0.0;

  // From 0 to 89 degrees
  int num_angles = 24;

  chk_sza.resize(num_angles);
  stokes_ps.resize(num_angles);
  stokes_pp.resize(num_angles);
  for(int ang_idx = 0; ang_idx < num_angles; ang_idx++) {
    sza = 1e-6 + ang_idx * (89.0 / (num_angles - 1));
    chk_sza(ang_idx) = sza(0);

    // Set up PS driver
    boost::shared_ptr<LidortRt> lidort_ps;
    lidort_ps.reset(new LidortRt(config_atmosphere, stokes_coefs, sza, zen, azm,
                                 pure_nadir, nstreams, nmoms,
                                 do_multiple_scattering_only));

    // Pseudo spherical
    lidort_ps->rt_driver()->set_pseudo_spherical();

    // Set up PP driver
    boost::shared_ptr<LidortRt> lidort_pp;
    lidort_pp.reset(new LidortRt(config_atmosphere, stokes_coefs, sza, zen, azm,
                                 pure_nadir, nstreams, nmoms,
                                 do_multiple_scattering_only));

    // Plane-parallel + ss correction
    lidort_pp->rt_driver()->set_plane_parallel_plus_ss_correction();

    // Run LIDORT drivers
    stokes_ps(ang_idx) = lidort_ps->stokes_single_wn(wn_arr(0), 0)(0);
    stokes_pp(ang_idx) = lidort_pp->stokes_single_wn(wn_arr(0), 0)(0);
  }

  // These two modes are similar up to a certain point
  Range similar_range = Range(0, last(chk_sza < 40.0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(stokes_ps(similar_range),
                               stokes_pp(similar_range), 1e-4);

  // The point closest to 0 sza should be almost exactly the same
  BOOST_CHECK_CLOSE(stokes_ps(0), stokes_pp(0), 1e-11);

  /*
  std::ofstream outfile("ps_compare.out");
  outfile << std::scientific
          << std::setprecision(20)
          << "# chk_sza" << std::endl
          << chk_sza << std::endl
          << "# ps" << std::endl
          << stokes_ps << std::endl
          << "# pp" << std::endl
          << stokes_pp <<std::endl;
  */
  // Python matplotlib code for plotting output above:
  // from matplotlib.pyplot import *
  // from Blitz_Array import Fast_Parser as Fpar
  // figure(2)
  // (vza, ps, pp) = Fpar("ps_compare.out").parse()
  // subplot(211);cla();plot(vza,ps);plot(vza,pp);title("LIDORT 3.5 PS vs PP -  8 streams, 180 moments");ylabel("Intensity");legend(["PS", "PP"], "lower left");#ylim([0.08,0.14]);
  // subplot(212);cla();plot(vza,(ps-pp)/ps);title("LIDORT 3.5 (PS - PP) / PP for VZA = 0.0001, AZM = 0");ylabel("Fractional difference");xlabel("Solar Angle");#ylim([0,0.0005])
  // savefig("lidort_35_ps_pp_compare.png")
  // show()
}

BOOST_AUTO_TEST_SUITE_END()

///////////////////////////////////////////////////////////////////////////////////////
// VVVVVVVVVVVVVV Cox-Munk VVVVVVVVVVVVVVV
///////////////////////////////////////////////////////////////////////////////////////

BOOST_FIXTURE_TEST_SUITE(lidort_rt_coxmunk_compare, LidortCoxmunkFixture)

BOOST_AUTO_TEST_CASE(compare_sphericity)
{
  blitz::Array<double, 1> wn_expect;
  blitz::Array<double, 1> reflectance_expect;
  blitz::Array<double, 2> jacobian_expect;

  ArrayAd<double, 1> refl_jac_calc;

  // Turn off delta-m scaling
  lidort_rt->rt_driver()
      ->lidort_interface()
      ->lidort_modin()
      .mbool()
      .ts_do_deltam_scaling(false);

  //////////////////////
  // Plane parallel
  lidort_rt->rt_driver()->set_plane_parallel();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to false to update expected results
    write_expected(pp_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_pp(pp_expected_filename);
  expected_data_pp >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-6);

  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.jacobian(), jacobian_expect, 1e-7);

  //////////////////////
  // Pseudo spherical
  lidort_rt->rt_driver()->set_pseudo_spherical();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to false to update expected results
    write_expected(ps_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_ps(ps_expected_filename);
  expected_data_ps >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-6);

  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.jacobian(), jacobian_expect, 1e-6);

  //////////////////////
  // Plane parallel + sscorrection on
  lidort_rt->rt_driver()->set_plane_parallel_plus_ss_correction();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to false to update expected results
    write_expected(pp_and_ss_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_pp_and_ss(pp_and_ss_expected_filename);
  expected_data_pp_and_ss >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-6);

  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.jacobian(), jacobian_expect, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

///////////////////////////////////////////////////////////////////////////////////////
// VVVVVVVVVVVVVV Cox-Munk Plus Lambertian VVVVVVVVVVVVVVV
///////////////////////////////////////////////////////////////////////////////////////

BOOST_FIXTURE_TEST_SUITE(lidort_rt_coxmunk_plus_lamb_compare,
                         LidortCoxmunkPlusLambertianFixture)

BOOST_AUTO_TEST_CASE(compare_sphericity)
{
  blitz::Array<double, 1> wn_expect;
  blitz::Array<double, 1> reflectance_expect;
  blitz::Array<double, 2> jacobian_expect;

  ArrayAd<double, 1> refl_jac_calc;

  // Turn off delta-m scaling
  lidort_rt->rt_driver()
      ->lidort_interface()
      ->lidort_modin()
      .mbool()
      .ts_do_deltam_scaling(false);

  //////////////////////
  // Plane parallel
  lidort_rt->rt_driver()->set_plane_parallel();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to false to update expected results
    write_expected(pp_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_pp(pp_expected_filename);
  expected_data_pp >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-6);

  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.jacobian(), jacobian_expect, 1e-4);

  //////////////////////
  // Pseudo spherical
  lidort_rt->rt_driver()->set_pseudo_spherical();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to false to update expected results
    write_expected(ps_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_ps(ps_expected_filename);
  expected_data_ps >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-6);

  // Jacobians wrong for Coxmunk+Lambertian in LIDORT 3.0
  // 3.5 jacobians verified using Finite Difference test
  //BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.jacobian(), jacobian_expect, 1e-6);

  //////////////////////
  // Plane parallel + sscorrection on
  lidort_rt->rt_driver()->set_plane_parallel_plus_ss_correction();

  refl_jac_calc.reference(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data_ad());

  if(false) // Set to false to update expected results
    write_expected(pp_and_ss_expected_filename, wn_arr, refl_jac_calc);
  IfstreamCs expected_data_pp_and_ss(pp_and_ss_expected_filename);
  expected_data_pp_and_ss >> wn_expect >> reflectance_expect >> jacobian_expect;

  BOOST_CHECK_MATRIX_CLOSE(wn_expect, wn_arr);
  BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.value(), reflectance_expect, 1e-6);

  // Jacobians wrong for Coxmunk+Lambertian in LIDORT 3.0
  // 3.5 jacobians verified using Finite Difference test
  //BOOST_CHECK_MATRIX_CLOSE_TOL(refl_jac_calc.jacobian(), jacobian_expect, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// LidortRt with several viewing geometries in one call, against one
// LidortRt per geometry, on the configured test atmosphere: radiance
// values and Jacobians with respect to the state vector (H2O scaling,
// surface pressure, temperature offset, aerosol, surface albedo; the CO2
// profile has no absorption at this wavenumber). The Fourier accuracy is
// set to zero so every call uses all Fourier terms (see
// lidort_driver_multi_view in lidort_driver_test.cc). As many views as
// LIDORT was built for are used, up to 5.
//=======================================================================

namespace {

boost::shared_ptr<LidortRt> multi_view_rt(LidortLambertianFixture& f,
                                          bool plane_parallel, double sza,
                                          double zen, double azm)
{
  int n = f.config_atmosphere->number_spectrometer();
  Array<double, 1> s(n), z(n), a(n);
  s = sza;
  z = zen;
  a = azm;
  boost::shared_ptr<LidortRt> rt(new LidortRt(
      f.config_atmosphere, f.stokes_coefs, s, z, a, false, 8, 16, false));
  if(plane_parallel)
    rt->rt_driver()->set_plane_parallel();
  rt->rt_driver()
      ->lidort_interface()
      ->lidort_fixin()
      .cont()
      .ts_fourier_accuracy(0.0);
  return rt;
}

void check_multi_view_rt(LidortLambertianFixture& f, bool plane_parallel)
{
  Lidort_Pars p = Lidort_Pars::instance();
  int nview = std::min({5, p.max_user_streams(), p.max_user_relazms()});
  FeDisableException disable_fp;
  Array<double, 1> sza(1), zen_all(5), azm_all(5);
  sza = 45.0;
  zen_all = 2.0, 19.0, 36.0, 53.0, 70.0;
  azm_all = 10.0, 82.5, 155.0, 227.5, 300.0;
  Array<double, 1> zen(zen_all(Range(0, nview - 1)).copy());
  Array<double, 1> azm(azm_all(Range(0, nview - 1)).copy());
  double wn = f.wn_arr(0);
  int spec = 0;
  boost::shared_ptr<LidortRt> rt =
      multi_view_rt(f, plane_parallel, sza(0), zen(0), azm(0));
  Array<double, 2> v_mv(
      rt->stokes_multi_view_single_wn(wn, spec, sza, zen, azm));
  ArrayAd<double, 2> j_mv(
      rt->stokes_and_jacobian_multi_view_single_wn(wn, spec, sza, zen, azm));
  BOOST_CHECK_EQUAL(v_mv.rows(), zen.rows());
  BOOST_CHECK_EQUAL(v_mv.cols(), rt->number_stokes());
  BOOST_CHECK_EQUAL(j_mv.number_variable(), f.config_atmosphere->ground()
                                                ->surface_parameter(wn, spec)
                                                .number_variable());

  Range ra = Range::all();
  const double tol = 1e-12;
  for(int v = 0; v < zen.rows(); ++v) {
    boost::shared_ptr<LidortRt> rt1 =
        multi_view_rt(f, plane_parallel, sza(0), zen(v), azm(v));
    Array<double, 1> v1(rt1->stokes_single_wn(wn, spec));
    ArrayAd<double, 1> j1(rt1->stokes_and_jacobian_single_wn(wn, spec));
    double scale = max(abs(v1));
    BOOST_CHECK_MATRIX_CLOSE_TOL(v1, v_mv(v, ra), tol * scale);
    BOOST_CHECK_MATRIX_CLOSE_TOL(j1.value(), j_mv.value()(v, ra), tol * scale);
    Array<double, 2> jac_mv(j_mv.jacobian()(v, ra, ra));
    BOOST_CHECK_MATRIX_CLOSE_TOL(j1.jacobian(), jac_mv,
                                 tol * max(abs(j1.jacobian())));
    // Gas (H2O scaling, element 20), temperature offset (22), aerosol (23)
    // and surface albedo (35) Jacobians are present at this wavenumber, so
    // the comparison covers each of them
    BOOST_CHECK(fabs(j1.jacobian()(0, 20)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 22)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 23)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 35)) > 0);
  }

  // The single geometry methods still use the constructor geometry
  boost::shared_ptr<LidortRt> rt0 =
      multi_view_rt(f, plane_parallel, sza(0), zen(0), azm(0));
  BOOST_CHECK(
      all(rt->stokes_single_wn(wn, spec) == rt0->stokes_single_wn(wn, spec)));
}

}

BOOST_FIXTURE_TEST_SUITE(lidort_rt_multi_view, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  check_multi_view_rt(*this, true);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  check_multi_view_rt(*this, false);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// The geometry given in the call. The result equals that of an object
// built with those angles, with and without Jacobians, does not depend on
// the order of the targets, and leaves the geometry of the constructor
// alone.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(lidort_rt_call_geometry, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(call_geometry)
{
  FeDisableException disable_fp;
  double wn = wn_arr(0);
  int spec = 0;
  boost::shared_ptr<LidortRt> rt =
      multi_view_rt(*this, false, 45.0, 19.0, 82.5);
  // Reference: one object per geometry
  boost::shared_ptr<LidortRt> rt_a =
      multi_view_rt(*this, false, 45.0, 19.0, 82.5);
  boost::shared_ptr<LidortRt> rt_b =
      multi_view_rt(*this, false, 30.0, 40.0, 150.0);
  Array<double, 1> v_a(rt_a->stokes_single_wn(wn, spec));
  ArrayAd<double, 1> j_a(rt_a->stokes_and_jacobian_single_wn(wn, spec));
  Array<double, 1> v_b(rt_b->stokes_single_wn(wn, spec));
  ArrayAd<double, 1> j_b(rt_b->stokes_and_jacobian_single_wn(wn, spec));
  BOOST_CHECK(max(abs(v_a - v_b)) > 1e-3 * max(abs(v_a)));

  // Targets A, B, A, B, B with the geometry in the call
  for(int k = 0; k < 5; ++k) {
    bool is_a = (k == 0 || k == 2);
    Array<double, 1>& v = is_a ? v_a : v_b;
    ArrayAd<double, 1>& j = is_a ? j_a : j_b;
    double sza_k = is_a ? 45.0 : 30.0, zen_k = is_a ? 19.0 : 40.0,
           azm_k = is_a ? 82.5 : 150.0;
    BOOST_CHECK(all(rt->stokes_single_wn_with_geometry(wn, spec, sza_k, zen_k,
                                                       azm_k) == v));
    ArrayAd<double, 1> jc(rt->stokes_and_jacobian_single_wn_with_geometry(
        wn, spec, sza_k, zen_k, azm_k));
    BOOST_CHECK(all(jc.value() == j.value()));
    BOOST_CHECK(all(jc.jacobian() == j.jacobian()));
  }

  // The geometry of the constructor is still used by the other methods,
  // also straight after a call with another geometry
  BOOST_CHECK(all(rt->stokes_single_wn(wn, spec) == v_a));
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));
  ArrayAd<double, 1> j_c(rt->stokes_and_jacobian_single_wn(wn, spec));
  BOOST_CHECK(all(j_c.value() == j_a.value()));
  BOOST_CHECK(all(j_c.jacobian() == j_a.jacobian()));

  // An object built without a geometry gives the same with the geometry in
  // the call, and refuses the calls that have no geometry
  boost::shared_ptr<LidortRt> rt0(
      new LidortRt(config_atmosphere, stokes_coefs, false, 8, 16, false));
  rt0->rt_driver()
      ->lidort_interface()
      ->lidort_fixin()
      .cont()
      .ts_fourier_accuracy(0.0);
  BOOST_CHECK(all(
      rt0->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  BOOST_CHECK(all(
      rt0->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));
  BOOST_CHECK_THROW(rt0->stokes_single_wn(wn, spec), Exception);
  BOOST_CHECK_THROW(rt0->stokes_and_jacobian_single_wn(wn, spec), Exception);

  // A multi-view call in between leaves other geometry in the drivers; the
  // next call with the geometry of the previous one has to set it again.
  // It works on an object without a default geometry as well.
  Array<double, 1> mv_sza(1), mv_zen(1), mv_azm(1);
  mv_sza = 30.0;
  mv_zen = 40.0;
  mv_azm = 150.0;
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  Array<double, 2> mv(
      rt->stokes_multi_view_single_wn(wn, spec, mv_sza, mv_zen, mv_azm));
  BOOST_CHECK(all(rt0->stokes_multi_view_single_wn(wn, spec, mv_sza, mv_zen,
                                                   mv_azm) == mv));
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));

  // A spectrometer index out of range is refused by the calls without angles
  BOOST_CHECK_THROW(rt->stokes_single_wn(wn, 5), Exception);
  BOOST_CHECK_THROW(rt->stokes_and_jacobian_single_wn(wn, -1), Exception);

  // Bad angles are refused, and the next call is not affected
  BOOST_CHECK_THROW(
      rt->stokes_single_wn_with_geometry(wn, spec, 95.0, 19.0, 82.5),
      Exception);
  BOOST_CHECK_THROW(rt->stokes_and_jacobian_single_wn_with_geometry(
                        wn, spec, 45.0, 19.0, 400.0),
                    Exception);
  BOOST_CHECK_THROW(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, -1.0, 82.5),
      Exception);
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
}

BOOST_AUTO_TEST_SUITE_END()

// Origin: plan FD4 (ANALYSIS decision 5, B2). An RT read from an archive has
// what the driver's functions had set; before, it had the constructor's
// settings, and the radiance was off by half for plane parallel.
BOOST_FIXTURE_TEST_SUITE(lidort_rt_archive_settings, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(driver_functions)
{
  const double wn = wn_arr(0);
  auto rt = boost::make_shared<LidortRt>(config_atmosphere, stokes_coefs, sza,
                                         zen, azm, false, 4, 8, false);
  std::vector<double> value;
  for(int mode = 0; mode < 5; ++mode) {
    if(mode == 1)
      rt->rt_driver()->set_plane_parallel();
    if(mode == 2)
      rt->rt_driver()->set_pseudo_spherical();
    if(mode == 3)
      rt->rt_driver()->set_line_of_sight();
    if(mode == 4)
      rt->rt_driver()->set_plane_parallel_plus_ss_correction();
    auto rt2 = serialize_read_string<LidortRt>(serialize_write_string(rt));
    BOOST_CHECK(rt2->rt_driver()->settings() == rt->rt_driver()->settings());
    Array<double, 1> v = rt->stokes_single_wn(wn, 0);
    Array<double, 1> v2 = rt2->stokes_single_wn(wn, 0);
    BOOST_CHECK_MATRIX_CLOSE_TOL(v, v2, 1e-12);
    value.push_back(v(0));
    // A calculation isn't a change of the settings
    BOOST_CHECK(!rt->rt_driver()->has_unsaved_settings());
    BOOST_CHECK(!rt2->rt_driver()->has_unsaved_settings());
  }
  // The settings make a difference, or this would test nothing
  BOOST_CHECK_GT(std::abs(value[0] - value[1]) / value[0], 1e-4);
  BOOST_CHECK_THROW(rt->rt_driver()->settings(std::vector<int>(2)), Exception);
}

BOOST_AUTO_TEST_CASE(written_into_the_fortran_types)
{
  auto rt = boost::make_shared<LidortRt>(config_atmosphere, stokes_coefs, sza,
                                         zen, azm, false, 4, 8, false);
  BOOST_CHECK(!rt->rt_driver()->has_unsaved_settings());
  auto& mb = rt->rt_driver()->lidort_interface()->lidort_modin().mbool();
  mb.ts_do_deltam_scaling(false);
  BOOST_CHECK(rt->rt_driver()->has_unsaved_settings());
  // Saved all the same, with a warning, and without the change
  auto rt2 = serialize_read_string<LidortRt>(serialize_write_string(rt));
  BOOST_CHECK(rt2->rt_driver()
                  ->lidort_interface()
                  ->lidort_modin()
                  .mbool()
                  .ts_do_deltam_scaling());
  mb.ts_do_deltam_scaling(true);
  BOOST_CHECK(!rt->rt_driver()->has_unsaved_settings());
}

BOOST_AUTO_TEST_CASE(downwelling)
{
  auto rt = boost::make_shared<LidortRt>(config_atmosphere, stokes_coefs, sza,
                                         zen, azm, false, 4, 8, false);
  const double up = rt->stokes_single_wn(wn_arr(0), 0)(0);
  rt->rt_driver()->set_downwelling(true);
  auto rt2 = serialize_read_string<LidortRt>(serialize_write_string(rt));
  BOOST_CHECK(rt2->rt_driver()->downwelling());
  const double down = rt->stokes_single_wn(wn_arr(0), 0)(0);
  BOOST_CHECK_CLOSE(rt2->stokes_single_wn(wn_arr(0), 0)(0), down, 1e-10);
  BOOST_CHECK_GT(std::abs(up - down) / up, 1e-4);
}

BOOST_AUTO_TEST_SUITE_END()

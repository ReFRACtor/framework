#include "first_order_rt.h"
#include "atmosphere_standard.h"
#include "lidort_fixture.h"
#include "unit_test_support.h"
#include <sstream>
#include "fe_disable_exception.h"

#include "altitude.h"
#include "deep_copy.h"

using namespace FullPhysics;
using namespace blitz;

const bool do_debug_output = false;

void compare_lidort_fo(boost::shared_ptr<RtAtmosphere>& atmosphere,
                       const boost::shared_ptr<StokesCoefficient>& stokes_coefs,
                       boost::shared_ptr<StateVector>& state_vector,
                       blitz::Array<double, 1>& sza,
                       blitz::Array<double, 1>& zen,
                       blitz::Array<double, 1>& azm,
                       blitz::Array<double, 1>& wn_arr, int sphericity_mode,
                       bool do_deltam_scaling, bool debug_output)
{
  int nstreams = 8;
  int nmoms = 16;
  bool do_multiple_scattering_only = false;
  bool pure_nadir = false;

  boost::shared_ptr<LidortRt> lidort_rt;
  lidort_rt.reset(new LidortRt(atmosphere, stokes_coefs, sza, zen, azm,
                               pure_nadir, nstreams, nmoms,
                               do_multiple_scattering_only));

  // Set deltam scaling on or off
  auto lidort_interface = lidort_rt->rt_driver()->lidort_interface();

  // Configured delta-m scaling flag to match
  auto& mbool = lidort_interface->lidort_modin().mbool();
  mbool.ts_do_deltam_scaling(do_deltam_scaling);

  // Configure sphericity and phase function affecting options
  switch(sphericity_mode) {
  case 0:
    lidort_rt->rt_driver()->set_plane_parallel();

    // This is important for getting agreement.
    mbool.ts_do_focorr_nadir(true);

    break;
  case 1:
    lidort_rt->rt_driver()->set_pseudo_spherical();
    break;
  case 2:
    lidort_rt->rt_driver()->set_line_of_sight();
    break;
  default:
    throw Exception("Unknown sphericity_mode value");
  }

  // Set up LIDORT to only perform single scattering calculations
  // Do this after sphericity mode since plane-parallel in LIDORT turns off do_focorr
  auto& fbool = lidort_interface->lidort_fixin().f_bool();
  fbool.ts_do_fullrad_mode(false);
  mbool.ts_do_focorr(true);
  mbool.ts_do_no_azimuth(false);

  ArrayAd<double, 2> lid_rad_jac = lidort_rt->stokes_and_jacobian(wn_arr, 0);

  boost::shared_ptr<FirstOrderRt> first_order_rt;
  first_order_rt.reset(new FirstOrderRt(atmosphere, stokes_coefs, sza, zen, azm,
                                        nstreams, nmoms));

  first_order_rt->rt_driver()->do_deltam_scaling(do_deltam_scaling);

  // Configure sphericity and phase function affecting options
  switch(sphericity_mode) {
  case 0:
    first_order_rt->rt_driver()->set_plane_parallel();
    break;
  case 1:
    first_order_rt->rt_driver()->set_pseudo_spherical();
    break;
  case 2:
    first_order_rt->rt_driver()->set_line_of_sight();
    break;
  default:
    throw Exception("Unknown sphericity_mode value");
  }

  ArrayAd<double, 2> fo_rad_jac =
      first_order_rt->stokes_and_jacobian(wn_arr, 0);

  Range all = Range::all();
  if(debug_output) {
    std::cerr << "lid_rad = " << lid_rad_jac.value()(all, 0) << '\n'
              << " fo_rad = " << fo_rad_jac.value()(all, 0) << '\n';
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(lid_rad_jac.value()(all, 0),
                               fo_rad_jac.value()(all, 0), 1e-6);

  Array<double, 1> sv0 = state_vector->state().copy();

  for(int jac_idx = 0; jac_idx < fo_rad_jac.jacobian().depth(); jac_idx++) {
    Array<double, 1> sv_pert = sv0.copy();

    double pert_val;
    if(sv_pert(jac_idx) < 0) {
      // Assuming log value
      sv_pert(jac_idx) = log(exp(sv_pert(jac_idx) * 1.01));
      pert_val = 0.01;
    } else {
      double eps;
      if(sv_pert(jac_idx) < 1) {
        // Small values
        eps = 0.0001;
      } else {
        eps = 0.01;
      }

      if(sv_pert(jac_idx) == 0) {
        sv_pert(jac_idx) = eps;
        pert_val = eps;
      } else {
        sv_pert(jac_idx) += sv_pert(jac_idx) * eps;
        pert_val = sv_pert(jac_idx) - sv0(jac_idx);
      }
    }

    state_vector->update_state(sv_pert);

    Array<double, 2> lidort_pert = lidort_rt->stokes(wn_arr, 0);
    Array<double, 1> lid_fd_jac(lid_rad_jac.rows());
    lid_fd_jac = (lidort_pert(all, 0) - lid_rad_jac.value()(all, 0)) / pert_val;

    Array<double, 2> fo_pert = first_order_rt->stokes(wn_arr, 0);
    Array<double, 1> fo_fd_jac(fo_rad_jac.rows());
    fo_fd_jac = (fo_pert(all, 0) - fo_rad_jac.value()(all, 0)) / pert_val;

    if(debug_output) {
      std::cerr << jac_idx << ": "
                << state_vector->state_vector_name()(jac_idx);
      std::cerr << "\npert_val = " << pert_val << '\n';

      std::cerr << '\n' << " -- lid: ";
      for(int wn_idx = 0; wn_idx < lid_rad_jac.jacobian().rows(); wn_idx++)
        std::cerr << lid_rad_jac.jacobian()(wn_idx, 0, jac_idx) << " ";
      std::cerr << " -- fd: ";
      for(int wn_idx = 0; wn_idx < lid_rad_jac.jacobian().rows(); wn_idx++)
        std::cerr << lid_fd_jac(wn_idx) << " ";
      std::cerr << '\n' << " -- fo: ";
      for(int wn_idx = 0; wn_idx < fo_rad_jac.jacobian().rows(); wn_idx++)
        std::cerr << fo_rad_jac.jacobian()(wn_idx, 0, jac_idx) << " ";
      std::cerr << " -- fd: ";
      for(int wn_idx = 0; wn_idx < fo_rad_jac.jacobian().rows(); wn_idx++)
        std::cerr << fo_fd_jac(wn_idx) << " ";
      std::cerr << '\n';
    }

    BOOST_CHECK_MATRIX_CLOSE_TOL(lid_rad_jac.jacobian()(all, 0, jac_idx),
                                 fo_rad_jac.jacobian()(all, 0, jac_idx), 1e-4);
  }

  state_vector->update_state(sv0);
}

BOOST_FIXTURE_TEST_SUITE(first_order_rt_lambertian, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(plane_parallel_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 0, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(psuedo_spherical_no_deltam)
{
  // Origin: plan FT4, triage A14. Was sphericity mode 0 (plane
  // parallel), a copy of the case above; the coxmunk suites use 1.
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 1, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(line_of_sight_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 2, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(plane_parallel_with_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 0, true, do_debug_output);
}

BOOST_AUTO_TEST_CASE(psuedo_spherical_with_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 1, true, do_debug_output);
}

BOOST_AUTO_TEST_CASE(line_of_sight_with_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 2, true, do_debug_output);
}

BOOST_AUTO_TEST_CASE(no_aerosol)
{

  boost::shared_ptr<AtmosphereStandard> src_atm(
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere));

  // The parts of one copy, so they share one Pressure
  auto c = deep_copy(src_atm);

  boost::shared_ptr<RtAtmosphere> atm_no_aerosol(new AtmosphereStandard(
      c->absorber_ptr(), c->pressure_ptr(), c->temperature_ptr(),
      c->rayleigh_ptr(), nullptr, c->relative_humidity_ptr(), c->ground(),
      nullptr, c->altitude_ptr(), c->constant_ptr()));

  compare_lidort_fo(atm_no_aerosol, stokes_coefs, config_state_vector, sza, zen,
                    azm, wn_arr, 2, true, do_debug_output);
}

// Origin: plan FT4, triage A14. What FT3's round trip and Jacobian
// cases don't reach: the accessors and print. (The driver's solar and
// thermal paths are checked against LIDORT in first_order_driver_test.cc.)
BOOST_AUTO_TEST_CASE(accessors_and_print)
{
  FirstOrderRt fo(config_atmosphere, stokes_coefs, sza, zen, azm, 8, 16);
  BOOST_CHECK_EQUAL(fo.number_stream(), 8);
  BOOST_CHECK_EQUAL(fo.number_moment(), 16);
  BOOST_CHECK_EQUAL(fo.number_stokes(),
                    stokes_coefs->stokes_coefficient().cols());
  BOOST_CHECK_EQUAL(fo.number_spectrometer(), sza.rows());
  BOOST_REQUIRE(fo.rt_driver());
  BOOST_CHECK(fo.brdf_driver());
  BOOST_CHECK_EQUAL(fo.rt_driver()->number_stream(), 8);
  std::ostringstream os;
  fo.print(os);
  BOOST_CHECK(os.str().contains("FirstOrderRt"));
  BOOST_CHECK(os.str().contains("Number stream: 8"));
  BOOST_CHECK(os.str().contains("Number moments: 16"));
  // Every stream count the driver accepts is one the RT reports
  FirstOrderRt fo4(config_atmosphere, stokes_coefs, sza, zen, azm, 4, 8);
  BOOST_CHECK_EQUAL(fo4.number_stream(), 4);
  BOOST_CHECK_EQUAL(fo4.number_moment(), 8);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(first_order_rt_coxmunk, LidortCoxmunkFixture)

BOOST_AUTO_TEST_CASE(plane_parallel_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 0, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(psuedo_spherical_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 1, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(line_of_sight_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 2, false, do_debug_output);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(first_order_rt_coxmunk_plus_lambertian,
                         LidortCoxmunkPlusLambertianFixture)

BOOST_AUTO_TEST_CASE(plane_parallel_no_deltam)
{
  // Not sure what is triggering an exception on ubuntu. It is hard to
  // duplicate this problem, so we'll just shut this off for now.
  FeDisableException disable_fp;
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 0, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(psuedo_spherical_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 1, false, do_debug_output);
}

BOOST_AUTO_TEST_CASE(line_of_sight_no_deltam)
{
  compare_lidort_fo(config_atmosphere, stokes_coefs, config_state_vector, sza,
                    zen, azm, wn_arr, 2, false, do_debug_output);
}

BOOST_AUTO_TEST_SUITE_END()

// Origin: plan FD4 (ANALYSIS decision 5, B2). An RT read from an archive has
// what the driver's functions had set; before, it had the constructor's
// settings, and the radiance was off by half for plane parallel.
BOOST_FIXTURE_TEST_SUITE(first_order_rt_archive_settings,
                         LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(driver_functions)
{
  const double wn = wn_arr(0);
  auto rt = boost::make_shared<FirstOrderRt>(config_atmosphere, stokes_coefs,
                                             sza, zen, azm, 4, 8);
  std::vector<double> value;
  for(int mode = 0; mode < 5; ++mode) {
    if(mode == 1)
      rt->rt_driver()->set_plane_parallel();
    if(mode == 2)
      rt->rt_driver()->set_pseudo_spherical();
    if(mode == 3)
      rt->rt_driver()->set_line_of_sight();
    if(mode == 4)
      rt->rt_driver()->do_deltam_scaling(false);
    auto rt2 = serialize_read_string<FirstOrderRt>(serialize_write_string(rt));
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

BOOST_AUTO_TEST_SUITE_END()

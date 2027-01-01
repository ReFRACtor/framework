#include "lsi_rt.h"
#include "fp_logger.h"
#include "lidort_fixture.h"
#include "locale_test_support.h"
#include "unit_test_support.h"
#include "hdf_file.h"
#include "snapshot_test_support.h"
#include "stokes_coefficient_constant.h"
#include "atmosphere_standard.h"

using namespace FullPhysics;
using namespace blitz;
namespace {
// Wavenumbers from Start to End, Step apart
Array<double, 1> wn_grid(double Start, double End, double Step)
{
  int n = static_cast<int>(std::round((End - Start) / Step)) + 1;
  Array<double, 1> wn(n);
  for(int i = 0; i < n; ++i)
    wn(i) = Start + i * Step;
  return wn;
}
}

BOOST_FIXTURE_TEST_SUITE(lsi_rt, LidortLowHighLambertianFixture)

BOOST_AUTO_TEST_CASE(err_est)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  turn_on_logger(); // Have log output show up.

  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  IfstreamCs expected_data(test_data_dir() + "expected/lsi_rt/lsi_expected");
  LsiRt rt(low_rt, high_rt, config);
  Array<double, 1> wn_arr(wn_grid(12929.94, 13210.14, 0.01));
  ArrayAd<double, 2> err_calc = rt.correction_only(wn_arr, 0);
  Logger::info() << low_rt->atmosphere_ptr()->timer_info();
  Array<double, 1> err_est_expect;
  expected_data >> err_est_expect;
  if(false) { // Write to output, if we need to
              // regenerate expected values.
    ofstream out_expt(test_data_dir() + "expected/lsi_rt/lsi_expected");
    out_expt << std::setprecision(20) << std::scientific
             << err_calc.value()(Range::all(), 0) << '\n';
  }
  if(false) {
    for(int i = 0; i < err_est_expect.rows(); i++) {
      std::cerr << "[" << i << "]: e: " << err_est_expect(i)
                << " c: " << err_calc.value()(i, 0)
                << " d: " << (err_est_expect(i) - err_calc.value()(i, 0))
                << '\n';
    }
  }
  BOOST_CHECK_MATRIX_CLOSE_TOL(err_calc.value()(Range::all(), 0),
                               err_est_expect, 1e-7);
}

BOOST_AUTO_TEST_CASE(err_est_jac)
{
  // Even for a long test, this takes a long time to run (several
  // minutes). We don't normally run this, since all the jacobian
  // calculation are done by AutoDerivative anyways which
  // automatically calculates this. But we can turn this test on if
  // needed.
  REFRACTOR_SKIP_UNLESS(really_long_tests_enabled(),
                        really_long_test_skip_reason);

  HdfFile c(test_data_dir() + "lua/example_static_input.h5");
  IfstreamCs expected_data(test_data_dir() + "expected/lsi_rt/lsi_expected");
  LsiRt rt(low_rt, high_rt, c);

  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess);
  sv.update_state(sv0);

  int sensor_index = 0;
  Array<double, 1> wn_arr(wn_grid(13000.0, 13000.09, 0.01));

  ArrayAd<double, 2> err_est = rt.correction_only(wn_arr, sensor_index);
  Array<double, 2> e0(err_est.shape());
  e0 = err_est.value();
  Array<double, 3> jac = err_est.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(err_est.shape());
    jacfd =
        (rt.correction_only(wn_arr, sensor_index).value() - e0) / epsilon(i);
    Array<double, 2> diff(jac(Range::all(), Range::all(), i) - jacfd);
    if(false) { // Can turn this on to dump values,
                // if needed for debugging
      if(max(abs(diff)) != 0) {
        std::cerr << i << ": "
                  << "jac_a = " << jac(Range::all(), Range::all(), i) << '\n'
                  << "jac_fd = " << jacfd << '\n'
                  << "abs_diff = " << max(abs(diff)) << " "
                  << "rel_diff = "
                  << max(abs(where(abs(jacfd) < 1e-15, 0, diff / jacfd)))
                  << "\n";
      }
    }
    BOOST_CHECK(max(abs(diff)) < 3e-4);
  }
}

BOOST_AUTO_TEST_CASE(stokes)
{
  // We don't normally need to run this test. All the real calculation
  // is in err_est test above. Stokes is just a direct function of the
  // err_est. We need a test to make sure that the actual calculation
  // is ok, but given the time it takes to run this we don't need to
  // generally do so.
  REFRACTOR_SKIP_UNLESS(really_long_tests_enabled(),
                        really_long_test_skip_reason);
  turn_on_logger(); // Have log output show up.

  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  IfstreamCs expected_data(test_data_dir() + "expected/lsi_rt/stokes");
  LsiRt rt(low_rt, high_rt, config);
  Array<double, 1> wn_arr(wn_grid(12929.94, 13210.14, 0.01));
  Array<double, 1> refl =
      rt.reflectance(wn_arr, 0, true).spectral_range().data();
  Array<double, 1> refl_expect;
  expected_data >> refl_expect;
  BOOST_CHECK_MATRIX_CLOSE(refl(Range(9, 19)), refl_expect);
  expected_data >> refl_expect;
  BOOST_CHECK_MATRIX_CLOSE(refl(Range(15999, 16009)), refl_expect);
  if(false) { // Write to output, if we need to
              // regenerate expected values.
    std::ofstream out_expt(test_data_dir() + "expected/lsi_rt/stokes");
    out_expt << std::setprecision(20) << std::scientific << "# refl Range(9,19)"
             << '\n'
             << std::scientific << refl(Range(9, 19)) << '\n'
             << "# refl Range(15999,16009)" << '\n'
             << std::scientific << refl(Range(15999, 16009)) << '\n';
  }
}

BOOST_AUTO_TEST_CASE(stokes_and_jacobian)
{
  // We don't normally need to run this test. All the real calculation
  // is in err_est test above. Stokes is just a direct function of the
  // err_est. We need a test to make sure that the actual calculation
  // is ok, but given the time it takes to run this we don't need to
  // generally do so.
  REFRACTOR_SKIP_UNLESS(really_long_tests_enabled(),
                        really_long_test_skip_reason);
  turn_on_logger(); // Have log output show up.

  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  IfstreamCs expected_data(test_data_dir() + "expected/lsi_rt/stokes");
  LsiRt rt(low_rt, high_rt, config);
  Array<double, 1> wn_arr(wn_grid(12929.94, 13210.14, 0.01));
  ArrayAd<double, 1> refl =
      rt.reflectance(wn_arr, 0).spectral_range().data_ad();
  Array<double, 1> refl_expect;
  expected_data >> refl_expect;
  BOOST_CHECK_MATRIX_CLOSE(refl.value()(Range(9, 19)), refl_expect);
  expected_data >> refl_expect;
  BOOST_CHECK_MATRIX_CLOSE(refl.value()(Range(15999, 16009)), refl_expect);
  if(false) { // Write to output, if we need to
              // regenerate expected values.
    std::cerr.precision(20);
    std::cerr << "# refl Range(9,19)" << '\n'
              << std::scientific << refl.value()(Range(9, 19)) << '\n'
              << "# refl Range(15999,16009)" << '\n'
              << std::scientific << refl.value()(Range(15999, 16009)) << '\n';
  }
}

// This next text is in response to Ticket #939. When we run the LSI
// twice on the same input, we expect to get the same results. For the
// very first point (and only for the very first point), we had a
// condition where the Jacobians were difference, primarily for the
// CO2 VMR. This test illustrates this problem.
BOOST_AUTO_TEST_CASE(lsi_run_twice)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  turn_on_logger(); // Have log output show up.
  int band = 1;     // Look at weak CO2
  SpectralDomain spec_domain = highres_grid(band);
  ArrayAd<double, 1> refl =
      config_rt->reflectance(spec_domain, band).spectral_range().data_ad();
  ArrayAd<double, 1> refl2 =
      config_rt->reflectance(spec_domain, band).spectral_range().data_ad();
  BOOST_CHECK_MATRIX_CLOSE(refl.jacobian(), refl2.jacobian());
}

// Quick versions of the long cases above (plan FT9 step 3): the same
// calculations on a few wavenumbers of the A band, 13141.1 to 13147.6
// cm^-1, inside the wavenumbers of the reduced ABSCO tables
// (test/unit/data/in/absco, 13139.14 to 13149.13 cm^-1 in the A band), so
// they give the same values with the reduced and with the full tables.
// The values are snapshots of today's code (bug 10, the long cases'
// expected files predating 48356a2d, didn't change them).
namespace {
// 131 wavenumbers 0.05 cm^-1 apart (the long cases use 0.01)
Array<double, 1> quick_a_band_wn()
{
  return wn_grid(13141.1, 13147.6, 0.05);
}
}

BOOST_AUTO_TEST_CASE(err_est_quick)
{
  // Origin: plan FT9 step 3, quick version of err_est
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);
  ArrayAd<double, 2> err_est = rt.correction_only(quick_a_band_wn(), 0);
  check_snapshot_ad("err_est", err_est, 1e-10, rt_jacobian_tol);
}

BOOST_AUTO_TEST_CASE(err_est_jac_quick)
{
  // Origin: plan FT9 step 3, quick version of err_est_jac
  HdfFile c(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, c);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess);
  sv.update_state(sv0);
  int sensor_index = 0;
  // 11 wavenumbers 0.01 cm^-1 apart, as the long case
  Array<double, 1> wn_arr(wn_grid(13145.0, 13145.1, 0.01));
  ArrayAd<double, 2> err_est = rt.correction_only(wn_arr, sensor_index);
  check_snapshot_ad("err_est", err_est, 1e-10, rt_jacobian_tol);
  Array<double, 2> e0(err_est.value().copy());
  Array<double, 3> jac = err_est.jacobian().copy();
  // A few state elements instead of all 47: the parts of the atmosphere
  // the A band sees (not the CO2), and the A band's albedo.
  Array<std::string, 1> nm = sv.state_vector_name();
  std::vector<std::string> names = {
      "H2O Scaling factor", "Surface Pressure", "Temperature Offset",
      "Aerosol kahn_2b gaussian_log Aerosol Ext for Press Lvl 2",
      "Ground Lambertian A-Band Albedo Parm 1"};
  for(const auto& n : names) {
    int i = -1;
    for(int j = 0; j < nm.rows() && i < 0; ++j)
      if(nm(j).contains(n))
        i = j;
    BOOST_REQUIRE_MESSAGE(i >= 0, "no state vector element named " << n);
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(err_est.shape());
    jacfd =
        (rt.correction_only(wn_arr, sensor_index).value() - e0) / epsilon(i);
    Array<double, 2> diff(jac(Range::all(), Range::all(), i) - jacfd);
    BOOST_CHECK_MESSAGE(max(abs(diff)) < 3e-4, n << ": Jacobian differs from "
                                                    "the finite difference by "
                                                 << max(abs(diff)));
  }
  sv.update_state(sv0);
}

BOOST_AUTO_TEST_CASE(stokes_quick)
{
  // Origin: plan FT9 step 3, quick version of stokes
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);
  Array<double, 1> refl =
      rt.reflectance(quick_a_band_wn(), 0, true).spectral_range().data();
  REFRACTOR_CHECK_SNAPSHOT("reflectance", refl);
}

BOOST_AUTO_TEST_CASE(stokes_and_jacobian_quick)
{
  // Origin: plan FT9 step 3, quick version of stokes_and_jacobian
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);
  ArrayAd<double, 1> refl =
      rt.reflectance(quick_a_band_wn(), 0).spectral_range().data_ad();
  check_snapshot_ad("reflectance", refl, 1e-10, rt_jacobian_tol);
  // The same value as without the Jacobian
  REFRACTOR_CHECK_SNAPSHOT("lsi_rt/stokes_quick/reflectance", refl.value());
}

BOOST_AUTO_TEST_CASE(lsi_run_twice_quick)
{
  // Origin: plan FT9 step 3, quick version of lsi_run_twice. 11
  // wavenumbers of the A band, not the weak CO2 band's high resolution
  // grid of the long case: the reduced ABSCO tables hold almost nothing
  // there, and the configuration's RT takes 0.15 s a wavenumber.
  SpectralDomain spec_domain(wn_grid(13145.0, 13145.1, 0.01), units::inv_cm);
  ArrayAd<double, 1> refl =
      config_rt->reflectance(spec_domain, 0).spectral_range().data_ad();
  ArrayAd<double, 1> refl2 =
      config_rt->reflectance(spec_domain, 0).spectral_range().data_ad();
  BOOST_CHECK_MATRIX_CLOSE(refl.jacobian(), refl2.jacobian());
  BOOST_CHECK_MATRIX_CLOSE(refl.value(), refl2.value());
  check_snapshot_ad("reflectance", refl, 1e-10, rt_jacobian_tol);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(text_configuration)
{
  // The ASCII form of the LSI configuration, written from the HDF one, gives
  // the same results
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  Array<std::string, 1> mg = config.read_field<std::string, 1>("/LSI/main_gas");
  {
    std::ofstream out("lsi_rt_text_config.txt");
    out << std::setprecision(17);
    for(int i = 0; i < mg.rows(); ++i) {
      Array<double, 1> b = config.read_field<double, 1>(
          "/LSI/optical_depth_boundary_" + std::to_string(i + 1));
      out << mg(i) << " " << b.rows() << "\n";
      for(int j = 0; j < b.rows(); ++j)
        out << b(j) << " ";
      out << "\n";
    }
  }
  add_file_to_cleanup("lsi_rt_text_config.txt");
  LsiRt rt_text(low_rt, high_rt, "lsi_rt_text_config.txt");
  LsiRt rt_hdf(low_rt, high_rt, config);
  BOOST_CHECK_EQUAL(rt_text.number_stokes(), high_rt->number_stokes());
  BOOST_CHECK(rt_text.low_stream_radiative_transfer() == low_rt);
  BOOST_CHECK(rt_text.high_stream_radiative_transfer() == high_rt);
  std::ostringstream os;
  os << rt_text;
  BOOST_CHECK(os.str().contains("LsiRt"));
  Array<double, 1> wn(wn_grid(13145.0, 13145.04, 0.01));
  Array<double, 1> r_text(
      rt_text.reflectance(wn, 0, true).spectral_range().data());
  Array<double, 1> r_hdf(
      rt_hdf.reflectance(wn, 0, true).spectral_range().data());
  BOOST_CHECK(all(r_text == r_hdf));
  REFRACTOR_CHECK_SNAPSHOT("reflectance", r_text);
}

// Origin: plan FT9 step 4f, bug list row 147
BOOST_AUTO_TEST_CASE(short_configuration)
{
  // A configuration with less than one entry per spectrometer is
  // refused, in the text and the HDF form
  {
    std::ofstream out("lsi_rt_short_config.txt");
    out << "o2 2\n1.0 10.0\nweak_co2 3\n1.0\n";
  }
  add_file_to_cleanup("lsi_rt_short_config.txt");
  CHECK_THROW_EXCEPTION_CONTAINS(
      LsiRt rt(low_rt, high_rt, "lsi_rt_short_config.txt"),
      "the data for spectrometer 1 is missing or malformed");
  {
    HdfFile h("lsi_rt_short_config.h5", HdfFile::CREATE);
    add_file_to_cleanup("lsi_rt_short_config.h5");
    Array<std::string, 1> mg(1);
    mg = "o2";
    h.write_field("/LSI/main_gas", mg);
    Array<double, 1> b(2);
    b = 1.0, 10.0;
    h.write_field("/LSI/optical_depth_boundary_1", b);
    h.write_field("/LSI/optical_depth_boundary_2", b);
    h.write_field("/LSI/optical_depth_boundary_3", b);
  }
  HdfFile hread("lsi_rt_short_config.h5");
  CHECK_THROW_EXCEPTION_CONTAINS(
      LsiRt rt(low_rt, high_rt, hread, "/LSI"),
      "main_gas has 1 entries, but there are 3 spectrometers");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(configuration_checks)
{
  // Low and high stream RT with a different number of Stokes parameters
  blitz::Array<double, 2> one_stokes_v(3, 1);
  one_stokes_v = 1.0;
  boost::shared_ptr<StokesCoefficient> one_stokes(
      new StokesCoefficientConstant(one_stokes_v));
  boost::shared_ptr<LidortRt> low1(new LidortRt(config_atmosphere, one_stokes,
                                                sza, zen, azm, pure_nadir,
                                                nstreams_low, nmoms_low, true));
  BOOST_REQUIRE(low1->number_stokes() != high_rt->number_stokes());
  CHECK_THROW_EXCEPTION_CONTAINS(LsiRt(low1, high_rt, "lsi_rt_not_there.txt"),
                                 "Low stream and high stream need to have the "
                                 "same number of stokes parameters");
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  CHECK_THROW_EXCEPTION_CONTAINS(LsiRt(low1, high_rt, config),
                                 "Low stream and high stream need to have the "
                                 "same number of stokes parameters");
  // A file that isn't there
  CHECK_THROW_EXCEPTION_CONTAINS(
      LsiRt(low_rt, high_rt, "lsi_rt_not_there.txt"),
      "Trouble reading LSI file lsi_rt_not_there.txt");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(aerosol_needs_to_be_optical)
{
  // The LSI correction takes the aerosol from the atmosphere of the low
  // stream RT. Without aerosol there is none to convert.
  boost::shared_ptr<AtmosphereStandard> atm =
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  BOOST_REQUIRE(atm);
  boost::shared_ptr<AtmosphereStandard> atm_no_aerosol(new AtmosphereStandard(
      atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
      atm->rayleigh_ptr(), nullptr, atm->relative_humidity_ptr(), atm->ground(),
      nullptr, atm->altitude_ptr(), atm->constant_ptr()));
  boost::shared_ptr<LidortRt> low(new LidortRt(atm_no_aerosol, stokes_coefs,
                                               sza, zen, azm, pure_nadir,
                                               nstreams_low, nmoms_low, true));
  boost::shared_ptr<LidortRt> high(
      new LidortRt(atm_no_aerosol, stokes_coefs, sza, zen, azm, pure_nadir,
                   nstreams_high, nmoms_high, true));
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low, high, config);
  Array<double, 1> wn(1);
  wn = 13145.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      rt.correction_only(wn, 0),
      "Failed to convert aerosol class to AerosolOptical");
}

// Origin: review pass 1, R18 (bug 248)
BOOST_AUTO_TEST_CASE(results_are_copies)
{
  // The arrays returned used to be the object's own, so a later call
  // changed an earlier result
  HdfFile c(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, c);
  Array<double, 1> wn(2), wn2(2);
  wn = 12929.94, 12930.30;
  wn2 = 12950.0, 12951.0;
  const Array<double, 2> s(rt.stokes(wn, 0));
  const Array<double, 2> s_before(s.copy());
  const ArrayAd<double, 2> j(rt.stokes_and_jacobian(wn, 0));
  const Array<double, 2> j_before(j.value().copy());
  rt.stokes(wn2, 0);
  rt.stokes_and_jacobian(wn2, 0);
  BOOST_CHECK_MATRIX_CLOSE(s, s_before);
  BOOST_CHECK_MATRIX_CLOSE(j.value(), j_before);
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_sensor_index)
{
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);
  Array<double, 1> wn(wn_grid(13145.0, 13145.04, 0.01));
  for(int i : {-1, rt.number_spectrometer()}) {
    const std::string msg = "Value:           " + std::to_string(i);
    CHECK_THROW_EXCEPTION_CONTAINS(rt.stokes(wn, i), msg);
    CHECK_THROW_EXCEPTION_CONTAINS(rt.stokes_and_jacobian(wn, i), msg);
    CHECK_THROW_EXCEPTION_CONTAINS(rt.correction_only(wn, i), msg);
  }
}

// Origin: bug hunt round 1, bug list row 330
BOOST_AUTO_TEST_CASE(text_configuration_decimal_comma)
{
  // The file is read the same whatever the program's locale is
  {
    std::ofstream out("lsi_rt_text_comma.txt");
    out << "O2 2 0.5 1.25\nCO2 1 1234.5\nCO2 1 2.5\n";
  }
  add_file_to_cleanup("lsi_rt_text_comma.txt");
  const auto text = [&] {
    LsiRt rt(low_rt, high_rt, "lsi_rt_text_comma.txt");
    Array<double, 1> wn(wn_grid(13145.0, 13145.04, 0.01));
    return rt.reflectance(wn, 0, true).spectral_range().data().copy();
  };
  Array<double, 1> expect(text());
  const DecimalCommaLocale comma;
  BOOST_CHECK(all(text() == expect));
}

BOOST_AUTO_TEST_SUITE_END()

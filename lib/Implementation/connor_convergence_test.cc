#include "connor_convergence.h"
#include "serialized_configuration_fixture.h"
#include "model_measure_test_double.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(connor_convergence, LambertianConfigurationFixture)

void check_conv(const boost::shared_ptr<ConnorConvergence>& conv)
{

  FitStatistic fs, fs_last;
  bool has_converged, convergence_failed, step_diverged;
  double gamma;

  gamma = 8.0;

  fs_last.chisq_apriori = 0.5;
  fs_last.chisq_measured = 1.5;
  fs_last.chisq_apriori_fc = 0.25;
  fs_last.chisq_measured_fc = 0.75;

  //  Set the value of the cost function to
  //  be the same as the predicted reduction
  //  from the previous iteration (the best
  //  prediction).
  //
  fs.chisq_apriori = 0.25;
  fs.chisq_measured = 0.75;

  //  Set the number of iterations to 1, which
  //  means that there is no predicted cost function,
  //  hence gamma should not get updated.  Moreover,
  //  there is no previously evaluated cost function;
  //  therefore, it is not possible to conclude that
  //  step diverged.
  //
  fs.number_iteration = 1;
  //
  fs.d_sigma_sq_scaled = 0.1 + 0.05;
  conv->convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                          step_diverged);
  BOOST_CHECK(gamma == 8.0);
  BOOST_CHECK(step_diverged == false);
  BOOST_CHECK(has_converged == false);
  //
  fs.d_sigma_sq_scaled = 0.1 - 0.05;
  conv->convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                          step_diverged);
  BOOST_CHECK(gamma == 8.0);
  BOOST_CHECK(step_diverged == false);
  BOOST_CHECK(has_converged == true);

  // Now after more than one iteration and
  // a reduction in the cost function as good
  // as the predicted reduction, gamma should
  // decrease.
  //
  fs.number_iteration = 2;
  //
  fs.d_sigma_sq_scaled = 0.1 + 0.05;
  gamma = 8.0;
  conv->convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                          step_diverged);
  BOOST_CHECK(gamma < 8.0);
  BOOST_CHECK(step_diverged == false);
  BOOST_CHECK(has_converged == false);
  //
  fs.d_sigma_sq_scaled = 0.1 - 0.05;
  gamma = 8.0;
  conv->convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                          step_diverged);
  BOOST_CHECK(gamma < 8.0);
  BOOST_CHECK(step_diverged == false);
  BOOST_CHECK(has_converged == true);

  // Now after more than one iteration and
  // an increase in the cost function (a bad
  // prediction), gamma should increase.
  //!G
  fs.chisq_apriori = 0.55;
  fs.chisq_measured = 1.75;
  //
  gamma = 8.0;
  fs.d_sigma_sq_scaled = 0.1 + 0.05;
  conv->convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                          step_diverged);
  BOOST_CHECK(gamma > 8.0);
  BOOST_CHECK(step_diverged == true);
  BOOST_CHECK(has_converged == false);
  //
  gamma = 8.0;
  fs.d_sigma_sq_scaled = 0.1 - 0.05;
  conv->convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                          step_diverged);
  BOOST_CHECK(gamma > 8.0);
  BOOST_CHECK(step_diverged == true);
  //  There is another logical error in the method convergence_check.
  //  Convergence check as implemented in the method (based on
  //  the step size) should be independent of the divergence
  //  check as implemented in the method (based on an increase
  //  or decrease in the value of the cost function). If a step
  //  is small enough to consider a convergence, then the
  //  convergence must be true regardless of whether the step
  //  increases or decreases the
  //  value of the cost function.  The description of the
  //  consequences of the incorrect implementation is beyond
  //  the scope of this comment.  The following check should
  //  not cause any error, but it does.  The method
  //  will work correctly if the return statement in the middle
  //  of the method is just deleted; however, I don't know
  //  whether or not the elimination of the return statement
  //  will cause an error in any other place.
  //  BOOST_CHECK( has_converged == true );
}

BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<ConnorConvergence> conv(
      new ConnorConvergence(config_forward_model, 0.1, 10, 4, 1.4));

  check_conv(conv);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  boost::shared_ptr<ConnorConvergence> conv_orig(
      new ConnorConvergence(config_forward_model, 0.1, 10, 4, 1.4));

  std::string serial_str = serialize_write_string(conv_orig);
  boost::shared_ptr<ConnorConvergence> conv_read =
      serialize_read_string<ConnorConvergence>(serial_str);

  check_conv(conv_read);
}

// Origin: plan FT4, triage A10. The branches check_conv doesn't reach,
// with a small forward model (only its band layout is used) so the
// cases don't need the configuration fixture.
using namespace blitz;
namespace {
boost::shared_ptr<ForwardModel> two_band_layout()
{
  // A forward model of 3 pixels; ConnorConvergence uses it only to
  // split the residual into bands (stacked_pixel_range).
  Array<double, 2> a(3, 1);
  Array<double, 1> b(3), wn(3);
  a = 0;
  b = 0;
  wn = 1, 2, 3;
  return boost::make_shared<TestLinearForwardModel>(
      boost::make_shared<TestModelState>(1), a, b, b, wn);
}
}

BOOST_FIXTURE_TEST_CASE(branches, GlobalFixture)
{
  ConnorConvergence conv(two_band_layout(), 0.1, 3, 2, 1.4);
  BOOST_CHECK(conv.print_to_string().contains("ConnorConvergence"));
  FitStatistic fs_last, fs;
  bool has_converged, convergence_failed, step_diverged;
  double gamma = 0;
  // A cost increase with gamma 0: gamma becomes 1 (not 0 * 10) and the
  // step is thrown away.
  fs_last.chisq_measured = 1.0;
  fs_last.chisq_measured_fc = 0.5;
  fs.chisq_measured = 2.0;
  fs.number_iteration = 2;
  fs.d_sigma_sq_scaled = 1.0;
  conv.convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                         step_diverged);
  BOOST_CHECK_EQUAL(gamma, 1.0);
  BOOST_CHECK(step_diverged);
  BOOST_CHECK(!convergence_failed);
  BOOST_CHECK(!has_converged);
  // Past the maximum number of divergent steps it gives up.
  fs.number_divergent = 2;
  conv.convergence_check(fs_last, fs, has_converged, convergence_failed, gamma,
                         step_diverged);
  BOOST_CHECK(step_diverged);
  BOOST_CHECK(convergence_failed);
  BOOST_CHECK_EQUAL(fs.outcome, FitStatistic::EXCEED_MAX_DIVERGENT);
  // A decrease where none was forecast (r2 = 0) is counted as a perfect
  // forecast (ratio 1), so gamma halves.
  FitStatistic fs2;
  fs_last.chisq_measured_fc = 1.0;
  fs2.chisq_measured = 0.5;
  fs2.number_iteration = 2;
  fs2.d_sigma_sq_scaled = 1.0;
  gamma = 4.0;
  conv.convergence_check(fs_last, fs2, has_converged, convergence_failed, gamma,
                         step_diverged);
  BOOST_CHECK_EQUAL(gamma, 2.0);
  BOOST_CHECK(!step_diverged);
  BOOST_CHECK(!has_converged);
  BOOST_CHECK(!convergence_failed);
  // At the maximum number of iterations without converging it gives up.
  fs2.number_iteration = 3;
  conv.convergence_check(fs_last, fs2, has_converged, convergence_failed, gamma,
                         step_diverged);
  BOOST_CHECK(convergence_failed);
  BOOST_CHECK_EQUAL(fs2.outcome, FitStatistic::EXCEED_MAX_ITERATION);
  // A ratio between 0.25 and 0.75 leaves gamma alone.
  FitStatistic fs3;
  fs_last.chisq_measured_fc = 0.0;
  fs3.chisq_measured = 0.5; // r1 = -0.5, r2 = -1, ratio 0.5
  fs3.number_iteration = 2;
  fs3.d_sigma_sq_scaled = 0.01;
  gamma = 4.0;
  conv.convergence_check(fs_last, fs3, has_converged, convergence_failed, gamma,
                         step_diverged);
  BOOST_CHECK_EQUAL(gamma, 4.0);
  BOOST_CHECK(has_converged);
}

BOOST_FIXTURE_TEST_CASE(evaluate_quality, GlobalFixture)
{
  ConnorConvergence conv(two_band_layout(), 0.1, 3, 2, 1.4);
  FitStatistic fs;
  Array<double, 1> res(3), se(3);
  res = 1, 1, 1;
  se = 1, 1, 1;
  BOOST_CHECK_THROW(conv.evaluate_quality(fs, res, se), Exception);
  fs.fit_succeeded = true;
  // chisq per pixel 1 < 1.4
  conv.evaluate_quality(fs, res, se);
  BOOST_CHECK_EQUAL(fs.outcome, FitStatistic::CONVERGE_ALL_BAND_OK);
  res = 2, 1, 1; // (4 + 1 + 1) / 3 = 2 > 1.4
  conv.evaluate_quality(fs, res, se);
  BOOST_CHECK_EQUAL(fs.outcome, FitStatistic::CONVERGE_NOT_ALL_BAND_OK);
}

BOOST_FIXTURE_TEST_CASE(bad_arguments, GlobalFixture)
{
  BOOST_CHECK_THROW(ConnorConvergence(two_band_layout(), -0.1, 3, 2, 1.4),
                    Exception);
  BOOST_CHECK_THROW(ConnorConvergence(two_band_layout(), 0.1, 0, 2, 1.4),
                    Exception);
  BOOST_CHECK_THROW(ConnorConvergence(two_band_layout(), 0.1, 3, 0, 1.4),
                    Exception);
  BOOST_CHECK_THROW(ConnorConvergence(two_band_layout(), 0.1, 3, 2, -1),
                    Exception);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(maximum_number_iteration)
{
  ConnorConvergence conv(config_forward_model, 0.1, 10, 4, 1.4);
  BOOST_CHECK_EQUAL(conv.maximum_number_iteration(), 10);
  conv.maximum_number_iteration(25);
  BOOST_CHECK_EQUAL(conv.maximum_number_iteration(), 25);
}

// Origin: review pass 1, I24
BOOST_FIXTURE_TEST_CASE(print_and_stream, GlobalFixture)
{
  ConnorConvergence conv(two_band_layout(), 0.1, 3, 2, 1.4);
  BOOST_CHECK(conv.print_to_string().contains("max_divergence: 2"));
  BOOST_CHECK(conv.print_to_string().contains("max_chisq:      1.4"));
  // to_stream left the caller's stream with a precision of 12
  std::ostringstream os;
  os.precision(3);
  FitStatistic().to_stream(os);
  BOOST_CHECK_EQUAL(os.precision(), 3);
}

BOOST_AUTO_TEST_SUITE_END()

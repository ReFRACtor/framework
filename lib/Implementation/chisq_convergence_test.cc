#include "chisq_convergence.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(chisq_convergence, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  ChisqConvergence conv;
  FitStatistic fs1, fs2;
  bool has_converged, convergence_failed, step_diverged;
  double gamma = 0.0;
  fs2.number_iteration = 1;
  conv.convergence_check(fs1, fs2, has_converged, convergence_failed, 
			 gamma, step_diverged);
  BOOST_CHECK_EQUAL(has_converged, false);
  BOOST_CHECK_EQUAL(convergence_failed, false);
  BOOST_CHECK_EQUAL(step_diverged, false);
  BOOST_CHECK_CLOSE(1.0 + gamma, 1.0, 1e-8);
  fs2.chisq_measured = 0.1;
  fs1.chisq_measured = 1.0;
  fs2.number_iteration = 2;
  conv.convergence_check(fs1, fs2, has_converged, convergence_failed, 
			 gamma, step_diverged);
  BOOST_CHECK_EQUAL(has_converged, false);
  BOOST_CHECK_EQUAL(convergence_failed, false);
  BOOST_CHECK_EQUAL(step_diverged, false);
  BOOST_CHECK_CLOSE(1.0 + gamma, 0.1, 1e-8);
  gamma = 0.0;
  fs2.chisq_measured = 1.0;
  fs1.chisq_measured = 0.1;
  conv.convergence_check(fs1, fs2, has_converged, convergence_failed, 
			 gamma, step_diverged);
  BOOST_CHECK_EQUAL(has_converged, false);
  BOOST_CHECK_EQUAL(convergence_failed, false);
  BOOST_CHECK_EQUAL(step_diverged, true);
  BOOST_CHECK_CLOSE(1.0 + gamma, 10.0, 1e-8);
  gamma = 0.0;
  fs2.number_iteration = 50;
  conv.convergence_check(fs1, fs2, has_converged, convergence_failed, 
			 gamma, step_diverged);
  BOOST_CHECK_EQUAL(has_converged, false);
  BOOST_CHECK_EQUAL(convergence_failed, true);
  BOOST_CHECK_EQUAL(step_diverged, false);
  BOOST_CHECK_CLOSE(1.0 + gamma, 1.0, 1e-8);
  fs2.chisq_measured = 1e-8;
  fs2.number_iteration = 2;
  conv.convergence_check(fs1, fs2, has_converged, convergence_failed, 
			 gamma, step_diverged);
  BOOST_CHECK_EQUAL(has_converged, true);
  BOOST_CHECK_EQUAL(convergence_failed, false);
  BOOST_CHECK_EQUAL(step_diverged, false);
  BOOST_CHECK_CLOSE(1.0 + gamma, 1.0, 1e-8);
  fs2.chisq_measured = fs1.chisq_measured * 0.99999999;
  conv.convergence_check(fs1, fs2, has_converged, convergence_failed, 
			 gamma, step_diverged);
  BOOST_CHECK_EQUAL(has_converged, true);
  BOOST_CHECK_EQUAL(convergence_failed, false);
  BOOST_CHECK_EQUAL(step_diverged, false);
  BOOST_CHECK_CLOSE(1.0 + gamma, 1.0, 1e-8);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(print)
{
  ChisqConvergence conv;
  BOOST_CHECK(check_snapshot("print", conv.print_to_string()));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(evaluate_quality)
{
  ChisqConvergence conv;
  FitStatistic fs;
  blitz::Array<double, 1> r(2), c(2);
  r = 1, 1;
  c = 1, 1;
  // A fit that failed has no quality
  fs.fit_succeeded = false;
  CHECK_THROW_EXCEPTION_CONTAINS(conv.evaluate_quality(fs, r, c),
                                 "Can not evaulate quality when the fit has not succeeded");
  fs.fit_succeeded = true;
  fs.chisq_measured = 0.5;
  conv.evaluate_quality(fs, r, c);
  BOOST_CHECK_EQUAL((int) fs.outcome, (int) FitStatistic::CONVERGE_ALL_BAND_OK);
  fs.chisq_measured = 2.0;
  conv.evaluate_quality(fs, r, c);
  BOOST_CHECK_EQUAL((int) fs.outcome, (int) FitStatistic::CONVERGE_NOT_ALL_BAND_OK);
}

BOOST_AUTO_TEST_SUITE_END()

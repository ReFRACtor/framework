#include "fm_nlls_problem.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "serialized_configuration_fixture.h"
#include "small_window_forward_model_fixture.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(fm_nlls_problem, GlobalFixture)

// Origin: plan FT9 step 4f, bug list row 140
BOOST_AUTO_TEST_CASE(size_mismatch_message)
{
  // The sizes are checked before the forward model or state vector is
  // used, so none is needed here.
  boost::shared_ptr<ForwardModel> fm;
  boost::shared_ptr<StateVector> sv;
  Array<double, 1> rad(3), unc(2), xa(2);
  rad = 1;
  unc = 1;
  xa = 0;
  Array<double, 2> cov(2, 2);
  cov = 1, 0, 0, 1;
  CHECK_THROW_EXCEPTION_CONTAINS(FmNLLSProblem p(fm, sv, rad, unc, xa, cov),
                                 "Rad has 3 values and Rad_uncer 2");
  Array<double, 1> unc3(3);
  unc3 = 1;
  Array<double, 2> cov3(3, 2);
  cov3 = 1;
  CHECK_THROW_EXCEPTION_CONTAINS(FmNLLSProblem p(fm, sv, rad, unc3, xa, cov3),
                                 "Apriori_cov is 3 x 2 and X_apriori has 2 values");
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(fm_nlls_problem_config, LambertianConfigurationFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(residual_and_jacobian)
{
  // The small A band window with the stand-in RT of
  // small_window_forward_model_fixture.h
  SmallWindowFm s(*this);
  Array<double, 1> x(config_state_vector->state().copy());
  int n = x.rows();
  Array<double, 1> rad(s.fm->radiance_all(true).spectral_range().data().copy());
  Array<double, 1> rad_meas(rad.shape());
  rad_meas = rad * 1.01;
  Array<double, 1> unc(rad.shape());
  unc = 0.02 * rad;
  Array<double, 2> cov(n, n);
  cov = 0;
  for(int i = 0; i < n; ++i)
    cov(i, i) = pow(0.1 * std::abs(x(i)) + 1e-6, 2);
  FmNLLSProblem p(s.fm, config_state_vector, rad_meas, unc, x, cov);
  BOOST_CHECK_EQUAL(p.residual_size(), rad.rows() + n);
  BOOST_CHECK_EQUAL(p.expected_parameter_size(), n);
  p.parameters(x);
  Array<double, 1> res(p.residual());
  BOOST_CHECK_EQUAL(res.rows(), p.residual_size());
  // At the a priori the a priori part of the residual is zero, and the
  // radiance part is -1% over the 2% uncertainty
  BOOST_CHECK_SMALL(max(abs(res(Range(rad.rows(), res.rows() - 1)))), 1e-8);
  Array<double, 1> half(rad.shape());
  half = -0.5;
  Array<double, 1> res_rad(res(Range(0, rad.rows() - 1)));
  BOOST_CHECK_MATRIX_CLOSE_TOL(res_rad, half, 1e-6);
  Array<double, 2> jac(p.jacobian());
  BOOST_CHECK_EQUAL(jac.rows(), p.residual_size());
  BOOST_CHECK_EQUAL(jac.cols(), n);
  REFRACTOR_CHECK_SNAPSHOT_TOL("residual", res, 1e-8);
  // Only the columns that matter
  Array<double, 1> colmax(n);
  for(int j = 0; j < n; ++j)
    colmax(j) = max(abs(jac(Range::all(), j)));
  REFRACTOR_CHECK_SNAPSHOT_TOL("jacobian_column_max", colmax, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

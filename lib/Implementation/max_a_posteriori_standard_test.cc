#include "max_a_posteriori_standard.h"
#include "nlls_max_a_posteriori.h"
#include "model_measure_test_double.h"
#include "unit_test_support.h"
#include "derivative_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A1. MaxAPosterioriStandard (and the
// MaxAPosteriori quantities built on ModelMeasureStandard) had no test.

namespace {
// The problem of model_measure_standard_test.cc's first case: a state of
// 2, 3 measurements, y = A x + b (+ q x(0)^2 when Nonlinear).
//   A = [1 2; 0 1; 3 -1], b = [0.5 -1 2], x = [1 2] gives M = [5.5 1 3]
//   S = [5 1.5 2], uncertainty [0.5 1 2]
//   Xa = [0.5 1.5], Sa = [4 2; 2 5], whose Cholesky factor is
//   L = [2 0; 1 2], L^-1 = [0.5 0; -0.25 0.5]
class MaxAPosterioriStandardFixture : public GlobalFixture {
public:
  MaxAPosterioriStandardFixture()
    : sv(boost::make_shared<StateVector>()),
      state(boost::make_shared<TestModelState>(2)),
      a(3, 2), b(3), q(3), wn(3), y(3), unc(3), c(3, 2), x(2), xa(2),
      sa(2, 2)
  {
    sv->add_observer(*state);
    a = 1, 2,
        0, 1,
        3, -1;
    b = 0.5, -1, 2;
    q = 0;
    wn = 1000, 1001, 1002;
    y = 5, 1.5, 2;
    unc = 0.5, 1, 2;
    c = 0.1, 0,
        0, 0.2,
        0.3, 0.4;
    x = 1, 2;
    xa = 0.5, 1.5;
    sa = 4, 2,
         2, 5;
  }
  boost::shared_ptr<MaxAPosterioriStandard>
  map(bool Nonlinear = false, bool Measurement_depends_on_state = false)
  {
    Array<double, 1> qv(q.copy());
    if(Nonlinear)
      qv = 0.3, -0.2, 0.5;
    auto fm = boost::make_shared<TestLinearForwardModel>(state, a, b, qv, wn);
    boost::shared_ptr<TestObservation> obs;
    if(Measurement_depends_on_state)
      obs = boost::make_shared<TestObservation>
        (y, unc, wn, Unit("W / cm^2 / sr / cm^-1"), state, c);
    else
      obs = boost::make_shared<TestObservation>(y, unc, wn);
    return boost::make_shared<MaxAPosterioriStandard>(fm, obs, sv, xa, sa);
  }
  boost::shared_ptr<StateVector> sv;
  boost::shared_ptr<TestModelState> state;
  Array<double, 2> a;
  Array<double, 1> b, q, wn, y, unc;
  Array<double, 2> c;
  Array<double, 1> x, xa;
  Array<double, 2> sa;
};

}

BOOST_FIXTURE_TEST_SUITE(max_a_posteriori_standard, MaxAPosterioriStandardFixture)

// Origin: FT3(d); F0 step 9, bug 59. Before the parameters are set
// once, the functions that use them aborted on the empty X (Debug) or
// read past it; they throw.
BOOST_AUTO_TEST_CASE(before_parameters_set)
{
  auto m = map();
  BOOST_CHECK_THROW(m->parameter_a_priori_diff(), Exception);
  BOOST_CHECK_THROW(m->cov_weighted_parameter_a_priori_diff(), Exception);
  BOOST_CHECK_THROW(m->model_measure_diff_aug(), Exception);
  BOOST_CHECK_THROW(m->weighted_model_measure_diff_aug(), Exception);
  BOOST_CHECK_THROW(m->weighted_jacobian_aug(), Exception);
  BOOST_CHECK_THROW(m->a_posteriori_covariance(), Exception);
  BOOST_CHECK_THROW(m->averaging_kernel(), Exception);
  BOOST_CHECK_THROW(m->param_a_posteriori_uncertainty(), Exception);
  // A priori quantities don't need them
  BOOST_CHECK_EQUAL(m->param_a_priori_uncertainty().rows(), 2);
  m->parameters(x);
  BOOST_CHECK_EQUAL(m->parameter_a_priori_diff().rows(), 2);
}

// Origin: FT4 (triage A); F0 step 9, bug 112. With a measurement that
// depends on the state, the averaging kernel and
// uncert_weighted_jac_inner_product() used the model's Jacobian K alone
// while the a posteriori covariance used the residual's, K - K_meas. The
// expected kernel is computed with numpy from the matrices above, and is
// I - S_post Sa^-1 as for a constant measurement.
BOOST_AUTO_TEST_CASE(averaging_kernel_measurement_depends_on_state)
{
  auto m = map(false, true);
  m->parameters(x);
  Array<double, 2> ak(2, 2);
  ak = 0.8890144446871991, 0.06634957360773422,
       0.04633725282321458, 0.962213873060103;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->averaging_kernel(), ak, 1e-10);
  firstIndex i1; secondIndex i2; thirdIndex i3;
  Array<double, 2> sainv(2, 2);
  sainv = 0.3125, -0.125,
          -0.125, 0.25;
  Array<double, 2> spost = m->a_posteriori_covariance();
  Array<double, 2> expect(2, 2);
  expect = -sum(spost(i1, i3) * sainv(i3, i2), i3);
  expect(0, 0) += 1;
  expect(1, 1) += 1;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->averaging_kernel(), expect, 1e-12);
  // The inner product is that of uncert_weighted_jacobian() by itself.
  Array<double, 2> w = m->uncert_weighted_jacobian();
  Array<double, 2> wtw(2, 2);
  wtw = sum(w(i3, i1) * w(i3, i2), i3);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->uncert_weighted_jac_inner_product(), wtw,
                               1e-12);
}

BOOST_AUTO_TEST_SUITE_END()

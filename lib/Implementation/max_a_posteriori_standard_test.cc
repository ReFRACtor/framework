#include "max_a_posteriori_standard.h"
#include "nlls_max_a_posteriori.h"
#include "model_measure_test_double.h"
#include "derivative_test_support.h"
#include "unit_test_support.h"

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

// Finite difference of the NLLS residual, central, step H.
Array<double, 2> residual_fd(NLLSMaxAPosteriori& P, const Array<double, 1>& X,
                             double H)
{
  int n = X.rows();
  Array<double, 2> fd(P.residual_size(), n);
  for(int j = 0; j < n; ++j) {
    Array<double, 1> xp(X.copy()), xm(X.copy());
    xp(j) += H;
    xm(j) -= H;
    P.parameters(xp);
    Array<double, 1> rp = P.residual();
    P.parameters(xm);
    Array<double, 1> rm = P.residual();
    fd(Range::all(), j) = (rp - rm) / (2 * H);
  }
  P.parameters(X);
  return fd;
}
}

BOOST_FIXTURE_TEST_SUITE(max_a_posteriori_standard, MaxAPosterioriStandardFixture)

BOOST_AUTO_TEST_CASE(a_priori)
{
  auto m = map();
  BOOST_CHECK_MATRIX_CLOSE(m->a_priori_params(), xa);
  BOOST_CHECK_MATRIX_CLOSE(m->a_priori_cov(), sa);
  Array<double, 2> l(2, 2), linv(2, 2);
  l = 2, 0,
      1, 2;
  linv = 0.5, 0,
         -0.25, 0.5;
  BOOST_CHECK_MATRIX_CLOSE(m->a_priori_cov_chol(), l);
  BOOST_CHECK_MATRIX_CLOSE(m->a_priori_cov_chol_inv(), linv);
  Array<double, 1> unc_expect(2);
  unc_expect = 2, sqrt(5.0);
  BOOST_CHECK_MATRIX_CLOSE(m->param_a_priori_uncertainty(), unc_expect);
  BOOST_CHECK_EQUAL(m->print_to_string(), "MaxAPosterioriStandard");
}

BOOST_AUTO_TEST_CASE(hand_computed)
{
  auto m = map();
  m->parameters(x);
  Array<double, 1> d(2);
  d = 0.5, 0.5;
  BOOST_CHECK_MATRIX_CLOSE(m->parameter_a_priori_diff(), d);
  // L^-1 (x - xa)
  d = 0.25, 0.125;
  BOOST_CHECK_MATRIX_CLOSE(m->cov_weighted_parameter_a_priori_diff(), d);
  Array<double, 1> aug(5);
  aug = 0.5, -0.5, 1, 0.5, 0.5;
  BOOST_CHECK_MATRIX_CLOSE(m->model_measure_diff_aug(), aug);
  aug = 1, -0.5, 0.5, 0.25, 0.125;
  BOOST_CHECK_MATRIX_CLOSE(m->weighted_model_measure_diff_aug(), aug);
  Array<double, 2> jaug(5, 2);
  jaug = 2, 4,
         0, 1,
         1.5, -0.5,
         0.5, 0,
         -0.25, 0.5;
  BOOST_CHECK_MATRIX_CLOSE(m->weighted_jacobian_aug(), jaug);
  // (K^T Se^-1 K + Sa^-1)^-1 = [17.5 -7.125; -7.125 6.5625] / 64.078125
  Array<double, 2> spost(2, 2);
  spost = 17.5, -7.125,
          -7.125, 6.5625;
  spost /= 64.078125;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->a_posteriori_covariance(), spost, 1e-12);
  Array<double, 2> ak(2, 2);
  ak = 0.9007559131919046, 0.06193611314313624,
       0.0475493782004389, 0.960497439648866;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->averaging_kernel(), ak, 1e-12);
  Array<double, 1> post_unc(2);
  post_unc = 0.522593648015464, 0.3200219451143804;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->param_a_posteriori_uncertainty(), post_unc,
                               1e-12);
}

BOOST_AUTO_TEST_CASE(nlls_residual_and_jacobian)
{
  // NLLSMaxAPosteriori, the way a solver sees the problem: its residual
  // is weighted_model_measure_diff_aug, its Jacobian
  // weighted_jacobian_aug, and that is the derivative of the residual.
  auto m = map(true);
  NLLSMaxAPosteriori p(m);
  BOOST_CHECK_EQUAL(p.expected_parameter_size(), 2);
  p.parameters(x);
  BOOST_CHECK_EQUAL(p.residual_size(), 5);
  BOOST_CHECK_MATRIX_CLOSE(p.residual(), m->weighted_model_measure_diff_aug());
  BOOST_CHECK_MATRIX_CLOSE(p.jacobian(), m->weighted_jacobian_aug());
  check_jacobian(p.jacobian(), residual_fd(p, x, 1e-6), 1e-7, 1e-9,
                 "NLLSMaxAPosteriori jacobian");
  // The quadratic term is there: the Jacobian isn't A / unc.
  BOOST_CHECK(abs(p.jacobian()(0, 0) - 2.0) > 0.1);
  // Cost is half the squared residual norm.
  Array<double, 1> r = p.residual();
  BOOST_CHECK_CLOSE(p.cost(), 0.5 * sum(r * r), 1e-10);
}

BOOST_AUTO_TEST_CASE(measurement_depends_on_state)
{
  auto m = map(true, true);
  NLLSMaxAPosteriori p(m);
  p.parameters(x);
  check_jacobian(p.jacobian(), residual_fd(p, x, 1e-6), 1e-7, 1e-9,
                 "NLLSMaxAPosteriori jacobian, measurement depends on state");
}

BOOST_AUTO_TEST_CASE(a_posteriori_measurement_depends_on_state)
{
  // With a measurement that depends on the state, the residual's
  // Jacobian is K - K_meas. Computed with numpy from the matrices above.
  auto m = map(false, true);
  m->parameters(x);
  Array<double, 2> spost(2, 2);
  spost = 0.3112430740357373, -0.10977675741306496,
          -0.10977675741306502, 0.09625612905305457;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->a_posteriori_covariance(), spost, 1e-12);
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

BOOST_AUTO_TEST_CASE(averaging_kernel_identity)
{
  auto m = map(true);
  m->parameters(x);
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
}

BOOST_AUTO_TEST_CASE(errors)
{
  auto fm = boost::make_shared<TestLinearForwardModel>(state, a, b, q, wn);
  auto obs = boost::make_shared<TestObservation>(y, unc, wn);
  Array<double, 1> xa3(3);
  xa3 = 1;
  Array<double, 2> sa3(3, 3);
  sa3 = 0;
  sa3(0, 0) = sa3(1, 1) = sa3(2, 2) = 1;
  // A priori of 3 for a state vector of 2.
  BOOST_CHECK_THROW(MaxAPosterioriStandard(fm, obs, sv, xa3, sa3), Exception);
  // Covariance not matching.
  BOOST_CHECK_THROW(MaxAPosterioriStandard(fm, obs, sv, xa, sa3), Exception);
  Array<double, 2> sa_ns(2, 3);
  sa_ns = 1;
  BOOST_CHECK_THROW(MaxAPosterioriStandard(fm, obs, sv, xa, sa_ns), Exception);
  Array<double, 1> empty;
  Array<double, 2> empty2;
  BOOST_CHECK_THROW(MaxAPosterioriStandard(fm, obs, sv, empty, empty2),
                    Exception);
  // The vector form checks the same.
  std::vector<boost::shared_ptr<ForwardModel> > fmv = {fm};
  std::vector<boost::shared_ptr<Observation> > obsv = {obs};
  BOOST_CHECK_THROW(MaxAPosterioriStandard(fmv, obsv, sv, xa3, sa3),
                    Exception);
  MaxAPosterioriStandard m(fmv, obsv, sv, xa, sa);
  m.parameters(x);
  Array<double, 1> mexpect(3);
  mexpect = 5.5, 1, 3;
  BOOST_CHECK_MATRIX_CLOSE(m.model(), mexpect);
}

BOOST_AUTO_TEST_SUITE_END()

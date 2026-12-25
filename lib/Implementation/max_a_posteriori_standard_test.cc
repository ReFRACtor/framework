#include "max_a_posteriori_standard.h"
#include "nlls_max_a_posteriori.h"
#include "model_measure_test_double.h"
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

BOOST_AUTO_TEST_SUITE_END()

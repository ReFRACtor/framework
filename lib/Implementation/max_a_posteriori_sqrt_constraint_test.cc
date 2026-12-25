#include "max_a_posteriori_sqrt_constraint.h"
#include "nlls_max_a_posteriori.h"
#include "state_mapping_basis_matrix.h"
#include "state_mapping_linear.h"
#include "model_measure_test_double.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A1. MaxAPosterioriSqrtConstraint is the one
// solver-side object refractor-muses uses
// (refractor/muses/cost_function.py: built from lists of forward models
// and observations, the forward model state vector, a constraint vector
// and sqrt constraint on the retrieval grid, and a StateMapping, then
// wrapped in NLLSMaxAPosteriori; it reads parameters, residual,
// jacobian, model, jacobian_fm, model_measure_diff_jacobian_fm and uses
// get_state/set_state). These tests use it the same way, on a problem
// small enough to check by hand. Expected values computed with numpy
// from the matrices below.

namespace {
// Forward model state x of 3 on the forward model grid, retrieval
// vector z of 2, x = B z with the basis matrix
//   B = [1 0; 1 1; 0 2].
// One forward model of 4 values y = A x + b, with
//   A = [1 2 0.5; 0 1 -1; 3 -1 2; 1 1 1], b = [0.5 -1 2 0];
// the measurement Y + C x (C nonzero only when it depends on the state)
//   Y = [5 1.5 2 3], uncertainty [0.5 1 2 1],
//   C = [0.1 0 0; 0 0.2 0; 0.3 0.4 0; 0 0 0.5].
// Constraint vector za = [0.5 0.25], sqrt constraint S = [2 1; 0 3]
// (not symmetric, so its transpose would give other numbers).
// At z = [1 0.5]: x = [1 1.5 1], M = [5 -0.5 5.5 3.5].
class SqrtConstraintFixture : public GlobalFixture {
public:
  SqrtConstraintFixture()
    : sv(boost::make_shared<StateVector>()),
      state(boost::make_shared<TestModelState>(3)),
      a(4, 3), b(4), q(4), wn(4), y(4), unc(4), c(4, 3), bm(3, 2), z(2),
      za(2), s(2, 2)
  {
    sv->add_observer(*state);
    a = 1, 2, 0.5,
        0, 1, -1,
        3, -1, 2,
        1, 1, 1;
    b = 0.5, -1, 2, 0;
    q = 0;
    wn = 1000, 1001, 1002, 1003;
    y = 5, 1.5, 2, 3;
    unc = 0.5, 1, 2, 1;
    c = 0.1, 0, 0,
        0, 0.2, 0,
        0.3, 0.4, 0,
        0, 0, 0.5;
    bm = 1, 0,
         1, 1,
         0, 2;
    z = 1, 0.5;
    za = 0.5, 0.25;
    s = 2, 1,
        0, 3;
    fm = boost::make_shared<TestLinearForwardModel>(state, a, b, q, wn);
    obs = boost::make_shared<TestObservation>
      (y, unc, wn, Unit("W / cm^2 / sr / cm^-1"), state, c);
  }
  boost::shared_ptr<MaxAPosterioriSqrtConstraint> map()
  {
    std::vector<boost::shared_ptr<ForwardModel> > fml = {fm};
    std::vector<boost::shared_ptr<Observation> > obsl = {obs};
    return boost::make_shared<MaxAPosterioriSqrtConstraint>
      (fml, obsl, sv, za, s, boost::make_shared<StateMappingBasisMatrix>(bm));
  }
  boost::shared_ptr<StateVector> sv;
  boost::shared_ptr<TestModelState> state;
  Array<double, 2> a;
  Array<double, 1> b, q, wn, y, unc;
  Array<double, 2> c, bm;
  Array<double, 1> z, za;
  Array<double, 2> s;
  boost::shared_ptr<TestLinearForwardModel> fm;
  boost::shared_ptr<TestObservation> obs;
};

class CountUpdate : public Observer<MaxAPosterioriSqrtConstraint> {
public:
  virtual void notify_update(const MaxAPosterioriSqrtConstraint&)
  { ++n; }
  int n = 0;
};
}

BOOST_FIXTURE_TEST_SUITE(max_a_posteriori_sqrt_constraint, SqrtConstraintFixture)

// Origin: FT4 (triage A); F0 step 9, bug 113. set_state (refractor-muses'
// CostFunction.set_state) left the measurement error covariance Se empty,
// since measurement_eval returned once the measurement was set, so the
// residual divided by an empty array (a Debug abort on the Blitz shape
// check; script/bug_hunt/sqrt_constraint_set_state_probe.cc).
BOOST_AUTO_TEST_CASE(set_state_measurement_error_cov)
{
  auto m = map();
  m->parameters(z);
  Array<double, 1> se = m->measurement_error_cov();
  bool is_const;
  Array<double, 1> mv, msv;
  Array<double, 2> kv, mjv, kxv, mjxv;
  m->get_state(is_const, mv, kv, msv, mjv, kxv, mjxv);
  auto m2 = map();
  m2->parameters(z);
  m2->set_state(is_const, mv, kv, msv, mjv, kxv, mjxv);
  BOOST_CHECK_EQUAL(m2->measurement_error_cov().rows(), se.rows());
  BOOST_CHECK_MATRIX_CLOSE(m2->measurement_error_cov(), se);
  BOOST_CHECK_MATRIX_CLOSE(m2->uncert_weighted_model_measure_diff(),
                           m->uncert_weighted_model_measure_diff());
  BOOST_CHECK_MATRIX_CLOSE(m2->measurement(), msv);
}

// Origin: the review of maintain_1.12 (V9), bug 226: with observations that
// have no uncertainty the first measurement() worked and every later one
// threw "The observations' uncertainty has size 0, the measurement 4".
BOOST_AUTO_TEST_CASE(observation_without_uncertainty)
{
  obs = boost::make_shared<TestObservation>(y, Array<double, 1>(), wn);
  auto m = map();
  m->parameters(z);
  for(int i = 0; i < 2; ++i) {
    BOOST_CHECK_MATRIX_CLOSE(m->measurement(), y);
    BOOST_CHECK_EQUAL(m->measurement_size(), 4);
    BOOST_CHECK_EQUAL(m->measurement_error_cov().rows(), 0);
  }
}

BOOST_AUTO_TEST_SUITE_END()

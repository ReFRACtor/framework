#include "max_a_posteriori_sqrt_constraint.h"
#include "nlls_max_a_posteriori.h"
#include "state_mapping_basis_matrix.h"
#include "state_mapping_linear.h"
#include "model_measure_test_double.h"
#include "derivative_test_support.h"
#include "expected_failure_support.h"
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

BOOST_AUTO_TEST_CASE(basis_matrix_mapping)
{
  auto m = map();
  NLLSMaxAPosteriori p(m);
  BOOST_CHECK_EQUAL(m->expected_parameter_size(), 2);
  BOOST_CHECK_EQUAL(p.expected_parameter_size(), 2);
  BOOST_CHECK_EQUAL(m->mapping()->name(), "basis matrix");
  BOOST_CHECK_EQUAL(m->print_to_string(), "MaxAPosterioriSqrtConstraint");
  CountUpdate cnt;
  m->add_observer(cnt);
  p.parameters(z);
  BOOST_CHECK_EQUAL(cnt.n, 1);
  // The same parameters again aren't an update.
  p.parameters(z);
  BOOST_CHECK_EQUAL(cnt.n, 1);
  BOOST_CHECK_MATRIX_CLOSE(p.parameters(), z);
  BOOST_CHECK_MATRIX_CLOSE(m->parameters(), z);
  // The forward model state vector gets B z.
  Array<double, 1> xexpect(3);
  xexpect = 1, 1.5, 1;
  BOOST_CHECK_MATRIX_CLOSE(sv->state(), xexpect);
  Array<double, 1> mexpect(4);
  mexpect = 5, -0.5, 5.5, 3.5;
  BOOST_CHECK_MATRIX_CLOSE(m->model(), mexpect);
  // K_x on the forward model grid, K = K_x B on the retrieval grid.
  BOOST_CHECK_MATRIX_CLOSE(m->jacobian_fm(), a);
  Array<double, 2> kexpect(4, 2);
  kexpect = 3, 3,
            1, -1,
            2, 3,
            2, 3;
  BOOST_CHECK_MATRIX_CLOSE(m->jacobian(), kexpect);
  BOOST_CHECK_MATRIX_CLOSE(m->measurement_jacobian_fm(), c);
  firstIndex i1; secondIndex i2; thirdIndex i3;
  Array<double, 2> cb(4, 2);
  cb = sum(c(i1, i3) * bm(i3, i2), i3);
  BOOST_CHECK_MATRIX_CLOSE(m->measurement_jacobian(), cb);
  BOOST_CHECK_MATRIX_CLOSE(m->model_measure_diff_jacobian_fm(),
                           (Array<double, 2>(a - c)));
  BOOST_CHECK_MATRIX_CLOSE(m->model_measure_diff_jacobian(),
                           (Array<double, 2>(kexpect - cb)));
  Array<double, 1> rexpect(6);
  rexpect = -0.2, -2.3, 1.3, 0, 1.25, 0.75;
  BOOST_CHECK_MATRIX_CLOSE_TOL(p.residual(), rexpect, 1e-12);
  Array<double, 2> jexpect(6, 2);
  jexpect(Range(0, 3), Range::all()) = (kexpect(i1, i2) - cb(i1, i2)) /
    unc(i1);
  jexpect(Range(4, 5), Range::all()) = s;
  BOOST_CHECK_MATRIX_CLOSE_TOL(p.jacobian(), jexpect, 1e-12);
  m->remove_observer(cnt);
}

BOOST_AUTO_TEST_CASE(a_priori_and_a_posteriori)
{
  auto m = map();
  m->parameters(z);
  BOOST_CHECK_MATRIX_CLOSE(m->a_priori_params(), za);
  // a_priori_cov_chol_inv is the sqrt constraint itself, so the a
  // priori term of the cost is |S (z - za)|^2 and Sa = (S^T S)^-1.
  BOOST_CHECK_MATRIX_CLOSE(m->a_priori_cov_chol_inv(), s);
  Array<double, 2> sinv(2, 2), saexpect(2, 2);
  sinv = 0.5, -1.0 / 6,
         0, 1.0 / 3;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->a_priori_cov_chol(), sinv, 1e-12);
  saexpect = 0.2777777777777778, -0.05555555555555555,
             -0.05555555555555555, 0.1111111111111111;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->a_priori_cov(), saexpect, 1e-12);
  Array<double, 2> spost(2, 2);
  spost = 0.08659940611030284, -0.06631464027098948,
          -0.06631464027098948, 0.06960307057077371;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->a_posteriori_covariance(), spost, 1e-12);
  Array<double, 1> unc_post(2);
  unc_post = sqrt(spost(0, 0)), sqrt(spost(1, 1));
  BOOST_CHECK_MATRIX_CLOSE_TOL(m->param_a_posteriori_uncertainty(), unc_post,
                               1e-12);
}

BOOST_AUTO_TEST_CASE(jacobian_against_finite_difference)
{
  // A quadratic term, so the derivative isn't just the matrix.
  fm->q = 0.3, -0.2, 0.5, 0.1;
  auto m = map();
  NLLSMaxAPosteriori p(m);
  p.parameters(z);
  Array<double, 2> jac = p.jacobian();
  Array<double, 2> fd(jac.shape());
  double h = 1e-6;
  for(int j = 0; j < z.rows(); ++j) {
    Array<double, 1> zp(z.copy()), zm(z.copy());
    zp(j) += h;
    zm(j) -= h;
    p.parameters(zp);
    Array<double, 1> rp = p.residual();
    p.parameters(zm);
    Array<double, 1> rm = p.residual();
    fd(Range::all(), j) = (rp - rm) / (2 * h);
  }
  check_jacobian(jac, fd, 1e-7, 1e-9, "MaxAPosterioriSqrtConstraint residual");
  // And jacobian_fm against a finite difference of the model in x.
  p.parameters(z);
  Array<double, 2> kx = m->jacobian_fm();
  Array<double, 2> kfd(kx.shape());
  for(int j = 0; j < 3; ++j) {
    Array<double, 1> xp(3), xm(3);
    xp = sv->state();
    xm = sv->state();
    xp(j) += h;
    xm(j) -= h;
    sv->update_state(xp);
    Array<double, 1> mp = fm->radiance(0, true).spectral_range().data();
    sv->update_state(xm);
    Array<double, 1> mm = fm->radiance(0, true).spectral_range().data();
    kfd(Range::all(), j) = (mp - mm) / (2 * h);
  }
  check_jacobian(kx, kfd, 1e-7, 1e-9, "MaxAPosterioriSqrtConstraint jacobian_fm");
}

BOOST_AUTO_TEST_CASE(linear_mapping)
{
  // The default mapping: retrieval grid is the forward model grid.
  auto mstate = boost::make_shared<TestModelState>(2);
  auto sv2 = boost::make_shared<StateVector>();
  sv2->add_observer(*mstate);
  Array<double, 2> a2(2, 2);
  a2 = 1, 2,
       3, 4;
  Array<double, 1> b2(2), q2(2), wn2(2), y2(2), unc2(2);
  b2 = 0;
  q2 = 0;
  wn2 = 1, 2;
  y2 = 1, 1;
  unc2 = 1, 1;
  auto fm2 = boost::make_shared<TestLinearForwardModel>(mstate, a2, b2, q2,
                                                        wn2);
  auto obs2 = boost::make_shared<TestObservation>(y2, unc2, wn2);
  MaxAPosterioriSqrtConstraint m(fm2, obs2, sv2, za, s);
  BOOST_CHECK_EQUAL(m.mapping()->name(), "linear");
  m.parameters(z);
  BOOST_CHECK_MATRIX_CLOSE(sv2->state(), z);
  BOOST_CHECK_MATRIX_CLOSE(m.jacobian(), a2);
  BOOST_CHECK_MATRIX_CLOSE(m.jacobian_fm(), a2);
  // A measurement with no Jacobian: model - measurement has the model's.
  BOOST_CHECK_MATRIX_CLOSE(m.model_measure_diff_jacobian_fm(), a2);
  BOOST_CHECK_EQUAL(m.measurement_jacobian_fm().size(), 0);
}

BOOST_AUTO_TEST_CASE(errors)
{
  std::vector<boost::shared_ptr<ForwardModel> > fml = {fm};
  std::vector<boost::shared_ptr<Observation> > obsl = {obs};
  auto mp = boost::make_shared<StateMappingBasisMatrix>(bm);
  Array<double, 1> empty;
  Array<double, 2> s23(2, 3), s33(3, 3);
  s23 = 1;
  s33 = 0;
  s33(0, 0) = s33(1, 1) = s33(2, 2) = 1;
  Array<double, 1> za3(3);
  za3 = 0;
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fml, obsl, sv, empty, s, mp),
                    Exception);
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fml, obsl, sv, za, s23, mp),
                    Exception);
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fml, obsl, sv, za, s33, mp),
                    Exception);
  // The constraint is on the retrieval grid, 2, not the forward model
  // grid, 3.
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fml, obsl, sv, za3, s33, mp),
                    Exception);
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fm, obs, sv, empty, s, mp),
                    Exception);
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fm, obs, sv, za, s23, mp),
                    Exception);
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fm, obs, sv, za, s33, mp),
                    Exception);
  BOOST_CHECK_THROW(MaxAPosterioriSqrtConstraint(fm, obs, sv, za3, s33, mp),
                    Exception);
  // Wrong number of parameters.
  auto m = map();
  Array<double, 1> z3(3);
  z3 = 1;
  BOOST_CHECK_THROW(m->parameters(z3), Exception);
}

BOOST_AUTO_TEST_CASE(get_state_set_state)
{
  // refractor-muses' CostFunction.get_state/set_state: run the forward
  // model once, save the state, and give it to a second object at the
  // same parameters, which then needs no forward model run.
  auto m = map();
  NLLSMaxAPosteriori p(m);
  p.parameters(z);
  Array<double, 1> r = p.residual();
  Array<double, 2> j = p.jacobian();
  Array<double, 2> kfm = m->jacobian_fm();
  Array<double, 2> dkfm = m->model_measure_diff_jacobian_fm();
  bool is_const;
  Array<double, 1> mv, msv;
  Array<double, 2> kv, mjv, kxv, mjxv;
  m->get_state(is_const, mv, kv, msv, mjv, kxv, mjxv);
  BOOST_CHECK(!is_const);
  BOOST_CHECK_MATRIX_CLOSE(mv, m->model());
  BOOST_CHECK_MATRIX_CLOSE(kv, m->jacobian());
  BOOST_CHECK_MATRIX_CLOSE(kxv, a);
  BOOST_CHECK_MATRIX_CLOSE(mjxv, c);
  int ncall = fm->ncall;

  auto m2 = map();
  NLLSMaxAPosteriori p2(m2);
  p2.parameters(z);
  m2->set_state(is_const, mv, kv, msv, mjv, kxv, mjxv);
  BOOST_CHECK_MATRIX_CLOSE(m2->model(), mv);
  BOOST_CHECK_MATRIX_CLOSE(m2->jacobian_fm(), kfm);
  BOOST_CHECK_MATRIX_CLOSE(m2->model_measure_diff_jacobian_fm(), dkfm);
  BOOST_CHECK_MATRIX_CLOSE(m2->measurement(), msv);
  BOOST_CHECK_EQUAL(fm->ncall, ncall);
}

// bug 113: set_state leaves the measurement error covariance Se
// empty (max_a_posteriori_sqrt_constraint.cc set_state sets msrmnt but
// not Se, and measurement_eval returns early once msrmnt is set), so
// after refractor-muses' CostFunction.set_state the residual divides by
// an empty array (uncert_weighted_model_measure_diff, res /= sqrt(Se)):
// a Debug build aborts on the Blitz shape check, an optimized build
// reads past the array. refractor-muses' docstring of get_state notes
// Se is lost but says nothing reads it; the residual does. The residual
// itself is left out here (it aborts); script/bug_hunt/
// sqrt_constraint_set_state_probe.cc shows it.
BOOST_AUTO_TEST_CASE(set_state_measurement_error_cov,
                     * boost::unit_test::expected_failures(1))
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
  check_expected_failures(1);
}

BOOST_AUTO_TEST_SUITE_END()

// The defaults of the optimization interfaces (CostFunc, CostFuncDiff,
// the problem states, solvers, ModelMeasure and friends), called
// through the base class or a small test double.
#include "cost_func.h"
#include "cost_func_diff.h"
#include "cost_func_state.h"
#include "cost_func_diff_state.h"
#include "problem_state.h"
#include "model_state.h"
#include "nlls_problem_state.h"
#include "nlls_problem.h"
#include "nlls_solver.h"
#include "cost_minimizer.h"
#include "iterative_solver.h"
#include "iterative_solver_der.h"
#include "max_a_posteriori.h"
#include "max_likelihood.h"
#include "model_measure.h"
#include "convergence_check.h"
#include "connor_convergence.h"
#include "bard_nlls_problem.h"
#include "bard_ml_problem.h"
#include "nlls_solver_gsl.h"
#include "cost_minimizer_gsl.h"
#include "max_a_posteriori_standard.h"
#include "model_measure_test_double.h"
#include "serialize_all_instances.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"
#include <limits>

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

Array<double, 1> vec(double A, double B)
{
  Array<double, 1> r(2);
  r = A, B;
  return r;
}

// cost = (x0^2 + x1^2) / 2, gradient = x, two parameters.
class TestQuad : public CostFuncDiff {
public:
  TestQuad() = default;
  int expected_parameter_size() const override { return 2; }
  double cost() override
  {
    increment_num_cost_evaluations();
    return 0.5 * sum(X * X);
  }
  Array<double, 1> gradient() override
  {
    increment_num_der1_evaluations();
    return X.copy();
  }
  void set_message(message_t M) { mssg = M; }
  void set_counts(int C, int D)
  {
    set_num_cost_evaluations(C);
    set_num_der1_evaluations(D);
  }
};

class ExposedProblemState : public ProblemState {
public:
  void fill(double A, double B) { X.reference(vec(A, B)); }
};

// Make the protected arrays of the states reachable.
class TestCostFuncDiffState : public CostFuncDiffState {
public:
  void fill()
  {
    X.reference(vec(1.0, 2.0));
    C.reference(vec(3.0, 4.0));
    G.reference(vec(5.0, 6.0));
  }
  Array<double, 1> c() const { return C; }
  Array<double, 1> g() const { return G; }
};

class ExposedModelState : public ModelState {
public:
  void fill()
  {
    X.reference(vec(1.0, 2.0));
    M.reference(vec(3.0, 4.0));
    K.resize(2, 2);
    K = 1.0, 2.0, 3.0, 4.0;
  }
  Array<double, 1> m() const { return M; }
  Array<double, 2> k() const { return K; }
};

class ExposedNLLSProblemState : public NLLSProblemState {
public:
  void fill()
  {
    X.reference(vec(1.0, 2.0));
    R.reference(vec(3.0, 4.0));
    J.resize(2, 2);
    J = 1.0, 2.0, 3.0, 4.0;
  }
  Array<double, 1> r() const { return R; }
  Array<double, 2> j() const { return J; }
};

// An IterativeSolver whose status can be set.
class TestSolver : public IterativeSolver {
public:
  TestSolver() = default;
  void solve() override {}
  void set_status(status_t S) { stat = S; }
};

boost::shared_ptr<BardNLLSProblem> bard()
{
  auto r = boost::make_shared<BardNLLSProblem>();
  Array<double, 1> x(3);
  x = 1.0, 1.5, 2.0;
  r->parameters(x);
  return r;
}
// A ModelMeasure whose measurement has a Jacobian of its own (empty
// here), so the Jacobian of the difference is checked for size
class VariableMeasurement : public BardMLProblem {
public:
  VariableMeasurement(const Array<double, 1>& Meas,
                      const Array<double, 1>& Uncer)
    : BardMLProblem(Meas, Uncer)
  {
    msrmnt_is_const = false;
  }
};
}

BOOST_FIXTURE_TEST_SUITE(cost_func, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(problem_state)
{
  ExposedProblemState p;
  BOOST_CHECK_EQUAL(base_print<ProblemState>(p), "ProblemState");
  BOOST_CHECK_EQUAL(p.ProblemState::expected_parameter_size(), -1);
  p.fill(1.0, 2.0);
  ExposedProblemState q;
  q.set(p);
  BOOST_CHECK_MATRIX_CLOSE_TOL(q.parameters(), vec(1.0, 2.0), 1e-12);
  // set keeps a copy
  p.fill(7.0, 8.0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(q.parameters(), vec(1.0, 2.0), 1e-12);
  q.clear();
  BOOST_CHECK_EQUAL(q.parameter_size(), 0);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(cost_func_states)
{
  TestCostFuncDiffState s;
  s.fill();
  BOOST_CHECK_EQUAL(base_print<CostFuncState>(s), "CostFuncState");
  BOOST_CHECK_EQUAL(base_print<CostFuncDiffState>(s), "CostFuncDiffState");
  TestCostFuncDiffState t;
  t.set(s);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.parameters(), vec(1.0, 2.0), 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.c(), vec(3.0, 4.0), 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.g(), vec(5.0, 6.0), 1e-12);
  // The copy constructors and set of the base classes
  CostFuncState cs(s);
  CostFuncDiffState ds(s);
  TestCostFuncDiffState u;
  u.CostFuncState::set(s);
  BOOST_CHECK_MATRIX_CLOSE_TOL(u.c(), vec(3.0, 4.0), 1e-12);
  BOOST_CHECK_EQUAL(u.g().rows(), 0);
  // The copy is deep
  s.fill();
  BOOST_CHECK(t.c().data() != s.c().data());
  t.clear();
  BOOST_CHECK_EQUAL(t.c().rows(), 0);
  BOOST_CHECK_EQUAL(t.g().rows(), 0);
  BOOST_CHECK_EQUAL(t.parameter_size(), 0);
  u.CostFuncState::clear();
  BOOST_CHECK_EQUAL(u.c().rows(), 0);
  // The class through the generic archive
  boost::shared_ptr<GenericObject> g = boost::make_shared<CostFuncDiffState>(s);
  boost::shared_ptr<CostFuncDiffState> r =
      boost::dynamic_pointer_cast<CostFuncDiffState>(
          serialize_read_binary(serialize_write_binary(g)));
  BOOST_REQUIRE(r);
  BOOST_CHECK_MATRIX_CLOSE_TOL(r->parameters(), vec(1.0, 2.0), 1e-12);
  boost::shared_ptr<GenericObject> g2 = boost::make_shared<CostFuncState>(s);
  boost::shared_ptr<CostFuncState> r2 =
      boost::dynamic_pointer_cast<CostFuncState>(
          serialize_read_binary(serialize_write_binary(g2)));
  BOOST_REQUIRE(r2);
  BOOST_CHECK_MATRIX_CLOSE_TOL(r2->parameters(), vec(1.0, 2.0), 1e-12);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(model_and_nlls_states)
{
  ExposedModelState m;
  m.fill();
  BOOST_CHECK_EQUAL(base_print<ModelState>(m), "ModelState");
  ExposedModelState m2;
  m2.set(m);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m2.m(), vec(3.0, 4.0), 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m2.k(), m.k(), 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m2.parameters(), vec(1.0, 2.0), 1e-12);
  ExposedNLLSProblemState n;
  n.fill();
  BOOST_CHECK_EQUAL(base_print<NLLSProblemState>(n), "NLLSProblemState");
  ExposedNLLSProblemState n2;
  n2.set(n);
  BOOST_CHECK_MATRIX_CLOSE_TOL(n2.r(), vec(3.0, 4.0), 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(n2.j(), n.j(), 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(n2.parameters(), vec(1.0, 2.0), 1e-12);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(cost_func_and_diff)
{
  TestQuad q;
  BOOST_CHECK_EQUAL(base_print<CostFunc>(q), "CostFunc");
  BOOST_CHECK_EQUAL(base_print<CostFuncDiff>(q), "CostFuncDiff");
  BOOST_CHECK_EQUAL(q.message_str(), "NONE");
  q.set_message(CostFunc::SOLVED);
  BOOST_CHECK_EQUAL(q.message_str(), "SOLVED");
  q.set_message(CostFunc::ERROR);
  BOOST_CHECK_EQUAL(q.message_str(), "ERROR");
  // Origin: F0's sanitizer run (2026-12-10), bug list row 212: a value
  // that isn't one of the enum's (an int from Python) reads as "NONE"
  q.set_message(static_cast<CostFunc::message_t>(99));
  BOOST_CHECK_EQUAL(q.message_str(), "NONE");
  BOOST_CHECK_EQUAL(q.gradient_size(), 2);
  // gradient_x, cost_gradient_x and cost_gradient
  Array<double, 1> g = q.gradient_x(vec(3.0, 4.0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(g, vec(3.0, 4.0), 1e-12);
  double c;
  Array<double, 1> gg;
  q.cost_gradient_x(vec(1.0, 2.0), c, gg);
  BOOST_CHECK_CLOSE(c, 2.5, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(gg, vec(1.0, 2.0), 1e-12);
  double c2;
  Array<double, 1> g2;
  q.cost_gradient(c2, g2);
  BOOST_CHECK_CLOSE(c2, 2.5, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(g2, vec(1.0, 2.0), 1e-12);
  // The counts
  q.set_counts(5, 7);
  BOOST_CHECK_EQUAL(q.num_cost_evaluations(), 5);
  BOOST_CHECK_EQUAL(q.num_der1_evaluations(), 7);
  q.CostFunc::zero_num_evaluations();
  BOOST_CHECK_EQUAL(q.num_cost_evaluations(), 0);
  BOOST_CHECK_EQUAL(q.num_der1_evaluations(), 7);
  q.set_counts(5, 7);
  q.zero_num_evaluations();
  BOOST_CHECK_EQUAL(q.num_cost_evaluations(), 0);
  BOOST_CHECK_EQUAL(q.num_der1_evaluations(), 0);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(nlls_problem_and_solvers)
{
  boost::shared_ptr<BardNLLSProblem> p = bard();
  BOOST_CHECK_EQUAL(base_print<NLLSProblem>(*p), "NLLSProblem");
  boost::shared_ptr<NLLSSolverGSL> s =
      boost::make_shared<NLLSSolverGSL>(p, 100);
  BOOST_CHECK_EQUAL(base_print<NLLSSolver>(*s), "NLLSSolver");
  BOOST_CHECK_EQUAL(base_print<IterativeSolverDer>(*s), "IterativeSolverDer");
  BOOST_CHECK_EQUAL(base_print<IterativeSolver>(*s), "IterativeSolver");
  BOOST_CHECK(s->NLLSSolver::problem() == p);
  check_add_remove_observer<IterativeSolver>(*s);
  boost::shared_ptr<CostMinimizerGSL> m =
      boost::make_shared<CostMinimizerGSL>(p, 100);
  BOOST_CHECK_EQUAL(base_print<CostMinimizer>(*m), "CostMinimizer");
  check_add_remove_observer<IterativeSolver>(*m);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(iterative_solver_status)
{
  TestSolver s;
  BOOST_CHECK_EQUAL(std::string(s.status_str()), "UNTRIED");
  s.set_status(IterativeSolver::SUCCESS);
  BOOST_CHECK_EQUAL(std::string(s.status_str()), "SUCCESS");
  s.set_status(IterativeSolver::CONTINUE);
  BOOST_CHECK_EQUAL(std::string(s.status_str()), "CONTINUE");
  s.set_status(IterativeSolver::STALLED);
  BOOST_CHECK_EQUAL(std::string(s.status_str()), "STALLED");
  s.set_status(IterativeSolver::ERROR);
  BOOST_CHECK_EQUAL(std::string(s.status_str()), "ERROR");
  s.set_status(static_cast<IterativeSolver::status_t>(99));
  BOOST_CHECK_EQUAL(std::string(s.status_str()), "UNKNOWN");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(model_measure_prints)
{
  Array<double, 1> meas(15), unc15(15);
  meas = 0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58, 0.73, 0.96,
  1.34, 2.10, 4.39;
  unc15 = 1.0;
  BardMLProblem ml(meas, unc15);
  BOOST_CHECK_EQUAL(base_print<MaxLikelihood>(ml), "MaxLikelihood");
  BOOST_CHECK_EQUAL(base_print<ModelMeasure>(ml), "ModelMeasure");
  auto state = boost::make_shared<TestModelState>(2);
  auto sv = boost::make_shared<StateVector>();
  sv->add_observer(*state);
  Array<double, 2> a(3, 2);
  a = 1, 2, 0, 1, 3, -1;
  Array<double, 1> b(3), q(3), wn(3), y(3), unc(3);
  b = 0.5, -1, 2;
  q = 0;
  wn = 1000, 1001, 1002;
  y = 5, 1.5, 2;
  unc = 0.5, 1, 2;
  auto fm = boost::make_shared<TestLinearForwardModel>(state, a, b, q, wn);
  auto obs = boost::make_shared<TestObservation>(y, unc, wn);
  Array<double, 2> sa(2, 2);
  sa = 4, 2, 2, 5;
  MaxAPosterioriStandard map(fm, obs, sv, vec(0.5, 1.5), sa);
  BOOST_CHECK_EQUAL(base_print<MaxAPosteriori>(map), "MaxAPosteriori");
  BOOST_CHECK_EQUAL(base_print<ModelMeasure>(map), "ModelMeasure");
  // The defaults of ForwardModel and Observation, through the doubles
  BOOST_CHECK_EQUAL(fm->ForwardModel::subobject_list().size(), 0u);
  BOOST_CHECK_EQUAL(base_print<Observation>(*obs), "Observation");
  check_add_remove_observer<Observation>(*obs);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(convergence_and_fit_statistic)
{
  ConnorConvergence c(fixture_object<ForwardModel>(lamb, "forward_model"), 2.0,
                      7, 2, 1.4);
  BOOST_CHECK_EQUAL(base_print<ConvergenceCheck>(c), "ConvergenceCheck");
  FitStatistic fs;
  Array<double, 1> r(3), m(3);
  r = 1.0, 2.0, 2.0;
  m = 3.0, 6.0, 9.0;
  BOOST_CHECK_CLOSE(fs.residual_abs_rms(r), 3.0 / sqrt(3.0), 1e-10);
  BOOST_CHECK_CLOSE(fs.residual_rel_rms(r, m), (3.0 / sqrt(3.0)) / 6.0, 1e-10);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(model_measure_checks)
{
  Array<double, 1> meas(15), unc15(15);
  meas = 0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58, 0.73, 0.96,
  1.34, 2.10, 4.39;
  unc15 = 1.0;
  BardMLProblem ml(meas, unc15);
  // The measurement and its covariance
  Array<double, 1> none(0), short_unc(14);
  short_unc = 1.0;
  CHECK_THROW_EXCEPTION_CONTAINS(ml.set_measurement(none, none),
                                 "The size of measurement data array is zero.");
  CHECK_THROW_EXCEPTION_CONTAINS(ml.set_measurement(meas, short_unc),
                                 "Measured data and the related diagonal error "
                                 "covariance matrix need to be the same size.");
  // The Jacobian of the model has the rows of the measurement and a
  // column for each parameter
  Array<double, 2> k_rows(14, ml.expected_parameter_size());
  k_rows = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      ml.assert_jacobian_correct(k_rows),
      "Model Jacobian and measurement error covariance matrix must have the "
      "same number of rows.");
  Array<double, 2> k_cols(15, ml.expected_parameter_size() + 1);
  k_cols = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(ml.assert_jacobian_correct(k_cols),
                                 "The number of model Jacobian columns must "
                                 "equal the number of parameters.");
  // A measurement with a Jacobian that doesn't match the model's
  VariableMeasurement v(meas, unc15);
  Array<double, 1> x(3);
  x = 1.0, 1.0, 1.0;
  v.parameters(x);
  CHECK_THROW_EXCEPTION_CONTAINS(
      v.model_measure_diff_jacobian(),
      "Model jacobian and measurement jacobian need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(
      v.uncert_weighted_jacobian(),
      "Model jacobian and measurement jacobian need to be the same size");
}

// The cached cost was kept for a change below a tolerance, and for a change
// to or from a NaN.
// Origin: review pass 1, I18
BOOST_AUTO_TEST_CASE(any_change_of_the_parameters)
{
  BardNLLSProblem p;
  Array<double, 1> x(3);
  x = 1, 1, 1;
  p.parameters(x);
  p.cost();
  p.parameters(x.copy());
  p.cost();
  BOOST_CHECK_EQUAL(p.num_residual_evaluations(), 1);
  x(1) = 1 + 1e-15;
  p.parameters(x);
  p.cost();
  BOOST_CHECK_EQUAL(p.parameters()(1), x(1));
  BOOST_CHECK_EQUAL(p.num_residual_evaluations(), 2);
  x(1) = std::numeric_limits<double>::quiet_NaN();
  p.parameters(x);
  BOOST_CHECK(std::isnan(p.parameters()(1)));
  x(1) = 1;
  p.parameters(x);
  BOOST_CHECK_EQUAL(p.parameters()(1), 1.0);
}

BOOST_AUTO_TEST_SUITE_END()

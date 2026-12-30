#include "connor_solver_map.h"
#include <cmath>
#include <limits>
#include "fe_disable_exception.h"
#include "chisq_convergence.h"
#include "connor_convergence.h"
#include "closed_loop_fixture.h"
#include "max_a_posteriori_standard.h"
#include "serialized_configuration_fixture.h"
#include "nlls_max_a_posteriori.h"
#include "max_a_posteriori.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Defined in connor_solver_map.cc (for the Lua interface)
boost::shared_ptr<IterativeSolver> connor_solver_map_create(
    const boost::shared_ptr<CostFunc>& NLLS_MAP,
    const boost::shared_ptr<ConvergenceCheck>& Convergence_check,
    int max_cost_function_calls, double Gamma_initial);

namespace {
// The nonlinear problem of connor_solver_test, with solution 1, 2, 3, 4, 5
// (as a MaxAPosteriori problem instead of a CostFunction).
class MapProblem : public MaxAPosteriori {
public:
  MapProblem(const Array<double, 1>& Msrmnt, const Array<double, 1>& Cov,
             const Array<double, 1>& Apriori,
             const Array<double, 2>& Apriori_cov)
    : ModelMeasure(Msrmnt, Cov), MaxAPosteriori(Apriori, Apriori_cov)
  {
  }
  int expected_parameter_size() const override { return 5; }
  /// The model gives this for one value, from evaluation number bad_from on
  double bad_value = 0;
  int bad_from = -1;
  int num_eval = 0;
  void model_eval() override
  {
    const Array<double, 1>& x = parameters();
    M.resize(10);
    M = x(0) * x(0), x(1) * x(1), x(2) * x(2), x(3) * x(3), x(4) * x(4),
    x(0) + x(1), x(1) + x(2), 2 * x(1) + x(3), 2 * x(3) - x(4), 2 * x(2) + x(3);
    if(bad_from >= 0 && num_eval++ >= bad_from)
      M(4) = bad_value;
  }
  void jacobian_eval() override
  {
    const Array<double, 1>& x = parameters();
    K.resize(10, 5);
    K = 0;
    for(int i = 0; i < 5; ++i)
      K(i, i) = 2 * x(i);
    K(5, 0) = 1;
    K(5, 1) = 1;
    K(6, 1) = 1;
    K(6, 2) = 1;
    K(7, 1) = 2;
    K(7, 3) = 1;
    K(8, 3) = 2;
    K(8, 4) = -1;
    K(9, 2) = 2;
    K(9, 3) = 1;
  }
};

boost::shared_ptr<NLLSMaxAPosteriori> make_problem(double Bad_value = 0,
                                                   int Bad_from = -1)
{
  Array<double, 1> msr(10), cov(10), apriori(5);
  Array<double, 2> apriori_cov(5, 5);
  msr = 1, 4, 9, 16, 25, 3, 5, 8, 3, 10;
  cov = 1e-6;
  apriori = 1, 2, 3, 4, 5;
  apriori_cov = 0;
  for(int i = 0; i < 5; ++i)
    apriori_cov(i, i) = 1;
  boost::shared_ptr<MapProblem> map =
      boost::make_shared<MapProblem>(msr, cov, apriori, apriori_cov);
  map->bad_value = Bad_value;
  map->bad_from = Bad_from;
  boost::shared_ptr<NLLSMaxAPosteriori> nlls =
      boost::make_shared<NLLSMaxAPosteriori>(map);
  Array<double, 1> x0(5);
  x0 = 2, 3, 4, 5, 6;
  nlls->parameters(x0);
  return nlls;
}
}

BOOST_FIXTURE_TEST_SUITE(connor_solver_map, GlobalFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(solve)
{
  boost::shared_ptr<NLLSMaxAPosteriori> nlls = make_problem();
  boost::shared_ptr<ConvergenceCheck> conv =
      boost::make_shared<ChisqConvergence>();
  ConnorSolverMAP cs(nlls, conv, 100);
  cs.solve();
  BOOST_CHECK_EQUAL(static_cast<int>(cs.status()),
                    static_cast<int>(IterativeSolver::SUCCESS));
  Array<double, 1> x(nlls->parameters().copy());
  for(int i = 0; i < 5; ++i)
    BOOST_CHECK_CLOSE(x(i), i + 1.0, 1e-2);
  REFRACTOR_CHECK_SNAPSHOT_TOL("solution", x, 1e-6);
  BOOST_CHECK(cs.convergence_check() == conv);
  BOOST_CHECK(cs.number_iteration() > 0);
  BOOST_CHECK(cs.number_divergent() >= 0);
  BOOST_CHECK_EQUAL(cs.outcome_flag(),
                    static_cast<int>(cs.fit_statistic().outcome));
  BOOST_CHECK_EQUAL(cs.x_update().rows(), 5);
  REFRACTOR_CHECK_SNAPSHOT("number_iteration", 1.0 * cs.number_iteration());
  REFRACTOR_CHECK_SNAPSHOT("number_divergent", 1.0 * cs.number_divergent());
  REFRACTOR_CHECK_SNAPSHOT("outcome_flag", 1.0 * cs.outcome_flag());
  REFRACTOR_CHECK_SNAPSHOT("gamma_last_step", cs.gamma_last_step());
  REFRACTOR_CHECK_SNAPSHOT_TOL("chisq_measured",
                               cs.fit_statistic().chisq_measured, 1e-6);
  BOOST_CHECK_EQUAL(cs.print_to_string(), "ConnorSolverMAP");
}

// A model that gives a value that isn't finite, at the start or after some
// steps, ends the solver at once with ERROR, as NLLSSolverLM does. The trap for
// invalid operations is off: the cost is calculated before the check.
// Origin: bug 101, triage T22
BOOST_AUTO_TEST_CASE(model_not_finite)
{
  FeDisableException disable_fp;
  for(double v : {std::numeric_limits<double>::quiet_NaN(),
                  std::numeric_limits<double>::infinity()})
    for(int from : {0, 2}) {
      boost::shared_ptr<NLLSMaxAPosteriori> nlls = make_problem(v, from);
      ConnorSolverMAP cs(nlls, boost::make_shared<ChisqConvergence>(), 100);
      cs.solve();
      BOOST_CHECK_EQUAL(static_cast<int>(cs.status()),
                        static_cast<int>(IterativeSolver::ERROR));
      BOOST_CHECK(!cs.fit_statistic().fit_succeeded);
      BOOST_CHECK_LE(cs.number_iteration(), from);
      Array<double, 1> x(nlls->parameters());
      for(int i = 0; i < x.rows(); ++i)
        BOOST_CHECK(std::isfinite(x(i)));
      // Origin: FD (bug 316)
      BOOST_CHECK(all(x == cs.accepted_points().back()));
    }
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(create)
{
  boost::shared_ptr<NLLSMaxAPosteriori> nlls = make_problem();
  boost::shared_ptr<IterativeSolver> s = connor_solver_map_create(
      nlls, boost::make_shared<ChisqConvergence>(), 100, 0.0);
  BOOST_REQUIRE(s);
  s->solve();
  BOOST_CHECK_EQUAL(static_cast<int>(s->status()),
                    static_cast<int>(IterativeSolver::SUCCESS));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0, 1e-2);
}

// The initial gamma went to the constructor's argument before it, vrbs, so
// the solver started from 0.
// Origin: F1 step 5, bug 232
BOOST_AUTO_TEST_CASE(create_gamma_initial)
{
  auto gamma_after_one_step = [](double Gamma_initial) {
    boost::shared_ptr<IterativeSolver> s = connor_solver_map_create(
        make_problem(), boost::make_shared<ChisqConvergence>(), 1,
        Gamma_initial);
    s->solve();
    return boost::dynamic_pointer_cast<ConnorSolverMAP>(s)->gamma_last_step();
  };
  ConnorSolverMAP direct(make_problem(), boost::make_shared<ChisqConvergence>(),
                         1, false, 10.0);
  direct.solve();
  BOOST_CHECK_EQUAL(gamma_after_one_step(10.0), direct.gamma_last_step());
  BOOST_CHECK(gamma_after_one_step(10.0) != gamma_after_one_step(0.0));
}

// The whole retrieval with the real forward model, from a start that isn't
// the truth, on a noise-free measurement: it must return to the truth.
// Origin: review pass 1, T13
BOOST_FIXTURE_TEST_CASE(closed_loop, LambertianConfigurationFixture)
{
  ClosedLoop c(*this);
  auto map = boost::make_shared<MaxAPosterioriStandard>(
      c.fm, c.observation, c.sv, c.x_start, c.covariance);
  auto problem = boost::make_shared<NLLSMaxAPosteriori>(map);
  problem->parameters(c.x_start);
  // Stops when the residual is a tenth of the uncertainty
  auto convergence =
      boost::make_shared<ChisqConvergence>(0.001, 0.1, 10.0, 0.01, 20);
  ConnorSolverMAP solver(problem, convergence, 20);
  solver.solve();
  BOOST_CHECK_EQUAL(int(solver.status()), int(NLLSSolver::SUCCESS));
  Array<double, 1> x(problem->parameters());
  for(int e : c.element) {
    double step = c.x_true(e) - c.x_start(e);
    BOOST_TEST_MESSAGE("element " << e << ": error relative to the step "
                                  << (x(e) - c.x_true(e)) / step);
    BOOST_CHECK_SMALL((x(e) - c.x_true(e)) / step, 1e-4);
  }
}

namespace {
// 100 atan(x) measured as 0, with a weak a priori: from x = 2 the full
// step goes far too far, so the solver has to redo it
class AtanProblem : public MaxAPosteriori {
public:
  AtanProblem(const Array<double, 1>& Msrmnt, const Array<double, 1>& Cov,
              const Array<double, 1>& Apriori,
              const Array<double, 2>& Apriori_cov)
    : ModelMeasure(Msrmnt, Cov), MaxAPosteriori(Apriori, Apriori_cov)
  {
  }
  int expected_parameter_size() const override { return 1; }
  void model_eval() override
  {
    M.resize(1);
    M = 100 * std::atan(parameters()(0));
  }
  void jacobian_eval() override
  {
    K.resize(1, 1);
    K = 100 / (1 + parameters()(0) * parameters()(0));
  }
};

boost::shared_ptr<NLLSMaxAPosteriori> atan_problem()
{
  Array<double, 1> msr(1), cov(1), apriori(1), x0(1);
  Array<double, 2> apriori_cov(1, 1);
  msr = 0;
  cov = 1;
  apriori = 0;
  apriori_cov = 1000;
  x0 = 2;
  auto nlls = boost::make_shared<NLLSMaxAPosteriori>(
      boost::make_shared<AtanProblem>(msr, cov, apriori, apriori_cov));
  nlls->parameters(x0);
  return nlls;
}
}

// A point that diverged was in the list of the accepted points, and the
// one reached by the repeated step wasn't.
// Origin: review pass 1, I11
BOOST_AUTO_TEST_CASE(accepted_points)
{
  boost::shared_ptr<NLLSMaxAPosteriori> nlls = atan_problem();
  ConnorSolverMAP cs(
      nlls, boost::make_shared<ChisqConvergence>(1e-4, 0.1, 10, 0.01, 50), 1);
  cs.solve();
  BOOST_CHECK_EQUAL(cs.status_str(), std::string("SUCCESS"));
  BOOST_CHECK_GT(cs.number_divergent(), 0);
  std::vector<double> cost = cs.cost_at_accepted_points();
  std::vector<Array<double, 1>> x = cs.accepted_points();
  BOOST_REQUIRE_GT(cost.size(), 2U);
  BOOST_CHECK_EQUAL(x.size(), cost.size());
  BOOST_CHECK_EQUAL(cs.gradient_at_accepted_points().size(), cost.size());
  // One for each step that was kept, and the start
  BOOST_CHECK_EQUAL(cs.num_accepted_steps(), cs.number_iteration());
  BOOST_CHECK_CLOSE(x.front()(0), 2.0, 1e-10);
  BOOST_CHECK_EQUAL(x.back()(0), nlls->parameters()(0));
  for(std::size_t i = 1; i < cost.size(); ++i)
    BOOST_CHECK_LE(cost[i], cost[i - 1] * (1 + 1e-10));
}

// Origin: FD (bug 316). The solver gives up at a step that diverged, for the
// number of those or for the number of iterations: the problem stayed at the
// point it had refused.
BOOST_AUTO_TEST_CASE(gives_up_at_the_last_good_point)
{
  const std::vector<boost::shared_ptr<ConvergenceCheck>> check = {
      boost::make_shared<ConnorConvergence>(boost::shared_ptr<ForwardModel>(),
                                            1e-4, 50, 1, 1.4),
      boost::make_shared<ChisqConvergence>(1e-4, 0.1, 10, 0.01, 2)};
  const std::vector<int> outcome = {FitStatistic::EXCEED_MAX_DIVERGENT,
                                    FitStatistic::EXCEED_MAX_ITERATION};
  for(std::size_t i = 0; i < check.size(); ++i) {
    boost::shared_ptr<NLLSMaxAPosteriori> nlls = atan_problem();
    ConnorSolverMAP cs(nlls, check[i], 1);
    cs.solve();
    const FitStatistic f = cs.fit_statistic();
    BOOST_CHECK_EQUAL(cs.status_str(), std::string("CONTINUE"));
    BOOST_CHECK_EQUAL(static_cast<int>(f.outcome), outcome[i]);
    BOOST_CHECK(!f.fit_succeeded);
    // No step was kept
    BOOST_CHECK_EQUAL(cs.num_accepted_steps(), 0);
    BOOST_CHECK_CLOSE(nlls->parameters()(0), 2.0, 1e-10);
    BOOST_CHECK_CLOSE(nlls->cost(), cs.cost_at_accepted_points().back(), 1e-10);
    BOOST_CHECK_CLOSE((f.chisq_measured + f.chisq_apriori) / 2, nlls->cost(),
                      1e-8);
  }
}

// A solver from an archive has the problem but no pointer to its
// MaxAPosteriori, which solve() used.
// Origin: review pass 1, I11
BOOST_AUTO_TEST_CASE(solve_after_load)
{
  // What a load leaves: the problem, but no map
  struct Loaded : public ConnorSolverMAP {
    explicit Loaded(const boost::shared_ptr<NLLSMaxAPosteriori>& Problem)
      : NLLSSolver(Problem, 100, false),
        ConnorSolverMAP(Problem, boost::make_shared<ChisqConvergence>(), 100)
    {
      map.reset();
    }
  };
  boost::shared_ptr<NLLSMaxAPosteriori> nlls = make_problem();
  Loaded cs(nlls);
  cs.solve();
  BOOST_CHECK_EQUAL(cs.status_str(), std::string("SUCCESS"));
  BOOST_CHECK_CLOSE(nlls->parameters()(0), 1.0, 1e-2);
}

BOOST_AUTO_TEST_SUITE_END()

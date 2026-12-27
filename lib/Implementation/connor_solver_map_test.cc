#include "connor_solver_map.h"
#include <cmath>
#include <limits>
#include "fe_disable_exception.h"
#include "chisq_convergence.h"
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

BOOST_AUTO_TEST_SUITE_END()

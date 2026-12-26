#include "connor_solver_map.h"
#include "chisq_convergence.h"
#include "nlls_max_a_posteriori.h"
#include "max_a_posteriori.h"
#include "unit_test_support.h"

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
  ~MapProblem() override = default;
  int expected_parameter_size() const override { return 5; }
  void model_eval() override
  {
    const Array<double, 1>& x = parameters();
    M.resize(10);
    M = x(0) * x(0), x(1) * x(1), x(2) * x(2), x(3) * x(3), x(4) * x(4),
    x(0) + x(1), x(1) + x(2), 2 * x(1) + x(3), 2 * x(3) - x(4), 2 * x(2) + x(3);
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

boost::shared_ptr<NLLSMaxAPosteriori> make_problem()
{
  Array<double, 1> msr(10), cov(10), apriori(5);
  Array<double, 2> apriori_cov(5, 5);
  msr = 1, 4, 9, 16, 25, 3, 5, 8, 3, 10;
  cov = 1e-6;
  apriori = 1, 2, 3, 4, 5;
  apriori_cov = 0;
  for(int i = 0; i < 5; ++i)
    apriori_cov(i, i) = 1;
  boost::shared_ptr<MaxAPosteriori> map =
      boost::make_shared<MapProblem>(msr, cov, apriori, apriori_cov);
  boost::shared_ptr<NLLSMaxAPosteriori> nlls =
      boost::make_shared<NLLSMaxAPosteriori>(map);
  Array<double, 1> x0(5);
  x0 = 2, 3, 4, 5, 6;
  nlls->parameters(x0);
  return nlls;
}
}

BOOST_FIXTURE_TEST_SUITE(connor_solver_map, GlobalFixture)

// The initial gamma went to the constructor's argument before it, vrbs, so
// the solver started from 0.
// Origin: develop_2_0 bug 232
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

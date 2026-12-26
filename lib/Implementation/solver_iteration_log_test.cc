#include "solver_iteration_log.h"
#include "serialized_configuration_fixture.h"
#include "nlls_solver_gsl.h"
#include "brown_nlls_problem.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(solver_iteration_log, LambertianConfigurationFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(log_and_observe)
{
  // A small solver stands in for the retrieval; the log only reads the
  // accepted points and the cost, and names the elements from the
  // state vector
  Array<double, 1> x0(2);
  x0 = 1.0, 1.0;
  boost::shared_ptr<BrownNLLSProblem> nlls(new BrownNLLSProblem);
  nlls->parameters(x0);
  NLLSSolverGSL solver(nlls, 100, 1e-5, 1e-5, 1e-5, false);
  SolverIterationLog log(config_state_vector);
  BOOST_CHECK_EQUAL(log.print_to_string(), "SolverIterationLog");
  solver.add_observer(log);
  // The observer is told after each accepted step (the text goes to the
  // Logger); this also covers the first step, with no previous point
  BOOST_CHECK_NO_THROW(solver.solve());
  BOOST_CHECK(solver.num_accepted_steps() > 0);
  BOOST_CHECK_NO_THROW(log.notify_update(solver));
  solver.remove_observer(log);
}

BOOST_AUTO_TEST_SUITE_END()

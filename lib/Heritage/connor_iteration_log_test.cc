#include "connor_iteration_log.h"
#include "solver_finished_fixture.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Defined in connor_iteration_log.cc (for the Lua interface)
void iter_log_add_as_observer(ConnorIterationLog& iter_log,
                              ConnorSolver& solver);

BOOST_FIXTURE_TEST_SUITE(connor_iteration_log, SolverFinishedFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(log_and_observe)
{
  ConnorIterationLog log(config_state_vector);
  BOOST_CHECK_EQUAL(log.print_to_string(), "ConnorIterationLog");
  // Writes the fit statistic and the state vector to the log
  BOOST_CHECK_NO_THROW(log.notify_update(*solver));
  iter_log_add_as_observer(log, *solver);
  solver->remove_observer(log);
}

BOOST_AUTO_TEST_SUITE_END()

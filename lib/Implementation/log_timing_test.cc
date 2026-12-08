#include "log_timing.h"
#include "solver_finished_fixture.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(log_timing, SolverFinishedFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(log_and_print)
{
  // The text written to the log has the host name, CPU and memory of
  // the machine running, so only that it runs is checked.
  LogTiming lt;
  BOOST_CHECK_NO_THROW(lt.write_to_log());
  BOOST_CHECK_NO_THROW(lt.write_to_log("Test"));
  BOOST_CHECK_NO_THROW(lt.notify_update(*solver));
  // print isn't const, so it doesn't override Printable's
  std::ostringstream os;
  lt.print(os);
  BOOST_CHECK_EQUAL(os.str(), "LogTiming");
}

BOOST_AUTO_TEST_SUITE_END()

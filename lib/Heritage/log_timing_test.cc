#include "log_timing.h"
#include "logger.h"
#include "solver_finished_fixture.h"
#include "unit_test_support.h"
#include <chrono>
#include <string>
#include <thread>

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
  std::ostringstream os;
  lt.print(os);
  BOOST_CHECK_EQUAL(os.str(), "LogTiming");
}

// Origin: review pass 1, R17 (bug 253)
BOOST_FIXTURE_TEST_CASE(wall_clock_seconds, GlobalFixture)
{
  class KeepLog : public LogImp {
  public:
    void flush([[maybe_unused]] log_level l) override
    {
      res += os.str();
      os.str("");
    }
    std::ostream* stream() override { return nullptr; }
    std::string res;
  };
  auto log = boost::make_shared<KeepLog>();
  Logger::set_implementation(log);
  LogTiming lt;
  // Sleeping takes wall clock time, and next to no CPU time
  std::this_thread::sleep_for(std::chrono::milliseconds(300));
  lt.write_to_log();
  Logger::set_implementation(nullptr);
  const std::string label = "Total Wall clock time:";
  const auto pos = log->res.find(label);
  BOOST_REQUIRE(pos != std::string::npos);
  std::istringstream is(log->res.substr(pos + label.size()));
  double t = 0;
  BOOST_REQUIRE(is >> t);
  BOOST_CHECK_GE(t, 0.3);
  BOOST_CHECK_LT(t, 60);
}

BOOST_AUTO_TEST_SUITE_END()

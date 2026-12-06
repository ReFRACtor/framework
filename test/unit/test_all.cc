// The main() of test_all, the program with all the C++ unit tests:
// Boost.Test's own, plus the report of the test cases skipped with
// REFRACTOR_SKIP_UNLESS (unit_test_support.h). Taken from geocal's
// lib/test_all.cc.

#define BOOST_TEST_MODULE "Full Physics Unit Tests"
#define BOOST_TEST_NO_MAIN
#define BOOST_TEST_ALTERNATIVE_INIT_API
#include <boost/test/included/unit_test.hpp>
#include "global_fixture.h"
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <string>

namespace {
namespace but = boost::unit_test;

//-----------------------------------------------------------------------
/// Counts the test cases run, and at the end of the run prints how many
/// were skipped, by reason.
//-----------------------------------------------------------------------

class SkipReport : public but::test_observer {
public:
  void test_unit_start(const but::test_unit& Tu) override
  {
    if(Tu.p_type == but::TUT_CASE)
      ++number_run;
  }
  void test_finish() override
  {
    const auto& skipped = FullPhysics::skipped_test_cases();
    if(skipped.empty())
      return;
    std::map<std::string, int> by_reason;
    for(const auto& s : skipped)
      ++by_reason[s.second];
    std::cout << "\ntest_all: " << number_skipped() << " of "
              << number_run << " test cases skipped:\n";
    for(const auto& r : by_reason)
      std::cout << "  " << r.second << "  " << r.first << "\n";
    std::cout << std::flush;
  }
  int number_skipped() const
  {
    std::set<std::string> names;
    for(const auto& s : FullPhysics::skipped_test_cases())
      names.insert(s.first);
    return static_cast<int>(names.size());
  }
  int number_run = 0;
};
} // namespace

//-----------------------------------------------------------------------
/// If the environment variable REFRACTOR_TEST_ALL_SKIPPED_STATUS is set
/// (test/run_suite.sh sets it to 77, the tests' SKIP_RETURN_CODE), a run
/// in which every test case was skipped and nothing failed exits with
/// that status.
//-----------------------------------------------------------------------

int main(int Argc, char* Argv[])
{
  SkipReport report;
  but::framework::register_observer(report);
  int status = but::unit_test_main(&init_unit_test, Argc, Argv);
  const char* s = std::getenv("REFRACTOR_TEST_ALL_SKIPPED_STATUS");
  if(status == 0 && s && *s && report.number_run > 0 &&
     report.number_skipped() == report.number_run)
    return static_cast<int>(std::strtol(s, nullptr, 10));
  return status;
}

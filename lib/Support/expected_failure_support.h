#ifndef EXPECTED_FAILURE_SUPPORT_H
#define EXPECTED_FAILURE_SUPPORT_H
// A test case that shows a recorded bug is marked
// *boost::unit_test::expected_failures(N), so the suite passes while the
// bug is there. Boost also passes such a case when it has fewer failures
// than N (it only prints "has fewer failures than expected"), so a fixed
// bug would go unnoticed. Calling check_expected_failures(N) as the last
// line of the case makes it fail then.

#include <boost/test/unit_test.hpp>
#include <boost/test/results_collector.hpp>

namespace FullPhysics {
inline void check_expected_failures(unsigned long N)
{
  unsigned long failed =
      boost::unit_test::results_collector
          .results(boost::unit_test::framework::current_test_case().p_id)
          .p_assertions_failed;
  if(failed < N)
    BOOST_FAIL(
        "Only " << failed << " of the " << N
                << " expected failures: "
                   "if the bug is fixed, remove the expected_failures marker, "
                   "this call and the bug comment");
}
}
#endif

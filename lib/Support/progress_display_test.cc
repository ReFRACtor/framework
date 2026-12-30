#include "progress_display.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;

namespace {
const std::string scale =
    "\n0%   10   20   30   40   50   60   70   80   90   100%\n"
    "|----|----|----|----|----|----|----|----|----|----|\n";

/// The stars after each step
std::string stars(std::size_t Expected_count, std::size_t Step, int Number_step)
{
  std::ostringstream os;
  ProgressDisplay p(Expected_count, os);
  for(int i = 0; i < Number_step; ++i)
    p += Step;
  BOOST_CHECK(os.str().starts_with(scale));
  return os.str().substr(scale.size());
}
}

BOOST_FIXTURE_TEST_SUITE(progress_display, GlobalFixture)

// Origin: modernization plan F2, the output is Boost's progress_display's
BOOST_AUTO_TEST_CASE(stars_written)
{
  BOOST_CHECK_EQUAL(stars(200, 1, 0), "");
  BOOST_CHECK_EQUAL(stars(200, 1, 1), "*");
  BOOST_CHECK_EQUAL(stars(200, 1, 100), std::string(26, '*'));
  BOOST_CHECK_EQUAL(stars(200, 1, 200), std::string(51, '*') + "\n");
  // Fewer counts than stars, and one step for all
  BOOST_CHECK_EQUAL(stars(7, 1, 7), std::string(51, '*') + "\n");
  BOOST_CHECK_EQUAL(stars(200, 200, 1), std::string(51, '*') + "\n");
}

BOOST_AUTO_TEST_CASE(count)
{
  std::ostringstream os;
  ProgressDisplay p(10, os);
  p += 3;
  p += 4;
  BOOST_CHECK_EQUAL(p.count(), 7u);
  BOOST_CHECK_EQUAL(p.expected_count(), 10u);
  // Nothing expected isn't a division by zero
  ProgressDisplay none(0, os);
  BOOST_CHECK_EQUAL(none.expected_count(), 1u);
}

BOOST_AUTO_TEST_SUITE_END()

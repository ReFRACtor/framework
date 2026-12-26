#include "accumulated_timer.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(accumulated_timer, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(reset)
{
  AccumulatedTimer t("timer test");
  BOOST_CHECK_EQUAL(t.elapsed(), 0.0);
  {
    FunctionTimer ft = t.function_timer();
    volatile double x = 0;
    for(int i = 0; i < 1000000; ++i)
      x = x + i;
  }
  BOOST_CHECK(t.elapsed() >= 0.0);
  BOOST_CHECK(t.print_to_string().find("timer test elapsed time") !=
              std::string::npos);
  t.reset_elapsed();
  BOOST_CHECK_EQUAL(t.elapsed(), 0.0);
}

BOOST_AUTO_TEST_SUITE_END()

#include "accumulated_timer.h"
#include "unit_test_support.h"
#include <chrono>
#include <thread>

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
  BOOST_CHECK(t.print_to_string().contains("timer test elapsed time"));
  t.reset_elapsed();
  BOOST_CHECK_EQUAL(t.elapsed(), 0.0);
}

// Origin: modernization plan F2 (Boost.Timer replaced). The time is the
// CPU's: waiting doesn't count, working does.
BOOST_AUTO_TEST_CASE(user_time)
{
  AccumulatedTimer waiting("waiting");
  {
    FunctionTimer ft = waiting.function_timer();
    std::this_thread::sleep_for(std::chrono::milliseconds(200));
  }
  BOOST_CHECK_LT(waiting.elapsed(), 0.1);

  AccumulatedTimer working("working");
  const double start = user_cpu_time();
  for(int i = 0; i < 2; ++i) {
    FunctionTimer ft = working.function_timer();
    const double begin = user_cpu_time();
    while(user_cpu_time() - begin < 0.05) {
    }
  }
  const double used = user_cpu_time() - start;
  BOOST_CHECK_GE(working.elapsed(), 0.1);
  BOOST_CHECK_LE(working.elapsed(), used);
}

BOOST_AUTO_TEST_SUITE_END()

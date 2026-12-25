#include "fp_exception.h"
#include "unit_test_support.h"
#include <iostream>
#include <cmath>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(fp_exception, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  Exception e("test");

  std::string expt_val1 = "test\n\nBacktrace:";

  BOOST_CHECK(std::string(e.what()).substr(0, expt_val1.size()) == expt_val1);

  if(false)			// Print out backtrace. Since this has
				// things like addresses in it, this
				// isn't a repeatable test we can
				// do. But we can inspect the results
				// visually if desired.
    std::cerr << boost::trace(e);
  Exception e2;
  e2 << "Test " << 5;

  std::string expt_val2 = "Test 5\n\nBacktrace:";
  BOOST_CHECK(std::string(e2.what()).substr(0, expt_val2.size()) == expt_val2);
}

BOOST_AUTO_TEST_CASE(range)
{
  range_check(2, 1, 3);
  try {
    range_check(4, 1, 3);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
  try {
    range_check(0, 1, 3);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
  range_min_check(4, 1);
  try {
    range_min_check(0, 1);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
  range_max_check(4, 5);
  try {
    range_max_check(6, 5);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
}

// Origin: plan FT9 step 4f, bug list row 153: the upper bound is
// excluded (most callers check an index against a size), and the message
// has to say so rather than call it the maximum allowed
BOOST_AUTO_TEST_CASE(range_message)
{
  BOOST_CHECK_EXCEPTION(range_check(3, 1, 3), Exception,
                          MessageContains("Must be less than: 3"));
  BOOST_CHECK_EXCEPTION(range_check(0, 1, 3), Exception,
                          MessageContains("Minimum allowed: 1"));
  BOOST_CHECK_EXCEPTION(range_max_check(5, 5), Exception,
                          MessageContains("Must be less than: 5"));
  range_check(1, 1, 3);
}

// Origin: F1 before starting (the ASan check), bug 221. Each what() built
// its text again and freed the buffer the previous call returned, so
// holding one what() while calling it again read freed memory (a
// BOOST_CHECK_MESSAGE that called e.what() in its condition and its
// message, blitz_array_serialize_support_test.cc). The text is built
// once and changes only when the message does.
BOOST_AUTO_TEST_CASE(what_stays_valid)
{
  Exception e("first");
  const char* p1 = e.what();
  const char* p2 = e.what();
  BOOST_CHECK(p1 == p2);
  BOOST_CHECK_EQUAL(std::string(p1).substr(0, 5), "first");
  // Writing to the exception (a non-const call) gives the new text
  e << " second";
  BOOST_CHECK_EQUAL(std::string(e.what()).substr(0, 12), "first second");
}

BOOST_AUTO_TEST_SUITE_END()

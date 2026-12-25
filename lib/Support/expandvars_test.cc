#include "unit_test_support.h"
#include "expandvars.h"
#include <cstdlib>
#include "fp_exception.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(expandvars_test, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  std::string h = getenv("HOME");
  std::string s = getenv("abs_top_srcdir");
  BOOST_CHECK_EQUAL(expandvars("${HOME}/hi/${abs_top_srcdir}"),
		    h + "/hi/" + s);
  std::cerr << expandvars("${HOME}/hi/${abs_top_srcdir}") << "\n";
  std::cerr << expandvars("~/hi") << "\n";
  std::cerr << expandvars("$(ls)") << "\n";
}

// Origin: plan FT9 step 4f, bug list row 92
BOOST_AUTO_TEST_CASE(no_words)
{
  // Nothing to expand gives an empty string, as the shell does
  BOOST_CHECK_EQUAL(expandvars(""), "");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_UNSET");
  BOOST_CHECK_EQUAL(expandvars("${REFRACTOR_EXPANDVARS_TEST_UNSET}"), "");
  // A syntax error is still an Exception naming the string
  BOOST_CHECK_EXCEPTION(expandvars("a|b"), Exception,
                          MessageContains("expandvars failed for string 'a|b'"));
}

BOOST_AUTO_TEST_SUITE_END()


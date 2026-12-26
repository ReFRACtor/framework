#include "unit_test_support.h"
#include "expandvars.h"
#include "fp_exception.h"
#include <cstdlib>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(expandvars_test, GlobalFixture)

// Origin: F0 step 9a, bug 13. The case read HOME and abs_top_srcdir
// with getenv and built a std::string from the result, so without
// abs_top_srcdir (test_all's global fixture sets it; a driver or case
// that doesn't, doesn't have it) it failed with "basic_string:
// construction from null is not valid". It now sets the variables it
// expands.
BOOST_AUTO_TEST_CASE(basic)
{
  setenv("REFRACTOR_EXPANDVARS_TEST_A", "/a/b", 1);
  setenv("REFRACTOR_EXPANDVARS_TEST_B", "c", 1);
  BOOST_CHECK_EQUAL(
      expandvars(
          "${REFRACTOR_EXPANDVARS_TEST_A}/hi/${REFRACTOR_EXPANDVARS_TEST_B}"),
      "/a/b/hi/c");
  BOOST_CHECK_EQUAL(expandvars("$REFRACTOR_EXPANDVARS_TEST_B"), "c");
  // ~ is the home directory, when there is one
  const char* home = getenv("HOME");
  if(home)
    BOOST_CHECK_EQUAL(expandvars("~/hi"), std::string(home) + "/hi");
  // A command substitution gives its first word
  BOOST_CHECK_EQUAL(expandvars("$(echo first second)"), "first");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_A");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_B");
}

// Origin: plan FT9 step 4f, bug list row 92
BOOST_AUTO_TEST_CASE(no_words)
{
  // Nothing to expand gives an empty string, as the shell does
  BOOST_CHECK_EQUAL(expandvars(""), "");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_UNSET");
  BOOST_CHECK_EQUAL(expandvars("${REFRACTOR_EXPANDVARS_TEST_UNSET}"), "");
  // A syntax error is still an Exception naming the string
  CHECK_THROW_EXCEPTION_CONTAINS(expandvars("a|b"),
                                 "expandvars failed for string 'a|b'");
}

BOOST_AUTO_TEST_SUITE_END()

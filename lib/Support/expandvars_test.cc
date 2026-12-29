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
  unsetenv("REFRACTOR_EXPANDVARS_TEST_A");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_B");
}

// Origin: review pass 1, S2. wordexp split a name at blanks, ran $(...) and
// refused ( ) & | ; < >.
BOOST_AUTO_TEST_CASE(literal)
{
  setenv("REFRACTOR_EXPANDVARS_TEST_A", "/a b/$HOME/~", 1);
  for(const char* s : {"",
                       "with blank.h5",
                       "tab\tx",
                       "$(echo first second)",
                       "`ls`",
                       "a|b",
                       "p_(paren) & < > ; {x}.h5",
                       "back\\slash",
                       "*.h5",
                       "'q' \"r",
                       "a~",
                       "a/~",
                       "~x/a",
                       "$",
                       "a$",
                       "$$",
                       "$1",
                       "${}",
                       "${",
                       "${A",
                       "${A:-b}",
                       "a b$"})
    BOOST_CHECK_EQUAL(expandvars(s), s);
  // What a variable has isn't expanded again
  BOOST_CHECK_EQUAL(expandvars("${REFRACTOR_EXPANDVARS_TEST_A}/x"),
                    "/a b/$HOME/~/x");
  BOOST_CHECK_EQUAL(
      expandvars("$REFRACTOR_EXPANDVARS_TEST_A.h5$REFRACTOR_EXPANDVARS_TEST_A"),
      "/a b/$HOME/~.h5/a b/$HOME/~");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_A");
}

// Origin: review pass 1, S2
BOOST_AUTO_TEST_CASE(unset_variable)
{
  unsetenv("REFRACTOR_EXPANDVARS_TEST_UNSET");
  for(const char* s : {"${REFRACTOR_EXPANDVARS_TEST_UNSET}",
                       "a/$REFRACTOR_EXPANDVARS_TEST_UNSET/b"}) {
    CHECK_THROW_EXCEPTION_CONTAINS(expandvars(s),
                                   "'REFRACTOR_EXPANDVARS_TEST_UNSET' is not "
                                   "set");
    CHECK_THROW_EXCEPTION_CONTAINS(expandvars(s), s);
  }
  // Set to nothing is set
  setenv("REFRACTOR_EXPANDVARS_TEST_UNSET", "", 1);
  BOOST_CHECK_EQUAL(expandvars("a${REFRACTOR_EXPANDVARS_TEST_UNSET}b"), "ab");
  unsetenv("REFRACTOR_EXPANDVARS_TEST_UNSET");
}

BOOST_AUTO_TEST_SUITE_END()

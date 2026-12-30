#include "string_util.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(string_util, GlobalFixture)

// Origin: modernization plan F2 (Boost.StringAlgorithms replaced)
BOOST_AUTO_TEST_CASE(upper)
{
  BOOST_CHECK_EQUAL(to_upper("h2o_Az"), "H2O_AZ");
  BOOST_CHECK_EQUAL(to_upper(""), "");
  // Only ASCII letters
  BOOST_CHECK_EQUAL(to_upper("\xe4{`"), "\xe4{`");
}

BOOST_AUTO_TEST_CASE(trim_white_space)
{
  BOOST_CHECK_EQUAL(trim(" \t\r\n a b \v\f"), "a b");
  BOOST_CHECK_EQUAL(trim("a"), "a");
  BOOST_CHECK_EQUAL(trim("  \n"), "");
  BOOST_CHECK_EQUAL(trim(""), "");
}

BOOST_AUTO_TEST_CASE(replace)
{
  BOOST_CHECK_EQUAL(replace_all("a/b/c", "/", "::"), "a::b::c");
  // What was put in isn't looked at again
  BOOST_CHECK_EQUAL(replace_all("aa", "a", "aa"), "aaaa");
  BOOST_CHECK_EQUAL(replace_all("aaa", "aa", "b"), "ba");
  BOOST_CHECK_EQUAL(replace_all("abc", "abc", ""), "");
  BOOST_CHECK_EQUAL(replace_all("abc", "", "x"), "abc");
}

BOOST_AUTO_TEST_SUITE_END()

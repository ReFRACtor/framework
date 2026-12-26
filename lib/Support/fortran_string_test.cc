#include "fortran_string.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(fortran_string_test, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<char, 1> a(6);
  a = 'a', 'b', ' ', '\0', 'x', '\0';
  BOOST_CHECK_EQUAL(fortran_string(a), "ab ");
  a = '\0';
  BOOST_CHECK_EQUAL(fortran_string(a), "");
}

BOOST_AUTO_TEST_CASE(no_null)
{
  Array<char, 1> a(3);
  a = 'a', 'b', 'c';
  BOOST_CHECK_EQUAL(fortran_string(a), "abc");
  BOOST_CHECK_EQUAL(fortran_string(Array<char, 1>(0)), "");
}

// A row of a column major array, which isn't contiguous, as the interface
// classes pass
BOOST_AUTO_TEST_CASE(row)
{
  Array<char, 2> a(2, 3, ColumnMajorArray<2>());
  a = '\0';
  a(0, 0) = 'a';
  a(1, 0) = 'b';
  a(1, 1) = 'c';
  BOOST_CHECK_EQUAL(fortran_string(a(0, Range::all())), "a");
  BOOST_CHECK_EQUAL(fortran_string(a(1, Range::all())), "bc");
}

BOOST_AUTO_TEST_SUITE_END()

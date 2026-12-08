#include "unit_test_support.h"
#include "array_ad.h"
#include <limits>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(unit_test_support, GlobalFixture)

// Origin: plan FT (from the 2026-12-07 review), bug list row 15. The
// array comparison (BOOST_CHECK_MATRIX_CLOSE) fails on what blitz's
// max(abs(A - B)) let through: NaN, empty arrays, and arrays of different
// shapes, of which a build without BZ_DEBUG compared only the overlap.
// The same cases as geocal's matrix_close_detects_errors.
BOOST_AUTO_TEST_CASE(matrix_close_detects_errors)
{
  using FullPhysics::UnitTestDetail::matrix_close;
  Array<double, 1> a5(5), b5(5), a2(2), e0(0), e0b(0);
  a5 = 1, 2, 3, 4, 5;
  b5 = a5;
  a2 = 1, 99;
  BOOST_CHECK(matrix_close(a5, b5, 1e-8));
  BOOST_CHECK_MATRIX_CLOSE(a5 * 2.0, a5 + a5);
  b5(2) = 3.1;
  BOOST_CHECK(!matrix_close(a5, b5, 1e-8));
  BOOST_CHECK(matrix_close(a5, b5, 0.2));
  b5 = a5;
  b5(4) = std::numeric_limits<double>::quiet_NaN();
  BOOST_CHECK(!matrix_close(a5, b5, 1e-8));
  BOOST_CHECK(!matrix_close(b5, a5, 1e-8));
  b5(4) = std::numeric_limits<double>::infinity();
  BOOST_CHECK(!matrix_close(a5, b5, 1e-8));
  BOOST_CHECK(!matrix_close(a2, a5, 1e-8));
  BOOST_CHECK(!matrix_close(e0, e0b, 1e-8));
  BOOST_CHECK(!matrix_close(e0, a5, 1e-8));
  BOOST_CHECK(!matrix_close(a5, e0, 1e-8));
  Array<double, 1> a5base1(Range(1, 5));
  a5base1 = a5;
  BOOST_CHECK(!matrix_close(a5, a5base1, 1e-8));
  Array<double, 2> m23(2, 3), m32(3, 2), m33(3, 3), m34(3, 4);
  m23 = 0;
  m32 = 0;
  m33 = 0;
  m34 = 0;
  m34(0, 3) = 1;
  BOOST_CHECK(!matrix_close(m23, m32, 1e-8));
  BOOST_CHECK(!matrix_close(m33, m34, 1e-8));
  Array<int, 2> i33(3, 3);
  i33 = 0;
  BOOST_CHECK(matrix_close(i33, m33, 1e-8));
  i33(1, 1) = 2;
  BOOST_CHECK(!matrix_close(i33, m33, 1e-8));
}

// Origin: plan FT, bug list row 15. An ArrayAd with no derivative has a
// Jacobian with no columns; two of the same shape are equal, two of
// different shapes are not.
BOOST_AUTO_TEST_CASE(jacobian_close_no_derivative)
{
  using FullPhysics::UnitTestDetail::jacobian_close;
  Array<double, 2> j30(3, 0), j30b(3, 0), j20(2, 0), j32(3, 2);
  j32 = 0;
  BOOST_CHECK(jacobian_close(j30, j30b, 1e-8));
  BOOST_CHECK(!jacobian_close(j30, j20, 1e-8));
  BOOST_CHECK(!jacobian_close(j30, j32, 1e-8));
  Array<double, 1> v(3);
  v = 1, 2, 3;
  ArrayAd<double, 1> a(v, 0), b(v, 0);
  BOOST_CHECK_ARRAYAD_CLOSE(a, b);
}

BOOST_AUTO_TEST_SUITE_END()

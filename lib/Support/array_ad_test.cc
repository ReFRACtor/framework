#include "array_ad.h"
#include "unit_test_support.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(array_ad, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  ArrayAd<double, 2> ad(2,3,4);
  ad(0, 1) = AutoDerivative<double>(3, 1, 4);
  ad(0, 2) = 5;
  BOOST_CHECK_CLOSE(ad.value()(0,1), 3.0, 1e-8);
  BOOST_CHECK_CLOSE(ad.value()(0,2), 5.0, 1e-8);
  Array<double, 1> grad_expect(4);
  grad_expect = 0, 1, 0, 0;
  BOOST_CHECK_MATRIX_CLOSE(ad.jacobian()(0,1,Range::all()), grad_expect);
  grad_expect = 0;
  BOOST_CHECK_MATRIX_CLOSE(ad.jacobian()(0,2,Range::all()), grad_expect);
}

BOOST_AUTO_TEST_CASE(io_test)
{
  ArrayAd<double, 1> ad(2,1);
  ad.value() = 1, 2;
  ad.jacobian() = 3, 4;
  add_file_to_cleanup("array_ad_io.txt");
  {
    std::ofstream os("array_ad_io.txt");
    os.precision(20);
    os << ad;
  }
  std::ifstream is("array_ad_io.txt");
  ArrayAd<double, 1> adin;
  is >> adin;
  BOOST_CHECK_ARRAYAD_CLOSE(adin, ad);
}

// The jacobian's first axes must be the value's shape; an empty jacobian
// (no variables) is taken for any value.
// Origin: F0 step 9, bug 17
BOOST_AUTO_TEST_CASE(jacobian_shape_checked)
{
  Array<double, 1> v(3);
  v = 1, 2, 3;
  BOOST_CHECK_THROW((ArrayAd<double, 1>(v, Array<double, 2>(4, 2))), Exception);
  Array<double, 2> v2(2, 3);
  v2 = 0;
  BOOST_CHECK_THROW((ArrayAd<double, 2>(v2, Array<double, 3>(2, 4, 1))), Exception);
  BOOST_CHECK_THROW((ArrayAd<double, 2>(v2, Array<double, 3>(3, 2, 1))), Exception);
  ArrayAd<double, 1> a(v, Array<double, 2>(3, 0));
  BOOST_CHECK(a.is_constant());
  ArrayAd<double, 1> b(v, Array<double, 2>());
  BOOST_CHECK(b.is_constant());
  BOOST_CHECK_EQUAL(b.rows(), 3);
  Array<double, 3> j(2, 3, 2);
  j = 1;
  ArrayAd<double, 2> c(v2, j);
  BOOST_CHECK_EQUAL(c.number_variable(), 2);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(equality)
{
  Array<double, 1> v(3);
  v = 1, 2, 3;
  ArrayAd<double, 1> a(v), b(v.copy());
  BOOST_CHECK(a == b);
  BOOST_CHECK(!(a != b));
  b.value()(1) = 5;
  BOOST_CHECK(a != b);
  // Origin: plan FT9 step 4f, bug list row 154: different shapes (a
  // different size, or a different number of variables) are unequal;
  // comparing them element by element aborted in Debug
  ArrayAd<double, 1> c(3, 2);
  c.value() = v;
  c.jacobian() = 0;
  BOOST_CHECK(!(c == a));
  BOOST_CHECK(c != a);
  ArrayAd<double, 1> d(4, 0);
  d.value() = 1;
  BOOST_CHECK(!(d == a));
  BOOST_CHECK(a != d);
}

// Origin: plan FT9 step 4f, bug list row 150 (the sibling of
// AutoDerivativeRef::operator=)
BOOST_AUTO_TEST_CASE(assign_wrong_number_variable)
{
  // A Jacobian of the wrong size is refused before the values are written
  ArrayAd<double, 1> a(2, 2);
  a.value() = 1, 2;
  a.jacobian() = 0;
  ArrayAd<double, 1> b(2, 3);
  b.value() = 5, 6;
  b.jacobian() = 1;
  BOOST_CHECK_EXCEPTION(a = b, Exception,
                          MessageContains("Trying to assign Jacobian with 3 variables to size 2"));
  BOOST_CHECK_EQUAL(a.value()(0), 1.0);
  BOOST_CHECK_EQUAL(a.value()(1), 2.0);
}

BOOST_AUTO_TEST_SUITE_END()

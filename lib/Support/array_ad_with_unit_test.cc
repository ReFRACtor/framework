#include "array_ad_with_unit.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(array_ad_with_unit, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(four_d)
{
  ArrayAd<double, 4> v(2, 1, 3, 2, 2);
  v.value() = 1.5;
  v.jacobian() = 0.25;
  ArrayAdWithUnit<double, 4> a(v, "m");
  ArrayAdWithUnit<double, 4> b(a);
  BOOST_CHECK_EQUAL(b.depth(), 3);
  BOOST_CHECK(!b.is_constant());
  ArrayAdWithUnit<double, 4> c;
  c = a;
  BOOST_CHECK_EQUAL(c.value.value()(1, 0, 2, 1), 1.5);
  BOOST_CHECK_EQUAL(c.depth(), 3);
  ArrayAdWithUnit<double, 4> k(ArrayAd<double, 4>(2, 1, 3, 2, 0), "m");
  BOOST_CHECK(k.is_constant());
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(slice_2d)
{
  ArrayAd<double, 2> v(3, 4, 2);
  v.value() = 2.0;
  v.jacobian() = 1.0;
  ArrayAdWithUnit<double, 2> a(v, "m");
  ArrayAdWithUnit<double, 1> s = a(Range(0, 1), 2);
  BOOST_CHECK_EQUAL(s.rows(), 2);
  BOOST_CHECK_EQUAL(s.value.value()(1), 2.0);
  ArrayAdWithUnit<double, 2> s2 = a(Range(0, 1), Range::all());
  BOOST_CHECK_EQUAL(s2.rows(), 2);
  BOOST_CHECK_EQUAL(s2.cols(), 4);
}

BOOST_AUTO_TEST_SUITE_END()

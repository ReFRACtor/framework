#include "array_with_unit.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(array_with_unit, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(float_4d)
{
  Array<float, 4> v(2, 1, 1, 3);
  v = 4.0f;
  Array<float, 4> w(2, 1, 1, 3);
  w = 2.0f;
  ArrayWithUnit<float, 4> a(v, "m");
  ArrayWithUnit<float, 4> b(w, "s");
  a /= b;
  BOOST_CHECK_EQUAL(a.value(1, 0, 0, 2), 2.0f);
  BOOST_CHECK_EQUAL(a.units.name(), (Unit("m") / Unit("s")).name());
  BOOST_CHECK_EQUAL(a.rows(), 2);
  BOOST_CHECK_EQUAL(a.cols(), 1);
  BOOST_CHECK_EQUAL(a.depth(), 1);
}

// Origin: review pass 1 of 2026-12, S28: one index and two ranges didn't
// compile, two templates fitted equally well
BOOST_AUTO_TEST_CASE(index_and_ranges)
{
  Array<double, 3> v(2, 3, 4);
  v = firstIndex() * 100 + secondIndex() * 10 + thirdIndex();
  ArrayWithUnit<double, 3> a(v, "m");
  Range all = Range::all();
  BOOST_CHECK_EQUAL(a(1, all, all).value(2, 3), 123);
  BOOST_CHECK_EQUAL(a(all, 2, all).value(1, 3), 123);
  BOOST_CHECK_EQUAL(a(all, all, 3).value(1, 2), 123);
  BOOST_CHECK_EQUAL(a(1, 2, all).value(3), 123);
  BOOST_CHECK_EQUAL(a(1, all, 3).value(2), 123);
  BOOST_CHECK_EQUAL(a(all, 2, 3).value(1), 123);
  BOOST_CHECK_EQUAL(a(1, 2, all).units.name(), "m");
}

BOOST_AUTO_TEST_SUITE_END()

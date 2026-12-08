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

BOOST_AUTO_TEST_SUITE_END()

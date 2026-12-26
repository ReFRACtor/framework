#include "array_ad.h"
#include "auto_derivative.h"
#include "unit_test_support.h"
#include <utility>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(blitz_copy_rule, GlobalFixture)

// What Blitz does, for code that copies, swaps or sorts what holds an array
// (a changed Blitz, or another array library, would show here).
// Origin: F1 step 5

BOOST_AUTO_TEST_CASE(copy_shares_assignment_copies)
{
  Array<double, 1> a(2), b(2);
  a = 1;
  b = 2;
  Array<double, 1> c(a);
  c = 3;
  BOOST_CHECK_EQUAL(a(0), 3); // the copy has the same data
  b = a;
  a = 4;
  BOOST_CHECK_EQUAL(b(0), 3); // assignment copies the values
}

namespace {
struct Row {
  int key;
  Array<double, 1> value;
};
}

// So std::swap, and std::sort with it, loses one of the arrays
BOOST_AUTO_TEST_CASE(swap_of_struct_loses_data)
{
  Row p{.key = 1, .value = Array<double, 1>(1)},
      q{.key = 2, .value = Array<double, 1>(1)};
  p.value = 1;
  q.value = 2;
  std::swap(p, q);
  BOOST_CHECK_EQUAL(p.key, 2);
  BOOST_CHECK_EQUAL(q.key, 1);
  BOOST_CHECK_EQUAL(p.value(0), 2);
  BOOST_CHECK_EQUAL(q.value(0), 2); // not 1
}

BOOST_AUTO_TEST_CASE(array_ad)
{
  ArrayAd<double, 1> a(2, 1);
  a.value() = 1;
  a.jacobian() = 1;
  ArrayAd<double, 1> b(a);
  b.value() = 2;
  b.jacobian() = 3;
  BOOST_CHECK_EQUAL(a.value()(0), 2);
  BOOST_CHECK_EQUAL(a.jacobian()(0, 0), 3);
  ArrayAd<double, 1> c(a.copy());
  c.value() = 5;
  BOOST_CHECK_EQUAL(a.value()(0), 2);
}

// Its copy constructor copies the gradient, so it can be swapped and sorted
BOOST_AUTO_TEST_CASE(auto_derivative)
{
  Array<double, 1> g(1);
  g = 1;
  AutoDerivative<double> a(1.0, g);
  AutoDerivative<double> b(a);
  b.value() = 2;
  b.gradient() = 3;
  BOOST_CHECK_EQUAL(a.value(), 1);
  BOOST_CHECK_EQUAL(a.gradient()(0), 1);
  std::swap(a, b);
  BOOST_CHECK_EQUAL(a.gradient()(0), 3);
  BOOST_CHECK_EQUAL(b.gradient()(0), 1);
}

// A copy keeps the direction: data() is the first element, not the lowest
// address
BOOST_AUTO_TEST_CASE(copy_of_reversed_is_reversed)
{
  Array<double, 1> a(3);
  a = 1, 2, 3;
  Array<double, 1> r(a.reverse(firstDim).copy());
  BOOST_CHECK_EQUAL(r(0), 3);
  BOOST_CHECK_EQUAL(r.stride(firstDim), -1);
}

BOOST_AUTO_TEST_SUITE_END()

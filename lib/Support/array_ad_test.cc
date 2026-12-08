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

// Origin: plan FT4, DR26 (design review 2026-12-07; bug 75 is one
// consequence). ArrayAd's copy semantics as they are: copy construction
// (and so pass and return by value) shares the value and Jacobian storage
// with the original; assignment into an empty ArrayAd makes a deep copy;
// assignment into a non-empty one writes the elements into its existing
// storage, which another ArrayAd may share. Three apply_effect bodies and
// the caches rely on this. If DR26 changes it, this test changes with it.
BOOST_AUTO_TEST_CASE(shallow_copy)
{
  ArrayAd<double, 1> a(2, 2);
  a.value() = 1, 2;
  a.jacobian() = 1, 0, 0, 1;

  // Copy construction shares the storage, values and Jacobian
  ArrayAd<double, 1> b(a);
  b.value()(0) = 10;
  b.jacobian()(1, 1) = 7;
  BOOST_CHECK_EQUAL(a.value()(0), 10);
  BOOST_CHECK_EQUAL(a.jacobian()(1, 1), 7);
  BOOST_CHECK(b.value().data() == a.value().data());

  // ... unless a copy is forced
  ArrayAd<double, 1> bc(a, true);
  bc.value()(0) = 11;
  BOOST_CHECK_EQUAL(a.value()(0), 10);
  ArrayAd<double, 1> bc2(a.copy());
  bc2.value()(0) = 12;
  BOOST_CHECK_EQUAL(a.value()(0), 10);

  // Assignment into an empty ArrayAd copies
  ArrayAd<double, 1> c;
  c = a;
  c.value()(1) = 20;
  c.jacobian()(0, 0) = 5;
  BOOST_CHECK_EQUAL(a.value()(1), 2);
  BOOST_CHECK_EQUAL(a.jacobian()(0, 0), 1);
  BOOST_CHECK(c.value().data() != a.value().data());

  // Assignment into a non-empty ArrayAd copies the elements into its own
  // storage ...
  ArrayAd<double, 1> d(2, 2);
  d = a;
  BOOST_CHECK_EQUAL(d.value()(0), 10);
  d.value()(0) = 30;
  BOOST_CHECK_EQUAL(a.value()(0), 10);
  BOOST_CHECK(d.value().data() != a.value().data());

  // ... and so into whatever shares that storage: e shares a's storage,
  // assigning d to e changes a.
  ArrayAd<double, 1> e(a);
  e = d;
  BOOST_CHECK_EQUAL(a.value()(0), 30);

  // A constant assigned into a non-constant one zeroes its Jacobian
  // (the number of variables is kept)
  ArrayAd<double, 1> k(2, 0);
  k.value() = 3, 4;
  ArrayAd<double, 1> f(a.copy());
  f = k;
  BOOST_CHECK_EQUAL(f.number_variable(), 2);
  BOOST_CHECK_EQUAL(max(abs(f.jacobian())), 0);
  BOOST_CHECK_EQUAL(f.value()(1), 4);

  // A non-constant with another number of variables is refused
  ArrayAd<double, 1> g(2, 3);
  g.jacobian() = 1;
  BOOST_CHECK_THROW(f = g, Exception);

  // A slice shares too
  ArrayAd<double, 1> s(a(Range(0, 0)));
  s.value()(0) = 40;
  BOOST_CHECK_EQUAL(a.value()(0), 40);
}

BOOST_AUTO_TEST_SUITE_END()

#include "array_ad.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(array_ad, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  ArrayAd<double, 2> ad(2, 3, 4);
  ad(0, 1) = AutoDerivative<double>(3, 1, 4);
  ad(0, 2) = 5;
  BOOST_CHECK_CLOSE(ad.value()(0, 1), 3.0, 1e-8);
  BOOST_CHECK_CLOSE(ad.value()(0, 2), 5.0, 1e-8);
  Array<double, 1> grad_expect(4);
  grad_expect = 0, 1, 0, 0;
  BOOST_CHECK_MATRIX_CLOSE(ad.jacobian()(0, 1, Range::all()), grad_expect);
  grad_expect = 0;
  BOOST_CHECK_MATRIX_CLOSE(ad.jacobian()(0, 2, Range::all()), grad_expect);
}

BOOST_AUTO_TEST_CASE(io_test)
{
  ArrayAd<double, 1> ad(2, 1);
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

// Origin: plan F3, ruling of 2026-12-30 (from Phase FD). An empty ArrayAd
// said it had one variable.
BOOST_AUTO_TEST_CASE(default_constructed)
{
  const ArrayAd<double, 1> e;
  BOOST_CHECK_EQUAL(e.rows(), 0);
  BOOST_CHECK_EQUAL(e.number_variable(), 0);
  BOOST_CHECK(e.is_constant());
  BOOST_CHECK_EQUAL(e.jacobian().size(), 0);
  const ArrayAd<double, 3> e3;
  BOOST_CHECK_EQUAL(e3.number_variable(), 0);

  // It takes the variables of what it is given
  ArrayAd<double, 1> a(2, 3);
  a.value() = 1, 2;
  a.jacobian() = 4;
  ArrayAd<double, 1> b;
  b = a;
  BOOST_CHECK_EQUAL(b.number_variable(), 3);
  BOOST_CHECK_ARRAYAD_CLOSE(b, a);
  ArrayAd<double, 1> c;
  c.resize(2, 3);
  BOOST_CHECK_EQUAL(c.number_variable(), 3);

  // Reading gives it the Jacobian in the text
  std::stringstream s;
  s << a;
  ArrayAd<double, 1> d;
  s >> d;
  BOOST_CHECK_EQUAL(d.number_variable(), 3);
  BOOST_CHECK_ARRAYAD_CLOSE(d, a);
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

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(higher_dimensions)
{
  ArrayAd<double, 4> a4(2, 1, 3, 2, 3);
  BOOST_CHECK_EQUAL(a4.rows(), 2);
  BOOST_CHECK_EQUAL(a4.number_variable(), 3);
  a4.value() = 1.5;
  a4.jacobian() = 0.25;
  a4(1, 0, 2, 1) = AutoDerivative<double>(7.0, 1, 3);
  const ArrayAd<double, 4>& ca4 = a4;
  BOOST_CHECK_EQUAL(ca4(1, 0, 2, 1).value(), 7.0);
  BOOST_CHECK_EQUAL(ca4(1, 0, 2, 1).gradient()(1), 1.0);
  ArrayAd<double, 5> a5(2, 1, 1, 2, 1, 2);
  BOOST_CHECK_EQUAL(a5.number_variable(), 2);
  a5.value() = 3.0;
  BOOST_CHECK_EQUAL(a5(1, 0, 0, 1, 0).value(), 3.0);
  a5.resize(1, 2, 1, 1, 1, 0);
  BOOST_CHECK(a5.is_constant());
  BOOST_CHECK_EQUAL(a5.cols(), 2);
  a5.resize(2, 2, 1, 1, 1, 4);
  BOOST_CHECK_EQUAL(a5.number_variable(), 4);
  a4.resize(1, 2, 1, 2, 2);
  BOOST_CHECK_EQUAL(a4.cols(), 2);
  BOOST_CHECK_EQUAL(a4.number_variable(), 2);
  a4.resize(1, 2, 1, 2, 0);
  BOOST_CHECK(a4.is_constant());
  ArrayAd<double, 4> r4(2, 1, 1, 3, 1);
  r4.value() = 0, 1, 2, 3, 4, 5;
  r4.jacobian() = 0, 1, 2, 3, 4, 5;
  ArrayAd<double, 4> rr = r4.reverse(3);
  BOOST_CHECK_EQUAL(rr.value()(0, 0, 0, 0), 2.0);
  BOOST_CHECK_EQUAL(rr.jacobian()(1, 0, 0, 2, 0), 3.0);
  ArrayAd<double, 4> r4c(2, 1, 1, 3, 0);
  r4c.value() = r4.value();
  BOOST_CHECK_EQUAL(r4c.reverse(3).value()(0, 0, 0, 0), 2.0);
  Array<double, 2> v2(2, 3);
  v2 = 1, 2, 3, 4, 5, 6;
  ArrayAd<double, 2> a2(v2);
  BOOST_CHECK_EQUAL(a2(1, 2).value(), 6.0);
  ArrayAd<double, 3> a3(2, 2, 2, 1);
  a3.value() = 9.0;
  const ArrayAd<double, 3>& ca3 = a3;
  BOOST_CHECK_EQUAL(ca3(1, 1, 1).value(), 9.0);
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
  CHECK_THROW_EXCEPTION_CONTAINS(
      a = b, "Trying to assign Jacobian with 3 variables to size 2");
  BOOST_CHECK_EQUAL(a.value()(0), 1.0);
  BOOST_CHECK_EQUAL(a.value()(1), 2.0);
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
  BOOST_CHECK_THROW((ArrayAd<double, 2>(v2, Array<double, 3>(2, 4, 1))),
                    Exception);
  BOOST_CHECK_THROW((ArrayAd<double, 2>(v2, Array<double, 3>(3, 2, 1))),
                    Exception);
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

// A Blitz array shares its data when copied and copies the elements when
// assigned, so a class with one as a member can't be swapped, sorted or erased
// by value: std::swap leaves the same values in both. AutoDerivative copies
// its gradient, so it can. If this fails, the Blitz rule has changed for the
// better; until then nothing may reorder such values.
// Origin: plan F1 step 10, the Blitz copy rule
BOOST_AUTO_TEST_CASE(swap_by_value)
{
  struct HoldsArray {
    Array<double, 1> a;
  };
  HoldsArray h1{Array<double, 1>(2)};
  HoldsArray h2{Array<double, 1>(2)};
  h1.a = 1;
  h2.a = 2;
  std::swap(h1, h2);
  BOOST_CHECK_EQUAL(h1.a(0), 2);
  BOOST_CHECK_EQUAL(h2.a(0), 2);

  Array<double, 1> v1(2), v2(2);
  v1 = 1;
  v2 = 2;
  ArrayAd<double, 1> a1(v1), a2(v2);
  std::swap(a1, a2);
  BOOST_CHECK_EQUAL(a1.value()(0), 2);
  BOOST_CHECK_EQUAL(a2.value()(0), 2);

  AutoDerivative<double> d1(1.0, 0, 2), d2(2.0, 1, 2);
  std::swap(d1, d2);
  BOOST_CHECK_EQUAL(d1.value(), 2.0);
  BOOST_CHECK_EQUAL(d2.value(), 1.0);
  BOOST_CHECK_EQUAL(d1.gradient()(1), 1.0);
  BOOST_CHECK_EQUAL(d2.gradient()(0), 1.0);
}

// Origin: review pass 1, S8. The columns were compared with the rows.
BOOST_AUTO_TEST_CASE(to_array_not_square)
{
  ArrayAd<double, 2> a(2, 3, 4);
  a.value() = 1.5;
  a.jacobian() = 0;
  a.jacobian()(1, 2, 3) = 2.5;
  Array<AutoDerivative<double>, 2> r = a.to_array();
  BOOST_CHECK_EQUAL(r.rows(), 2);
  BOOST_CHECK_EQUAL(r.cols(), 3);
  BOOST_CHECK_EQUAL(r(1, 2).value(), 1.5);
  BOOST_CHECK_EQUAL(r(1, 2).gradient()(3), 2.5);
  Array<double, 2> v(3, 3);
  Array<double, 3> j(3, 2, 4);
  v = 0;
  j = 0;
  CHECK_THROW_EXCEPTION_CONTAINS(auto_derivative(v, j), "Jac cols: 2");
}

// Origin: review pass 1, S9
BOOST_AUTO_TEST_CASE(assign_auto_derivative)
{
  ArrayAd<double, 1> a(2, 3);
  a.value() = 0;
  a.jacobian() = 1;
  Array<double, 1> g(3);
  g = 1, 2, 3;
  a = AutoDerivative<double>(5.0, g);
  BOOST_CHECK_EQUAL(a.value()(1), 5.0);
  BOOST_CHECK_EQUAL(a.jacobian()(1, 2), 3);
  // A constant has no gradient, this read outside of it
  a = AutoDerivative<double>(6.0);
  BOOST_CHECK_EQUAL(a.value()(1), 6.0);
  BOOST_CHECK_EQUAL(max(abs(a.jacobian())), 0);
  BOOST_CHECK_EQUAL(a.number_variable(), 3);
  // The gradient has no place here, it was dropped
  ArrayAd<double, 1> c(2, 0);
  c.value() = 1;
  CHECK_THROW_EXCEPTION_CONTAINS(c = AutoDerivative<double>(5.0, g),
                                 "Trying to assign Jacobian with 3 variables");
  BOOST_CHECK_EQUAL(c.value()(0), 1);
}

// Origin: review pass 1, S10. A part of this one ended the process in a
// debug build.
BOOST_AUTO_TEST_CASE(value_without_variables)
{
  Array<double, 1> v(3);
  v = 1, 2, 3;
  ArrayAd<double, 1> a(v, 0);
  BOOST_CHECK(a.is_constant());
  BOOST_CHECK_EQUAL(a.number_variable(), 0);
  ArrayAd<double, 1> s(a(Range(0, 1)));
  BOOST_CHECK_EQUAL(s.rows(), 2);
  BOOST_CHECK(s.is_constant());
}

BOOST_AUTO_TEST_SUITE_END()

#include "array_ad.h"
#include "auto_derivative.h"
#include "unit_test_support.h"
#include <numbers>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(auto_derivative, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  double xv = 2;
  double yv = 3;
  AutoDerivative<double> x(xv, 0, 2);
  AutoDerivative<double> y(yv, 1, 2);
  AutoDerivative<double> z;

  z = 2 * x + y;
  BOOST_CHECK_CLOSE(z.value(), 2 * xv + yv, 1e-8);
  Array<double, 1> grad(2);
  grad = 2, 1;
  BOOST_CHECK_MATRIX_CLOSE(z.gradient(), grad);

  // Check unary negation operator
  z = -z;
  BOOST_CHECK_CLOSE(z.value(), -(2 * xv + yv), 1e-8);
  grad = -2, -1;
  BOOST_CHECK_MATRIX_CLOSE(z.gradient(), grad);

  z = x * x + x / (x * x + 1);
  BOOST_CHECK_CLOSE(z.value(), xv * xv + xv / (xv * xv + 1), 1e-8);
  grad(0) = 2 * xv + 1 / (xv * xv + 1) -
            xv / ((xv * xv + 1) * (xv * xv + 1)) * (2 * xv);
  grad(1) = 0;
  BOOST_CHECK_MATRIX_CLOSE(z.gradient(), grad);
}

BOOST_AUTO_TEST_CASE(math_function)
{
  AutoDerivative<double> x(5, 0, 1);
  AutoDerivative<double> r;
  r = sqrt(x * x);
  BOOST_CHECK_CLOSE(r.value(), sqrt(5.0 * 5.0), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 2 * 5.0 / (2 * sqrt(5.0 * 5.0)), 1e-8);
  r = log(x * x * x);
  BOOST_CHECK_CLOSE(r.value(), log(5.0 * 5.0 * 5.0), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 3 / 5.0, 1e-8);
  r = log10(x * x * x);
  BOOST_CHECK_CLOSE(r.value(), log10(5.0 * 5.0 * 5.0), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 3 / 5.0 * M_LOG10E, 1e-8);
  r = exp(x * x);
  BOOST_CHECK_CLOSE(r.value(), exp(5.0 * 5.0), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 2 * 5.0 * r.value(), 1e-8);

  // Use something within the range of these functions
  AutoDerivative<double> y(0.5, 0, 1);

  r = sin(y * y);
  BOOST_CHECK_CLOSE(r.value(), sin(0.5 * 0.5), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 2 * 0.5 * cos(0.5 * 0.5), 1e-8);

  r = asin(y * y);
  BOOST_CHECK_CLOSE(r.value(), asin(0.5 * 0.5), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 2 * 0.5 / sqrt(1 - 0.5 * 0.5 * 0.5 * 0.5),
                    1e-8);

  r = cos(y * y);
  BOOST_CHECK_CLOSE(r.value(), cos(0.5 * 0.5), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), -2 * 0.5 * sin(0.5 * 0.5), 1e-8);

  r = acos(y * y);
  BOOST_CHECK_CLOSE(r.value(), acos(0.5 * 0.5), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), -2 * 0.5 / sqrt(1 - 0.5 * 0.5 * 0.5 * 0.5),
                    1e-8);

  r = tan(y * y);
  BOOST_CHECK_CLOSE(r.value(), tan(0.5 * 0.5), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0),
                    2 * 0.5 / (cos(0.5 * 0.5) * cos(0.5 * 0.5)), 1e-8);

  r = atan(y * y);
  BOOST_CHECK_CLOSE(r.value(), atan(0.5 * 0.5), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 2 * 0.5 / (0.5 * 0.5 * 0.5 * 0.5 + 1),
                    1e-8);

  r = pow(y * y, 2);
  BOOST_CHECK_CLOSE(r.value(), pow(0.5 * 0.5, 2), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), 2 * 0.5 * 2 * pow(0.5 * 0.5, 1), 1e-8);

  r = y * y * y * y;
  AutoDerivative<double> r2 = pow(y, 4);
  BOOST_CHECK_CLOSE(r.value(), r2.value(), 1e-8);
  BOOST_CHECK_CLOSE(r.gradient()(0), r2.gradient()(0), 1e-8);
}

template<class T> T f(const T& X, const T& Y)
{
  return X * X + X * Y + 2 * Y * Y;
}

BOOST_AUTO_TEST_CASE(func)
{
  double xval = 1;
  double yval = 2;
  double fexpect = xval * xval + xval * yval + 2 * yval * yval;
  BOOST_CHECK_CLOSE(f(xval, yval), fexpect, 1e-8);
  AutoDerivative<double> xauto(xval, 0, 2);
  AutoDerivative<double> yauto(yval, 1, 2);
  AutoDerivative<double> fauto = f(xauto, yauto);
  BOOST_CHECK_CLOSE(fauto.value(), fexpect, 1e-8);
  double dfdx_expect = 2 * xval + yval;
  double dfdy_expect = xval + 4 * yval;
  BOOST_CHECK_CLOSE(fauto.gradient()(0), dfdx_expect, 1e-8);
  BOOST_CHECK_CLOSE(fauto.gradient()(1), dfdy_expect, 1e-8);
}

BOOST_AUTO_TEST_CASE(array)
{
  Array<AutoDerivative<double>, 1> a(2);
  a(0) = AutoDerivative<double>(1, 0, 2);
  a(1) = 2 * AutoDerivative<double>(2, 1, 2);
  AutoDerivative<double> sm;
  sm = sum(a);
  BOOST_CHECK_CLOSE(sm.value(), 1 + 2 * 2, 1e-8);
  BOOST_CHECK_CLOSE(sm.gradient()(0), 1, 1e-8);
  BOOST_CHECK_CLOSE(sm.gradient()(1), 2, 1e-8);
  Array<AutoDerivative<double>, 1> av(log(a));
  BOOST_CHECK_CLOSE(av(1).value(), log(4), 1e-8);
  BOOST_CHECK_CLOSE(av(1).gradient()(1), 2.0 / 4, 1e-8);
  av = exp(a);
  BOOST_CHECK_CLOSE(av(1).value(), exp(4), 1e-8);
  BOOST_CHECK_CLOSE(av(1).gradient()(1), exp(4) * 2, 1e-8);
}

BOOST_AUTO_TEST_CASE(array_assignment)
{
  Array<AutoDerivative<double>, 1> a(2);
  Array<double, 1> b(2);
  b = 1, 2;
  a = 2;
  BOOST_CHECK_EQUAL(a(1).value(), 2);
  a = a + b;
  BOOST_CHECK_EQUAL(a(0).value(), 3);
  BOOST_CHECK_EQUAL(a(1).value(), 4);
  a = cast<AutoDerivative<double>>(b);
  BOOST_CHECK_EQUAL(a(0).value(), 1);
  BOOST_CHECK_EQUAL(a(1).value(), 2);
  BOOST_CHECK(a(1).is_constant());
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(comparison_pow_and_ref_print)
{
  AutoDerivative<double> x(2.0, 0, 2);
  AutoDerivative<double> y(3.0, 1, 2);
  BOOST_CHECK(y > x);
  BOOST_CHECK(y > 2.5);
  BOOST_CHECK(!(x > y));
  // Origin: F0 step 3 (C++23: these are members, no longer from Boost)
  BOOST_CHECK(x <= y && x <= x && !(y <= x));
  BOOST_CHECK(y >= x && x >= x && !(x >= y));
  BOOST_CHECK(x != y && !(x != x));
  BOOST_CHECK(2.5 < y && 2.5 > x && 2.0 <= x && 3.0 >= y && 2.5 != x);
  BOOST_CHECK(x == AutoDerivative<double>(2.0));
  BOOST_CHECK(x == 2.0);
  BOOST_CHECK(!(x == y));
  AutoDerivative<double> p = pow(2.0, y);
  BOOST_CHECK_CLOSE(p.value(), 8.0, 1e-10);
  BOOST_CHECK_CLOSE(p.gradient()(1), 8.0 * log(2.0), 1e-10);
  BOOST_CHECK_EQUAL(p.gradient()(0), 0.0);
  AutoDerivative<double> p2 = pow(y, 2.0);
  BOOST_CHECK_CLOSE(p2.gradient()(1), 6.0, 1e-10);
  ArrayAd<double, 1> a(2, 2);
  a.value() = 1.5, 2.5;
  a.jacobian() = 1, 0, 0, 1;
  std::string s = a(1).print_to_string();
  BOOST_CHECK(s.contains("AutoDerivativeRef"));
  Array<AutoDerivative<double>, 4> ad4(1, 2, 1, 2);
  for(int i = 0; i < 2; ++i)
    for(int j = 0; j < 2; ++j)
      ad4(0, i, 0, j) = AutoDerivative<double>(i + 2 * j, 0, 2);
  Array<double, 5> j5 = jacobian(ad4);
  BOOST_CHECK_EQUAL(j5.extent(fourthDim), 2);
  BOOST_CHECK_EQUAL(j5.extent(fifthDim), 2);
  BOOST_CHECK_EQUAL(j5(0, 1, 0, 1, 0), 1.0);
  BOOST_CHECK_EQUAL(j5(0, 1, 0, 1, 1), 0.0);
  ad4(0, 0, 0, 0) = 5.0;
  BOOST_CHECK_EQUAL(jacobian(ad4)(0, 0, 0, 0, 0), 0.0);
}

// Origin: plan FT9 step 4f, bug list row 150
BOOST_AUTO_TEST_CASE(ref_assign_wrong_gradient_size)
{
  // A gradient of the wrong size is refused before anything is written
  double v = 1.0;
  Array<double, 1> g(2);
  g = 3, 4;
  AutoDerivativeRef<double> r(v, g);
  CHECK_THROW_EXCEPTION_CONTAINS(
      r = AutoDerivative<double>(5.0, 0, 3),
      "Size of destination is 2 and size of source is 3");
  BOOST_CHECK_EQUAL(v, 1.0);
  BOOST_CHECK_EQUAL(g(0), 3.0);
  BOOST_CHECK_EQUAL(g(1), 4.0);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  // Value and Jacobian have the same number of rows
  Array<double, 1> v(3);
  v = 1, 2, 3;
  Array<double, 2> j(2, 4);
  j = 0.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::auto_derivative(v, j),
      "Val and Jac need to have the same number of rows.");
  // The arcsine and arccosine are for -1 to 1, inclusive
  CHECK_THROW_EXCEPTION_CONTAINS(
      asin(AutoDerivative<double>(1.5)),
      "Value not within domain of arcsine: -1 <= x <= 1 where x = 1.5");
  CHECK_THROW_EXCEPTION_CONTAINS(
      asin(AutoDerivative<double>(-1.5)),
      "Value not within domain of arcsine: -1 <= x <= 1 where x = -1.5");
  CHECK_THROW_EXCEPTION_CONTAINS(
      acos(AutoDerivative<double>(1.5)),
      "Value not within domain of arccosine: -1 <= x <= 1 where x = 1.5");
  CHECK_THROW_EXCEPTION_CONTAINS(
      acos(AutoDerivative<double>(-1.5)),
      "Value not within domain of arccosine: -1 <= x <= 1 where x = -1.5");
  BOOST_CHECK_CLOSE(asin(AutoDerivative<double>(1.0)).value(),
                    std::numbers::pi / 2, 1e-10);
  BOOST_CHECK_CLOSE(acos(AutoDerivative<double>(-1.0)).value(),
                    std::numbers::pi, 1e-10);
}

// Origin: FD1 (DC7, bug 165). In a Release build the result was wrong, with
// values from outside of the shorter gradient.
BOOST_AUTO_TEST_CASE(gradient_sizes_differ)
{
  const AutoDerivative<double> a(2.0, 0, 4), b(3.0, 1, 2), c(5.0);
  const std::string message = "have different sizes, 4 and 2";
  CHECK_THROW_EXCEPTION_CONTAINS(a + b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(a - b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(a * b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(a / b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(b + a, "have different sizes, 2 and 4");
  // The value is as it was
  AutoDerivative<double> d(a);
  CHECK_THROW_EXCEPTION_CONTAINS(d += b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(d -= b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(d *= b, message);
  CHECK_THROW_EXCEPTION_CONTAINS(d /= b, message);
  BOOST_CHECK_EQUAL(d.value(), 2.0);
  // Changed by itself
  d += d;
  BOOST_CHECK_EQUAL(d.value(), 4.0);
  BOOST_CHECK_EQUAL(d.gradient()(0), 2.0);
  // A constant goes with any size
  BOOST_CHECK_EQUAL((a * c).number_variable(), 4);
  BOOST_CHECK_EQUAL((c * b).number_variable(), 2);
}

BOOST_AUTO_TEST_SUITE_END()

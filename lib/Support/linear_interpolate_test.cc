#include "array_ad.h"
#include "unit_test_support.h"
#include "linear_interpolate.h"
#include <blitz/array.h>
#include "auto_derivative.h"
#include "linear_interpolate_ad.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(linear_interpolate, GlobalFixture)

BOOST_AUTO_TEST_CASE(linear_interpolate_2_point)
{
  Array<double, 1> y0(3), y1(3);
  y0 = 1, 2, 3;
  y1 = 5, 7, 8;
  LinearInterpolate2Point<double, Array<double, 1>> interp(0, y0, 2, y1);
  BOOST_CHECK_MATRIX_CLOSE(interp(1), (y0 + y1) / 2);
}

BOOST_AUTO_TEST_CASE(linear_interpolate)
{
  Array<double, 1> y0(3), y1(3), y2(3);
  y0 = 1, 2, 3;
  y1 = 5, 7, 8;
  y2 = 20, 21, 22;
  std::vector<double> xvec;
  std::vector<Array<double, 1>> yvec;
  xvec.push_back(0);
  yvec.push_back(y0);
  xvec.push_back(2);
  yvec.push_back(y1);
  xvec.push_back(6);
  yvec.push_back(y2);
  LinearInterpolate<double, Array<double, 1>> interp(xvec.begin(), xvec.end(),
                                                     yvec.begin());
  BOOST_CHECK_MATRIX_CLOSE(interp(1), (y0 + y1) / 2);
  BOOST_CHECK_MATRIX_CLOSE(interp(4), (y1 + y2) / 2);
  BOOST_CHECK_MATRIX_CLOSE(interp(7), y1 + (y2 - y1) / (6 - 2) * (7 - 2));
}

BOOST_AUTO_TEST_CASE(out_of_range)
{
  Array<double, 1> x(3), y(3);
  x = 1, 2, 3;
  y = 1, 2, 3;
  LinearInterpolate<double, double> i1(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_ERROR);
  LinearInterpolate<double, double> i2(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_EXTRAPOLATE);
  LinearInterpolate<double, double> i3(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_CLIP);
  BOOST_CHECK_THROW(i1(0), Exception);
  BOOST_CHECK_THROW(i1(4), Exception);
  BOOST_CHECK_CLOSE(i2(0), 0, 1e-8);
  BOOST_CHECK_CLOSE(i2(4), 4, 1e-8);
  BOOST_CHECK_CLOSE(i3(0), 1, 1e-8);
  BOOST_CHECK_CLOSE(i3(4), 3, 1e-8);
}

BOOST_AUTO_TEST_CASE(no_value)
{
  Array<double, 1> x(0), y(0);
  LinearInterpolate<double, double> i1(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_ERROR);
  BOOST_CHECK_THROW(i1(1), Exception);
}

BOOST_AUTO_TEST_CASE(one_value)
{
  Array<double, 1> x(1), y(1);
  x = 1;
  y = 1;
  LinearInterpolate<double, double> i1(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_ERROR);
  LinearInterpolate<double, double> i2(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_EXTRAPOLATE);
  LinearInterpolate<double, double> i3(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_CLIP);
  BOOST_CHECK_CLOSE(i1(1), 1, 1e-8);
  BOOST_CHECK_THROW(i1(0), Exception);
  BOOST_CHECK_THROW(i1(2), Exception);
  BOOST_CHECK_CLOSE(i2(0), 1, 1e-8);
  BOOST_CHECK_CLOSE(i2(2), 1, 1e-8);
  BOOST_CHECK_CLOSE(i3(0), 1, 1e-8);
  BOOST_CHECK_CLOSE(i3(2), 1, 1e-8);
}

BOOST_AUTO_TEST_CASE(serialize)
{
  Array<double, 1> y0(3), y1(3), y2(3);
  y0 = 1, 2, 3;
  y1 = 5, 7, 8;
  y2 = 20, 21, 22;
  std::vector<double> xvec;
  std::vector<double> yvec;
  xvec.push_back(0);
  yvec.push_back(1);
  xvec.push_back(2);
  yvec.push_back(5);
  xvec.push_back(6);
  yvec.push_back(20);
  boost::shared_ptr<LinearInterpolate<double, double>> interp =
      boost::make_shared<LinearInterpolate<double, double>>(
          xvec.begin(), xvec.end(), yvec.begin());
  std::string d = serialize_write_string(interp);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LinearInterpolate<double, double>> interpr =
      serialize_read_string<LinearInterpolate<double, double>>(d);
  BOOST_CHECK_CLOSE((*interp)(1), (*interpr)(1), 1e-8);
  BOOST_CHECK_CLOSE((*interp)(4), (*interpr)(4), 1e-8);
  BOOST_CHECK_CLOSE((*interp)(7), (*interpr)(7), 1e-8);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(return_1_point_and_serialize)
{
  Return1Point<double, double> r(2.0, 5.0);
  BOOST_CHECK_EQUAL(r.x_min(), 2.0);
  BOOST_CHECK_EQUAL(r.x_max(), 2.0);
  BOOST_CHECK_EQUAL(r(10.0), 5.0);
  BOOST_CHECK_EQUAL(r.print_to_string(), "Return1Point");
  Array<double, 1> x(1), y(1);
  x = 1;
  y = 4;
  boost::shared_ptr<LinearInterpolate<double, double>> interp =
      boost::make_shared<LinearInterpolate<double, double>>(x.begin(), x.end(),
                                                            y.begin());
  std::string d = serialize_write_string(interp);
  boost::shared_ptr<LinearInterpolate<double, double>> interpr =
      serialize_read_string<LinearInterpolate<double, double>>(d);
  BOOST_CHECK_EQUAL((*interpr)(3), 4.0);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(auto_derivative_points)
{
  typedef AutoDerivative<double> AD;
  Return1Point<AD, AD> r(AD(2.0, 0, 2), AD(5.0, 1, 2));
  BOOST_CHECK_EQUAL(r.x_min().value(), 2.0);
  BOOST_CHECK_EQUAL(r.x_max().value(), 2.0);
  ArrayAd<double, 1> res(1, 2);
  r.interpolate(AD(9.0), res(0));
  BOOST_CHECK_EQUAL(res.value()(0), 5.0);
  BOOST_CHECK_EQUAL(res.jacobian()(0, 1), 1.0);
  LinearInterpolate2Point<AD, AD> p(AD(1.0, 0, 2), AD(3.0), AD(4.0), AD(9.0));
  BOOST_CHECK_EQUAL(p.x_max().value(), 4.0);
  BOOST_CHECK_EQUAL(p.x_min().value(), 1.0);
}

// Origin: plan FT9 step 4f, bug list row 145
BOOST_AUTO_TEST_CASE(auto_derivative_constant_first_point)
{
  // A constant point is padded to the number of variables of the
  // others, wherever it is
  typedef AutoDerivative<double> AD;
  std::vector<AD> x, y;
  x.push_back(AD(1.0));
  x.push_back(AD(2.0, 0, 2));
  x.push_back(AD(3.0, 1, 2));
  y.push_back(AD(10.0));
  y.push_back(AD(20.0, 0, 2));
  y.push_back(AD(30.0));
  LinearInterpolate<AD, AD> li(x.begin(), x.end(), y.begin());
  AD r = li(AD(1.5));
  BOOST_CHECK_CLOSE(r.value(), 15.0, 1e-10);
  BOOST_CHECK_EQUAL(r.number_variable(), 2);
  // Two points with different numbers of variables still can't mix
  std::vector<AD> x2, y2;
  x2.push_back(AD(1.0, 0, 2));
  x2.push_back(AD(2.0, 0, 3));
  y2.push_back(AD(1.0));
  y2.push_back(AD(2.0));
  CHECK_THROW_EXCEPTION_CONTAINS(
      (LinearInterpolate<AD, AD>(x2.begin(), x2.end(), y2.begin())),
      "All X and Y need to have the same number of variables");
}

// Origin: plan FT9 step 4f, bug list row 149
BOOST_AUTO_TEST_CASE(out_of_range_message)
{
  // The range reported is the whole of x, from its first point
  Array<double, 1> x(3), y(3);
  x = 1, 2, 3;
  y = 1, 2, 3;
  LinearInterpolate<double, double> i1(
      x.begin(), x.end(), y.begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_ERROR);
  CHECK_THROW_EXCEPTION_CONTAINS(i1(0), "[1, 3]");
  CHECK_THROW_EXCEPTION_CONTAINS(i1(4), "[1, 3]");
  typedef AutoDerivative<double> AD;
  std::vector<AD> xa, ya;
  for(int i = 1; i <= 3; ++i) {
    xa.push_back(AD(i));
    ya.push_back(AD(i));
  }
  LinearInterpolate<AD, AD> i2(xa.begin(), xa.end(), ya.begin(),
                               LinearInterpolate<AD, AD>::OUT_OF_RANGE_ERROR);
  CHECK_THROW_EXCEPTION_CONTAINS(i2(AD(0.0)), "[1, 3]");
  CHECK_THROW_EXCEPTION_CONTAINS(i2(AD(4.0)), "[1, 3]");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  typedef LinearInterpolate<double, double> LI;
  Array<double, 1> x(2), y(2), xd(2);
  x = 1, 2;
  y = 1, 2;
  xd = 2, 1;
  CHECK_THROW_EXCEPTION_CONTAINS(LI(xd.begin(), xd.end(), y.begin()),
                                 "X needs to be sorted");
  // A behavior for out of range that isn't one of them
  LI::BehaviorOutOfRange bad = static_cast<LI::BehaviorOutOfRange>(99);
  LI li(x.begin(), x.end(), y.begin(), bad);
  CHECK_THROW_EXCEPTION_CONTAINS(li(3.0), "Unknown out_of_range value");
  CHECK_THROW_EXCEPTION_CONTAINS(li(0.0), "Unknown out_of_range value");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(auto_derivative_argument_checks)
{
  typedef AutoDerivative<double> AD;
  typedef LinearInterpolate<AD, AD> LI;
  // One point: x and y have the same number of variables
  {
    std::vector<AD> x, y;
    x.push_back(AD(1.0, 0, 2));
    y.push_back(AD(1.0, 0, 3));
    CHECK_THROW_EXCEPTION_CONTAINS(
        LI(x.begin(), x.end(), y.begin()),
        "x0 and y0 need  to have the same number of variables");
  }
  // Several points: all of them have the most variables of any
  {
    std::vector<AD> x, y;
    x.push_back(AD(1.0));
    x.push_back(AD(2.0));
    y.push_back(AD(1.0, 0, 2));
    y.push_back(AD(2.0, 0, 3));
    CHECK_THROW_EXCEPTION_CONTAINS(
        LI(x.begin(), x.end(), y.begin()),
        "All X and Y need to have the same number of variables");
  }
  {
    std::vector<AD> x, y;
    x.push_back(AD(1.0, 0, 3));
    x.push_back(AD(2.0, 0, 2));
    y.push_back(AD(1.0));
    y.push_back(AD(2.0));
    CHECK_THROW_EXCEPTION_CONTAINS(
        LI(x.begin(), x.end(), y.begin()),
        "All X and Y need to have the same number of variables");
  }
  {
    std::vector<AD> x, y;
    x.push_back(AD(1.0));
    x.push_back(AD(2.0));
    y.push_back(AD(1.0, 0, 3));
    y.push_back(AD(2.0, 0, 2));
    CHECK_THROW_EXCEPTION_CONTAINS(
        LI(x.begin(), x.end(), y.begin()),
        "All X and Y need to have the same number of variables");
  }
  // Sorted x
  {
    std::vector<AD> x, y;
    x.push_back(AD(2.0));
    x.push_back(AD(1.0));
    y.push_back(AD(1.0));
    y.push_back(AD(2.0));
    CHECK_THROW_EXCEPTION_CONTAINS(LI(x.begin(), x.end(), y.begin()),
                                   "X needs to be sorted");
  }
  // No points, and a behavior for out of range that isn't one of them
  std::vector<AD> none;
  LI empty(none.begin(), none.end(), none.begin());
  CHECK_THROW_EXCEPTION_CONTAINS(
      empty(AD(1.0)), "Can not interpolate since interpolation map is empty.");
  std::vector<AD> x, y;
  x.push_back(AD(1.0));
  x.push_back(AD(2.0));
  y.push_back(AD(1.0));
  y.push_back(AD(2.0));
  LI li(x.begin(), x.end(), y.begin(), static_cast<LI::BehaviorOutOfRange>(99));
  CHECK_THROW_EXCEPTION_CONTAINS(li(AD(3.0)), "Unknown out_of_range value");
  CHECK_THROW_EXCEPTION_CONTAINS(li(AD(0.0)), "Unknown out_of_range value");
}

BOOST_AUTO_TEST_SUITE_END()

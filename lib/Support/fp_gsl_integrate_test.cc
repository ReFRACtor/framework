#include "fp_gsl_integrate.h"
#include "unit_test_support.h"
#include <cmath>
#include <iostream>
#include <numbers>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(fp_gsl_integrate, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  GslIntegrate ig;
  std::function<double(double)> f;
  f = static_cast<double (*)(double)>(&::cos);
  BOOST_CHECK_CLOSE(ig.integrate(f, 0, std::numbers::pi / 2), 1.0, 1e-8);
}

BOOST_AUTO_TEST_SUITE_END()

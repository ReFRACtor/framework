#include "spectral_bound.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(spectral_bound, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  std::vector<DoubleWithUnit> lbound, ubound;
  lbound.push_back(DoubleWithUnit(0.755, "micron"));
  ubound.push_back(DoubleWithUnit(0.785, "micron"));
  lbound.push_back(DoubleWithUnit(1.58, "micron"));
  ubound.push_back(DoubleWithUnit(1.65, "micron"));
  lbound.push_back(DoubleWithUnit(2.03, "micron"));
  ubound.push_back(DoubleWithUnit(2.09, "micron"));
  SpectralBound sb(lbound, ubound);
  BOOST_CHECK_EQUAL(sb.number_spectrometer(), 3);
  for(int i = 0; i < 3; ++i) {
    BOOST_CHECK_CLOSE(sb.lower_bound(i).value,
                      lbound[static_cast<std::size_t>(i)].value, 1e-4);
    BOOST_CHECK_CLOSE(sb.upper_bound(i).value,
                      ubound[static_cast<std::size_t>(i)].value, 1e-4);
  }
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  std::vector<DoubleWithUnit> lbound, ubound;
  lbound.push_back(DoubleWithUnit(0.755, "micron"));
  lbound.push_back(DoubleWithUnit(1.58, "micron"));
  ubound.push_back(DoubleWithUnit(0.785, "micron"));
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralBound(lbound, ubound),
      "Lower bound and upper bound need to be the same size");
  // The upper bound is converted to the units of the lower
  ubound.push_back(DoubleWithUnit(1.0, "micron"));
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralBound(lbound, ubound),
      "Lower bound needs to be less than upper bound");
  // In an array, one row for each spectrometer with the lower and upper
  ArrayWithUnit<double, 2> b3;
  b3.value.resize(2, 3);
  b3.value = 1.0;
  b3.units = units::micron;
  CHECK_THROW_EXCEPTION_CONTAINS(SpectralBound sb(b3),
                                 "Bound must have cols of 2");
  ArrayWithUnit<double, 2> b;
  b.value.resize(2, 2);
  b.value = 0.7, 0.8, 1.6, 1.5;
  b.units = units::micron;
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralBound sb(b), "Lower bound needs to be less than upper bound");
}

BOOST_AUTO_TEST_SUITE_END()

#include "spectral_range.h"
#include "unit_test_support.h"
#include "spectrum.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(spectral_range, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(constructors_and_data_ad)
{
  Array<double, 1> d(3);
  d = 1.0, 2.0, 3.0;
  SpectralRange r(ArrayWithUnit<double, 1>(d, "W"));
  BOOST_CHECK_MATRIX_CLOSE_TOL(r.data(), d, 1e-12);
  BOOST_CHECK_EQUAL(r.units().name(), Unit("W").name());
  BOOST_CHECK_EQUAL(r.data_ad().rows(), 3);
  ArrayAd<double, 1> ad(3, 2);
  ad.value() = 4.0, 5.0, 6.0;
  ad.jacobian() = 1.0;
  r.data_ad(ad);
  BOOST_CHECK_EQUAL(r.data()(1), 5.0);
  ad.value() = 0.0;
  BOOST_CHECK_EQUAL(r.data()(1), 5.0);
  BOOST_CHECK_EQUAL(r.data_ad().number_variable(), 2);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(spectrum_size_check)
{
  // A spectrum has a value for each point of its spectral domain
  Array<double, 1> d(3), r(2);
  d = 1.0, 2.0, 3.0;
  r = 1.0, 2.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      Spectrum(SpectralDomain(d, units::micron),
               SpectralRange(r, units::dimensionless)),
      "Spectral domain and range aren't the same size");
}

// An uncertainty is as long as the data, or empty; setting the data
// keeps that.
// Origin: F0 step 9, bug 19
BOOST_AUTO_TEST_CASE(uncertainty_size_checked)
{
  Array<double, 1> d(3);
  d = 1, 2, 3;
  Array<double, 1> u2(2);
  u2 = 0.1;
  BOOST_CHECK_THROW(SpectralRange(d, Unit("W"), u2), Exception);
  BOOST_CHECK_THROW((SpectralRange(ArrayAd<double, 1>(d), Unit("W"), u2)),
                    Exception);
  Array<double, 1> u3(3);
  u3 = 0.1;
  SpectralRange r(d, Unit("W"), u3);
  BOOST_CHECK_THROW(r.data_ad((ArrayAd<double, 1>(4, 0))), Exception);
  BOOST_CHECK_EQUAL(r.data().rows(), 3);
  SpectralRange r2(d, Unit("W"), Array<double, 1>());
  r2.data_ad(ArrayAd<double, 1>(4, 0));
  BOOST_CHECK_EQUAL(r2.data().rows(), 4);
}

BOOST_AUTO_TEST_SUITE_END()

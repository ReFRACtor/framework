#include "spectral_range.h"
#include "unit_test_support.h"
#include "spectrum.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(spectral_range, GlobalFixture)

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
  BOOST_CHECK_THROW((SpectralRange(ArrayAd<double, 1>(d), Unit("W"), u2)), Exception);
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

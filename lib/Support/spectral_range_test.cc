#include "named_spectrum.h"
#include <utility>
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

// Origin: FD7, DR26. A copy of a spectrum or one of its parts, by
// construction or by assignment, has its own data; a move takes the data
// and leaves the source empty.
BOOST_AUTO_TEST_CASE(copies_have_their_own_data)
{
  Array<double, 1> w(3), y(3), u(3);
  Array<int, 1> si(3);
  w = 1, 2, 3;
  y = 10, 20, 30;
  u = 0.1, 0.2, 0.3;
  si = 1, 2, 3;
  ArrayAd<double, 1> yad(y.copy(), 2);
  yad.jacobian() = 5;
  auto unchanged = [](const Spectrum& s) {
    BOOST_CHECK_EQUAL(s.spectral_range().data()(1), 20);
    BOOST_CHECK_EQUAL(s.spectral_range().data_ad().jacobian()(1, 1), 5);
    BOOST_CHECK_EQUAL(s.spectral_range().uncertainty()(1), 0.2);
    BOOST_CHECK_EQUAL(s.spectral_domain().data()(1), 2);
    BOOST_CHECK_EQUAL(s.spectral_domain().sample_index()(1), 2);
  };
  // Changes everything, also what is only given as const
  auto change = [](const Spectrum& s) {
    ArrayAd<double, 1> d(s.spectral_range().data_ad());
    d.value() = -1;
    d.jacobian() = -1;
    Array<double, 1> unc(s.spectral_range().uncertainty());
    unc = -1;
    Array<double, 1> x(s.spectral_domain().data());
    x = -1;
    Array<int, 1> i(s.spectral_domain().sample_index());
    i = -1;
  };
  Spectrum s(SpectralDomain(w, si, units::inv_cm),
             SpectralRange(yad, Unit("W"), u));

  Spectrum c1(s);
  change(c1);
  unchanged(s);
  Spectrum c2;
  c2 = s;
  change(c2);
  unchanged(s);
  Spectrum c3(s.spectral_domain(), s.spectral_range());
  change(c3);
  unchanged(s);
  NamedSpectrum c4(s, "name", 1);
  change(c4);
  unchanged(s);
  NamedSpectrum c5(c4);
  c5 = NamedSpectrum(s, "other", 2);
  BOOST_CHECK_EQUAL(c5.name(), "other");
  change(c5);
  unchanged(s);

  // Assigned to itself
  const Spectrum& self = s;
  s = self;
  unchanged(s);

  // Moved
  const double* p = s.spectral_range().data().data();
  Spectrum m1(std::move(s));
  unchanged(m1);
  BOOST_CHECK(m1.spectral_range().data().data() == p);
  // NOLINTNEXTLINE(bugprone-use-after-move)
  BOOST_CHECK_EQUAL(s.spectral_range().data().rows(), 0);
  BOOST_CHECK_EQUAL(s.spectral_range().uncertainty().rows(), 0);
  BOOST_CHECK_EQUAL(s.spectral_domain().data().rows(), 0);
  BOOST_CHECK_EQUAL(s.spectral_domain().sample_index().rows(), 0);
  Spectrum m2;
  m2 = std::move(m1);
  unchanged(m2);
  BOOST_CHECK(m2.spectral_range().data().data() == p);
}

BOOST_AUTO_TEST_SUITE_END()

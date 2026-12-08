// Origin: plan FT4, triage B9 (the class had no test)
#include "apply_instrument_units.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(apply_instrument_units, GlobalFixture)

// A unitless spectrum with a Jacobian gets the units, its values and
// Jacobian scaled.
BOOST_AUTO_TEST_CASE(with_jacobian)
{
  Unit u("W / cm^2 / sr / cm^-1");
  ApplyInstrumentUnits a(u, 2.5);
  ArrayAd<double, 1> d(3, 2);
  d.value() = 1, 2, 3;
  d.jacobian() = 1, 0,
                 0, 1,
                 4, 5;
  Array<double, 1> unc(3);
  unc = 0.1, 0.2, 0.3;
  SpectralRange r(d.copy(), units::dimensionless, unc);
  Array<double, 1> wn(3);
  wn = 1000, 1001, 1002;
  std::vector<int> plist = {0, 1, 2};
  a.apply_correction(SpectralDomain(wn, units::inv_cm), plist, r);
  BOOST_CHECK(r.units() == u);
  BOOST_CHECK_EQUAL(r.units().name(), u.name());
  BOOST_CHECK_MATRIX_CLOSE(r.data(), (Array<double, 1>(d.value() * 2.5)));
  BOOST_CHECK_MATRIX_CLOSE(r.data_ad().jacobian(),
                           (Array<double, 2>(d.jacobian() * 2.5)));
  // The uncertainty is kept as it is, not scaled
  BOOST_CHECK_MATRIX_CLOSE(r.uncertainty(), unc);
}

// Without a Jacobian, and with the default scale factor 1
BOOST_AUTO_TEST_CASE(no_jacobian)
{
  Array<double, 1> v(3);
  v = 1, 2, 3;
  Array<double, 1> wn(3);
  wn = 1000, 1001, 1002;
  std::vector<int> plist = {0, 1, 2};
  SpectralRange r(v.copy(), units::dimensionless);
  ApplyInstrumentUnits a(Unit("ph / s / m^2 / micron / sr"), 1e3);
  a.apply_correction(SpectralDomain(wn, units::inv_cm), plist, r);
  BOOST_CHECK_EQUAL(r.data_ad().number_variable(), 0);
  BOOST_CHECK_MATRIX_CLOSE(r.data(), (Array<double, 1>(v * 1e3)));
  BOOST_CHECK(r.units() == Unit("ph / s / m^2 / micron / sr"));

  SpectralRange r1(v.copy(), units::dimensionless);
  ApplyInstrumentUnits a1(Unit("W / m^2 / sr / micron"));
  a1.apply_correction(SpectralDomain(wn, units::inv_cm), plist, r1);
  BOOST_CHECK_MATRIX_CLOSE(r1.data(), v);
  BOOST_CHECK(r1.units() == Unit("W / m^2 / sr / micron"));
  // A converted value is the radiance in the new units
  BOOST_CHECK_CLOSE(r1.convert(Unit("W / cm^2 / sr / micron")).data()(2),
                    3e-4, 1e-10);

  std::ostringstream os;
  a.print(os);
  BOOST_CHECK(os.str().find("ApplyInstrumentUnits") != std::string::npos);
  BOOST_CHECK(os.str().find("scale_factor: 1000") != std::string::npos);
}

BOOST_AUTO_TEST_SUITE_END()

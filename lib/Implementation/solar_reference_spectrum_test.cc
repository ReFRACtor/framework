#include "solar_reference_spectrum.h"
#include "solar_doppler_shift_distance_velocity.h"
#include "old_constant.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(solar_reference_spectrum, GlobalFixture)

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> wn(3), irr(3);
  wn = 12900.0, 13000.0, 13100.0;
  irr = 1.0e20, 2.0e20, 4.0e20;
  boost::shared_ptr<Spectrum> ref(
      new Spectrum(SpectralDomain(wn, units::inv_cm),
                   SpectralRange(irr, Unit("ph / s / m^2 / micron"))));
  boost::shared_ptr<SolarDopplerShift> doppler(
      new SolarDopplerShiftDistanceVelocity(
          DoubleWithUnit(2.0, OldConstant::AU),
          DoubleWithUnit(0.0, OldConstant::AU / units::day)));
  SolarReferenceSpectrum sr(ref, doppler);
  SolarReferenceSpectrum sr_nodoppler(ref);
  BOOST_CHECK(sr.doppler_shift() == doppler);
  BOOST_CHECK(!sr_nodoppler.doppler_shift());
  // print(Os) hides SpectrumEffect::print(Os, bool): known, bug 79
  std::ostringstream os;
  sr.SolarReferenceSpectrum::print(os);
  BOOST_CHECK_EQUAL(os.str(), "SolarReferenceSpectrum\n");
  std::vector<boost::shared_ptr<GenericObject>> sub = sr.subobject_list();
  BOOST_CHECK_EQUAL(static_cast<int>(sub.size()), 2);
  BOOST_CHECK(sub[0] == ref);
  BOOST_CHECK(sub[1] == doppler);
  // Linear interpolation, divided by the square of the distance
  Array<double, 1> g(2);
  g = 12950.0, 13050.0;
  SpectralDomain gd(g, units::inv_cm);
  Array<double, 1> expect(2), expect2(2);
  expect = 1.5e20 / 4.0, 3.0e20 / 4.0;
  expect2 = 1.5e20, 3.0e20;
  BOOST_CHECK_MATRIX_CLOSE(sr.solar_spectrum(gd).spectral_range().data(),
                           expect);
  BOOST_CHECK_MATRIX_CLOSE(
      sr_nodoppler.solar_spectrum(gd).spectral_range().data(), expect2);
  REFRACTOR_CHECK_SNAPSHOT("solar_spectrum",
                           sr.solar_spectrum(gd).spectral_range().data());
}

// A point outside of the reference spectrum was extrapolated
// Origin: review pass 1, I24 and decision 4
BOOST_AUTO_TEST_CASE(outside_of_spectrum)
{
  Array<double, 1> wl(3), irr(3), g(1);
  wl = 400, 410, 420;
  irr = 1, 2, 4;
  auto s =
      boost::make_shared<SolarReferenceSpectrum>(boost::make_shared<Spectrum>(
          SpectralDomain(wl, units::nm),
          SpectralRange(irr, Unit("ph / s / m^2 / micron"))));
  std::string archive = serialize_write_string(s);
  for(const auto& t :
      {s, serialize_read_string<SolarReferenceSpectrum>(archive)}) {
    g = 425;
    CHECK_THROW_EXCEPTION_CONTAINS(
        t->solar_spectrum(SpectralDomain(g, units::nm)),
        "the SolarReferenceSpectrum, 400 to 420 nm");
    g = 0.399;
    CHECK_THROW_EXCEPTION_CONTAINS(
        t->solar_spectrum(SpectralDomain(g, units::micron)),
        "The point 399 nm is outside of the range of");
    g = 420.001;
    BOOST_CHECK_CLOSE(t->solar_spectrum(SpectralDomain(g, units::nm))
                          .spectral_range()
                          .data()(0),
                      4.0002, 1e-6);
  }
}

BOOST_AUTO_TEST_SUITE_END()

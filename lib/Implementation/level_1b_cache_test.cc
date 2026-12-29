#include "unit_test_support.h"
#include "level_1b_cache.h"
#include "example_level_1b.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(level_1b_cache, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<HdfFile> hfile = boost::make_shared<HdfFile>(
      test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1b l1b_ex = ExampleLevel1b(hfile, "2014090915251774");
  Level1bCache l1b_cache(l1b_ex);

  BOOST_CHECK_EQUAL(l1b_cache.number_spectrometer(), 3);

  BOOST_CHECK_CLOSE(l1b_cache.latitude(0).value, -29.802030563354492, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.latitude(1).value, -29.802614212036133, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.latitude(2).value, -29.803081512451172, 1e-4);

  BOOST_CHECK_CLOSE(l1b_cache.solar_zenith(0).value, 43.490657806396484, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.solar_zenith(1).value, 43.491470336914062, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.solar_zenith(2).value, 43.492301940917969, 1e-4);

  BOOST_CHECK_CLOSE(l1b_cache.solar_azimuth(0).value, 319.0213623046875, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.solar_azimuth(1).value, 319.02096557617188, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.solar_azimuth(2).value, 319.02029418945312, 1e-4);

  BOOST_CHECK_CLOSE(l1b_cache.altitude(0).value, 0, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.altitude(1).value, 0, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.altitude(2).value, 0, 1e-4);

  BOOST_CHECK_CLOSE(l1b_cache.sounding_zenith(0).value, 34.251796722412109,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.sounding_zenith(1).value, 34.244930267333984,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.sounding_zenith(2).value, 34.242877960205078,
                    1e-4);

  BOOST_CHECK_CLOSE(l1b_cache.sounding_azimuth(0).value, 138.78759765625, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.sounding_azimuth(1).value, 138.78660583496094,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.sounding_azimuth(2).value, 138.79510498046875,
                    1e-4);

  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(0)(0), 0.5, 1e-8);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(0)(1), 0.49999275803565979,
                    1e-8);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(0)(2), -0.0026892200112342834,
                    1e-6);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(0)(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(1)(0), 0.5, 1e-8);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(1)(1), 0.4999927282333374,
                    1e-8);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(1)(2), -0.0026979264803230762,
                    1e-6);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(1)(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(2)(0), 0.5, 1e-8);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(2)(1), 0.49999341368675232,
                    1e-8);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(2)(2), -0.0025685979053378105,
                    1e-6);
  BOOST_CHECK_CLOSE(l1b_cache.stokes_coefficient(2)(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(l1b_cache.relative_velocity(0).value, 3350.394775390625,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cache.time(0).pgs_time(), 684429925.64504862, 1e-4);

  BOOST_CHECK_EQUAL(l1b_cache.radiance(0).data().extent(blitz::firstDim), 1016);
  BOOST_CHECK_CLOSE(l1b_cache.radiance(0).data()(1005), 6.0255898020264018e+19,
                    1e-4);
  BOOST_CHECK_EQUAL(l1b_cache.radiance(1).data().extent(blitz::firstDim), 1016);
  BOOST_CHECK_CLOSE(l1b_cache.radiance(1).data()(1005), 2.3494947203480289e+19,
                    1e-4);
  BOOST_CHECK_EQUAL(l1b_cache.radiance(2).data().extent(blitz::firstDim), 1016);
  BOOST_CHECK_CLOSE(l1b_cache.radiance(2).data()(1005), 8.0934638603730944e+18,
                    1e-4);

  BOOST_CHECK_EQUAL(l1b_cache.sample_grid(0).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cache.sample_grid(0).data()(1005), 0.7724454693899255,
                    1e-4);
  BOOST_CHECK_EQUAL(l1b_cache.sample_grid(1).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cache.sample_grid(1).data()(1005), 1.6214942358960505,
                    1e-4);
  BOOST_CHECK_EQUAL(l1b_cache.sample_grid(2).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cache.sample_grid(2).data()(1005), 2.082915352703643,
                    1e-4);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  boost::shared_ptr<HdfFile> hfile = boost::make_shared<HdfFile>(
      test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1b l1b_ex = ExampleLevel1b(hfile, "2014090915251774");
  boost::shared_ptr<Level1bCache> l1b_cache =
      boost::make_shared<Level1bCache>(l1b_ex);
  std::string d = serialize_write_string(l1b_cache);
  if(false)
    std::cerr << d;
  boost::shared_ptr<Level1bCache> l1b_cacher =
      serialize_read_string<Level1bCache>(d);
  BOOST_CHECK_EQUAL(l1b_cacher->number_spectrometer(), 3);

  BOOST_CHECK_CLOSE(l1b_cacher->latitude(0).value, -29.802030563354492, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->latitude(1).value, -29.802614212036133, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->latitude(2).value, -29.803081512451172, 1e-4);

  BOOST_CHECK_CLOSE(l1b_cacher->solar_zenith(0).value, 43.490657806396484,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->solar_zenith(1).value, 43.491470336914062,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->solar_zenith(2).value, 43.492301940917969,
                    1e-4);

  BOOST_CHECK_CLOSE(l1b_cacher->solar_azimuth(0).value, 319.0213623046875,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->solar_azimuth(1).value, 319.02096557617188,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->solar_azimuth(2).value, 319.02029418945312,
                    1e-4);

  BOOST_CHECK_CLOSE(l1b_cacher->altitude(0).value, 0, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->altitude(1).value, 0, 1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->altitude(2).value, 0, 1e-4);

  BOOST_CHECK_CLOSE(l1b_cacher->sounding_zenith(0).value, 34.251796722412109,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->sounding_zenith(1).value, 34.244930267333984,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->sounding_zenith(2).value, 34.242877960205078,
                    1e-4);

  BOOST_CHECK_CLOSE(l1b_cacher->sounding_azimuth(0).value, 138.78759765625,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->sounding_azimuth(1).value, 138.78660583496094,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->sounding_azimuth(2).value, 138.79510498046875,
                    1e-4);

  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(0)(0), 0.5, 1e-8);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(0)(1), 0.49999275803565979,
                    1e-8);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(0)(2),
                    -0.0026892200112342834, 1e-6);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(0)(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(1)(0), 0.5, 1e-8);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(1)(1), 0.4999927282333374,
                    1e-8);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(1)(2),
                    -0.0026979264803230762, 1e-6);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(1)(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(2)(0), 0.5, 1e-8);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(2)(1), 0.49999341368675232,
                    1e-8);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(2)(2),
                    -0.0025685979053378105, 1e-6);
  BOOST_CHECK_CLOSE(l1b_cacher->stokes_coefficient(2)(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(l1b_cacher->relative_velocity(0).value, 3350.394775390625,
                    1e-4);
  BOOST_CHECK_CLOSE(l1b_cacher->time(0).pgs_time(), 684429925.64504862, 1e-4);

  BOOST_CHECK_EQUAL(l1b_cacher->radiance(0).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cacher->radiance(0).data()(1005),
                    6.0255898020264018e+19, 1e-4);
  BOOST_CHECK_EQUAL(l1b_cacher->radiance(1).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cacher->radiance(1).data()(1005),
                    2.3494947203480289e+19, 1e-4);
  BOOST_CHECK_EQUAL(l1b_cacher->radiance(2).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cacher->radiance(2).data()(1005),
                    8.0934638603730944e+18, 1e-4);

  BOOST_CHECK_EQUAL(l1b_cacher->sample_grid(0).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cacher->sample_grid(0).data()(1005), 0.7724454693899255,
                    1e-4);
  BOOST_CHECK_EQUAL(l1b_cacher->sample_grid(1).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cacher->sample_grid(1).data()(1005), 1.6214942358960505,
                    1e-4);
  BOOST_CHECK_EQUAL(l1b_cacher->sample_grid(2).data().extent(blitz::firstDim),
                    1016);
  BOOST_CHECK_CLOSE(l1b_cacher->sample_grid(2).data()(1005), 2.082915352703643,
                    1e-4);
}

// Origin: plan FT4, triage D4. The array constructor, every setter, the
// partial radiance update and the index checks: the "simple editable
// Level 1B object" the class is kept for.
namespace {
boost::shared_ptr<Level1bCache> two_band_cache()
{
  Array<double, 1> lat(2), lon(2), szen(2), sazm(2), solzen(2), solazm(2),
      alt(2), rvel(2);
  lat = 10, 11;
  lon = 20, 21;
  szen = 30, 31;
  sazm = 40, 41;
  solzen = 50, 51;
  solazm = 60, 61;
  alt = 70, 71;
  rvel = 80, 81;
  Array<double, 2> stk(2, 4);
  stk = 1, 0, 0, 0, 0.5, 0.5, 0, 0;
  std::vector<boost::shared_ptr<SpectralDomain>> sg;
  std::vector<boost::shared_ptr<Time>> tm;
  std::vector<boost::shared_ptr<SpectralRange>> rad;
  for(int b = 0; b < 2; ++b) {
    Array<double, 1> wn(3), r(3), u(3);
    wn = 1000 + 10 * b, 1001 + 10 * b, 1002 + 10 * b;
    r = 1 + b, 2 + b, 3 + b;
    u = 0.1, 0.2, 0.3;
    sg.push_back(boost::make_shared<SpectralDomain>(wn, units::inv_cm));
    tm.push_back(boost::make_shared<Time>(Time::time_unix(1000.0 + b)));
    rad.push_back(
        boost::make_shared<SpectralRange>(r, Unit("W / cm^2 / sr / cm^-1"), u));
  }
  return boost::make_shared<Level1bCache>(lat, lon, szen, sazm, solzen, solazm,
                                          alt, rvel, stk, sg, tm, rad);
}
}

BOOST_AUTO_TEST_CASE(array_constructor)
{
  boost::shared_ptr<Level1bCache> c = two_band_cache();
  BOOST_CHECK_EQUAL(c->number_spectrometer(), 2);
  for(int b = 0; b < 2; ++b) {
    BOOST_CHECK_EQUAL(c->latitude(b).value, 10 + b);
    BOOST_CHECK(c->latitude(b).units == units::deg);
    BOOST_CHECK_EQUAL(c->longitude(b).value, 20 + b);
    BOOST_CHECK_EQUAL(c->sounding_zenith(b).value, 30 + b);
    BOOST_CHECK_EQUAL(c->sounding_azimuth(b).value, 40 + b);
    BOOST_CHECK_EQUAL(c->solar_zenith(b).value, 50 + b);
    BOOST_CHECK_EQUAL(c->solar_azimuth(b).value, 60 + b);
    BOOST_CHECK_EQUAL(c->altitude(b).value, 70 + b);
    BOOST_CHECK(c->altitude(b).units == units::m);
    BOOST_CHECK_EQUAL(c->relative_velocity(b).value, 80 + b);
    BOOST_CHECK(c->relative_velocity(b).units == Unit("m/s"));
    BOOST_CHECK_CLOSE(c->time(b).unix_time(), 1000.0 + b, 1e-10);
    BOOST_CHECK_EQUAL(c->sample_grid(b).data()(0), 1000 + 10 * b);
    BOOST_CHECK_EQUAL(c->radiance(b).data()(2), 3 + b);
    BOOST_CHECK_EQUAL(c->radiance(b).uncertainty()(2), 0.3);
    BOOST_CHECK_EQUAL(c->radiance(b).units().name(), "W / cm^2 / sr / cm^-1");
  }
  BOOST_CHECK_EQUAL(c->stokes_coefficient(1)(0), 0.5);
  BOOST_CHECK_EQUAL(c->stokes_coefficient(1)(1), 0.5);
  std::ostringstream os;
  os << *c;
  BOOST_CHECK_EQUAL(os.str(), "Level1bCache");

  // Arguments of different sizes
  Array<double, 1> one(1), two(2);
  one = 0;
  two = 0;
  Array<double, 2> stk(2, 4);
  stk = 0;
  std::vector<boost::shared_ptr<SpectralDomain>> sg(2);
  std::vector<boost::shared_ptr<Time>> tm(2);
  std::vector<boost::shared_ptr<SpectralRange>> rad(2);
  BOOST_CHECK_THROW(
      Level1bCache(two, one, two, two, two, two, two, two, stk, sg, tm, rad),
      Exception);
  std::vector<boost::shared_ptr<Time>> tm1(1);
  BOOST_CHECK_THROW(
      Level1bCache(two, two, two, two, two, two, two, two, stk, sg, tm1, rad),
      Exception);
}

BOOST_AUTO_TEST_CASE(setters)
{
  boost::shared_ptr<Level1bCache> c = two_band_cache();
  c->set_latitude(1, DoubleWithUnit(-5, units::deg));
  c->set_longitude(1, DoubleWithUnit(-6, units::deg));
  c->set_sounding_zenith(1, DoubleWithUnit(1, units::deg));
  c->set_sounding_azimuth(1, DoubleWithUnit(2, units::deg));
  c->set_solar_zenith(1, DoubleWithUnit(3, units::deg));
  c->set_solar_azimuth(1, DoubleWithUnit(4, units::deg));
  c->set_altitude(1, DoubleWithUnit(5, units::m));
  c->set_relative_velocity(1, DoubleWithUnit(6, Unit("m/s")));
  c->set_time(1, Time::time_unix(5.0));
  BOOST_CHECK_EQUAL(c->latitude(1).value, -5);
  BOOST_CHECK_EQUAL(c->longitude(1).value, -6);
  BOOST_CHECK_EQUAL(c->sounding_zenith(1).value, 1);
  BOOST_CHECK_EQUAL(c->sounding_azimuth(1).value, 2);
  BOOST_CHECK_EQUAL(c->solar_zenith(1).value, 3);
  BOOST_CHECK_EQUAL(c->solar_azimuth(1).value, 4);
  BOOST_CHECK_EQUAL(c->altitude(1).value, 5);
  BOOST_CHECK_EQUAL(c->relative_velocity(1).value, 6);
  BOOST_CHECK_CLOSE(c->time(1).unix_time(), 5.0, 1e-10);
  // Band 0 untouched
  BOOST_CHECK_EQUAL(c->latitude(0).value, 10);
  BOOST_CHECK_EQUAL(c->altitude(0).value, 70);

  // The Stokes coefficients are copied: changing the array passed in
  // afterwards doesn't change the cache.
  Array<double, 1> stk(4);
  stk = 0.25, 0.25, 0.25, 0.25;
  c->set_stokes_coefficient(0, stk);
  stk = 9;
  BOOST_CHECK_EQUAL(c->stokes_coefficient(0)(3), 0.25);

  Array<double, 1> wn(2);
  wn = 0.76, 0.77;
  c->set_sample_grid(0, SpectralDomain(wn, units::micron));
  BOOST_CHECK_EQUAL(c->sample_grid(0).data().rows(), 2);
  BOOST_CHECK(c->sample_grid(0).units() == units::micron);

  // The whole radiance
  Array<double, 1> r(3), u(3);
  r = 7, 8, 9;
  u = 0.7, 0.8, 0.9;
  c->set_radiance(1, SpectralRange(r, Unit("ph / s / m^2 / micron / sr"), u));
  BOOST_CHECK_MATRIX_CLOSE(c->radiance(1).data(), r);
  BOOST_CHECK_EQUAL(c->radiance(1).units().name(),
                    "ph / s / m^2 / micron / sr");

  // Some pixels: the others keep their value and uncertainty, the units
  // are the new ones.
  Array<double, 1> rp(2), up(2);
  rp = 70, 90;
  up = 7, 9;
  std::vector<int> plist = {0, 2};
  c->set_radiance(0, SpectralRange(rp, Unit("W / cm^2 / sr / cm^-1"), up),
                  plist);
  Array<double, 1> rexpect(3), uexpect(3);
  rexpect = 70, 2, 90;
  uexpect = 7, 0.2, 9;
  BOOST_CHECK_MATRIX_CLOSE(c->radiance(0).data(), rexpect);
  BOOST_CHECK_MATRIX_CLOSE(c->radiance(0).uncertainty(), uexpect);
  std::vector<int> plist1 = {0};
  BOOST_CHECK_THROW(
      c->set_radiance(0, SpectralRange(rp, units::dimensionless, up), plist1),
      Exception);
}

BOOST_AUTO_TEST_CASE(index_checked)
{
  boost::shared_ptr<Level1bCache> c = two_band_cache();
  BOOST_CHECK_THROW(c->latitude(2), Exception);
  BOOST_CHECK_THROW(c->latitude(-1), Exception);
  BOOST_CHECK_THROW(c->radiance(2), Exception);
  BOOST_CHECK_THROW(c->sample_grid(2), Exception);
  BOOST_CHECK_THROW(c->time(2), Exception);
  BOOST_CHECK_THROW(c->stokes_coefficient(2), Exception);
  BOOST_CHECK_THROW(c->set_latitude(2, DoubleWithUnit(0, units::deg)),
                    Exception);
  BOOST_CHECK_THROW(c->set_radiance(2, c->radiance(0)), Exception);
}

// The radiance of some pixels was stored without looking at its units, and
// one with an uncertainty for a radiance without one wrote past the end of
// an array.
// Origin: review pass 1, I10
BOOST_AUTO_TEST_CASE(set_radiance_of_some_pixels)
{
  boost::shared_ptr<HdfFile> hfile = boost::make_shared<HdfFile>(
      test_data_dir() + "in/common/l1b_example_data.h5");
  Level1bCache c(ExampleLevel1b(hfile, "2014090915251774"));
  Array<double, 1> r(3), u(3), rnew(1), unew(1);
  r = 1, 2, 3;
  u = 0.1, 0.2, 0.3;
  rnew = 5;
  unew = 0.5;
  const Unit w("W / m^2"), mw("mW / m^2");
  c.set_radiance(0, SpectralRange(r, w, u));
  c.set_radiance(0, SpectralRange(rnew, mw, unew), {1});
  Array<double, 1> r_expect(3), u_expect(3);
  r_expect = 1, 0.005, 3;
  u_expect = 0.1, 0.0005, 0.3;
  BOOST_CHECK(c.radiance(0).units() == w);
  BOOST_CHECK_MATRIX_CLOSE(c.radiance(0).data(), r_expect);
  BOOST_CHECK_MATRIX_CLOSE(c.radiance(0).uncertainty(), u_expect);
  // Without a new uncertainty the old one stays
  c.set_radiance(0, SpectralRange(rnew, w), {2});
  BOOST_CHECK_EQUAL(c.radiance(0).data()(2), 5.0);
  BOOST_CHECK_MATRIX_CLOSE(c.radiance(0).uncertainty(), u_expect);
  BOOST_CHECK_THROW(c.set_radiance(0, SpectralRange(rnew, w), {3}), Exception);
  BOOST_CHECK_THROW(c.set_radiance(0, SpectralRange(rnew, w), {-1}), Exception);
  BOOST_CHECK_THROW(c.set_radiance(0, SpectralRange(rnew, Unit("m")), {1}),
                    Exception);
  // Neither has one
  c.set_radiance(0, SpectralRange(r, w));
  c.set_radiance(0, SpectralRange(rnew, mw), {1});
  BOOST_CHECK_MATRIX_CLOSE(c.radiance(0).data(), r_expect);
  BOOST_CHECK_EQUAL(c.radiance(0).uncertainty().rows(), 0);
  CHECK_THROW_EXCEPTION_CONTAINS(
      c.set_radiance(0, SpectralRange(rnew, w, unew), {1}),
      "has none for the other pixels");
}

BOOST_AUTO_TEST_SUITE_END()

#include "unit_test_support.h"
#include "level_1b_average.h"
#include "level_1b_cache.h"
#include "example_level_1b.h"
#include "fp_exception.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(level_1b_average, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<HdfFile> hf(
      new HdfFile(test_data_dir() + "in/common/l1b_example_data.h5"));

  std::vector<boost::shared_ptr<Level1b>> l1b;

  boost::shared_ptr<Level1b> l1b_1(new ExampleLevel1b(hf, "2014090915251774"));
  l1b.push_back(l1b_1);

  boost::shared_ptr<Level1b> l1b_2(new ExampleLevel1b(hf, "2014120112331638"));
  l1b.push_back(l1b_2);

  Level1bAverage h(l1b);
  BOOST_CHECK_EQUAL(h.number_spectrometer(), 3);
  blitz::Array<double, 2> st_expect(3, 4);
  st_expect = 0.5, 0.3677656278, -0.2218676396, 0.0, 0.5, 0.3678720668,
  -0.2218151002, 0.0, 0.5, 0.3678224012, -0.2217771686, 0.0;

  for(int i = 0; i < 3; ++i) {
    // Check that these are close enough, the value per spectrometer does vary
    BOOST_CHECK_CLOSE(h.latitude(i).value, -3.850e+01, 1e-1);
    BOOST_CHECK_CLOSE(h.solar_zenith(i).value, 3.986e+01, 1e-1);
    BOOST_CHECK_CLOSE(h.solar_azimuth(i).value, 3.1112e+02, 1e-2);
    BOOST_CHECK_CLOSE(h.altitude(i).value, 0.0, 1e-2);
    BOOST_CHECK_CLOSE(h.sounding_zenith(i).value, 3.148e+01, 1e-1);
    BOOST_CHECK_CLOSE(h.sounding_azimuth(i).value, 1.303e+02, 1e-1);

    BOOST_CHECK_MATRIX_CLOSE_TOL(h.stokes_coefficient(i),
                                 st_expect(i, Range::all()), 1e-4);
  }
  BOOST_CHECK_CLOSE(h.relative_velocity(0).value, 2.8214946289e+03, 1e-4);
  BOOST_CHECK_CLOSE(h.time(0).pgs_time(), 6.8442992565e+08, 1e-4);

  IfstreamCs expected_data(test_data_dir() + "expected/level_1b_average/basic");
  Array<double, 1> rad_expected, uncert_expected;
  expected_data >> rad_expected;
  expected_data >> uncert_expected;
  BOOST_CHECK_MATRIX_CLOSE_TOL(h.radiance(0).data(), rad_expected, 1e10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(h.radiance(0).uncertainty(), uncert_expected,
                               1e10);
}

// Origin: plan FT9 steps 4c and 4g
BOOST_AUTO_TEST_CASE(sample_grid_longitude_print)
{
  boost::shared_ptr<HdfFile> hf(
      new HdfFile(test_data_dir() + "in/common/l1b_example_data.h5"));
  std::vector<boost::shared_ptr<Level1b>> l1b;
  boost::shared_ptr<Level1b> l1b_1(new ExampleLevel1b(hf, "2014090915251774"));
  boost::shared_ptr<Level1b> l1b_2(new ExampleLevel1b(hf, "2014120112331638"));
  l1b.push_back(l1b_1);
  l1b.push_back(l1b_2);
  // The sample grid has to be the same in all the Level1b, and these
  // two soundings have different ones
  Level1bAverage h(l1b);
  CHECK_THROW_EXCEPTION_CONTAINS(
      h.sample_grid(0), "All instances of sample_grid(0) are not equal");
  std::vector<boost::shared_ptr<Level1b>> same(2, l1b_1);
  Level1bAverage hs(same);
  BOOST_CHECK_MATRIX_CLOSE(hs.sample_grid(0).data(),
                           l1b_1->sample_grid(0).data());
  // The longitude is the mean
  BOOST_CHECK_CLOSE(
      h.longitude(0).value,
      0.5 * (l1b_1->longitude(0).value + l1b_2->longitude(0).value), 1e-10);
  BOOST_CHECK(h.longitude(0).units == l1b_1->longitude(0).units);
  REFRACTOR_CHECK_SNAPSHOT("longitude_0", h.longitude(0).value);
  BOOST_CHECK_EQUAL(h.print_to_string(), "Level1bAverage");
}

// Origin: F0 step 9a, bug 215. The average was accumulated into the
// first Level1b's radiance array, which a Level1bCache hands out as its
// own storage: each call changed the cache and the average drifted.
BOOST_AUTO_TEST_CASE(first_level_1b_not_changed)
{
  boost::shared_ptr<HdfFile> hf(
      new HdfFile(test_data_dir() + "in/common/l1b_example_data.h5"));
  boost::shared_ptr<Level1b> l1b_1(new ExampleLevel1b(hf, "2014090915251774"));
  boost::shared_ptr<Level1b> l1b_2(new ExampleLevel1b(hf, "2014120112331638"));
  boost::shared_ptr<Level1b> cache(new Level1bCache(*l1b_1));
  std::vector<boost::shared_ptr<Level1b>> l1b;
  l1b.push_back(cache);
  l1b.push_back(l1b_2);
  Level1bAverage h(l1b);
  for(int i = 0; i < h.number_spectrometer(); ++i) {
    Array<double, 1> cache_before(cache->radiance(i).data().copy());
    Array<double, 1> unc_before(cache->radiance(i).uncertainty().copy());
    Array<double, 1> expect(
        0.5 * (l1b_1->radiance(i).data() + l1b_2->radiance(i).data()));
    Array<double, 1> first(h.radiance(i).data().copy());
    Array<double, 1> second(h.radiance(i).data().copy());
    BOOST_CHECK(all(cache->radiance(i).data() == cache_before));
    BOOST_CHECK(all(cache->radiance(i).uncertainty() == unc_before));
    BOOST_CHECK(all(first == second));
    BOOST_CHECK_MATRIX_CLOSE_TOL(first, expect, 1e-6 * max(abs(expect)));
  }
}

// The sounding azimuth was always the one of spectrometer 1, and an angle
// on both sides of 0 or 180 degrees averaged to the opposite direction.
// Origin: review pass 1, I15
BOOST_AUTO_TEST_CASE(angles)
{
  boost::shared_ptr<HdfFile> hf = boost::make_shared<HdfFile>(
      test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1b ex(hf, "2014090915251774");
  auto a = boost::make_shared<Level1bCache>(ex);
  auto b = boost::make_shared<Level1bCache>(ex);
  auto set = [](Level1bCache& L, int i, double Azimuth, double Longitude) {
    L.set_sounding_azimuth(i, DoubleWithUnit(Azimuth, units::deg));
    L.set_solar_azimuth(i, DoubleWithUnit(Azimuth, units::deg));
    L.set_longitude(i, DoubleWithUnit(Longitude, units::deg));
  };
  set(*a, 0, 350, 178);
  set(*b, 0, 20, -179);
  set(*a, 1, 100, 10);
  set(*b, 1, 110, 20);
  set(*a, 2, 10, -170);
  set(*b, 2, 330, 160);
  Level1bAverage avg({a, b});
  Array<double, 1> azimuth(3), longitude(3);
  azimuth = 5, 105, 350;
  longitude = 179.5, 15, 175;
  for(int i = 0; i < 3; ++i) {
    BOOST_CHECK_CLOSE(avg.sounding_azimuth(i).value, azimuth(i), 1e-10);
    BOOST_CHECK_CLOSE(avg.solar_azimuth(i).value, azimuth(i), 1e-10);
    BOOST_CHECK_CLOSE(avg.longitude(i).value, longitude(i), 1e-10);
  }
}

// Origin: review pass 1, I15
BOOST_AUTO_TEST_CASE(empty_list)
{
  CHECK_THROW_EXCEPTION_CONTAINS(
      Level1bAverage(std::vector<boost::shared_ptr<Level1b>>()),
      "needs at least one Level1b");
}

BOOST_AUTO_TEST_SUITE_END()

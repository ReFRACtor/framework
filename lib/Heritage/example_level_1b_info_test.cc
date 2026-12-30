#include <boost/make_shared.hpp>

#include "default_constant.h"
#include "unit_test_support.h"
#include <numbers>
#include "snapshot_test_support.h"
#include "hdf_file.h"
#include "fp_time.h"
#include "example_level_1b_info.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(example_level_1b_info, GlobalFixture)

BOOST_AUTO_TEST_CASE(level1b_list)
{
  float expected_lats[5] = {
      static_cast<float>(-29.802), static_cast<float>(-47.2022),
      static_cast<float>(29.7131), static_cast<float>(33.6253),
      static_cast<float>(35.1393)};
  int sensor_index = 0;
  ExampleLevel1bInfo ex_lev1_info(test_data_dir() +
                                  "in/common/l1b_example_data.h5");
  std::vector<boost::shared_ptr<Level1b>> level1b_series =
      ex_lev1_info.level1b_list();
  for(std::size_t i = 0; i < level1b_series.size(); i++) {
    BOOST_CHECK_CLOSE(level1b_series[i].get()->latitude(sensor_index).value,
                      expected_lats[i], 1e-3);
  }
}

BOOST_AUTO_TEST_CASE(obs_distance)
{
  DoubleWithUnit expected_dist(4249.6243199759228, "km");
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  boost::shared_ptr<HdfFile> h_file =
      boost::make_shared<HdfFile>(input_filename);
  ExampleLevel1bInfo example_level_1b_info(input_filename);
  boost::shared_ptr<Level1b> example_level_1b_ptr =
      boost::make_shared<ExampleLevel1b>(h_file, "2014090915251774");
  DoubleWithUnit dist =
      example_level_1b_info
          .obs_distance(std::move(example_level_1b_ptr), 0.0, 0.0)
          .convert(expected_dist.units);
  BOOST_CHECK_CLOSE(dist.value, expected_dist.value, 1e-8);
  h_file->close();
}

// Origin: modernization plan F2 (Boost.Geometry replaced), known arcs
BOOST_AUTO_TEST_CASE(obs_distance_known_arcs)
{
  ExampleLevel1bInfo info(test_data_dir() + "in/common/l1b_example_data.h5");
  const boost::shared_ptr<Level1b> l1b = info.level1b_list()[0];
  const double lat = l1b->latitude(0).value;
  const double lon = l1b->longitude(0).value;
  const double radius = DefaultConstant().equatorial_radius().value;
  const auto angle = [&](double Lat, double Lon) {
    return info.obs_distance(l1b, Lat, Lon, 0).value / radius;
  };
  const double degree = std::numbers::pi / 180;
  BOOST_CHECK_EQUAL(angle(lat, lon), 0.0);
  BOOST_CHECK_SMALL(angle(lat, lon + 360), 1e-12);
  // The other side of the sphere, and the poles
  BOOST_CHECK_CLOSE(angle(-lat, lon + 180), std::numbers::pi, 1e-5);
  BOOST_CHECK_CLOSE(angle(90, 0), (90 - lat) * degree, 1e-10);
  BOOST_CHECK_CLOSE(angle(-90, 77), (90 + lat) * degree, 1e-10);
  // Along the meridian, a close point also
  BOOST_CHECK_CLOSE(angle(lat + 1e-6, lon), 1e-6 * degree, 1e-6);
}

BOOST_AUTO_TEST_CASE(close_obs_distance)
{
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1bInfo example_level_1b_info(input_filename);
  int sensor_index = 0;
  DoubleWithUnit threshold(4250, "km");
  std::vector<boost::shared_ptr<Level1b>> found_close_obs =
      example_level_1b_info.close_obs(0.0, 0.0, threshold, sensor_index);

  std::vector<Time> expected_times = std::vector<Time>();
  expected_times.push_back(Time::time_unix(1410276325.6450486));

  for(std::size_t i = 0; i < found_close_obs.size(); i++) {
    BOOST_CHECK_EQUAL(found_close_obs[i].get()->time(sensor_index),
                      expected_times[i]);
  }
}

BOOST_AUTO_TEST_CASE(closest_obs_n_distance)
{
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1bInfo example_level_1b_info(input_filename);
  int sensor_index = 0;

  std::vector<boost::shared_ptr<Level1b>> closest_5 =
      example_level_1b_info.closest_obs_n(0.0, 0.0, 5, sensor_index);

  std::vector<Time> expected_times = std::vector<Time>();
  expected_times.push_back(Time::time_unix(1410276325.6450486));
  expected_times.push_back(Time::time_unix(1417437204.4190402));
  expected_times.push_back(Time::time_unix(1423009851.2847152));
  expected_times.push_back(Time::time_unix(1422843621.2577152));
  expected_times.push_back(Time::time_unix(1422926758.23139));

  for(std::size_t i = 0; i < closest_5.size(); i++) {
    BOOST_CHECK_EQUAL(closest_5[i].get()->time(sensor_index),
                      expected_times[i]);
  }
}

BOOST_AUTO_TEST_CASE(closest_obs_distance)
{
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1bInfo example_level_1b_info(input_filename);
  int sensor_index = 0;

  boost::shared_ptr<Level1b> closest =
      example_level_1b_info.closest_obs(0.0, 0.0, sensor_index);

  Time expected_time = Time::time_unix(1410276325.6450486);
  BOOST_CHECK_EQUAL(closest.get()->time(sensor_index), expected_time);
}

BOOST_AUTO_TEST_CASE(close_obs_time)
{
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1bInfo example_level_1b_info(input_filename);
  int sensor_index = 0;
  Time threshold = Time::time_unix(10);

  std::vector<boost::shared_ptr<Level1b>> found_close_obs =
      example_level_1b_info.close_obs(
          Time::parse_time("2014-09-09T15:25:34.645049Z"), threshold,
          sensor_index);

  std::vector<Time> expected_times = std::vector<Time>();
  expected_times.push_back(Time::time_unix(1410276325.6450486));

  for(std::size_t i = 0; i < found_close_obs.size(); i++) {
    BOOST_CHECK_EQUAL(found_close_obs[i].get()->time(sensor_index),
                      expected_times[i]);
  }
}

BOOST_AUTO_TEST_CASE(closest_obs_n_time)
{
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  ExampleLevel1bInfo example_level_1b_info(input_filename);
  int sensor_index = 0;

  std::vector<boost::shared_ptr<Level1b>> closest_5 =
      example_level_1b_info.closest_obs_n(
          Time::parse_time("2014-09-09T15:30:25.645049Z"), 5, sensor_index);

  std::vector<Time> expected_times = std::vector<Time>();

  expected_times.push_back(Time::time_unix(1410276325.6450486));
  expected_times.push_back(Time::time_unix(1417437204.4190402));
  expected_times.push_back(Time::time_unix(1422843621.2577152));
  expected_times.push_back(Time::time_unix(1422926758.23139));
  expected_times.push_back(Time::time_unix(1423009851.2847152));

  for(std::size_t i = 0; i < closest_5.size(); i++) {
    BOOST_CHECK_EQUAL(closest_5[i].get()->time(sensor_index),
                      expected_times[i]);
  }
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(accessors)
{
  std::string input_filename(test_data_dir() + "in/common/l1b_example_data.h5");
  boost::shared_ptr<HdfFile> h_file =
      boost::make_shared<HdfFile>(input_filename);
  ExampleLevel1bInfo info(h_file);
  BOOST_CHECK(info.input() == h_file);
  BOOST_CHECK_EQUAL(static_cast<int>(info.level1b_list().size()), 5);
}

// Origin: F0 step 9, bug 78
BOOST_AUTO_TEST_CASE(print)
{
  ExampleLevel1bInfo l1b_info(test_data_dir() +
                              "in/common/l1b_example_data.h5");
  std::ostringstream os;
  os << l1b_info;
  BOOST_CHECK_EQUAL(os.str(), "ExampleLevel1bInfo");
  BOOST_CHECK_EQUAL(l1b_info.print_to_string(), "ExampleLevel1bInfo");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(level_1b_info_closest_obs)
{
  ExampleLevel1bInfo info(test_data_dir() + "in/common/l1b_example_data.h5");
  // Level1bInfo::print is private (bug 78), it can't be called
  boost::shared_ptr<Level1b> c = info.Level1bInfo::closest_obs(
      Time::parse_time("2014-09-09T15:30:25.645049Z"), 0);
  BOOST_REQUIRE(c);
  REFRACTOR_CHECK_SNAPSHOT("closest_latitude", c->latitude(0).value);
  REFRACTOR_CHECK_SNAPSHOT("closest_longitude", c->longitude(0).value);
}

BOOST_AUTO_TEST_SUITE_END()

#include <functional>

#include "level_1b_info.h"
#include "default_constant.h"
#include "fp_serialize_support.h"
#include <algorithm>
#include <cmath>
#include <numbers>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void Level1bInfo::serialize(Archive& ar,
                            [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(Level1bInfo);

  // Dummy placeholder, just so we can have derived classes call
  // serialization of this. We use to have derived classes "know"
  // that the base class doesn't have anything. But seems better to
  // *always* have base classes do something, so we can add stuff in
  // the future w/o breaking a bunch of code.
  std::string p = "empty";
  ar& FP_NVP2("placeholder", p);
}

FP_IMPLEMENT(Level1bInfo);

namespace {
/// Angle in radians between two points on a sphere, given in degrees. The
/// haversine formula, which keeps its precision for close points.
double great_circle_angle(double Lat1, double Lon1, double Lat2, double Lon2)
{
  constexpr double deg_to_rad = std::numbers::pi / 180;
  const auto hav = [](double X) { return std::pow(std::sin(X / 2), 2); };
  const double lat1 = Lat1 * deg_to_rad;
  const double lat2 = Lat2 * deg_to_rad;
  const double dlon = Lon2 * deg_to_rad - Lon1 * deg_to_rad;
  const double a =
      hav(lat2 - lat1) + std::cos(lat1) * std::cos(lat2) * hav(dlon);
  // Rounding can put opposite points past 1
  return 2 * std::asin(std::sqrt(std::min(a, 1.0)));
}
} // namespace

DoubleWithUnit Level1bInfo::obs_distance(boost::shared_ptr<Level1b> level1b_ptr,
                                         double lat, double lon,
                                         int sensor_index)
{
  DefaultConstant cs;
  Level1b* level1b = level1b_ptr.get();
  DoubleWithUnit curr_lat = level1b->latitude(sensor_index);
  DoubleWithUnit curr_lon = level1b->longitude(sensor_index);
  return great_circle_angle(lat, lon, curr_lat.value, curr_lon.value) *
         cs.equatorial_radius();
}

bool Level1bInfo::compare_level1b_distance(
    const boost::shared_ptr<Level1b>& level1b_1,
    const boost::shared_ptr<Level1b>& level1b_2, double lat, double lon,
    int sensor_index)
{
  DoubleWithUnit obs1_dist =
      Level1bInfo::obs_distance(level1b_1, lat, lon, sensor_index);
  DoubleWithUnit obs2_dist =
      Level1bInfo::obs_distance(level1b_2, lat, lon, sensor_index)
          .convert(obs1_dist.units);
  return (std::abs(obs1_dist.value) < std::abs(obs2_dist.value));
}

bool Level1bInfo::compare_level1b_time(
    const boost::shared_ptr<Level1b>& level1b_1,
    const boost::shared_ptr<Level1b>& level1b_2, Time search_time,
    int sensor_index)
{
  double obs1_timediff =
      std::abs((level1b_1->time(sensor_index) - search_time));
  double obs2_timediff =
      std::abs((level1b_2->time(sensor_index) - search_time));
  return (obs1_timediff < obs2_timediff);
}

std::vector<boost::shared_ptr<Level1b>>
Level1bInfo::close_obs(double lat, double lon, DoubleWithUnit threshold,
                       int sensor_index)
{
  std::vector<boost::shared_ptr<Level1b>> all_level1b = level1b_list();

  std::vector<boost::shared_ptr<Level1b>> close_observations =
      std::vector<boost::shared_ptr<Level1b>>();
  for(const auto& level1b : all_level1b) {
    DoubleWithUnit dist =
        Level1bInfo::obs_distance(level1b, lat, lon, sensor_index)
            .convert(threshold.units);
    if(std::abs(threshold.value) - std::abs(dist.value) > 0) {
      close_observations.push_back(level1b);
    }
  }
  return close_observations;
}

std::vector<boost::shared_ptr<Level1b>>
Level1bInfo::closest_obs_n(double lat, double lon, int n, int sensor_index)
{
  std::vector<boost::shared_ptr<Level1b>> all_level1b = level1b_list();
  auto compare_level1b_latlon =
      std::bind(Level1bInfo::compare_level1b_distance, std::placeholders::_1,
                std::placeholders::_2, lat, lon, sensor_index);
  std::ranges::sort(all_level1b, compare_level1b_latlon);

  std::vector<boost::shared_ptr<Level1b>> closest_observations =
      std::vector<boost::shared_ptr<Level1b>>();
  for(int obs_num = 0;
      (obs_num < n) && (obs_num < static_cast<int>(all_level1b.size()));
      obs_num++) {
    closest_observations.push_back(
        all_level1b[static_cast<std::size_t>(obs_num)]);
  }
  return closest_observations;
}

boost::shared_ptr<Level1b> Level1bInfo::closest_obs(double lat, double lon,
                                                    int sensor_index)
{
  std::vector<boost::shared_ptr<Level1b>> closest =
      closest_obs_n(lat, lon, 1, sensor_index);
  if(!closest.empty()) {
    return closest.front();
  }
  return boost::shared_ptr<Level1b>();
}

std::vector<boost::shared_ptr<Level1b>>
Level1bInfo::close_obs(Time search_time, Time threshold, int sensor_index)
{
  std::vector<boost::shared_ptr<Level1b>> all_level1b = level1b_list();

  std::vector<boost::shared_ptr<Level1b>> close_observations =
      std::vector<boost::shared_ptr<Level1b>>();
  for(const auto& level1b : all_level1b) {
    double timediff = std::abs(level1b->time(sensor_index) - search_time);
    if(std::abs(threshold.unix_time()) - timediff > 0) {
      close_observations.push_back(level1b);
    }
  }

  return close_observations;
}

std::vector<boost::shared_ptr<Level1b>>
Level1bInfo::closest_obs_n(Time search_time, int n, int sensor_index)
{
  std::vector<boost::shared_ptr<Level1b>> all_level1b = level1b_list();
  auto compare_level1b_timediff =
      std::bind(Level1bInfo::compare_level1b_time, std::placeholders::_1,
                std::placeholders::_2, search_time, sensor_index);
  std::ranges::sort(all_level1b, compare_level1b_timediff);

  std::vector<boost::shared_ptr<Level1b>> closest_observations =
      std::vector<boost::shared_ptr<Level1b>>();
  for(int obs_num = 0;
      (obs_num < n) && (obs_num < static_cast<int>(all_level1b.size()));
      obs_num++) {
    closest_observations.push_back(
        all_level1b[static_cast<std::size_t>(obs_num)]);
  }
  return closest_observations;
}

boost::shared_ptr<Level1b> Level1bInfo::closest_obs(Time search_time,
                                                    int sensor_index)
{
  std::vector<boost::shared_ptr<Level1b>> closest =
      closest_obs_n(search_time, 1, sensor_index);
  if(!closest.empty()) {
    return closest.front();
  }
  return boost::shared_ptr<Level1b>();
}

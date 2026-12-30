#include "level_1b_average.h"
#include "fp_serialize_support.h"
#include <cmath>
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void Level1bAverage::serialize(Archive& ar,
                               [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(Level1b) & FP_NVP(l1b);
}

FP_IMPLEMENT(Level1bAverage);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(Level1bAverage, Level1b)
.def(luabind::constructor<const std::vector<boost::shared_ptr<Level1b> > &>())
REGISTER_LUA_END()
// clang-format on
#endif

Level1bAverage::Level1bAverage(
    const std::vector<boost::shared_ptr<Level1b>>& Data)
  : l1b(Data)
{
  if(l1b.empty())
    throw Exception("Level1bAverage needs at least one Level1b");
}

//-----------------------------------------------------------------------
/// Average of an angle that goes round the circle (a longitude or an
/// azimuth). 359 and 1 degrees average to 0, not to 180, so we average the
/// differences from the first angle. The result is in the range the
/// angles are given in, -180 to 180 or 0 to 360.
//-----------------------------------------------------------------------

DoubleWithUnit
Level1bAverage::average_angle(DoubleWithUnit (Level1b::*Angle)(int) const,
                              int i) const
{
  const DoubleWithUnit first = ((*l1b[0]).*Angle)(i);
  const double circle =
      DoubleWithUnit(360, units::deg).convert(first.units).value;
  double sum = 0;
  bool have_negative = false;
  for(const boost::shared_ptr<Level1b>& f : l1b) {
    const double a = ((*f).*Angle)(i).convert(first.units).value;
    have_negative = have_negative || a < 0;
    sum += std::remainder(a - first.value, circle);
  }
  double res = first.value + sum / static_cast<double>(l1b.size());
  const double upper = (have_negative ? circle / 2 : circle);
  if(res >= upper)
    res -= circle;
  else if(res < upper - circle)
    res += circle;
  return DoubleWithUnit(res, first.units);
}

int Level1bAverage::number_spectrometer() const
{
  assert_field_equal(&Level1b::number_spectrometer, "number_spectrometer");
  return l1b[0]->number_spectrometer();
}

DoubleWithUnit Level1bAverage::relative_velocity(int Sensor_index) const
{
  DoubleWithUnit sum(0, l1b[0]->relative_velocity(Sensor_index).units);
  for(const boost::shared_ptr<Level1b>& f : l1b)
    sum += f->relative_velocity(Sensor_index);
  return sum / (static_cast<int>(l1b.size()));
}

Time Level1bAverage::time(int Sensor_index) const
{
  return l1b[0]->time(Sensor_index);
}

SpectralDomain Level1bAverage::sample_grid(int Sensor_index) const
{
  assert_field_equal(&Level1b::sample_grid, "sample_grid", Sensor_index);
  return l1b[0]->sample_grid(Sensor_index);
}

DoubleWithUnit Level1bAverage::latitude(int i) const
{
  DoubleWithUnit sum(0, l1b[0]->latitude(i).units);
  for(const boost::shared_ptr<Level1b>& f : l1b)
    sum += f->latitude(i);
  return sum / (static_cast<int>(l1b.size()));
}

DoubleWithUnit Level1bAverage::longitude(int i) const
{
  return average_angle(&Level1b::longitude, i);
}

DoubleWithUnit Level1bAverage::sounding_zenith(int i) const
{
  DoubleWithUnit sum(0, l1b[0]->sounding_zenith(i).units);
  for(const boost::shared_ptr<Level1b>& f : l1b)
    sum += f->sounding_zenith(i);
  return sum / (static_cast<int>(l1b.size()));
}

DoubleWithUnit Level1bAverage::sounding_azimuth(int i) const
{
  return average_angle(&Level1b::sounding_azimuth, i);
}

Array<double, 1> Level1bAverage::stokes_coefficient(int i) const
{
  Array<double, 1> res(l1b[0]->stokes_coefficient(i).rows());
  res = 0;
  for(const boost::shared_ptr<Level1b>& f : l1b)
    res += f->stokes_coefficient(i);
  res /= static_cast<int>(l1b.size());
  return res;
}

DoubleWithUnit Level1bAverage::solar_zenith(int i) const
{
  DoubleWithUnit sum(0, l1b[0]->solar_zenith(i).units);
  for(const boost::shared_ptr<Level1b>& f : l1b)
    sum += f->solar_zenith(i);
  return sum / (static_cast<int>(l1b.size()));
}

DoubleWithUnit Level1bAverage::solar_azimuth(int i) const
{
  return average_angle(&Level1b::solar_azimuth, i);
}

DoubleWithUnit Level1bAverage::altitude(int i) const
{
  DoubleWithUnit sum(0, l1b[0]->altitude(i).units);
  for(const boost::shared_ptr<Level1b>& f : l1b)
    sum += f->altitude(i);
  return sum / (static_cast<int>(l1b.size()));
}

SpectralRange Level1bAverage::radiance(int Sensor_index) const
{
  SpectralRange t = l1b[0]->radiance(Sensor_index);
  // A copy: a Level1b may hand out its own storage (Level1bCache does),
  // which the sum below would otherwise change.
  Array<double, 1> rad(t.data().copy());
  Array<double, 1> sum(rad.shape());
  sum = 0;
  bool have_uncertainty = (t.uncertainty().rows() > 0);
  if(have_uncertainty)
    sum += sqr(t.uncertainty());
  for(int i = 1; i < static_cast<int>(l1b.size()); ++i) {
    SpectralRange t2 = l1b[static_cast<std::size_t>(i)]->radiance(Sensor_index);
    rad += t2.data() * FullPhysics::conversion(t2.units(), t.units());
    if(have_uncertainty)
      sum += sqr(t2.uncertainty() *
                 FullPhysics::conversion(t2.units(), t.units()));
  }
  rad /= (static_cast<int>(l1b.size()));
  Array<double, 1> uncer;
  if(have_uncertainty)
    uncer.reference(Array<double, 1>(sqrt(sum) / static_cast<int>(l1b.size())));
  return SpectralRange(rad, t.units(), uncer);
}

template<typename T>
bool Level1bAverage::check_field_equal(T&& check_field) const
{
  auto first_result = std::bind(check_field, l1b[0])();
  for(const boost::shared_ptr<Level1b>& f : l1b) {
    if(std::bind(check_field, f)() != first_result) {
      return false;
    }
  }
  return true;
}

template<typename T>
bool Level1bAverage::check_field_equal(T&& check_field, int arg1) const
{
  auto first_result = std::bind(check_field, l1b[0], arg1)();
  for(const boost::shared_ptr<Level1b>& f : l1b) {
    if(std::bind(check_field, f, arg1)() != first_result) {
      return false;
    }
  }
  return true;
}

template<typename T>
void Level1bAverage::assert_field_equal(T&& check_field, const char* Name) const
{
  bool field_equal = check_field_equal(check_field);
  if(!field_equal) {
    Exception e;
    e << "All instances of " << Name
      << " are not equal in the Level1b being averaged.\n";
    throw e;
  }
}

template<typename T>
void Level1bAverage::assert_field_equal(T&& check_field, const char* Name,
                                        int arg1) const
{
  bool field_equal = check_field_equal(check_field, arg1);
  if(!field_equal) {
    Exception e;
    e << "All instances of " << Name << "(" << arg1
      << ") are not equal in the Level1b being averaged.\n";
    throw e;
  }
}

void Level1bAverage::print(std::ostream& Os) const
{
  Os << "Level1bAverage";
}

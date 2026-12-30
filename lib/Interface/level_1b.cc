#include "level_1b.h"
#include "fe_disable_exception.h"
#include "fp_serialize_support.h"
#include <chrono>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void Level1b::serialize(Archive& ar,
                        [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(Level1b);

  // Dummy placeholder, just so we can have derived classes call
  // serialization of this. We use to have derived classes "know"
  // that the base class doesn't have anything. But seems better to
  // *always* have base classes do something, so we can add stuff in
  // the future w/o breaking a bunch of code.
  std::string p = "empty";
  ar& FP_NVP2("placeholder", p);
}

FP_IMPLEMENT(Level1b);

#ifdef HAVE_LUA

// Convenience function to give us solar zenith, relative azimuth,
// stokes_coefficents, and sounding azimuth in different forms for Lua

blitz::Array<double, 1> level_1b_sza(const Level1b& Lev1)
{
  blitz::Array<double, 1> res(Lev1.number_spectrometer());
  for(int i = 0; i < res.rows(); ++i)
    res(i) = Lev1.solar_zenith(i).convert(units::deg).value;
  return res;
}

double level_1b_sza_i(const Level1b& Lev1, int Sensor_index)
{
  return Lev1.solar_zenith(Sensor_index).convert(units::deg).value;
}

blitz::Array<double, 1> level_1b_zen(const Level1b& Lev1)
{
  blitz::Array<double, 1> res(Lev1.number_spectrometer());
  for(int i = 0; i < res.rows(); ++i)
    res(i) = Lev1.sounding_zenith(i).convert(units::deg).value;
  return res;
}

double level_1b_zen_i(const Level1b& Lev1, int Sensor_index)
{
  return Lev1.sounding_zenith(Sensor_index).convert(units::deg).value;
}

blitz::Array<double, 1> level_1b_azm(const Level1b& Lev1)
{
  blitz::Array<double, 1> res(Lev1.number_spectrometer());
  for(int i = 0; i < res.rows(); ++i) {
    res(i) = Lev1.relative_azimuth(i).convert(units::deg).value;
  }
  return res;
}

double level_1b_azm_i(const Level1b& Lev1, int Sensor_index)
{
  return Lev1.relative_azimuth(Sensor_index).convert(units::deg).value;
}

blitz::Array<double, 2> level_1b_stokes(const Level1b& Lev1)
{
  blitz::Array<double, 2> res(Lev1.number_spectrometer(), 4);
  for(int i = 0; i < res.rows(); ++i)
    res(i, blitz::Range::all()) = Lev1.stokes_coefficient(i);
  return res;
}

blitz::Array<double, 1> level_1b_radiance(const Level1b& Lev1, int Sensor_index)
{
  return Lev1.radiance(Sensor_index).data();
}

blitz::Array<double, 1> level_1b_uncertainty(const Level1b& Lev1,
                                             int Sensor_index)
{
  return Lev1.radiance(Sensor_index).uncertainty();
}

ArrayWithUnit<double, 1> level_1b_uncertainty_with_unit(const Level1b& Lev1,
                                                        int Sensor_index)
{
  return ArrayWithUnit<double, 1>(Lev1.radiance(Sensor_index).uncertainty(),
                                  Lev1.radiance(Sensor_index).units());
}

ArrayWithUnit<double, 1> level_1b_radiance_with_unit(const Level1b& Lev1,
                                                     int Sensor_index)
{
  return ArrayWithUnit<double, 1>(Lev1.radiance(Sensor_index).data(),
                                  Lev1.radiance(Sensor_index).units());
}

SpectralRange level_1b_radiance_spectral_range(const Level1b& Lev1,
                                               int Sensor_index)
{
  return Lev1.radiance(Sensor_index);
}

double level_1b_relative_velocity(const Level1b& Lev1, int i)
{
  return Lev1.relative_velocity(i).value;
}

namespace {
using TimePoint = std::chrono::sys_time<std::chrono::microseconds>;

std::chrono::year_month_day level_1b_date(const Level1b& Lev1, int i)
{
  const TimePoint t = Lev1.time(i);
  return std::chrono::floor<std::chrono::days>(t);
}

std::chrono::hh_mm_ss<std::chrono::microseconds>
level_1b_time_of_day(const Level1b& Lev1, int i)
{
  const TimePoint t = Lev1.time(i);
  return std::chrono::hh_mm_ss(t - std::chrono::floor<std::chrono::days>(t));
}
}

int level_1b_year(const Level1b& Lev1, int i)
{
  return static_cast<int>(level_1b_date(Lev1, i).year());
}

int level_1b_month(const Level1b& Lev1, int i)
{
  return static_cast<int>(
      static_cast<unsigned>(level_1b_date(Lev1, i).month()));
}

int level_1b_day(const Level1b& Lev1, int i)
{
  return static_cast<int>(static_cast<unsigned>(level_1b_date(Lev1, i).day()));
}

int level_1b_hour(const Level1b& Lev1, int i)
{
  return static_cast<int>(level_1b_time_of_day(Lev1, i).hours().count());
}

int level_1b_minute(const Level1b& Lev1, int i)
{
  return static_cast<int>(level_1b_time_of_day(Lev1, i).minutes().count());
}

int level_1b_second(const Level1b& Lev1, int i)
{
  return static_cast<int>(level_1b_time_of_day(Lev1, i).seconds().count());
}

/// Counted from 0, as tm_yday is
int level_1b_dayofyear(const Level1b& Lev1, int i)
{
  const std::chrono::year_month_day date = level_1b_date(Lev1, i);
  const std::chrono::sys_days new_year = date.year() / std::chrono::January / 1;
  return static_cast<int>((std::chrono::sys_days(date) - new_year).count());
}

DoubleWithUnit l1b_signal_no_indexes(const boost::shared_ptr<Level1b>& l1b,
                                     int Sensor_index)
{
  return l1b->signal(Sensor_index, std::vector<int>());
}

#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(Level1b)
.def("number_spectrometer", &Level1b::number_spectrometer)
.def("latitude", &Level1b::latitude)
.def("longitude", &Level1b::longitude)
.def("altitude", &Level1b::altitude)
.def("sza", &level_1b_sza)
.def("sza", &level_1b_sza_i)
.def("sza_with_unit", &Level1b::solar_zenith)
.def("azm", &level_1b_azm)
.def("azm", &level_1b_azm_i)
.def("azm_with_unit", &Level1b::relative_azimuth)
.def("zen", &level_1b_zen)
.def("zen", &level_1b_zen_i)
.def("zen_with_unit", &Level1b::sounding_zenith)
.def("stokes_coef", &level_1b_stokes)
.def("year", &level_1b_year)
.def("month", &level_1b_month)
.def("day", &level_1b_day)
.def("hour", &level_1b_hour)
.def("minute", &level_1b_minute)
.def("second", &level_1b_second)
.def("dayofyear", &level_1b_dayofyear)
.def("radiance", &level_1b_radiance)
.def("uncertainty", &level_1b_uncertainty)
.def("uncertainty_with_unit", &level_1b_uncertainty_with_unit)
.def("radiance_with_unit", &level_1b_radiance_with_unit)
.def("radiance_spectral_range", &level_1b_radiance_spectral_range)
.def("signal", &Level1b::signal)
.def("signal", &l1b_signal_no_indexes)
.def("relative_velocity", &level_1b_relative_velocity)
.def("time", &Level1b::time)
REGISTER_LUA_END()

// typedef to distinguish between copying value or moving value (C++11) push_back prototoypes 
typedef void(std::vector<boost::shared_ptr<Level1b> >::*pbt1)(
        const std::vector<boost::shared_ptr<Level1b> >::value_type&);

REGISTER_LUA_CLASS_NAME(std::vector<boost::shared_ptr<Level1b> >,
                        VectorLevel1b)
.def(luabind::constructor<>())
.def("push_back", ((pbt1) &std::vector<boost::shared_ptr<Level1b> >::push_back))
REGISTER_LUA_END()
// clang-format on
#endif

// Azimuth is modified because the convention used by the OCO L1B file is to
// take both solar and observation angles as viewed from an observer
// standing in the FOV.  In this convention, the convention for glint
// would be a relative azimuth difference of 180 degrees, as the
// spacecraft and sun would be on opposite sides of the sky. However, the
// radiative transfer convention is that the azimuth angles must be the
// same for glint (it is "follow the photons" convention). However, we'd
// like the solar azimuth to not be changed, so as to continue to agree
// with zenith, so this change of the observation azimuth has the effect
// of putting everything in a "reverse follow-the-photons" convention,
// where we look from the satellite to the FOV, then from the FOV to the
// sun.  Note that because of an old historical reason, however, both
// zenith angles remain > 0 and < 90, even in the RT convention.

DoubleWithUnit Level1b::relative_azimuth(int Sensor_index) const
{
  Unit orig_unit = sounding_azimuth(Sensor_index).units;
  double res =
      (180 + sounding_azimuth(Sensor_index).convert(units::deg).value) -
      solar_azimuth(Sensor_index).convert(units::deg).value;

  if(res > 360)
    res -= 360;
  else if(res < 0)
    res += 360;

  return DoubleWithUnit(res, units::deg).convert(orig_unit);
}

DoubleWithUnit Level1b::signal(int Sensor_index,
                               const std::vector<int>& Sample_indexes) const
{
  // Basically a copy of what is in ErrorAnalysis::signal
  FeDisableException disable_fp;
  const int nrad = 10;
  SpectralRange rad(radiance(Sensor_index));

  if(rad.data().rows() == 0) {
    return DoubleWithUnit(0, rad.units());
  }

  // Copy either the whole data if no sample index list is used
  // or only selected samples indexes listed in Sample_indexes
  Array<double, 1> used_rad;
  if(Sample_indexes.empty()) {
    used_rad.resize(rad.data().rows());
    used_rad = rad.data();
  } else {
    used_rad.resize(static_cast<int>(Sample_indexes.size()));
    for(int samp_idx = 0; samp_idx < static_cast<int>(Sample_indexes.size());
        samp_idx++) {
      used_rad(samp_idx) =
          rad.data()(Sample_indexes[static_cast<std::size_t>(samp_idx)]);
    }
  }
  std::sort(used_rad.data(),
            used_rad.data() + used_rad.rows()); // Min to max value
  used_rad.reverseSelf(firstDim);               // Now max to min value
  Range avg_range(0, std::min(nrad - 1, used_rad.rows() - 1));
  return DoubleWithUnit(sum(used_rad(avg_range) / avg_range.length()),
                        rad.units());
}

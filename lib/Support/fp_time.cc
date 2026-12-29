#include "fp_time.h"
#include <cmath>
#include <format>
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace boost::posix_time;
using namespace boost::gregorian;

template<class Archive>
void Time::serialize(Archive& ar, [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(Time);
  ar& FP_NVP_(unix_time);
}

FP_IMPLEMENT(Time);

//-----------------------------------------------------------------------
/// Create from a boost posix time.
//-----------------------------------------------------------------------

Time::Time(const boost::posix_time::ptime& t)
{
  const ptime epoch(date(1970, 1, 1), time_duration(0, 0, 0, 0));
  unix_time_ = static_cast<double>((t - epoch).ticks()) /
               (static_cast<double>(time_duration::ticks_per_second()));
}

//-----------------------------------------------------------------------
/// Convert to a boost ptime.
//-----------------------------------------------------------------------

Time::operator boost::posix_time::ptime() const
{
  return ptime(
      date(1970, 1, 1),
      time_duration(
          0, 0, 0,
          static_cast<long>(
              floor(unix_time() * time_duration::ticks_per_second() + 0.5))));
}

//-----------------------------------------------------------------------
/// Calculate the fractional day of the year. This is the day of the
/// year, counted from 1, plus the fractional part of the time of day:
/// midnight January 1 is 1.0, noon January 1 is 1.5.
//-----------------------------------------------------------------------

double Time::frac_day_of_year() const
{
  ptime pt(*this);
  return pt.date().day_of_year() +
         static_cast<double>(pt.time_of_day().total_microseconds()) /
             (24 * 60 * 60 * 1e6);
}

//-----------------------------------------------------------------------
/// Calculate the fractional year. This is the year plus the fractional
/// part of it, from 0 at midnight January 1 to 1 a year later.
//-----------------------------------------------------------------------

double Time::frac_year() const
{
  ptime pt(*this);
  // Fractional part of the year. Do it this way to account for leap years
  // Use total_microseconds for greater precision
  double frac =
      double((pt - ptime(date(pt.date().year(), 1, 1))).total_microseconds()) /
      double((ptime(date(pt.date().year() + 1, 1, 1)) -
              ptime(date(pt.date().year(), 1, 1)))
                 .total_microseconds());
  return pt.date().year() + frac;
}

//-----------------------------------------------------------------------
/// Parse CCSDS format time (e.g., "1996-07-03T04:13:57.987654Z")
//-----------------------------------------------------------------------

Time Time::parse_time(const std::string& Time_string)
{
  std::string tstring(Time_string);

  // boost::posix_time::time_from_string can't directly read CCSDS
  // format strings, but it can read something very close to
  // this. Massage the string into a format that time_from_string can
  // read.
  if(tstring.contains('T'))
    tstring[tstring.find('T')] = ' ';
  tstring = tstring.substr(0, tstring.find('Z'));
  return Time(boost::posix_time::time_from_string(tstring));
}

//-----------------------------------------------------------------------
/// Convert to CCSDS format.
//-----------------------------------------------------------------------

std::string Time::to_string() const
{
  // Not to_iso_extended_string, which writes the numbers as the global
  // locale does (12:00:00.500.000 in a German one).
  const ptime pt(*this);
  const auto ymd = pt.date().year_month_day();
  const time_duration tod = pt.time_of_day();
  std::string t = std::format(
      "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}", static_cast<int>(ymd.year),
      static_cast<int>(ymd.month.as_number()), static_cast<int>(ymd.day),
      tod.hours(), tod.minutes(), tod.seconds());
  if(tod.fractional_seconds() != 0)
    t += std::format(".{:0{}}", tod.fractional_seconds(),
                     static_cast<int>(time_duration::num_fractional_digits()));
  return t + "Z";
}

#include "fp_time.h"
#include <cmath>
#include <format>
#include <string_view>
#include "fp_exception.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void Time::serialize(Archive& ar, [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(Time);
  ar& FP_NVP_(unix_time);
}

FP_IMPLEMENT(Time);

namespace {
using Microseconds = std::chrono::microseconds;
using TimePoint = std::chrono::sys_time<Microseconds>;

/// The date and the time of day of a time point.
struct DayAndTime {
  explicit DayAndTime(const TimePoint& t)
    : day(std::chrono::floor<std::chrono::days>(t)), ymd(day),
      time_of_day(t - day)
  {
  }
  std::chrono::sys_days day;
  std::chrono::year_month_day ymd;
  Microseconds time_of_day;
};

std::chrono::sys_days new_year(std::chrono::year y)
{
  return y / std::chrono::January / 1;
}

//-----------------------------------------------------------------------
/// Reads a time from left to right.
//-----------------------------------------------------------------------

class TimeReader {
public:
  explicit TimeReader(std::string_view s) : rest(s) {}
  bool at_end() const { return rest.empty(); }

  /// Skip the character if it is next.
  bool skip(char c)
  {
    if(!rest.starts_with(c))
      return false;
    rest.remove_prefix(1);
    return true;
  }

  /// Read a number of min_digit to max_digit digits. False if there
  /// isn't one, or if it has more digits.
  bool number(int min_digit, int max_digit, int& value)
  {
    int n = 0;
    value = 0;
    for(; is_digit(); ++n) {
      if(n == max_digit)
        return false;
      value = 10 * value + take_digit();
    }
    return n >= min_digit;
  }

  /// Read the digits after a decimal point as microseconds. Further
  /// digits are dropped, not rounded.
  int microsecond()
  {
    int value = 0;
    for(int scale = 100000; is_digit(); scale /= 10)
      value += scale * take_digit();
    return value;
  }

private:
  bool is_digit() const
  {
    return !rest.empty() && rest.front() >= '0' && rest.front() <= '9';
  }
  int take_digit()
  {
    const int d = rest.front() - '0';
    rest.remove_prefix(1);
    return d;
  }
  std::string_view rest;
};

//-----------------------------------------------------------------------
/// Parse a time, return false if it isn't one.
//-----------------------------------------------------------------------

bool read_time(std::string_view s, TimePoint& result)
{
  TimeReader r(s);
  int year = 0;
  int month = 0;
  int day = 0;
  if(!r.number(4, 4, year))
    return false;
  const char separator = (r.skip('/') ? '/' : '-');
  if(separator == '-' && !r.skip('-'))
    return false;
  if(!r.number(1, 2, month) || !r.skip(separator) || !r.number(1, 2, day))
    return false;
  if(!r.skip('T') && !r.skip(' '))
    return false;
  const std::chrono::year_month_day ymd{
      std::chrono::year(year), std::chrono::month(static_cast<unsigned>(month)),
      std::chrono::day(static_cast<unsigned>(day))};
  if(!ymd.ok() || year < 1400)
    return false;

  int hour = 0;
  int minute = 0;
  int second = 0;
  int microsecond = 0;
  if(!r.number(1, 2, hour))
    return false;
  if(r.skip(':')) {
    if(!r.number(1, 2, minute))
      return false;
    if(r.skip(':')) {
      if(!r.number(1, 2, second))
        return false;
      if(r.skip('.'))
        microsecond = r.microsecond();
    }
  }
  if(!r.at_end())
    return false;
  // 24:00:00 is the end of the day. Second 60 is a leap second, which
  // unix time doesn't have: it is the first second of the next minute.
  const bool end_of_day =
      (hour == 24 && minute == 0 && second == 0 && microsecond == 0);
  if((hour > 23 && !end_of_day) || minute > 59 || second > 60)
    return false;
  result = std::chrono::sys_days(ymd) + std::chrono::hours(hour) +
           std::chrono::minutes(minute) + std::chrono::seconds(second) +
           Microseconds(microsecond);
  return true;
}
}

//-----------------------------------------------------------------------
/// Create from a time point of the system clock.
//-----------------------------------------------------------------------

Time::Time(const std::chrono::sys_time<std::chrono::microseconds>& t)
  : unix_time_(static_cast<double>(t.time_since_epoch().count()) / 1e6)
{
}

//-----------------------------------------------------------------------
/// Convert to a time point of the system clock, rounded to the
/// microsecond. Throws an exception if the year isn't in 1400 to 9999.
//-----------------------------------------------------------------------

Time::operator std::chrono::sys_time<std::chrono::microseconds>() const
{
  const double us = std::floor(unix_time() * 1e6 + 0.5);
  const TimePoint first = new_year(std::chrono::year(1400));
  const TimePoint last = new_year(std::chrono::year(10000));
  // NaN first: comparing it raises the floating point exception that the
  // tests and some programs trap
  if(std::isnan(us) ||
     us < static_cast<double>(first.time_since_epoch().count()) ||
     us >= static_cast<double>(last.time_since_epoch().count())) {
    Exception e;
    e << "The unix time " << unix_time()
      << " is not in the years 1400 to 9999.";
    throw e;
  }
  return TimePoint(Microseconds(static_cast<Microseconds::rep>(us)));
}

//-----------------------------------------------------------------------
/// Calculate the fractional day of the year. This is the day of the
/// year, counted from 1, plus the fractional part of the time of day:
/// midnight January 1 is 1.0, noon January 1 is 1.5.
//-----------------------------------------------------------------------

double Time::frac_day_of_year() const
{
  const DayAndTime t(*this);
  const auto day_of_year = (t.day - new_year(t.ymd.year())).count() + 1;
  return static_cast<double>(day_of_year) +
         static_cast<double>(t.time_of_day.count()) / (24 * 60 * 60 * 1e6);
}

//-----------------------------------------------------------------------
/// Calculate the fractional year. This is the year plus the fractional
/// part of it, from 0 at midnight January 1 to 1 a year later.
//-----------------------------------------------------------------------

double Time::frac_year() const
{
  const TimePoint t(*this);
  const std::chrono::year year = DayAndTime(t).ymd.year();
  // Fractional part of the year. Do it this way to account for leap years
  const TimePoint start = new_year(year);
  const TimePoint end = new_year(year + std::chrono::years(1));
  const double frac = static_cast<double>((t - start).count()) /
                      static_cast<double>((end - start).count());
  return static_cast<int>(year) + frac;
}

//-----------------------------------------------------------------------
/// Parse CCSDS format time (e.g., "1996-07-03T04:13:57.987654Z").
///
/// Also accepted: a blank in place of the "T", no "Z" (the time is UTC
/// with or without it; what follows a "Z" is ignored), "/" between the
/// parts of the date, one digit for the month, day, hour, minute or
/// second, no seconds or no minutes and seconds, 24:00:00 for the end
/// of the day and second 60. Digits after the microseconds are dropped.
///
/// Anything else throws an exception. In particular a time zone offset
/// ("+01:00") does, it isn't applied.
//-----------------------------------------------------------------------

Time Time::parse_time(const std::string& Time_string)
{
  const std::string_view s(Time_string);
  TimePoint t;
  if(!read_time(s.substr(0, s.find('Z')), t)) {
    Exception e;
    e << "Can't read the time '" << Time_string
      << "'. Expected a UTC time such as 1996-07-03T04:13:57.987654Z, in the "
      << "years 1400 to 9999 and without a time zone offset.";
    throw e;
  }
  return Time(t);
}

//-----------------------------------------------------------------------
/// Convert to CCSDS format.
//-----------------------------------------------------------------------

std::string Time::to_string() const
{
  // Not a chrono format such as {:%S}, which writes the numbers as the
  // global locale does.
  const DayAndTime t(*this);
  const std::chrono::hh_mm_ss tod(t.time_of_day);
  std::string res = std::format(
      "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}", static_cast<int>(t.ymd.year()),
      static_cast<unsigned>(t.ymd.month()), static_cast<unsigned>(t.ymd.day()),
      tod.hours().count(), tod.minutes().count(), tod.seconds().count());
  if(tod.subseconds().count() != 0)
    res += std::format(".{:06}", tod.subseconds().count());
  return res + "Z";
}

#include "fp_time.h"
#include "fp_exception.h"
#include "unit_test_support.h"
#include <chrono>
#include <limits>
#include <locale>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(fp_time, GlobalFixture)
BOOST_AUTO_TEST_CASE(basic_test)
{
  Time t = Time::time_unix(100.0);
  BOOST_CHECK_CLOSE(t.unix_time(), 100.0, 1e-6);
  BOOST_CHECK_CLOSE((t + 200.0).unix_time(), 100.0 + 200.0, 1e-6);
  BOOST_CHECK_CLOSE((t - 200.0).unix_time(), 100.0 - 200.0, 1e-6);
  Time t2 = t;
  t2 += 10;
  BOOST_CHECK(t < t2);
  BOOST_CHECK(t2 > t);
  BOOST_CHECK(t2 <= t2);
  BOOST_CHECK(t2 >= t2);
  BOOST_CHECK_CLOSE(t2 - t, 10.0, 1e-6);
  Time r = Time::parse_time("1996-07-03T04:13:57.987654Z");
  BOOST_CHECK_CLOSE(r.unix_time(), 836367237.987654, 1e-6);
  BOOST_CHECK_EQUAL(r.to_string(), std::string("1996-07-03T04:13:57.987654Z"));
}

// Origin: modernization plan F2, std::chrono in place of Boost.DateTime
BOOST_AUTO_TEST_CASE(chrono_time_point)
{
  using namespace std::chrono;
  using TimePoint = sys_time<microseconds>;
  const TimePoint tp =
      sys_days(2006y / September / 14) + 12h + 27min + 22s + microseconds(1000);
  const Time t(tp);
  BOOST_CHECK_EQUAL(t.unix_time(), 1158236842.001);
  BOOST_CHECK(TimePoint(t) == tp);
  BOOST_CHECK_EQUAL(t.to_string(), "2006-09-14T12:27:22.001000Z");
  // Rounded to the nearest microsecond, before 1970 also
  BOOST_CHECK_EQUAL(
      TimePoint(Time::time_unix(0.0000016)).time_since_epoch().count(), 2);
  BOOST_CHECK_EQUAL(
      TimePoint(Time::time_unix(-0.0000016)).time_since_epoch().count(), -2);
  BOOST_CHECK_EQUAL(Time::time_unix(-0.25).to_string(),
                    "1969-12-31T23:59:59.750000Z");
  // The first and last second, and just outside
  const double first = -17987443200.0;
  const double end = 253402300800.0;
  BOOST_CHECK_EQUAL(Time::time_unix(first).to_string(), "1400-01-01T00:00:00Z");
  BOOST_CHECK_EQUAL(Time::time_unix(end - 1).to_string(),
                    "9999-12-31T23:59:59Z");
  for(double bad :
      {first - 1, end, 1e300, -1e300, std::numeric_limits<double>::infinity(),
       std::numeric_limits<double>::quiet_NaN()})
    BOOST_CHECK_EXCEPTION(Time::time_unix(bad).to_string(), Exception,
                          [](const Exception& e) {
                            return std::string(e.what()).contains(
                                "not in the years 1400 to 9999");
                          });
}

// Origin: modernization plan F2, the forms Boost's parser accepted and
// that are kept
BOOST_AUTO_TEST_CASE(parse_time_accepted)
{
  const std::pair<const char*, const char*> cases[] = {
      {"1996-07-03T04:13:57", "1996-07-03T04:13:57Z"},
      {"1996-07-03 04:13:57", "1996-07-03T04:13:57Z"},
      {"1996/07/03 04:13:57Z", "1996-07-03T04:13:57Z"},
      {"1996-7-3T4:3:7Z", "1996-07-03T04:03:07Z"},
      {"1996-07-03T04:13Z", "1996-07-03T04:13:00Z"},
      {"1996-07-03T04Z", "1996-07-03T04:00:00Z"},
      {"1996-07-03T04:13:57.Z", "1996-07-03T04:13:57Z"},
      {"1996-07-03T04:13:57.9Z", "1996-07-03T04:13:57.900000Z"},
      {"1996-07-03T04:13:57.000001Z", "1996-07-03T04:13:57.000001Z"},
      // Digits after the microseconds are dropped
      {"1996-07-03T04:13:57.9876549999999999Z", "1996-07-03T04:13:57.987654Z"},
      {"1996-07-03T04:13:57Zjunk", "1996-07-03T04:13:57Z"},
      {"1996-12-31T24:00:00Z", "1997-01-01T00:00:00Z"},
      // A leap second
      {"2016-12-31T23:59:60.5Z", "2017-01-01T00:00:00.500000Z"},
      {"2000-02-29T00:00:00Z", "2000-02-29T00:00:00Z"},
      {"1960-01-01T00:00:00.25Z", "1960-01-01T00:00:00.250000Z"},
      {"1400-01-01T00:00:00Z", "1400-01-01T00:00:00Z"},
      {"9999-12-31T23:59:59Z", "9999-12-31T23:59:59Z"}};
  for(const auto& [s, expected] : cases)
    BOOST_CHECK_EQUAL(Time::parse_time(s).to_string(), expected);
}

// Origin: modernization plan F2 (maintainer 2026-12-30). Boost's parser
// read the first six wrongly without an error, and accepted the next four
BOOST_AUTO_TEST_CASE(parse_time_refused)
{
  for(const char* s : {"1996-07-03T04:13:57-01:00",
                       "1996-07-03T-04:13:57Z",
                       "1996-07-03T25:61:61Z",
                       "1996-07-03T24:00:01Z",
                       "1996-07-03T04:60:00Z",
                       "1996-07-03T04:13:61Z",
                       "1996-Jul-03T04:13:57Z",
                       "1996-07-03T04.13.57Z",
                       "1996.07.03T04:13:57Z",
                       "1996-07-03T04:13:57,5Z",
                       "1996-07-03T04:13:57+01:00",
                       "1996-07/03T04:13:57Z",
                       "1996-13-03T04:13:57Z",
                       "1996-00-03T04:13:57Z",
                       "1996-02-30T04:13:57Z",
                       "1900-02-29T04:13:57Z",
                       "1399-12-31T23:59:59Z",
                       "96-07-03T04:13:57Z",
                       "11996-07-03T04:13:57Z",
                       "1996-007-03T04:13:57Z",
                       "19960703T041357Z",
                       "1996-07-03",
                       "1996-07-03Z",
                       "1996-07-03T",
                       "1996-07-03T04:",
                       "1996-07-03T04:13:",
                       " 1996-07-03T04:13:57Z",
                       "1996-07-03T04:13:57 Z",
                       "1996-07-03T 04:13:57Z",
                       "1996-07-03T04:13:57.5.7Z",
                       "1996-07-03T04:13:57junk",
                       "",
                       "Z",
                       "garbage"})
    BOOST_CHECK_EXCEPTION(
        Time::parse_time(s), Exception, [s](const Exception& e) {
          return std::string(e.what()).contains("'" + std::string(s) + "'");
        });
}

BOOST_AUTO_TEST_CASE(serialization)
{
  boost::shared_ptr<Time> tm = boost::make_shared<Time>(Time::time_unix(100.0));
  std::string d = serialize_write_string(tm);
  if(false)
    std::cerr << d;
  boost::shared_ptr<Time> tmr = serialize_read_string<Time>(d);
  BOOST_CHECK_CLOSE(tmr->unix_time(), 100.0, 1e-6);
}

// Origin: review pass 1, S14. The year was taken a day too short, so the
// fraction passed 1 on December 31.
BOOST_AUTO_TEST_CASE(frac_year)
{
  auto fy = [](const char* s) { return Time::parse_time(s).frac_year(); };
  BOOST_CHECK_EQUAL(fy("2011-01-01T00:00:00Z"), 2011.0);
  BOOST_CHECK_EQUAL(fy("2012-01-01T00:00:00Z"), 2012.0);
  BOOST_CHECK_CLOSE(fy("2011-07-02T12:00:00Z"), 2011.5, 1e-10);
  BOOST_CHECK_CLOSE(fy("2011-12-31T12:00:00Z"), 2011 + 364.5 / 365, 1e-10);
  // Leap years
  BOOST_CHECK_CLOSE(fy("2012-07-02T00:00:00Z"), 2012.5, 1e-10);
  BOOST_CHECK_CLOSE(fy("2012-12-31T00:00:00Z"), 2012 + 365.0 / 366, 1e-10);
  BOOST_CHECK_CLOSE(fy("2000-03-01T00:00:00Z"), 2000 + 60.0 / 366, 1e-10);
  // Counted from 1
  BOOST_CHECK_EQUAL(Time::parse_time("2011-01-01T00:00:00Z").frac_day_of_year(),
                    1.0);
  BOOST_CHECK_CLOSE(Time::parse_time("2012-12-31T12:00:00Z").frac_day_of_year(),
                    366.5, 1e-10);
}

namespace {
struct DecimalComma : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return '.'; }
  std::string do_grouping() const override { return "\3"; }
};
}

// Origin: review pass 1, S12
BOOST_AUTO_TEST_CASE(to_string_other_locale)
{
  for(const char* s :
      {"1996-07-03T04:13:57.987654Z", "2011-01-01T12:00:00Z",
       "2011-01-01T12:00:00.500000Z", "1969-12-31T23:59:59.000100Z"}) {
    BOOST_CHECK_EQUAL(Time::parse_time(s).to_string(), s);
    const std::locale old =
        std::locale::global(std::locale(std::locale(), new DecimalComma));
    std::string r = Time::parse_time(s).to_string();
    std::locale::global(old);
    BOOST_CHECK_EQUAL(r, s);
  }
}

BOOST_AUTO_TEST_SUITE_END()

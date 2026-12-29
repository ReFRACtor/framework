#include "fp_time.h"
#include "unit_test_support.h"
#include <locale>

using namespace FullPhysics;
using namespace boost::posix_time;
using namespace boost::gregorian;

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
  ptime pt(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  Time t3(pt);
  ptime pt2(t3);
  BOOST_CHECK_EQUAL((pt - pt2).total_microseconds(), 0);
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

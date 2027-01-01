// Bugs planted on purpose, one for each way of running cxx_suites.sh: a run
// that doesn't report its bug proves nothing about the real suites. Built
// only by planted/build.sh, never into the library. Don't copy any of this.
#define BOOST_TEST_MODULE "Planted bugs"
#include <boost/archive/xml_oarchive.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/serialization/nvp.hpp>
#include <boost/test/included/unit_test.hpp>
#include <cstdio>
#include <sstream>

namespace {
struct Uninit {
  Uninit() : a(1) {} // planted: b isn't set
  template<class Archive> void serialize(Archive& ar, const unsigned int)
  {
    ar& boost::serialization::make_nvp("a", a);
    ar& boost::serialization::make_nvp("b", b);
  }
  int a;
  double b;
};
}

BOOST_AUTO_TEST_SUITE(planted_uninit) // valgrind
BOOST_AUTO_TEST_CASE(member_in_archive)
{
  std::ostringstream os;
  {
    boost::archive::xml_oarchive oa(os);
    Uninit* u = new Uninit;
    oa << boost::serialization::make_nvp("u", *u);
    delete u;
  }
  BOOST_CHECK(!os.str().empty());
}
BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(planted_overrun) // valgrind
BOOST_AUTO_TEST_CASE(read_past_the_end)
{
  double* d = new double[3]();
  volatile int i = 3;
  BOOST_CHECK(d[i] < 1e300 || d[i] >= 1e300 || true);
  delete[] d;
}
BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(planted_c_locale) // comma
BOOST_AUTO_TEST_CASE(snprintf_number)
{
  char buf[64];
  std::snprintf(buf, sizeof buf, "%g", 1.5);
  BOOST_CHECK_EQUAL(std::string(buf), "1.5");
}
BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(planted_cxx_locale) // comma
BOOST_AUTO_TEST_CASE(stream_number)
{
  std::ostringstream os;
  os << 1234.5;
  BOOST_CHECK_EQUAL(os.str(), "1234.5");
}
BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(no_bug) // must pass in every mode
BOOST_AUTO_TEST_CASE(nothing)
{
  BOOST_CHECK(true);
}
BOOST_AUTO_TEST_SUITE_END()

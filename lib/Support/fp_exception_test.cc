#include "fp_exception.h"
#include "unit_test_support.h"
#include <cmath>
#include <iostream>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(fp_exception, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  Exception e("test");

  std::string expt_val1 = "test\n\nBacktrace:";

  BOOST_CHECK(std::string(e.what()).substr(0, expt_val1.size()) == expt_val1);

  if(false) // Print out backtrace. Since this has
    // things like addresses in it, this
    // isn't a repeatable test we can
    // do. But we can inspect the results
    // visually if desired.
    std::cerr << boost::trace(e);
  Exception e2;
  e2 << "Test " << 5;

  std::string expt_val2 = "Test 5\n\nBacktrace:";
  BOOST_CHECK(std::string(e2.what()).substr(0, expt_val2.size()) == expt_val2);
}

// A class derived from Exception, for the test below (framework's
// library has none at present).
class DerivedTestException : public Exception {
public:
  DerivedTestException(const std::string& W = "") : Exception(W) {}
};

BOOST_AUTO_TEST_CASE(long_chain)
{
  // operator<< is a free function so long chains compile quickly with
  // gcc's -fsanitize=vptr (see fp_exception.h). A chain as long as the
  // one in absco_hdf.cc, 20 <<.
  int n1 = 1, n2 = 2, n3 = 3, n4 = 4, n5 = 5, n6 = 6;
  Exception e;
  e << "Data out of range\n"
    << "  N1: " << n1 << "\n"
    << "  N2: " << n2 << "\n"
    << "  N3: " << n3 << "\n"
    << "  N4: " << n4 << "\n"
    << "  N5: " << n5 << "\n"
    << "  N6: " << n6 << "\n";
  std::string expt = "Data out of range\n  N1: 1\n  N2: 2\n  N3: 3\n"
                     "  N4: 4\n  N5: 5\n  N6: 6\n\n\nBacktrace:";
  BOOST_CHECK_EQUAL(std::string(e.what()).substr(0, expt.size()), expt);
  // append is the same as <<
  Exception e2;
  e2.append("a").append(1);
  e2 << 2.5;
  std::string expt2 = "a12.5\n\nBacktrace:";
  BOOST_CHECK_EQUAL(std::string(e2.what()).substr(0, expt2.size()), expt2);
}

BOOST_AUTO_TEST_CASE(derived_chain)
{
  // << on a derived class returns the same object, which is still the
  // derived class, and is thrown as that class.
  DerivedTestException d("start");
  Exception& r = (d << " here " << 3 << " and " << 4.5);
  BOOST_CHECK(&r == &d);
  BOOST_CHECK(dynamic_cast<DerivedTestException*>(&r) != 0);
  std::string expt = "start here 3 and 4.5\n\nBacktrace:";
  BOOST_CHECK_EQUAL(std::string(d.what()).substr(0, expt.size()), expt);
  try {
    throw d;
  } catch(const DerivedTestException& e) {
    BOOST_CHECK_EQUAL(std::string(e.what()).substr(0, expt.size()), expt);
  } catch(...) {
    BOOST_ERROR("Should have caught DerivedTestException");
  }
}

BOOST_AUTO_TEST_CASE(range)
{
  range_check(2, 1, 3);
  try {
    range_check(4, 1, 3);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
  try {
    range_check(0, 1, 3);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
  range_min_check(4, 1);
  try {
    range_min_check(0, 1);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
  range_max_check(4, 5);
  try {
    range_max_check(6, 5);
    BOOST_ERROR("Should have thrown exception");
  } catch(const Exception& e) {
    BOOST_CHECK(true);
  }
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(print_and_backtrace)
{
  Exception e("print me");
  std::string s = e.print_to_string();
  BOOST_CHECK(s.find("Full Physics Exception") != std::string::npos);
  BOOST_CHECK(s.find("print me") != std::string::npos);
  boost::backtrace bt(8);
  BOOST_CHECK(bt.stack_size() > 0);
  BOOST_CHECK(!bt.trace().empty());
  no_gsl_abort();
}

// Origin: plan FT9 step 4f, bug list row 153: the upper bound is
// excluded (most callers check an index against a size), and the message
// has to say so rather than call it the maximum allowed
BOOST_AUTO_TEST_CASE(range_message)
{
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(3, 1, 3), "Must be less than: 3");
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(0, 1, 3), "Minimum allowed: 1");
  CHECK_THROW_EXCEPTION_CONTAINS(range_max_check(5, 5), "Must be less than: 5");
  range_check(1, 1, 3);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(range_checks_bounds)
{
  // range_check: the minimum is allowed, the upper bound is not (the
  // use is an index against a size)
  range_check(0, 0, 3);
  range_check(2, 0, 3);
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(3, 0, 3), "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(-1, 0, 3), "Value:           -1");
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(-1, 0, 3), "Minimum allowed: 0");
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(3, 0, 3), "Must be less than: 3");
  // The index of an empty array is never in range
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(0, 0, 0), "Must be less than: 0");
  // Other types of the value
  range_check(0.0, 0.0, 1.0);
  range_check(std::nextafter(1.0, 0.0), 0.0, 1.0);
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(1.0, 0.0, 1.0),
                                 "Must be less than: 1");
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(-1e-300, 0.0, 1.0),
                                 "Minimum allowed: 0");
  range_check(5L, 5L, 6L);
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(6L, 5L, 6L), "Value:           6");
  // range_min_check: the minimum is allowed, there is no upper bound
  range_min_check(1, 1);
  range_min_check(1000000, 1);
  CHECK_THROW_EXCEPTION_CONTAINS(range_min_check(0, 1), "Value:           0");
  CHECK_THROW_EXCEPTION_CONTAINS(range_min_check(0, 1), "Minimum allowed: 1");
  range_min_check(0.5, 0.5);
  CHECK_THROW_EXCEPTION_CONTAINS(range_min_check(std::nextafter(0.5, 0.0), 0.5),
                                 "Minimum allowed: 0.5");
  // range_max_check: the maximum is not allowed, there is no lower bound
  range_max_check(4, 5);
  range_max_check(-1000000, 5);
  CHECK_THROW_EXCEPTION_CONTAINS(range_max_check(5, 5), "Must be less than: 5");
  CHECK_THROW_EXCEPTION_CONTAINS(range_max_check(6, 5), "Value:           6");
  range_max_check(std::nextafter(0.5, 0.0), 0.5);
  CHECK_THROW_EXCEPTION_CONTAINS(range_max_check(0.5, 0.5),
                                 "Must be less than: 0.5");
  // The message names where the check is
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(9, 0, 3),
                                 "Out of range error in file ");
  CHECK_THROW_EXCEPTION_CONTAINS(range_check(9, 0, 3),
                                 "fp_exception_test.cc at line ");
  // The three give the same Exception
  BOOST_CHECK_THROW(range_check(9, 0, 3), Exception);
  BOOST_CHECK_THROW(range_min_check(-9, 0), Exception);
  BOOST_CHECK_THROW(range_max_check(9, 3), Exception);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(gsl_check)
{
  gsl_check_func(0, "file.cc", 12);
  CHECK_THROW_EXCEPTION_CONTAINS(gsl_check_func(GSL_EDOM, "file.cc", 12),
                                 "GSL error in file file.cc at line 12");
  CHECK_THROW_EXCEPTION_CONTAINS(gsl_check_func(GSL_EDOM, "file.cc", 12),
                                 "GSL error: input domain error");
}

// An exception's message is what was written to it, however short.
// Origin: F0 step 9, bug 194
BOOST_AUTO_TEST_CASE(short_message)
{
  std::string bt = "\n\nBacktrace:";
  Exception e("ab");
  BOOST_CHECK_EQUAL(std::string(e.what()).substr(0, 2 + bt.size()), "ab" + bt);
  Exception e2;
  e2 << "x";
  BOOST_CHECK_EQUAL(std::string(e2.what()).substr(0, 1 + bt.size()), "x" + bt);
  Exception e3;
  BOOST_CHECK_EQUAL(std::string(e3.what()).substr(0, bt.size()), bt);
  // A copy keeps the message, and what is written to it afterwards
  // follows it.
  Exception e4(e2);
  e4 << "yz";
  BOOST_CHECK_EQUAL(std::string(e4.what()).substr(0, 3 + bt.size()),
                    "xyz" + bt);
}

// Origin: F1 before starting (the ASan check), bug 221. Each what() built
// its text again and freed the buffer the previous call returned, so
// holding one what() while calling it again read freed memory (a
// BOOST_CHECK_MESSAGE that called e.what() in its condition and its
// message, blitz_array_serialize_support_test.cc). The text is built
// once and changes only when the message does.
BOOST_AUTO_TEST_CASE(what_stays_valid)
{
  Exception e("first");
  const char* p1 = e.what();
  const char* p2 = e.what();
  BOOST_CHECK(p1 == p2);
  BOOST_CHECK_EQUAL(std::string(p1).substr(0, 5), "first");
  // Writing to the exception (a non-const call) gives the new text
  e << " second";
  BOOST_CHECK_EQUAL(std::string(e.what()).substr(0, 12), "first second");
}

BOOST_AUTO_TEST_SUITE_END()

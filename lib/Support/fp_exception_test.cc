#include "fp_exception.h"
#include "unit_test_support.h"
#include <cmath>
#include <format>
#include <iomanip>
#include <limits>
#include <source_location>
#include <string_view>
#include <type_traits>

using namespace FullPhysics;

namespace {
template<class T> void check_derived()
{
  static_assert(std::is_constructible_v<T, std::string>);
  static_assert(std::is_nothrow_copy_constructible_v<T>);
  T e("start");
  Exception& r = (e << " here " << 3 << " and " << 4.5);
  BOOST_CHECK(&r == &e);
  BOOST_CHECK_EQUAL(std::string(e.what()), "start here 3 and 4.5");
  BOOST_CHECK_THROW(throw e, T);
  BOOST_CHECK_THROW(throw e, Exception);
  BOOST_CHECK_EQUAL(std::string(T("Line {}", 5).what()), "Line 5");
}
}

BOOST_FIXTURE_TEST_SUITE(fp_exception, GlobalFixture)

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(basic)
{
  Exception e("x");
  BOOST_CHECK_EQUAL(std::string(e.what()), "x");
  Exception e2;
  BOOST_CHECK_EQUAL(std::string(e2.what()), "");
  e2 << "Value " << 1 << " " << 2.5;
  BOOST_CHECK_EQUAL(std::string(e2.what()), "Value 1 2.5");
  Exception e3("start ");
  e3 << "more";
  BOOST_CHECK_EQUAL(std::string(e3.what()), "start more");
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(copy)
{
  Exception e("a message");
  Exception e2(e);
  BOOST_CHECK_EQUAL(std::string(e2.what()), "a message");
  e2 << " changed";
  BOOST_CHECK_EQUAL(std::string(e.what()), "a message");
  BOOST_CHECK_EQUAL(std::string(e2.what()), "a message changed");
}

// The message alone, with no stack trace (it is stacktrace()).
// Origin: plan F1 step 6 (DR30)
BOOST_AUTO_TEST_CASE(print)
{
  Exception e("x");
  BOOST_CHECK_EQUAL(e.print_to_string(), "Full Physics Exception:\n"
                                         "=========================\n"
                                         "x\n"
                                         "=========================\n");
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(throw_catch)
{
  try {
    Exception e;
    e << "Thrown " << 3;
    throw e;
  } catch(const std::exception& e) {
    BOOST_CHECK_EQUAL(std::string(e.what()), "Thrown 3");
  }
  BOOST_CHECK_THROW(throw Exception("x"), Exception);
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
  // range_check_inclusive: both ends are allowed, a NaN isn't
  range_check_inclusive(90.0, 0.0, 90.0);
  range_check_inclusive(0.0, 0.0, 90.0);
  CHECK_THROW_EXCEPTION_CONTAINS(
      range_check_inclusive(std::nextafter(90.0, 91.0), 0.0, 90.0),
      "Maximum allowed: 90");
  BOOST_CHECK_THROW(range_check_inclusive(
                        std::numeric_limits<double>::quiet_NaN(), 0.0, 90.0),
                    Exception);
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

// The type comes from the value, the limits convert to it; the error is
// reported at the caller's line.
// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(range_check_caller)
{
  std::size_t n = 3;
  BOOST_CHECK_NO_THROW(range_check(n, 0, 10));
  BOOST_CHECK_THROW(range_check(n, 0, 3), Exception);
  // Outside the macro: gcc and clang differ on the line of its arguments
  const unsigned int line = std::source_location::current().line() + 1;
  auto out_of_range = [] { range_check(5, 0, 2); };
  BOOST_CHECK_EXCEPTION(out_of_range(), Exception, [&](const Exception& e) {
    return e.source_location().line() == line &&
           std::string(e.what()).contains(std::format("at line {}\n", line));
  });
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
BOOST_AUTO_TEST_CASE(gsl_error)
{
  BOOST_CHECK_NO_THROW(gsl_check(0));
  BOOST_CHECK_EXCEPTION(
      gsl_check(GSL_EDOM), Exception, [&](const Exception& e) {
        const std::string w(e.what());
        return w.starts_with("GSL error in file ") &&
               w.contains(std::format("fp_exception_test.cc at line {}\n",
                                      e.source_location().line())) &&
               w.contains("GSL error: input domain error");
      });
  no_gsl_abort();
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(format_constructor)
{
  Exception e("x = {}, y = {:.2f}, s = {}", 1, 2.5, "str");
  BOOST_CHECK_EQUAL(std::string(e.what()), "x = 1, y = 2.50, s = str");
  // With no arguments the string is used as is, not as a format string.
  Exception e2("{} 100% literal");
  BOOST_CHECK_EQUAL(std::string(e2.what()), "{} 100% literal");
  // << still appends after the format constructor.
  e << " more";
  BOOST_CHECK_EQUAL(std::string(e.what()), "x = 1, y = 2.50, s = str more");
  try {
    throw Exception("Line {} out of range [0, {})", 10, 5);
  } catch(const std::exception& ex) {
    BOOST_CHECK_EQUAL(std::string(ex.what()), "Line 10 out of range [0, 5)");
  }
  // A Printable object as a format argument.
  Exception e3("{}", Exception("inner"));
  BOOST_CHECK_EQUAL(std::string(e3.what()),
                    Exception("inner").print_to_string());
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(manipulators)
{
  // Stream state carries over between <<, as on a stream.
  Exception e;
  e << std::setprecision(3) << 3.14159 << " " << 2.71828;
  BOOST_CHECK_EQUAL(std::string(e.what()), "3.14 2.72");
  Exception e2;
  e2 << std::hex << 255 << " " << 16 << std::dec << " " << 16;
  BOOST_CHECK_EQUAL(std::string(e2.what()), "ff 10 16");
  Exception e3;
  e3 << "[" << std::setw(4) << 7 << "]" << std::setfill('0') << std::setw(3)
     << 5;
  BOOST_CHECK_EQUAL(std::string(e3.what()), "[   7]005");
  // The defaults are a fresh stream's.
  Exception e4;
  e4 << 1.0 / 3 << " " << true;
  BOOST_CHECK_EQUAL(std::string(e4.what()), "0.333333 1");
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(source_location)
{
  int line = __LINE__ + 1;
  Exception e("x");
  BOOST_CHECK_EQUAL(e.source_location().line(), line);
  BOOST_CHECK(std::string_view(e.source_location().file_name())
                  .ends_with("fp_exception_test.cc"));
  line = __LINE__ + 1;
  Exception e2("x = {}", 1);
  BOOST_CHECK_EQUAL(e2.source_location().line(), line);
  BOOST_CHECK(std::string_view(e2.source_location().file_name())
                  .ends_with("fp_exception_test.cc"));
  line = __LINE__ + 1;
  Exception e3;
  BOOST_CHECK_EQUAL(e3.source_location().line(), line);
  // A copy keeps the original location.
  Exception e4(e2); // NOLINT(performance-unnecessary-copy-initialization)
  BOOST_CHECK_EQUAL(e4.source_location().line(), e2.source_location().line());
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(stacktrace)
{
  BOOST_CHECK(Exception::capture_stacktrace());
  Exception e("x");
  std::string st = e.stacktrace();
  BOOST_CHECK(!st.empty());
  BOOST_CHECK(st.starts_with(" 0# "));
  // A copy has the same stack trace.
  Exception e2(e); // NOLINT(performance-unnecessary-copy-initialization)
  BOOST_CHECK_EQUAL(e2.stacktrace(), st);
  // Turned off, nothing is captured. Restore the default afterwards.
  Exception::capture_stacktrace(false);
  Exception e3("x");
  Exception::capture_stacktrace(true);
  BOOST_CHECK_EQUAL(e3.stacktrace(), "");
  BOOST_CHECK(!Exception("y").stacktrace().empty());
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(copy_shares_message)
{
  // Copying can't throw (the data is shared), and appending to a copy
  // doesn't change the original (copy on write).
  static_assert(std::is_nothrow_copy_constructible_v<Exception> &&
                std::is_nothrow_copy_assignable_v<Exception>);
  Exception e("first");
  Exception e2 = e;
  BOOST_CHECK(e2.what() == e.what());
  e2 << " second";
  BOOST_CHECK_EQUAL(std::string(e.what()), "first");
  BOOST_CHECK_EQUAL(std::string(e2.what()), "first second");
  // A move copies, so the moved-from exception still works.
  Exception e3 = std::move(e2); // NOLINT(performance-move-const-arg)
  BOOST_CHECK_EQUAL(std::string(e3.what()), "first second");
  BOOST_CHECK_EQUAL(std::string(e2.what()), "first second"); // NOLINT
}

// Origin: plan F1 step 6 (the skeleton's test)
BOOST_AUTO_TEST_CASE(long_chain)
{
  // operator<< is a free function so long chains compile quickly with
  // gcc's -fsanitize=vptr (see fp_exception.h). A 22 << chain, the
  // length that took geocal's sanitizer build hours with the member
  // operator<<.
  int lstart = 1, sstart = 2, nline = 3, nsamp = 4, nl = 5, ns = 6;
  Exception e;
  e << "Data out of range\n"
    << "  Lstart: " << lstart << "\n"
    << "  Sstart: " << sstart << "\n"
    << "  Nline:  " << nline << "\n"
    << "  Nsamp:  " << nsamp << "\n"
    << "  Raster number line: " << nl << "\n"
    << "  Raster number sample: " << ns << "\n"
    << "  End\n";
  BOOST_CHECK_EQUAL(std::string(e.what()),
                    "Data out of range\n  Lstart: 1\n  Sstart: 2\n"
                    "  Nline:  3\n  Nsamp:  4\n  Raster number line: 5\n"
                    "  Raster number sample: 6\n  End\n");
  // append is the same as <<
  Exception e2;
  e2.append("a").append(1);
  e2 << 2.5;
  BOOST_CHECK_EQUAL(std::string(e2.what()), "a12.5");
  // << on a derived class, which then is still thrown as that class.
  TypeError te("none");
  te << " here " << 3;
  BOOST_CHECK_EQUAL(std::string(te.what()), "none here 3");
  BOOST_CHECK_THROW(throw te, TypeError);
}

// The derived classes are thrown as themselves, are caught as an Exception,
// and have the constructor from a string the Python bindings need.
// Origin: plan F1 step 6 (DR30)
BOOST_AUTO_TEST_CASE(derived_classes)
{
  check_derived<TypeError>();
  check_derived<IndexException>();
  check_derived<ValueException>();
  check_derived<FileException>();
}

// Origin: review pass 1, S30
BOOST_AUTO_TEST_CASE(range_min_check_nan)
{
  BOOST_CHECK_THROW(range_min_check(std::nan(""), 0.0), FullPhysics::Exception);
  BOOST_CHECK_NO_THROW(range_min_check(0.0, 0.0));
}

BOOST_AUTO_TEST_SUITE_END()

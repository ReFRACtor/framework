#ifndef UNIT_TEST_SUPPORT_H
#define UNIT_TEST_SUPPORT_H
#include "global_fixture.h"
#define SWIG_MAPPER_NAMESPACE FullPhysics
#include "serialize_function.h"
#include "ifstream_cs.h"
#include <boost/test/unit_test.hpp>
#include <boost/test/tools/floating_point_comparison.hpp>
#include <boost/make_shared.hpp>
#include <blitz/array.h>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <sstream>
#include <string>
#include <type_traits>

// ***********************************************************************
// This is some common routines used in unit tests.
//
// See also global_fixture.h, which defines a global fixture that sets up
// some useful functions available everywhere.
// ***********************************************************************

namespace FullPhysics {
namespace UnitTestDetail {

//-----------------------------------------------------------------------
/// The argument of BOOST_CHECK_MATRIX_CLOSE as an array: an array as it
/// is, a blitz expression (data / 2, where(...)) evaluated into one.
//-----------------------------------------------------------------------

template<class T, int N>
inline blitz::Array<T, N> as_array(const blitz::Array<T, N>& A)
{
  return A; // a blitz copy refers to the same data
}

template<class E>
inline blitz::Array<typename blitz::_bz_ArrayExpr<E>::T_numtype,
                    blitz::_bz_ArrayExpr<E>::rank_>
as_array(const blitz::_bz_ArrayExpr<E>& A)
{
  return blitz::Array<typename blitz::_bz_ArrayExpr<E>::T_numtype,
                      blitz::_bz_ArrayExpr<E>::rank_>(A);
}

template<class T>
inline typename std::enable_if<std::is_floating_point<T>::value, bool>::type
is_finite_value(const T& V)
{
  return std::isfinite(V);
}

template<class T>
inline typename std::enable_if<std::is_integral<T>::value, bool>::type
is_finite_value(const T&)
{
  return true;
}

template<class T> inline bool is_finite_value(const std::complex<T>& V)
{
  return std::isfinite(V.real()) && std::isfinite(V.imag());
}

template<class TA, class TB>
inline typename std::enable_if<std::is_arithmetic<TA>::value &&
                                   std::is_arithmetic<TB>::value,
                               double>::type
abs_difference(const TA& A, const TB& B)
{
  return std::abs(static_cast<double>(A) - static_cast<double>(B));
}

template<class TA, class TB>
inline typename std::enable_if<!(std::is_arithmetic<TA>::value &&
                                 std::is_arithmetic<TB>::value),
                               double>::type
abs_difference(const TA& A, const TB& B)
{
  return std::abs(A - B);
}

template<class T, int N>
inline std::string shape_string(const blitz::Array<T, N>& A)
{
  std::ostringstream os;
  os << "(";
  for(int i = 0; i < N; ++i)
    os << (i > 0 ? ", " : "") << A.lbound(i) << ".." << A.ubound(i);
  os << ")";
  return os.str();
}

// Index of the first non-finite value of A; false if there is none.
template<class T, int N>
inline bool first_non_finite(const blitz::Array<T, N>& A,
                             blitz::TinyVector<int, N>& Index)
{
  for(auto i = A.begin(); i != A.end(); ++i)
    if(!is_finite_value(*i)) {
      Index = i.position();
      return true;
    }
  return false;
}

//-----------------------------------------------------------------------
/// What BOOST_CHECK_MATRIX_CLOSE_TOL checks. Fails, saying why, if the
/// two arrays differ in shape or base, if both are empty (a comparison of
/// nothing), if either has a NaN or infinite value, or if the largest
/// absolute difference isn't below Tol.
///
/// It was BOOST_CHECK_LT(max(abs(A - B)), Tol), which passes for NaN
/// (every comparison with NaN is false, so blitz's max skips it), for
/// two empty arrays, and without BZ_DEBUG for arrays of different
/// shapes, of which it compares only the overlap. Taken from geocal's
/// matrix_close (C++14 here).
//-----------------------------------------------------------------------

template<class TA, class TB, int NA, int NB>
inline boost::test_tools::assertion_result
matrix_close(const blitz::Array<TA, NA>& A, const blitz::Array<TB, NB>& B,
             double Tol)
{
  static_assert(NA == NB, "comparing arrays of different rank");
  boost::test_tools::assertion_result res(false);
  for(int i = 0; i < NA; ++i)
    if(A.lbound(i) != B.lbound(i) || A.extent(i) != B.extent(i)) {
      res.message() << "the arrays have different shapes, " << shape_string(A)
                    << " and " << shape_string(B);
      return res;
    }
  if(A.size() == 0) {
    res.message() << "both arrays are empty " << shape_string(A)
                  << ", so nothing is compared";
    return res;
  }
  blitz::TinyVector<int, NA> ibad;
  if(first_non_finite(A, ibad)) {
    res.message() << "the first array has " << A(ibad) << " at " << ibad;
    return res;
  }
  if(first_non_finite(B, ibad)) {
    res.message() << "the second array has " << B(ibad) << " at " << ibad;
    return res;
  }
  double dmax = -1;
  blitz::TinyVector<int, NA> imax(0);
  for(auto i = A.begin(); i != A.end(); ++i) {
    double d = abs_difference(*i, B(i.position()));
    if(d > dmax) {
      dmax = d;
      imax = i.position();
    }
  }
  if(!(dmax < Tol)) {
    res.message() << "largest difference " << dmax << " is at " << imax << " ("
                  << A(imax) << " and " << B(imax) << "), tolerance " << Tol;
    return res;
  }
  return boost::test_tools::assertion_result(true);
}

} // namespace UnitTestDetail
} // namespace FullPhysics

//-----------------------------------------------------------------------
/// Check that two arrays (or blitz expressions) have the same shape,
/// hold only finite values, and differ by less than tol everywhere
/// (BOOST_CHECK_MATRIX_CLOSE: 1e-8). Two empty arrays fail: a test
/// that expects an empty result checks its size instead.
//-----------------------------------------------------------------------

#define BOOST_CHECK_MATRIX_CLOSE_TOL(A, B, tol)                                \
  BOOST_CHECK(FullPhysics::UnitTestDetail::matrix_close(                       \
      FullPhysics::UnitTestDetail::as_array(A),                                \
      FullPhysics::UnitTestDetail::as_array(B), tol))
#define BOOST_CHECK_MATRIX_CLOSE(A, B) BOOST_CHECK_MATRIX_CLOSE_TOL(A, B, 1e-8)

//-----------------------------------------------------------------------
/// Check for two ArrayAd being equal.
/// The values are compared as BOOST_CHECK_MATRIX_CLOSE does. The
/// Jacobians are too, except that two Jacobians with no columns (no
/// derivative) of the same shape are equal.
//-----------------------------------------------------------------------

namespace FullPhysics {
namespace UnitTestDetail {
template<class TA, class TB, int NA, int NB>
inline boost::test_tools::assertion_result
jacobian_close(const blitz::Array<TA, NA>& A, const blitz::Array<TB, NB>& B,
               double Tol)
{
  if(A.size() == 0 && B.size() == 0) {
    for(int i = 0; i < NA; ++i)
      if(A.extent(i) != B.extent(i)) {
        boost::test_tools::assertion_result res(false);
        res.message() << "the Jacobians have different shapes, "
                      << shape_string(A) << " and " << shape_string(B);
        return res;
      }
    return boost::test_tools::assertion_result(true);
  }
  return matrix_close(A, B, Tol);
}
} // namespace UnitTestDetail
} // namespace FullPhysics

#define BOOST_CHECK_ARRAYAD_CLOSE_TOL(A, B, tol)                               \
  do {                                                                         \
    BOOST_CHECK_MATRIX_CLOSE_TOL((A).value(), (B).value(), tol);               \
    BOOST_CHECK(FullPhysics::UnitTestDetail::jacobian_close(                   \
        (A).jacobian(), (B).jacobian(), tol));                                 \
  } while(false)
#define BOOST_CHECK_ARRAYAD_CLOSE(A, B)                                        \
  BOOST_CHECK_ARRAYAD_CLOSE_TOL(A, B, 1e-8)

//-----------------------------------------------------------------------
/// Throw Exception, with string the given value.
//-----------------------------------------------------------------------

#define CHECK_THROW_EXCEPTION(S, V)                                            \
  try {                                                                        \
    S;                                                                         \
    BOOST_ERROR("Exception was not thrown");                                   \
  } catch(const FullPhysics::Exception& E) {                                   \
    BOOST_CHECK_EQUAL(std::string(E.what()), std::string(V));                  \
  }

//-----------------------------------------------------------------------
/// Throw Exception, with a message that contains the given text (so a
/// test can check the message names the values without depending on
/// the rest of it, e.g. the file and line a range_check gives).
//-----------------------------------------------------------------------

#define CHECK_THROW_EXCEPTION_CONTAINS(S, V)                                   \
  try {                                                                        \
    S;                                                                         \
    BOOST_ERROR("Exception was not thrown");                                   \
  } catch(const FullPhysics::Exception& E) {                                   \
    const std::string what_message_(E.what());                                 \
    BOOST_CHECK_MESSAGE(what_message_.find(V) != std::string::npos,            \
                        "message \"" << what_message_                          \
                                     << "\" does not contain \"" << V          \
                                     << "\"");                                 \
  }

template<class T, int N>
inline void compare_shapes(const blitz::Array<T, N>& A,
                           const blitz::Array<T, N>& B)
{
  if(product(A.shape()) != product(B.shape())) {
    std::cerr << "Shapes of arrays do not match: " << A.shape() << " vs. "
              << B.shape() << std::endl;
  }
}

//-----------------------------------------------------------------------
/// Go through two 1D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 1>& A,
                                 const blitz::Array<T, 1>& B, double tol,
                                 bool show_all = false)
{
  compare_shapes(A, B);
  double max = 0;
  for(int i = 0; i < A.extent(blitz::firstDim); i++) {
    double diff = fabs(A(i) - B(i));
    if(diff > max) {
      max = diff;
    }
    if(diff >= tol or show_all) {
      std::cerr << "@[" << i << "] " << A(i) << " != " << B(i) << " -- " << diff
                << std::endl;
    }
  }
  std::cerr << "Maximum difference = " << max << std::endl;
}

//-----------------------------------------------------------------------
/// Go through two 2D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 2>& A,
                                 const blitz::Array<T, 2>& B, double tol,
                                 bool show_all = false)
{
  compare_shapes(A, B);
  double max = 0;
  for(int i = 0; i < A.extent(blitz::firstDim); i++) {
    for(int j = 0; j < A.extent(blitz::secondDim); j++) {
      double diff = fabs(A(i, j) - B(i, j));
      if(diff > max) {
        max = diff;
      }
      if(diff >= tol or show_all) {
        std::cerr << "@[" << i << ", " << j << "] " << A(i, j)
                  << " != " << B(i, j) << " -- " << diff << std::endl;
      }
    }
  }
  std::cerr << "Maximum difference = " << max << std::endl;
}

//-----------------------------------------------------------------------
/// Go through two 3D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 3>& A,
                                 const blitz::Array<T, 3>& B, double tol,
                                 bool show_all = false)
{
  compare_shapes(A, B);
  double max = 0;
  for(int i = 0; i < A.extent(blitz::firstDim); i++) {
    for(int j = 0; j < A.extent(blitz::secondDim); j++) {
      for(int k = 0; k < A.extent(blitz::thirdDim); k++) {
        double diff = fabs(A(i, j, k) - B(i, j, k));
        if(diff > max) {
          max = diff;
        }
        if(diff >= tol or show_all) {
          std::cerr << "@[" << i << ", " << j << ", " << k << "] " << A(i, j, k)
                    << " != " << B(i, j, k) << " -- " << diff << std::endl;
        }
      }
    }
  }
  std::cerr << "Maximum difference = " << max << std::endl;
}

//-----------------------------------------------------------------------
/// Go through two 4D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 4>& A,
                                 const blitz::Array<T, 4>& B, double tol,
                                 bool show_all = false)
{
  compare_shapes(A, B);
  double max = 0;
  for(int i = 0; i < A.extent(blitz::firstDim); i++) {
    for(int j = 0; j < A.extent(blitz::secondDim); j++) {
      for(int k = 0; k < A.extent(blitz::thirdDim); k++) {
        for(int m = 0; m < A.extent(blitz::fourthDim); m++) {
          double diff = fabs(A(i, j, k, m) - B(i, j, k, m));
          if(diff > max) {
            max = diff;
          }
          if(diff >= tol or show_all) {
            std::cerr << "@[" << i << ", " << j << ", " << k << ", " << m
                      << "] " << A(i, j, k, m) << " != " << B(i, j, k, m)
                      << " -- " << diff << std::endl;
          }
        }
      }
    }
  }
  std::cerr << "Maximum difference = " << max << std::endl;
}

//-----------------------------------------------------------------------
/// Skip the rest of a test case when something it needs is missing or
/// not asked for: if Cond is false, record the test case as skipped with
/// Reason (a string saying what is missing: the file, the
/// environment variable, the build setting) and return from it.
///
///   BOOST_AUTO_TEST_CASE(full_absco)
///   {
///     REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
///     ...
///   }
///
/// Boost.Test has no way to skip a test case once it has started (its
/// precondition decorator is checked before the fixture is made, so it
/// can't see a fixture member, and it only reports the skip at
/// --log_level=test_suite), so this is our own, taken from geocal's
/// GEOCAL_SKIP_UNLESS. It works anywhere in a test case body, but not in
/// a helper function or lambda (the return would leave only that).
///
/// What it does: prints "SKIPPED: <suite>/<case>: <reason>" to stdout at
/// once; test_all prints the count of skipped test cases by reason at the
/// end, and exits with the status in REFRACTOR_TEST_ALL_SKIPPED_STATUS
/// (77, set by test/run_suite.sh, ctest's SKIP_RETURN_CODE) when every
/// test case it ran was skipped and nothing failed. script/test_suites.py
/// compares the SKIPPED lines of a run with the expected ones. A check
/// that failed before the skip still fails the test case: Boost's result
/// isn't changed.
///
/// A case that is switched off on purpose is marked
/// * boost::unit_test::disabled() instead.
//-----------------------------------------------------------------------

#define REFRACTOR_SKIP_UNLESS(Cond, Reason)                                    \
  do {                                                                         \
    if(!(Cond)) {                                                              \
      FullPhysics::skip_test_case(Reason);                                     \
      return;                                                                  \
    }                                                                          \
  } while(false)

//-----------------------------------------------------------------------
/// Long tests run only when the environment variable L2_FP_LONG_CHECK
/// (or L2_FP_REALLY_LONG_CHECK) is set, really long tests only with
/// L2_FP_REALLY_LONG_CHECK, timing tests only with L2_FP_TIMING_CHECK:
///
///   REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
//-----------------------------------------------------------------------

inline bool long_tests_enabled()
{
  return std::getenv("L2_FP_LONG_CHECK") ||
         std::getenv("L2_FP_REALLY_LONG_CHECK");
}

inline bool really_long_tests_enabled()
{
  return std::getenv("L2_FP_REALLY_LONG_CHECK") != nullptr;
}

inline bool timing_tests_enabled()
{
  return std::getenv("L2_FP_TIMING_CHECK") != nullptr;
}

const char* const long_test_skip_reason =
    "long test, runs with L2_FP_LONG_CHECK or L2_FP_REALLY_LONG_CHECK set";
const char* const really_long_test_skip_reason =
    "really long test, runs with L2_FP_REALLY_LONG_CHECK set";
const char* const timing_test_skip_reason =
    "timing test, runs with L2_FP_TIMING_CHECK set";

#endif

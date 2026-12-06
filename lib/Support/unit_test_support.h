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
#include <cstdlib>
#include <string>

// ***********************************************************************
// This is some common routines used in unit tests.
//
// See also global_fixture.h, which defines a global fixture that sets up
// some useful functions available everywhere.
// ***********************************************************************

//-----------------------------------------------------------------------
/// Check for two matrixes being equal
//-----------------------------------------------------------------------

#define BOOST_CHECK_MATRIX_CLOSE_TOL( A, B, tol ) BOOST_CHECK_LT(max(abs(A - (B))), tol)
#define BOOST_CHECK_MATRIX_CLOSE( A, B ) BOOST_CHECK_MATRIX_CLOSE_TOL(A, B, 1e-8)

//-----------------------------------------------------------------------
/// Check for two ArrayAd being equal
//-----------------------------------------------------------------------

#define BOOST_CHECK_ARRAYAD_CLOSE_TOL( A, B, tol ) BOOST_CHECK_MATRIX_CLOSE_TOL(A.value(), B.value(), tol); BOOST_CHECK_MATRIX_CLOSE_TOL(A.jacobian(), B.jacobian(), tol)
#define BOOST_CHECK_ARRAYAD_CLOSE( A, B ) BOOST_CHECK_MATRIX_CLOSE(A.value(), B.value()); BOOST_CHECK_MATRIX_CLOSE(A.jacobian(), B.jacobian())

//-----------------------------------------------------------------------
/// Throw Exception, with string the given value.
//-----------------------------------------------------------------------

#define CHECK_THROW_EXCEPTION( S , V ) \
  try { \
    S; \
    BOOST_ERROR("Exception was not thrown"); \
  } catch(const FullPhysics::Exception& E) {	\
    BOOST_CHECK_EQUAL(std::string(E.what()), std::string(V)) ;	\
  }

template<class T, int N>
inline void compare_shapes(const blitz::Array<T, N>& A, const blitz::Array<T, N>& B) {
    if( product(A.shape()) != product(B.shape()) ) {
        std::cerr << "Shapes of arrays do not match: " << A.shape() << " vs. " << B.shape() << std::endl;
    }
}

//-----------------------------------------------------------------------
/// Go through two 1D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 1>& A, const blitz::Array<T, 1>& B, double tol, bool show_all=false) {
    compare_shapes(A, B);
    double max = 0;
    for(int i = 0; i < A.extent(blitz::firstDim); i++) {
        double diff = fabs(A(i) - B(i));
        if (diff > max) { max = diff; }
        if( diff >= tol or show_all ) {
            std::cerr << "@[" << i << "] " << A(i) << " != " << B(i) << " -- " << diff << std::endl;
        }
    }
    std::cerr << "Maximum difference = " << max << std::endl;
}

//-----------------------------------------------------------------------
/// Go through two 2D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 2>& A, const blitz::Array<T, 2>& B, double tol, bool show_all=false) {
    compare_shapes(A, B);
    double max = 0;
    for(int i = 0; i < A.extent(blitz::firstDim); i++) {
        for(int j = 0; j < A.extent(blitz::secondDim); j++) {
            double diff = fabs(A(i,j) - B(i,j));
            if (diff > max) { max = diff; }
            if( diff >= tol or show_all ) {
                std::cerr << "@[" << i << ", " << j << "] " << A(i,j) << " != " << B(i,j) << " -- " << diff << std::endl;
            }
        }
    }
    std::cerr << "Maximum difference = " << max << std::endl;
}

//-----------------------------------------------------------------------
/// Go through two 3D arrays and compare items item by item
//-----------------------------------------------------------------------

template<class T>
inline void compare_item_by_item(const blitz::Array<T, 3>& A, const blitz::Array<T, 3>& B, double tol, bool show_all=false) {
    compare_shapes(A, B);
    double max = 0;
    for(int i = 0; i < A.extent(blitz::firstDim); i++) {
        for(int j = 0; j < A.extent(blitz::secondDim); j++) {
            for(int k = 0; k < A.extent(blitz::thirdDim); k++) {
                double diff = fabs(A(i,j,k) - B(i,j,k));
                if (diff > max) { max = diff; }
                if( diff >= tol or show_all ) {
                    std::cerr << "@[" << i << ", " << j << ", " << k << "] " << A(i,j,k) << " != " << B(i,j,k) << " -- " << diff << std::endl;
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
inline void compare_item_by_item(const blitz::Array<T, 4>& A, const blitz::Array<T, 4>& B, double tol, bool show_all=false) {
    compare_shapes(A, B);
    double max = 0;
    for(int i = 0; i < A.extent(blitz::firstDim); i++) {
        for(int j = 0; j < A.extent(blitz::secondDim); j++) {
            for(int k = 0; k < A.extent(blitz::thirdDim); k++) {
                for(int m = 0; m < A.extent(blitz::fourthDim); m++) {
                    double diff = fabs(A(i,j,k,m) - B(i,j,k,m));
                    if (diff > max) { max = diff; }
                    if( diff >= tol or show_all ) {
                        std::cerr << "@[" << i << ", " << j << ", " << k << ", " << m << "] " << A(i,j,k,m) << " != " << B(i,j,k,m) << " -- " << diff << std::endl;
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
/// Reason (a std::string saying what is missing: the file, the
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

#define REFRACTOR_SKIP_UNLESS(Cond, Reason)                            \
  do {                                                                 \
    if(!(Cond)) {                                                      \
      FullPhysics::skip_test_case(Reason);                             \
      return;                                                          \
    }                                                                  \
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
  return std::getenv("L2_FP_LONG_CHECK") || std::getenv("L2_FP_REALLY_LONG_CHECK");
}

inline bool really_long_tests_enabled()
{
  return std::getenv("L2_FP_REALLY_LONG_CHECK") != nullptr;
}

inline bool timing_tests_enabled()
{
  return std::getenv("L2_FP_TIMING_CHECK") != nullptr;
}

const std::string long_test_skip_reason =
  "long test, runs with L2_FP_LONG_CHECK or L2_FP_REALLY_LONG_CHECK set";
const std::string really_long_test_skip_reason =
  "really long test, runs with L2_FP_REALLY_LONG_CHECK set";
const std::string timing_test_skip_reason =
  "timing test, runs with L2_FP_TIMING_CHECK set";

#endif

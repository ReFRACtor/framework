#include "scattering_moment_interpolator.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(scattering_moment_interpolator, GlobalFixture)

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(sorted_check)
{
  std::vector<double> wn_ok = {1.0, 2.0, 3.0};
  std::vector<double> wn_bad = {1.0, 3.0, 2.0};
  std::vector<double> wn_same = {1.0, 1.0, 2.0};
  std::vector<Array<double, 2>> pf;
  for(int i = 0; i < 3; ++i) {
    pf.emplace_back(2, 1);
    pf.back() = 1.0 + i;
  }
  // Interpolation between the first two points
  ScatteringMomentInterpolate ok(wn_ok.begin(), wn_ok.end(), pf.begin());
  BOOST_CHECK_CLOSE(ok(1.5)(0, 0), 1.5, 1e-10);
  CHECK_THROW_EXCEPTION_CONTAINS(
      ScatteringMomentInterpolate(wn_bad.begin(), wn_bad.end(), pf.begin()),
      "X needs to be sorted");
  // Equal points are refused too
  CHECK_THROW_EXCEPTION_CONTAINS(
      ScatteringMomentInterpolate(wn_same.begin(), wn_same.end(), pf.begin()),
      "X needs to be sorted");
}

// Origin: F0 step 9, bug 83. Asking for as many moments as the table
// holds, or more, sliced past the table (a Debug build aborts); the
// moments past the table are zero.
BOOST_AUTO_TEST_CASE(number_moments)
{
  Array<double, 2> p1(3, 6), p2(3, 6);
  for(int i = 0; i < 3; ++i)
    for(int j = 0; j < 6; ++j) {
      p1(i, j) = 1 + i + 10 * j;
      p2(i, j) = 3 + i + 10 * j;
    }
  ScatteringMomentInterpolate2Point s(12900, p1, 13100, p2);
  Array<double, 2> mid(3, 6);
  mid = (p1 + p2) / 2;
  // All of them
  BOOST_CHECK_MATRIX_CLOSE(s(13000), mid);
  // nummom is the highest moment, so nummom + 1 rows
  for(int nummom = 0; nummom < 6; ++nummom) {
    BOOST_TEST_CONTEXT("nummom " << nummom)
    {
      Array<double, 2> r = s(13000, nummom);
      BOOST_CHECK_EQUAL(r.rows(), nummom + 1);
      BOOST_CHECK_EQUAL(r.cols(), 6);
      int n = std::min(nummom + 1, 3);
      BOOST_CHECK_MATRIX_CLOSE(r(Range(0, n - 1), Range::all()),
                               mid(Range(0, n - 1), Range::all()));
      if(nummom + 1 > 3)
        BOOST_CHECK(all(r(Range(3, nummom), Range::all()) == 0));
      // Fewer scattering elements
      Array<double, 2> r4 = s(13000, nummom, 4);
      BOOST_CHECK_EQUAL(r4.rows(), nummom + 1);
      BOOST_CHECK_EQUAL(r4.cols(), 4);
      BOOST_CHECK_MATRIX_CLOSE(r4(Range(0, n - 1), Range::all()),
                               mid(Range(0, n - 1), Range(0, 3)));
    }
  }
  // Through ScatteringMomentInterpolate
  std::vector<double> wn = {12900, 13100};
  std::vector<Array<double, 2>> pf = {p1, p2};
  ScatteringMomentInterpolate si(wn.begin(), wn.end(), pf.begin());
  Array<double, 2> r = si(13000, 3);
  BOOST_CHECK_EQUAL(r.rows(), 4);
  BOOST_CHECK_MATRIX_CLOSE(r(Range(0, 2), Range::all()), mid);
  BOOST_CHECK(all(r(3, Range::all()) == 0));
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(one_wave_number)
{
  // The first use was a segmentation fault
  std::vector<double> wn(1, 13000.0);
  std::vector<Array<double, 2>> pf(1, Array<double, 2>(3, 1));
  pf[0] = 1;
  CHECK_THROW_EXCEPTION_CONTAINS(
      ScatteringMomentInterpolate(wn.begin(), wn.end(), pf.begin()),
      "at least two wave numbers");
}

BOOST_AUTO_TEST_SUITE_END()

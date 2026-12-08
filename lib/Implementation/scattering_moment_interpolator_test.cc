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
  std::vector<Array<double, 2> > pf;
  for(int i = 0; i < 3; ++i) {
    pf.push_back(Array<double, 2>(2, 1));
    pf.back() = 1.0 + i;
  }
  // Interpolation between the first two points
  ScatteringMomentInterpolate ok(wn_ok.begin(), wn_ok.end(), pf.begin());
  BOOST_CHECK_CLOSE(ok(1.5)(0, 0), 1.5, 1e-10);
  CHECK_THROW_EXCEPTION_CONTAINS
    (ScatteringMomentInterpolate(wn_bad.begin(), wn_bad.end(), pf.begin()),
     "X needs to be sorted");
  // Equal points are refused too
  CHECK_THROW_EXCEPTION_CONTAINS
    (ScatteringMomentInterpolate(wn_same.begin(), wn_same.end(), pf.begin()),
     "X needs to be sorted");
}

BOOST_AUTO_TEST_SUITE_END()

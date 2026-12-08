#include "state_mapping_gaussian.h"
#include "pressure_sigma.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_mapping_gaussian, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(accessors)
{
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.1, 0.5, 1.0;
  boost::shared_ptr<Pressure> press(new PressureSigma(a, b, 1000.0));
  StateMappingGaussian m(press, true, 1e-7);
  BOOST_CHECK_EQUAL(m.min_desired(), 1e-7);
  BOOST_CHECK(m.pressure() == press);
  BOOST_CHECK(m.is_linear_total());
  BOOST_CHECK_EQUAL(m.name(), "gaussian_linear");
  StateMappingGaussian mlog(press, false);
  BOOST_CHECK_EQUAL(mlog.min_desired(), 1e-9);
  BOOST_CHECK_EQUAL(mlog.name(), "gaussian_log");
}

BOOST_AUTO_TEST_SUITE_END()

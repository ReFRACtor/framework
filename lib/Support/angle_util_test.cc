#include "unit.h"
#include "unit_test_support.h"

#include "angle_util.h"
#include <cmath>

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(angle_util, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  // Angles come out of test case where I was testing OMI against MUSES
  DoubleWithUnit vza(50.36930465698242, units::deg);
  DoubleWithUnit sza(30.606971740722656, units::deg);
  DoubleWithUnit raz(175.28192138671875, units::deg);

  DoubleWithUnit sca = scattering_angle(vza, sza, raz);

  BOOST_CHECK_CLOSE(sca.convert(units::deg).value, 19.9862759301103, 1e-10);
}

// Origin: review pass 1, S21. Rounding took the cosine past -1 or 1.
BOOST_AUTO_TEST_CASE(scattering_angle_backscatter)
{
  int n = 0;
  for(int a = 0; a < 900; ++a)
    for(double az : {0.0, 180.0}) {
      DoubleWithUnit z(a / 10.0, units::deg);
      if(!std::isfinite(
             scattering_angle(z, z, DoubleWithUnit(az, units::deg)).value))
        ++n;
    }
  BOOST_CHECK_EQUAL(n, 0);
  BOOST_CHECK_SMALL(scattering_angle(DoubleWithUnit(63, units::deg),
                                     DoubleWithUnit(63, units::deg),
                                     DoubleWithUnit(180, units::deg))
                        .value,
                    1e-4);
}

BOOST_AUTO_TEST_SUITE_END()

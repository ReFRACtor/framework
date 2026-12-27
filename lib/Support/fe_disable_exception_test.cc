#include "fe_disable_exception.h"
#include "unit_test_support.h"

using namespace FullPhysics;

BOOST_FIXTURE_TEST_SUITE(fe_disable_exception, GlobalFixture)

// The floating point exceptions GlobalFixture turns on are off while the
// object exists, and on again afterwards with the flags raised in between
// cleared.
// Origin: plan F1 step 7
BOOST_AUTO_TEST_CASE(scope)
{
#ifdef HAVE_FEENABLEEXCEPT
  const int trap = fegetexcept();
  BOOST_CHECK((trap & FE_DIVBYZERO) != 0);
  {
    FeDisableException disable_fp;
    BOOST_CHECK_EQUAL(fegetexcept(), 0);
    volatile double zero = 0.0;
    volatile double res = 1.0 / zero;
    BOOST_CHECK(res > 1e300);
    BOOST_CHECK(fetestexcept(FE_DIVBYZERO) != 0);
  }
  BOOST_CHECK_EQUAL(fegetexcept(), trap);
  BOOST_CHECK_EQUAL(fetestexcept(FE_DIVBYZERO), 0);
#else
  FeDisableException disable_fp;
  BOOST_CHECK(true);
#endif
}

BOOST_AUTO_TEST_SUITE_END()

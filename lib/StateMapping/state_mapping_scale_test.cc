#include "state_mapping_scale.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_mapping_scale, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> scalee(3);
  scalee = 1, 2, 3;
  StateMappingScale m(0.5, scalee);
  BOOST_CHECK_EQUAL(m.initial_scale_factor(), 0.5);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.scalee(), scalee, 1e-12);
  BOOST_CHECK_EQUAL(m.name(), "scale");
  Array<double, 1> rv(1);
  rv = 2.0;
  Array<double, 1> expt(3);
  expt = 2, 4, 6;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.mapped_state(ArrayAd<double, 1>(rv)).value(),
                               expt, 1e-12);
  BOOST_CHECK_EQUAL(m.retrieval_state(ArrayAd<double, 1>(scalee)).value()(0),
                    0.5);
}

BOOST_AUTO_TEST_SUITE_END()

#include "state_mapping_offset.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(state_mapping_offset, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> offsetee(3);
  offsetee = 1, 2, 3;
  StateMappingOffset m(0.5, offsetee);
  BOOST_CHECK_EQUAL(m.initial_offset(), 0.5);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.offsetee(), offsetee, 1e-12);
  BOOST_CHECK_EQUAL(m.name(), "offset");
  Array<double, 1> rv(1);
  rv = 2.0;
  Array<double, 1> expt(3);
  expt = 3, 4, 5;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.mapped_state(ArrayAd<double, 1>(rv)).value(),
                               expt, 1e-12);
  ArrayAd<double, 1> r = m.retrieval_state(ArrayAd<double, 1>(offsetee));
  BOOST_CHECK_EQUAL(r.rows(), 1);
  BOOST_CHECK_EQUAL(r.value()(0), 0.5);
  boost::shared_ptr<StateMapping> c = m.clone();
  BOOST_CHECK_EQUAL(c->name(), "offset");
}

BOOST_AUTO_TEST_SUITE_END()

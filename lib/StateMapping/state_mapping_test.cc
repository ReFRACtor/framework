#include "state_mapping.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// StateMapping with only its defaults, to reach them.
class DefaultStateMapping : public StateMapping {
public:
  virtual boost::shared_ptr<StateMapping> clone() const
  { return boost::make_shared<DefaultStateMapping>(); }
};
}

BOOST_FIXTURE_TEST_SUITE(state_mapping, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(defaults)
{
  DefaultStateMapping m;
  Array<double, 1> v(3);
  v = 1, 2, 3;
  ArrayAd<double, 1> a(v);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.mapped_state(a).value(), v, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.retrieval_state(a).value(), v, 1e-12);
  BOOST_CHECK_EQUAL(m.name(), "state mapping");
  BOOST_CHECK_EQUAL(m.state_vector_name_index(2), 2);
  BOOST_CHECK(m.print_to_string().find("StateMapping") != std::string::npos);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(jacobian_retrieval_shape)
{
  DefaultStateMapping m;
  Array<double, 1> z(3);
  z = 1, 2, 3;
  // The Jacobian of the mapped state has a column for each mapped value
  Array<double, 2> k_ok(2, 3), k_bad(2, 4);
  k_ok = 1.0;
  k_bad = 1.0;
  BOOST_CHECK_MATRIX_CLOSE_TOL(m.jacobian_retrieval(z, k_ok), k_ok, 1e-12);
  CHECK_THROW_EXCEPTION_CONTAINS(m.jacobian_retrieval(z, k_bad),
     "jacobian_mapped cols needs to match the mapped vector rows");
}

BOOST_AUTO_TEST_SUITE_END()

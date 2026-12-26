#include "sub_state_vector_observer.h"
#include "unit_test_support.h"
#include "state_vector.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
class TestSub : public SubStateVectorObserver {
public:
  TestSub() : SubStateVectorObserver(2) {}
  void update_sub_state([[maybe_unused]] const ArrayAd<double, 1>& Sv_sub,
                                [[maybe_unused]] const Array<double, 2>& Cov) override {}
  ArrayAd<double, 1> sub_state_vector_values() const override
  { return sv_sub; }
  virtual void print(std::ostream& Os) const { Os << "TestSub"; }
};
}

BOOST_FIXTURE_TEST_SUITE(sub_state_vector_observer, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(identifier)
{
  TestSub t;
  BOOST_CHECK_EQUAL(t.sub_state_identifier(), "unknown/not_set");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(state_vector_name_checks)
{
  TestSub t;
  StateVector sv;
  // Not attached to a state vector, so the start is not set
  Array<std::string, 1> names(5);
  names = "a", "b", "c", "d", "e";
  CHECK_THROW_EXCEPTION_CONTAINS(t.SubStateVectorObserver::state_vector_name(sv, names),
                                 "pstart < 0");
  // Shorter than the start and the length of this one
  Array<std::string, 1> none(0);
  CHECK_THROW_EXCEPTION_CONTAINS(t.SubStateVectorObserver::state_vector_name(sv, none),
                                 "StateVector not the expected size");
}

BOOST_AUTO_TEST_SUITE_END()

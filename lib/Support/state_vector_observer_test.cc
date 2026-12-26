#include "state_vector.h"
#include "sub_state_vector_observer.h"
#include "unit_test_support.h"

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

BOOST_FIXTURE_TEST_SUITE(state_vector_observer, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(sv_name)
{
  TestSub t;
  BOOST_CHECK(t.sv_name().empty());
  std::vector<std::string> n;
  n.push_back("first");
  n.push_back("");
  t.sv_name(n);
  BOOST_CHECK_EQUAL(t.sv_name().size(), 2u);
  BOOST_CHECK_EQUAL(t.sv_name()[0], "first");
  Array<std::string, 1> names(2);
  names = "x", "y";
  StateVector sv;
  t.StateVectorObserver::state_vector_name(sv, names);
  BOOST_CHECK_EQUAL(names(0), "first");
  BOOST_CHECK_EQUAL(names(1), "y");
  Array<std::string, 1> bad(3);
  CHECK_THROW_EXCEPTION_CONTAINS(t.StateVectorObserver::state_vector_name(sv, bad),
                                 "sv_name_ and Sv_name need to be the same size");
}

BOOST_AUTO_TEST_SUITE_END()

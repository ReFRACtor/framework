#include <boost/lexical_cast.hpp>
#include "sub_state_vector_proxy.h"
#include "state_vector.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
class TestSub : public SubStateVectorObserver {
public:
  TestSub(int N, const std::string& Prefix, bool With_jac)
    : SubStateVectorObserver(N), prefix(Prefix), with_jac(With_jac)
  {
  }
  void update_sub_state(const ArrayAd<double, 1>& Sv_sub,
                        [[maybe_unused]] const Array<double, 2>& Cov) override
  {
    v.reference(Sv_sub.copy());
  }
  void state_vector_name_sub(Array<std::string, 1>& Sv_name) const override
  {
    for(int i = 0; i < Sv_name.rows(); ++i)
      Sv_name(i) = prefix + boost::lexical_cast<std::string>(i);
  }
  ArrayAd<double, 1> sub_state_vector_values() const override
  {
    ArrayAd<double, 1> r(sub_vector_size(), with_jac ? 2 : 0);
    r.value() = 1.0;
    if(with_jac)
      r.jacobian() = 0.5;
    return r;
  }
  virtual void print(std::ostream& Os) const { Os << "TestSub"; }
  std::string prefix;
  bool with_jac;
  ArrayAd<double, 1> v;
};

class TestProxy : public SubStateVectorProxy {
public:
  TestProxy(const boost::shared_ptr<TestSub>& A,
            const boost::shared_ptr<TestSub>& B)
  {
    std::vector<boost::shared_ptr<SubStateVectorObserver>> p;
    p.emplace_back(A);
    p.emplace_back(B);
    initialize(p);
  }
  virtual void print(std::ostream& Os) const { Os << "TestProxy"; }
};
}

BOOST_FIXTURE_TEST_SUITE(sub_state_vector_proxy, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(proxy)
{
  boost::shared_ptr<TestSub> a(new TestSub(2, "a", false));
  boost::shared_ptr<TestSub> b(new TestSub(3, "b", true));
  TestProxy p(a, b);
  BOOST_CHECK_EQUAL(p.sub_vector_size(), 5);
  StateVector sv;
  sv.add_observer(p);
  Array<std::string, 1> names(sv.state_vector_name());
  BOOST_CHECK_EQUAL(names(0), "a0");
  BOOST_CHECK_EQUAL(names(4), "b2");
  ArrayAd<double, 1> vals = p.sub_state_vector_values();
  REFRACTOR_CHECK_SNAPSHOT("values", vals.value());
  REFRACTOR_CHECK_SNAPSHOT("jacobian", vals.jacobian());
  Array<double, 1> x(5);
  x = 1, 2, 3, 4, 5;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(a->v.value()(1), 2);
  BOOST_CHECK_EQUAL(b->v.value()(0), 3);
}

// Origin: review pass 1, S7. Both ended the process in a debug build.
BOOST_AUTO_TEST_CASE(removed_from_state_vector)
{
  boost::shared_ptr<TestSub> a(new TestSub(2, "a", false));
  boost::shared_ptr<TestSub> b(new TestSub(3, "b", true));
  TestProxy p(a, b);
  StateVector sv;
  sv.add_observer(p);
  Array<double, 1> x(5);
  x = 1, 2, 3, 4, 5;
  sv.update_state(x);
  sv.remove_observer(p);
  BOOST_CHECK_EQUAL(a->v.rows(), 0);
  BOOST_CHECK_EQUAL(b->v.rows(), 0);
}

// Origin: review pass 1, S7
BOOST_AUTO_TEST_CASE(proxied_without_elements)
{
  boost::shared_ptr<TestSub> a(new TestSub(0, "a", false));
  boost::shared_ptr<TestSub> b(new TestSub(3, "b", true));
  for(bool empty_first : {true, false}) {
    TestProxy p(empty_first ? a : b, empty_first ? b : a);
    StateVector sv;
    sv.add_observer(p);
    BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 3);
    Array<double, 1> x(3);
    x = 1, 2, 3;
    sv.update_state(x);
    BOOST_CHECK_EQUAL(a->v.rows(), 0);
    BOOST_CHECK_EQUAL(b->v.value()(2), 3);
    BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "b0");
    BOOST_CHECK_EQUAL(p.sub_state_vector_values().rows(), 3);
    BOOST_CHECK_EQUAL(p.sub_state_vector_values().number_variable(), 2);
    sv.remove_observer(p);
    BOOST_CHECK_EQUAL(b->v.rows(), 0);
  }
}

BOOST_AUTO_TEST_SUITE_END()

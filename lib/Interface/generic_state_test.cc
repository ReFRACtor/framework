#include "generic_state.h"
#include "state_mapping_log.h"
#include "generic_object_with_cloud_handling.h"
#include "observer_count_test_support.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A9. GenericStateImpBase is what refractor-muses'
// Python state elements derive from (two subclasses); it had no C++ test.
// Used here the way a Python subclass uses it: default constructed, then
// init with the coefficients and a mapping.

namespace {
class CountGenericState : public Observer<GenericState> {
public:
  void notify_update(const GenericState&) override { ++n; }
  int n = 0;
};
}

BOOST_FIXTURE_TEST_SUITE(generic_state, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  GenericStateImpBase g;
  BOOST_CHECK_EQUAL(g.coefficient().rows(), 0);
  Array<double, 1> c(3);
  c = 1, 2, 3;
  g.init(c);
  BOOST_CHECK_EQUAL(g.sub_state_identifier(), "generic_state");
  BOOST_CHECK_EQUAL(g.print_to_string(), "GenericStateImpBase");
  BOOST_CHECK_MATRIX_CLOSE(g.coefficient().value(), c);
  StateVector sv;
  CountGenericState cnt;
  g.add_observer(cnt);
  sv.add_observer(g);
  BOOST_CHECK_EQUAL(sv.observer_claimed_size(), 3);
  Array<double, 1> x(3);
  x = 4, 5, 6;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(cnt.n, 1);
  BOOST_CHECK_MATRIX_CLOSE(g.coefficient().value(), x);
  BOOST_CHECK_MATRIX_CLOSE(g.mapped_state().value(), x);
  BOOST_CHECK_EQUAL(g.coefficient().number_variable(), 3);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(2), "Generic State 2");
  g.remove_observer(cnt);
  sv.update_state(x);
  BOOST_CHECK_EQUAL(cnt.n, 1);
}

BOOST_AUTO_TEST_CASE(log_mapping)
{
  GenericStateImpBase g;
  Array<double, 1> c(2);
  c = 2, 3;
  g.init(c, boost::make_shared<StateMappingLog>());
  BOOST_CHECK_CLOSE(g.coefficient().value()(1), log(3.0), 1e-12);
  StateVector sv;
  sv.add_observer(g);
  Array<double, 1> x(2);
  x = log(4.0), log(5.0);
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "log Generic State 0");
  ArrayAd<double, 1> m = g.mapped_state();
  BOOST_CHECK_CLOSE(m.value()(1), 5.0, 1e-10);
  BOOST_CHECK_CLOSE(m.jacobian()(1, 1), 5.0, 1e-10);
  BOOST_CHECK_EQUAL(m.jacobian()(1, 0), 0.0);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  auto g = boost::make_shared<GenericStateImpBase>();
  Array<double, 1> c(2);
  c = 2, 3;
  g->init(c, boost::make_shared<StateMappingLog>());
  auto r =
      serialize_read_string<GenericStateImpBase>(serialize_write_string(g));
  BOOST_CHECK_MATRIX_CLOSE(r->coefficient().value(), g->coefficient().value());
  BOOST_CHECK_EQUAL(r->state_mapping()->name(), "log");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(generic_state_defaults)
{
  GenericStateImpBase g;
  BOOST_CHECK_EQUAL(base_print<GenericState>(g), "GenericState");
  check_add_remove_observer<GenericState>(g);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(generic_object_with_cloud_handling)
{
  GenericObjectWithCloudHandling c;
  BOOST_CHECK(!c.do_cloud());
  BOOST_CHECK_EQUAL(c.print_to_string(), "GenericObjectWithCloudHandling");
  // The default notification does nothing
  c.notify_do_cloud_update();
  c.do_cloud(true);
  BOOST_CHECK(c.do_cloud());
  GenericObjectWithCloudHandling c2(true);
  BOOST_CHECK(c2.do_cloud());
}

BOOST_AUTO_TEST_SUITE_END()

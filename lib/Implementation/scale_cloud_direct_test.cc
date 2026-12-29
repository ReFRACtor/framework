#include "scale_cloud_direct.h"
#include "state_mapping_log.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A9. refractor-muses uses ScaleCloudDirect for
// its OSS RT; it had no C++ test.

namespace {
class CountScaleCloud : public Observer<ScaleCloud> {
public:
  void notify_update(const ScaleCloud&) override { ++n; }
  int n = 0;
};
}

BOOST_FIXTURE_TEST_SUITE(scale_cloud_direct, GlobalFixture)

BOOST_AUTO_TEST_CASE(linear)
{
  Array<double, 1> s(2);
  s = 0.5, 1.5;
  ScaleCloudDirect sc(s);
  BOOST_CHECK_EQUAL(sc.sub_state_identifier(), "scale_cloud");
  BOOST_CHECK_EQUAL(sc.print_to_string(), "ScaleCloudDirect");
  BOOST_CHECK_CLOSE(sc.scale_cloud(1).value(), 1.5, 1e-12);
  StateVector sv;
  CountScaleCloud cnt;
  sc.add_observer(cnt);
  sv.add_observer(sc);
  Array<double, 1> x(2);
  x = 0.25, 2.0;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(cnt.n, 1);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(1),
                    "Scale Cloud for sensor index 1");
  AutoDerivative<double> v = sc.scale_cloud(1);
  BOOST_CHECK_CLOSE(v.value(), 2.0, 1e-12);
  BOOST_CHECK_EQUAL(v.gradient()(0), 0.0);
  BOOST_CHECK_EQUAL(v.gradient()(1), 1.0);
  sc.remove_observer(cnt);
}

BOOST_AUTO_TEST_CASE(log_mapping)
{
  Array<double, 1> s(1);
  s = 0.8;
  ScaleCloudDirect sc(s, boost::make_shared<StateMappingLog>());
  BOOST_CHECK_CLOSE(sc.coefficient().value()(0), log(0.8), 1e-12);
  StateVector sv;
  sv.add_observer(sc);
  Array<double, 1> x(1);
  x = log(0.6);
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "log Scale Cloud for sensor index 0");
  BOOST_CHECK_CLOSE(sc.scale_cloud(0).value(), 0.6, 1e-10);
  BOOST_CHECK_CLOSE(sc.scale_cloud(0).gradient()(0), 0.6, 1e-10);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Array<double, 1> s(2);
  s = 0.5, 1.5;
  auto sc = boost::make_shared<ScaleCloudDirect>(s);
  auto r = serialize_read_string<ScaleCloudDirect>(serialize_write_string(sc));
  BOOST_CHECK_CLOSE(r->scale_cloud(1).value(), 1.5, 1e-12);
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(sensor_index_out_of_range)
{
  Array<double, 1> f(1);
  f = 0.5;
  ScaleCloudDirect sc(f);
  CHECK_THROW_EXCEPTION_CONTAINS(sc.scale_cloud(3), "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(sc.scale_cloud(-1), "Value:           -1");
}

BOOST_AUTO_TEST_SUITE_END()

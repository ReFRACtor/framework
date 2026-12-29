#include "pcloud_direct.h"
#include "state_mapping_log.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A9. refractor-muses uses PcloudDirect for its
// OSS RT; it had no C++ test.

namespace {
class CountPcloud : public Observer<Pcloud> {
public:
  void notify_update(const Pcloud&) override { ++n; }
  int n = 0;
};
}

BOOST_FIXTURE_TEST_SUITE(pcloud_direct, GlobalFixture)

BOOST_AUTO_TEST_CASE(linear)
{
  Array<double, 1> p(2);
  p = 500, 700;
  PcloudDirect pc(ArrayWithUnit<double, 1>(p, Unit("hPa")));
  BOOST_CHECK_EQUAL(pc.sub_state_identifier(), "pcloud");
  BOOST_CHECK_EQUAL(pc.print_to_string(), "PcloudDirect");
  BOOST_CHECK_CLOSE(pc.pressure_cloud(1).value.value(), 700.0, 1e-12);
  BOOST_CHECK_EQUAL(pc.pressure_cloud(1).units.name(), Unit("hPa").name());
  StateVector sv;
  CountPcloud cnt;
  pc.add_observer(cnt);
  sv.add_observer(pc);
  Array<double, 1> x(2);
  x = 400, 800;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(cnt.n, 1);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "Pressure Cloud for sensor index 0");
  AutoDerivativeWithUnit<double> v = pc.pressure_cloud(0);
  BOOST_CHECK_CLOSE(v.value.value(), 400.0, 1e-12);
  BOOST_CHECK_CLOSE(v.convert(units::Pa).value.value(), 40000.0, 1e-12);
  // d pcloud(0) / d x = (1, 0).
  BOOST_CHECK_EQUAL(v.value.gradient()(0), 1.0);
  BOOST_CHECK_EQUAL(v.value.gradient()(1), 0.0);
  pc.remove_observer(cnt);
}

BOOST_AUTO_TEST_CASE(log_mapping)
{
  Array<double, 1> p(1);
  p = 600;
  PcloudDirect pc(ArrayWithUnit<double, 1>(p, Unit("hPa")),
                  boost::make_shared<StateMappingLog>());
  // The state vector holds log(p).
  BOOST_CHECK_CLOSE(pc.coefficient().value()(0), log(600.0), 1e-12);
  BOOST_CHECK_CLOSE(pc.pressure_cloud(0).value.value(), 600.0, 1e-10);
  StateVector sv;
  sv.add_observer(pc);
  Array<double, 1> x(1);
  x = log(550.0);
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "log Pressure Cloud for sensor index 0");
  AutoDerivativeWithUnit<double> v = pc.pressure_cloud(0);
  BOOST_CHECK_CLOSE(v.value.value(), 550.0, 1e-10);
  BOOST_CHECK_CLOSE(v.value.gradient()(0), 550.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Array<double, 1> p(2);
  p = 500, 700;
  auto pc =
      boost::make_shared<PcloudDirect>(ArrayWithUnit<double, 1>(p, Unit("hPa")),
                                       boost::make_shared<StateMappingLog>());
  auto r = serialize_read_string<PcloudDirect>(serialize_write_string(pc));
  BOOST_CHECK_CLOSE(r->pressure_cloud(1).value.value(), 700.0, 1e-10);
  BOOST_CHECK_EQUAL(r->pressure_cloud(1).units.name(), Unit("hPa").name());
  BOOST_CHECK_EQUAL(r->state_mapping()->name(), "log");
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(sensor_index_out_of_range)
{
  Array<double, 1> p(1);
  p = 500;
  PcloudDirect pc(ArrayWithUnit<double, 1>(p, Unit("hPa")));
  CHECK_THROW_EXCEPTION_CONTAINS(pc.pressure_cloud(3), "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(pc.pressure_cloud(-1), "Value:           -1");
}

BOOST_AUTO_TEST_SUITE_END()

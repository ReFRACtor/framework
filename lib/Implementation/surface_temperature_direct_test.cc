#include "surface_temperature_direct.h"
#include "state_mapping_log.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A9. refractor-muses uses
// SurfaceTemperatureDirect (two Python tests there); it had no C++ test.

namespace {
class CountSurfaceTemperature : public Observer<SurfaceTemperature> {
public:
  void notify_update(const SurfaceTemperature&) override { ++n; }
  int n = 0;
};
}

BOOST_FIXTURE_TEST_SUITE(surface_temperature_direct, GlobalFixture)

BOOST_AUTO_TEST_CASE(linear)
{
  Array<double, 1> t(2);
  t = 290, 300;
  SurfaceTemperatureDirect st(ArrayWithUnit<double, 1>(t, units::K));
  BOOST_CHECK_EQUAL(st.sub_state_identifier(), "surface_temperature");
  BOOST_CHECK_EQUAL(st.print_to_string(), "SurfaceTemperatureDirect");
  BOOST_CHECK_CLOSE(st.surface_temperature(1).value.value(), 300.0, 1e-12);
  BOOST_CHECK_EQUAL(st.surface_temperature(1).units.name(), units::K.name());
  StateVector sv;
  CountSurfaceTemperature cnt;
  st.add_observer(cnt);
  sv.add_observer(st);
  Array<double, 1> x(2);
  x = 280, 310;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(cnt.n, 1);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "Surface Temperature for sensor index 0");
  AutoDerivativeWithUnit<double> v = st.surface_temperature(0);
  BOOST_CHECK_CLOSE(v.value.value(), 280.0, 1e-12);
  BOOST_CHECK_EQUAL(v.value.gradient()(0), 1.0);
  BOOST_CHECK_EQUAL(v.value.gradient()(1), 0.0);
  st.remove_observer(cnt);
}

BOOST_AUTO_TEST_CASE(log_mapping)
{
  Array<double, 1> t(1);
  t = 290;
  SurfaceTemperatureDirect st(ArrayWithUnit<double, 1>(t, units::K),
                              boost::make_shared<StateMappingLog>());
  StateVector sv;
  sv.add_observer(st);
  Array<double, 1> x(1);
  x = log(295.0);
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "log Surface Temperature for sensor index 0");
  BOOST_CHECK_CLOSE(st.surface_temperature(0).value.value(), 295.0, 1e-10);
  BOOST_CHECK_CLOSE(st.surface_temperature(0).value.gradient()(0), 295.0,
                    1e-10);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Array<double, 1> t(2);
  t = 290, 300;
  auto st = boost::make_shared<SurfaceTemperatureDirect>(
      ArrayWithUnit<double, 1>(t, units::K));
  auto r = serialize_read_string<SurfaceTemperatureDirect>(
      serialize_write_string(st));
  BOOST_CHECK_CLOSE(r->surface_temperature(1).value.value(), 300.0, 1e-12);
  BOOST_CHECK_EQUAL(r->surface_temperature(1).units.name(), units::K.name());
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(sensor_index_out_of_range)
{
  Array<double, 1> t(1);
  t = 290;
  SurfaceTemperatureDirect st(ArrayWithUnit<double, 1>(t, units::K));
  CHECK_THROW_EXCEPTION_CONTAINS(st.surface_temperature(3),
                                 "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(st.surface_temperature(-1),
                                 "Value:           -1");
}

BOOST_AUTO_TEST_SUITE_END()

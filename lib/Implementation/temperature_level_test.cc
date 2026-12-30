#include "temperature_level.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "generic_object_map.h"
#include "pressure_sigma.h"
#include "met_data_fixture.h"

using namespace FullPhysics;
using namespace blitz;

// Consolidate reused test setup and checking
class TemperatureLevelTest {
public:
  explicit TemperatureLevelTest(const boost::shared_ptr<Pressure>& press_in)
    : pressure(press_in)
  {
    test_temp.resize(19);
    test_temp = 244.2, 214.553, 218.029, 222.544, 218.341, 221.37, 227.38,
    233.493, 239.376, 244.52, 248.708, 251.979, 254.537, 256.655, 258.521,
    260.155, 261.747, 261.732, 258.598;

    if(pressure->type_preference() == Pressure::PREFER_INCREASING_PRESSURE)
      temp_lev.reset(new TemperatureLevel(test_temp, pressure));
    else
      temp_lev.reset(
          new TemperatureLevel(test_temp.reverse(blitz::firstDim), pressure));
  }

  void check_results(const boost::shared_ptr<TemperatureLevel>& check_obj)
  {
    for(int i = 0; i < test_temp.rows() - 1; ++i) {
      // Check interpolation by simply picking a pressure between two levels for
      // a simple check
      AutoDerivativeWithUnit<double> grid_pressure_1 =
          pressure->pressure_grid()(i);
      AutoDerivativeWithUnit<double> grid_pressure_2 =
          pressure->pressure_grid()(i + 1);
      AutoDerivativeWithUnit<double> check_pressure(
          (grid_pressure_1.value + grid_pressure_2.value) / 2,
          grid_pressure_1.units);
      double expt_temperature = (test_temp(i) + test_temp(i + 1)) / 2;

      BOOST_CHECK_CLOSE(check_obj->temperature(check_pressure)
                            .convert(units::K)
                            .value.value(),
                        expt_temperature, 1e-8);
    }
  }

  Array<double, 1> test_temp;
  boost::shared_ptr<Pressure> pressure;
  boost::shared_ptr<TemperatureLevel> temp_lev;
};

BOOST_FIXTURE_TEST_SUITE(temperature_level, MetDataFixture)

BOOST_AUTO_TEST_CASE(basic)
{

  TemperatureLevelTest temp_test(pressure);

  StateVector sv;
  sv.add_observer(*temp_test.temp_lev);

  temp_test.check_results(temp_test.temp_lev);
  sv.update_state(temp_test.test_temp);
  std::cerr << sv << "\n";
  temp_test.check_results(temp_test.temp_lev);
}

BOOST_AUTO_TEST_CASE(reversed)
{

  TemperatureLevelTest temp_test(pressure_reverse);

  StateVector sv;
  sv.add_observer(*temp_test.temp_lev);

  temp_test.check_results(temp_test.temp_lev);
  sv.update_state(temp_test.test_temp.reverse(blitz::firstDim));
  std::cerr << sv << "\n";
  temp_test.check_results(temp_test.temp_lev);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  TemperatureLevelTest temp_test(pressure);

  std::string serial_str = serialize_write_string(temp_test.temp_lev);
  boost::shared_ptr<TemperatureLevel> temp_lev_read =
      serialize_read_string<TemperatureLevel>(serial_str);

  temp_test.check_results(temp_lev_read);
}

// Origin: plan FT4, DR24 (design review 2026-12-07), bug 30, fixed FD3. One
// input changed and a value downstream read: the pressure grid changes and
// the temperature is read at the new levels. Only the temperature's own
// state update cleared its cache, so it still interpolated on the old grid.
BOOST_AUTO_TEST_CASE(pressure_changed_alone)
{
  Array<double, 1> a(3), b(3), t(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  t = 200, 250, 300;
  boost::shared_ptr<PressureSigma> p(new PressureSigma(a, b, 1000));
  TemperatureLevel tl(t, p);
  // Levels 300, 600, 1000 Pa: halfway between the first two is 225 K
  BOOST_CHECK_CLOSE(
      tl.temperature(AutoDerivativeWithUnit<double>(450, units::Pa))
          .value.value(),
      225.0, 1e-10);
  // Levels 600, 1200, 2000 Pa
  p->set_surface_pressure(2000);
  BOOST_CHECK_CLOSE(p->pressure_grid().value.value()(1), 1200, 1e-10);
  // A temperature at a level is the level's value; halfway between the
  // first two is 225 K.
  BOOST_CHECK_CLOSE(
      tl.temperature(AutoDerivativeWithUnit<double>(900, units::Pa))
          .value.value(),
      225.0, 1e-10);
  BOOST_CHECK_CLOSE(
      tl.temperature(AutoDerivativeWithUnit<double>(1200, units::Pa))
          .value.value(),
      250.0, 1e-10);
  // Also after a round trip through an archive
  auto m = boost::make_shared<GenericObjectMap>();
  (*m)["p"] = p;
  (*m)["t"] = boost::make_shared<TemperatureLevel>(t, p);
  auto l = serialize_read_string<GenericObjectMap>(serialize_write_string(m));
  auto p2 = boost::dynamic_pointer_cast<PressureSigma>((*l)["p"]);
  auto t2 = boost::dynamic_pointer_cast<TemperatureLevel>((*l)["t"]);
  const AutoDerivativeWithUnit<double> p450(450, units::Pa);
  BOOST_CHECK_CLOSE(t2->temperature(p450).value.value(), 187.5, 1e-10);
  p2->set_surface_pressure(1000);
  BOOST_CHECK_CLOSE(t2->temperature(p450).value.value(), 225.0, 1e-10);
}

// The same with both in one state vector, as the configurations attach
// them: one update reaches both, so the temperature follows the new
// grid.
BOOST_AUTO_TEST_CASE(pressure_and_temperature_updated_together)
{
  Array<double, 1> a(3), b(3), t(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  t = 200, 250, 300;
  boost::shared_ptr<PressureSigma> p(new PressureSigma(a, b, 1000));
  boost::shared_ptr<TemperatureLevel> tl(new TemperatureLevel(t, p));
  StateVector sv;
  sv.add_observer(*p);
  sv.add_observer(*tl);
  Array<double, 1> x(4);
  x = 1000, 200, 250, 300;
  sv.update_state(x);
  BOOST_CHECK_CLOSE(
      tl->temperature(AutoDerivativeWithUnit<double>(450, units::Pa))
          .value.value(),
      225.0, 1e-10);
  x(0) = 2000;
  sv.update_state(x);
  BOOST_CHECK_CLOSE(
      tl->temperature(AutoDerivativeWithUnit<double>(900, units::Pa))
          .value.value(),
      225.0, 1e-10);
  BOOST_CHECK_CLOSE(
      tl->temperature(AutoDerivativeWithUnit<double>(1200, units::Pa))
          .value.value(),
      250.0, 1e-10);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(profiles_and_identifier)
{
  TemperatureLevelTest temp_test(pressure);
  const TemperatureLevel& tl = *temp_test.temp_lev;
  BOOST_CHECK(
      check_snapshot("sub_state_identifier", tl.sub_state_identifier()));
  BOOST_CHECK_MATRIX_CLOSE(tl.temperature_profile(), temp_test.test_temp);
  BOOST_CHECK_MATRIX_CLOSE(
      tl.pressure_profile(),
      pressure->pressure_grid(Pressure::NATIVE_ORDER).value.value());
  ArrayWithUnit<double, 1> ipl = tl.important_pressure_level();
  BOOST_CHECK(ipl.units == units::Pa);
  BOOST_CHECK_MATRIX_CLOSE(ipl.value, tl.pressure_profile());
  REFRACTOR_CHECK_SNAPSHOT("important_pressure_level", ipl.value);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(grid_checks)
{
  // The temperature levels have to match the pressure levels
  Array<double, 1> a(3), b(3), t2(2), t1(1), a1(1), b1(1);
  a = 0;
  b = 0.3, 0.6, 1.0;
  t2 = 200, 250;
  boost::shared_ptr<PressureSigma> p(new PressureSigma(a, b, 1000));
  TemperatureLevel tl(t2, p);
  CHECK_THROW_EXCEPTION_CONTAINS(
      tl.temperature(AutoDerivativeWithUnit<double>(450, units::Pa)),
      "Size of pressure grid: 3 != size of temperature levels: 2");
  // and there have to be two of them
  a1 = 0;
  b1 = 1.0;
  t1 = 200;
  boost::shared_ptr<PressureSigma> p1(new PressureSigma(a1, b1, 1000));
  TemperatureLevel tl1(t1, p1);
  CHECK_THROW_EXCEPTION_CONTAINS(
      tl1.temperature(AutoDerivativeWithUnit<double>(450, units::Pa)),
      "Must have at least 2 pressure level");
}

BOOST_AUTO_TEST_SUITE_END()

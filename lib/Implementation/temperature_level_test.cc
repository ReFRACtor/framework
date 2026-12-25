#include "temperature_level.h"
#include "unit_test_support.h"
#include "met_data_fixture.h"
#include "state_vector.h"
#include "pressure_sigma.h"

using namespace FullPhysics;
using namespace blitz;

// Consolidate reused test setup and checking
class TemperatureLevelTest {
public:
  TemperatureLevelTest(const boost::shared_ptr<Pressure>& press_in)
    : pressure(press_in)
  {
    test_temp.resize(19);
    test_temp = 244.2, 214.553, 218.029, 222.544, 218.341, 221.37, 227.38,
      233.493, 239.376, 244.52, 248.708, 251.979, 254.537, 256.655, 258.521,
      260.155, 261.747, 261.732, 258.598;

    if(pressure->type_preference() == Pressure::PREFER_INCREASING_PRESSURE)
      temp_lev.reset(new TemperatureLevel(test_temp, pressure));
    else
      temp_lev.reset(new TemperatureLevel(test_temp.reverse(blitz::firstDim), pressure));
  }

  void check_results(const boost::shared_ptr<TemperatureLevel>& check_obj) {
    for(int i = 0; i < test_temp.rows() - 1; ++i) {
      // Check interpolation by simply picking a pressure between two levels for
      // a simple check
      AutoDerivativeWithUnit<double> grid_pressure_1 = pressure->pressure_grid()(i);
      AutoDerivativeWithUnit<double> grid_pressure_2 = pressure->pressure_grid()(i+1);
      AutoDerivativeWithUnit<double> check_pressure((grid_pressure_1.value + grid_pressure_2.value)/2, grid_pressure_1.units);
      double expt_temperature = (test_temp(i) + test_temp(i+1)) / 2;

      BOOST_CHECK_CLOSE(check_obj->temperature(check_pressure).convert(units::K).value.value(), expt_temperature, 1e-8);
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
  boost::shared_ptr<TemperatureLevel> temp_lev_read = serialize_read_string<TemperatureLevel>(serial_str);

  temp_test.check_results(temp_lev_read);
}

// Origin: bug 85. The temperature at a level doesn't depend on the surface
// pressure (the table moves with the levels), but the Jacobian had a
// derivative with respect to it.
BOOST_AUTO_TEST_CASE(jacobian_with_pressure)
{
  Array<double, 1> a(6), b(6), tlev(6);
  a = 0;
  b = 0.05, 0.2, 0.4, 0.6, 0.8, 1.0;
  tlev = 215, 225, 240, 255, 270, 285;
  boost::shared_ptr<PressureSigma> p(new PressureSigma(a, b, 98000.0));
  TemperatureLevel t(tlev, p);
  StateVector sv;
  sv.add_observer(*p);
  sv.add_observer(t);
  int nt = t.coefficient().rows();
  Array<double, 1> x(1 + nt);
  x(0) = 98000.0;
  x(Range(1, nt)) = t.coefficient().value();
  sv.update_state(x);
  ArrayAd<double, 1> t0(t.temperature_grid(*p).value.copy());
  BOOST_REQUIRE_EQUAL(t0.number_variable(), 1 + nt);
  for(int i = 0; i < 1 + nt; ++i) {
    double step = (i == 0 ? 10.0 : 0.01);
    Array<double, 1> xp(x.copy());
    xp(i) += step;
    sv.update_state(xp);
    Array<double, 1> fd((t.temperature_grid(*p).value.value() - t0.value()) / step);
    BOOST_CHECK_MATRIX_CLOSE_TOL(t0.jacobian()(Range::all(), i), fd, 1e-8);
  }
}

BOOST_AUTO_TEST_SUITE_END()


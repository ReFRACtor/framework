#include "temperature_met.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"
#include "temperature_level_offset.h"
#include "state_vector.h"
#include "pressure_sigma.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(temperature_level_offset, MetDataFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  StateVector sv;

  Array<double, 1> temp_expect(19);
  temp_expect = 244.2, 214.553, 218.029, 222.544, 218.341, 221.37, 227.38,
    233.493, 239.376, 244.52, 248.708, 251.979, 254.537, 256.655, 258.521,
    260.155, 261.747, 261.732, 258.598;

  TemperatureLevelOffset t1(pressure, temp_expect, 0);
  sv.add_observer(t1);

  for(int i = 0; i < temp_expect.rows(); ++i) {
    BOOST_CHECK_CLOSE(t1.temperature(pressure->pressure_grid()(i)).convert(units::K).value.value(), temp_expect(i), 1e-3);
  }
}

BOOST_AUTO_TEST_CASE(reversed)
{
  StateVector sv;

  Array<double, 1> temp_expect(19);
  temp_expect = 244.2, 214.553, 218.029, 222.544, 218.341, 221.37, 227.38,
    233.493, 239.376, 244.52, 248.708, 251.979, 254.537, 256.655, 258.521,
    260.155, 261.747, 261.732, 258.598;

  TemperatureLevelOffset t1(pressure_reverse, temp_expect.reverse(blitz::firstDim), 0);
  sv.add_observer(t1);

  for(int i = 0; i < temp_expect.rows(); ++i) {
    BOOST_CHECK_CLOSE(t1.temperature(pressure->pressure_grid()(i)).convert(units::K).value.value(), temp_expect(i), 1e-3);
  }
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
  TemperatureLevelOffset t(p, tlev, 0);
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


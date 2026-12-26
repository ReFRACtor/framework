#include "rayleigh_bodhaine.h"

#include "pressure.h"
#include "serialized_configuration_fixture.h"
#include "altitude_hydrostatic.h"
#include "atmosphere_standard.h"
#include "unit_test_support.h"
#include "default_constant.h"
#include "state_vector.h"
#include "pressure_sigma.h"
#include "temperature_level.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(rayleigh_bodhaine, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(cross_section)
{
  boost::shared_ptr<Constant> constant(new DefaultConstant());
  boost::shared_ptr<Pressure> p = config_pressure;
  boost::shared_ptr<Temperature> t = config_temperature;
  DoubleWithUnit lat(11.099972, units::deg);
  DoubleWithUnit height(0, units::m);
  std::vector<boost::shared_ptr<Altitude>> alt;
  alt.push_back(
      boost::shared_ptr<Altitude>(new AltitudeHydrostatic(p, t, lat, height)));
  RayleighBodhaine r(p, alt, constant);

  // Expected values from MUSES version Bodhaine implementation (Fortran)
  IfstreamCs expt_data(test_data_dir() +
                       "expected/rayleigh_bodhaine/cross_section");
  Array<double, 2> xsect_expect;
  expt_data >> xsect_expect;

  for(int wl_idx = 0; wl_idx < xsect_expect.rows(); wl_idx++) {
    DoubleWithUnit c =
        r.cross_section(DoubleWithUnit(xsect_expect(wl_idx, 0), units::nm));
    BOOST_CHECK_CLOSE(c.convert(Unit("cm^2")).value, xsect_expect(wl_idx, 1),
                      1e-6);
  }
}

// The Rayleigh optical depth depends on gravity, so on the hydrostatic altitude, which depends on
// the temperature. A Rayleigh made before a state vector update has to give the same optical depth
// as one made after it. Only the temperature is in the state vector here: with the pressure in it
// as well, the pressure notifies the Rayleigh on every update and hides a missing notification
// from the altitude.
BOOST_AUTO_TEST_CASE(follows_the_temperature)
{
  boost::shared_ptr<Constant> constant(new DefaultConstant());
  Array<double, 1> grid(5);
  grid = 1000.0, 20000.0, 50000.0, 80000.0, 100000.0;
  boost::shared_ptr<Pressure> p(new PressureSigma(grid, 100000.0));
  Array<double, 1> temp0(5);
  temp0 = 220.0, 230.0, 250.0, 270.0, 285.0;
  boost::shared_ptr<TemperatureLevel> t(new TemperatureLevel(temp0, p));
  StateVector sv;
  sv.add_observer(*t);
  // Update the state vector once first. The Rayleigh also refreshes its values when the number of
  // Jacobian variables changes, which the first update does, and that would hide a missing
  // notification from the altitude.
  sv.update_state(temp0);
  DoubleWithUnit lat(11.099972, units::deg);
  DoubleWithUnit height(0, units::m);
  std::vector<boost::shared_ptr<Altitude>> alt;
  alt.push_back(
      boost::shared_ptr<Altitude>(new AltitudeHydrostatic(p, t, lat, height)));
  RayleighBodhaine early(p, alt, constant);
  double wn = 13000.0;
  Array<double, 1> before(early.optical_depth_each_layer(wn, 0).value().copy());

  Array<double, 1> temp1(temp0 + 15.0);
  sv.update_state(temp1);

  RayleighBodhaine late(p, alt, constant);
  Array<double, 1> expect(late.optical_depth_each_layer(wn, 0).value().copy());
  Array<double, 1> got(early.optical_depth_each_layer(wn, 0).value().copy());
  // the temperature does change the optical depth, so an unchanged value is not the right one
  BOOST_CHECK(max(abs(expect - before)) > 1e-8 * max(abs(before)));
  BOOST_CHECK_MATRIX_CLOSE_TOL(got, expect, 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()

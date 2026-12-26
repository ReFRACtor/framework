#include "absorber_vmr_level_scaled.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(absorber_vmr_level_scaled, MetDataFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> grid_expect(19);
  grid_expect = 6.52839575e-06, 4.74787247e-06, 4.92904187e-06, 7.15214080e-06,
  3.08558918e-05, 7.61965519e-05, 1.16499294e-04, 1.36102208e-04,
  1.84245383e-04, 2.64503160e-04, 3.69431451e-04, 4.66057518e-04,
  5.48717085e-04, 5.73098800e-04, 6.15544205e-04, 7.41377218e-04,
  9.09569234e-04, 1.30658765e-03, 1.46738835e-03;

  AbsorberVmrLevelScaled avmr(pressure, grid_expect, 1.0, "H2O");
  AbsorberVmrLevelScaled avmr2(
      pressure_reverse, grid_expect.reverse(blitz::firstDim), 1.0, "H2O");

  for(int i = 0; i < grid_expect.rows(); ++i) {
    BOOST_CHECK_CLOSE(
        avmr.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(),
        grid_expect(i), 1e-3);
    BOOST_CHECK_CLOSE(
        avmr2.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(),
        grid_expect(i), 1e-3);
  }
}

// Origin: plan FT4, triage A13. The scale factor through the state
// vector: the VMR scales with it, its name, and the Jacobian.
BOOST_AUTO_TEST_CASE(scale_factor_and_name)
{
  Array<double, 1> vmr(pressure->number_level());
  vmr = 1e-4;
  AbsorberVmrLevelScaled avmr(pressure, vmr, 1.5, "CO2");
  BOOST_CHECK_CLOSE(avmr.scale_factor(), 1.5, 1e-10);
  AutoDerivativeWithUnit<double> p = pressure->pressure_grid()(3);
  BOOST_CHECK_CLOSE(avmr.volume_mixing_ratio(p.value).value(), 1.5e-4, 1e-8);
  StateVector sv;
  sv.add_observer(avmr);
  Array<double, 1> x(1);
  x = 2.0;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0), "CO2 Scaled VMR");
  BOOST_CHECK_CLOSE(avmr.scale_factor(), 2.0, 1e-10);
  AutoDerivative<double> v = avmr.volume_mixing_ratio(p.value);
  BOOST_CHECK_CLOSE(v.value(), 2e-4, 1e-8);
  BOOST_CHECK_CLOSE(v.gradient()(0), 1e-4, 1e-8);
}

BOOST_AUTO_TEST_SUITE_END()

#include "absorber_vmr_level.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "pressure_sigma.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(absorber_vmr_level, MetDataFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> vmr(19);
  vmr = 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19;
  AbsorberVmrLevel avmr(pressure, vmr, "CO2");
  AbsorberVmrLevel avmr2(pressure_reverse, vmr.reverse(blitz::firstDim), "CO2");
  for(int i = 0; i < pressure->pressure_grid().rows(); ++i) {
    BOOST_CHECK_CLOSE(
        avmr.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(),
        vmr(i), 1e-8);
    BOOST_CHECK_CLOSE(
        avmr2.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(),
        vmr(i), 1e-8);
  }
  StateVector sv;
  StateVector sv2;
  sv.add_observer(avmr);
  sv2.add_observer(avmr2);
  sv.update_state(vmr);
  sv2.update_state(vmr.reverse(blitz::firstDim));
  for(int i = 0; i < pressure->pressure_grid().rows(); ++i) {
    BOOST_CHECK_CLOSE(
        avmr.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(),
        vmr(i), 1e-8);
    BOOST_CHECK_CLOSE(
        avmr2.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(),
        vmr(i), 1e-8);
  }
  std::cerr << avmr << "\n" << avmr2 << "\n" << sv << "\n" << sv2 << "\n";
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(profiles)
{
  Array<double, 1> vmr(19);
  vmr = 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19;
  AbsorberVmrLevel avmr(pressure, vmr, "CO2");
  AbsorberVmrLevel avmr2(pressure_reverse, vmr.reverse(blitz::firstDim), "CO2");
  BOOST_CHECK(
      check_snapshot("sub_state_identifier", avmr.sub_state_identifier()));
  BOOST_CHECK_MATRIX_CLOSE(avmr.vmr_profile(), vmr);
  BOOST_CHECK_MATRIX_CLOSE(
      avmr.pressure_profile(),
      pressure->pressure_grid(Pressure::NATIVE_ORDER).value.value());
  BOOST_CHECK_MATRIX_CLOSE(avmr.coeff_pressure_profile(),
                           avmr.pressure_profile());
  // Native order is the order the pressure was given in
  BOOST_CHECK_MATRIX_CLOSE(avmr2.pressure_profile(),
                           avmr.pressure_profile().reverse(blitz::firstDim));
  REFRACTOR_CHECK_SNAPSHOT("pressure_profile", avmr.pressure_profile());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(error_checks)
{
  Array<double, 1> p(
      pressure->pressure_grid().value.value()(Range(0, 9)).copy());
  boost::shared_ptr<Pressure> p10 = boost::make_shared<PressureSigma>(p, p(9));
  Array<double, 1> vmr(19);
  vmr = 1;
  // Coefficients are on the coefficient pressure grid
  CHECK_THROW_EXCEPTION_CONTAINS(
      AbsorberVmrLevel(pressure, vmr, "CO2",
                       boost::make_shared<StateMappingLinear>(), p10),
      "does not match VMR size: 19 for gas: CO2");
  // and the mapped state to the mapped pressure grid
  Array<double, 1> vmr10(10);
  vmr10 = 1;
  AbsorberVmrLevel a(pressure, vmr10, "CO2",
                     boost::make_shared<StateMappingLinear>(), p10);
  CHECK_THROW_EXCEPTION_CONTAINS(
      a.volume_mixing_ratio(pressure->pressure_grid()(0).value),
      "does not match VMR forward model grid size");
}

BOOST_AUTO_TEST_SUITE_END()

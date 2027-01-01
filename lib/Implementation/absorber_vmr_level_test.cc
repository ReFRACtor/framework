#include "absorber_vmr_level.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "pressure_sigma.h"
#include "generic_object_map.h"
#include <locale>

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

namespace {
class DecimalComma : public std::numpunct<char> {
protected:
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return '.'; }
  std::string do_grouping() const override { return "\3"; }
};
}

// Origin: review pass 1, A23
BOOST_AUTO_TEST_CASE(state_vector_name_other_locale)
{
  Array<double, 1> v(2), p(2);
  v = 1e-4;
  p = 10000, 123456;
  AbsorberVmrLevel avmr(boost::make_shared<PressureSigma>(p, 123456), v, "CO2");
  std::string expected = avmr.state_vector_name_i(1);
  BOOST_CHECK_EQUAL(expected, "CO2 linear VMR at 1234.560 hPa");
  const std::locale old =
      std::locale::global(std::locale(std::locale(), new DecimalComma));
  std::string name = avmr.state_vector_name_i(1);
  std::locale::global(old);
  BOOST_CHECK_EQUAL(name, expected);
}

// Origin: FD3 (bug 30, DC1). Only the pressure changes: the VMR was still
// interpolated on the old levels.
BOOST_AUTO_TEST_CASE(pressure_changed_alone)
{
  Array<double, 1> a(3), b(3), v(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  v = 1, 2, 3;
  auto p = boost::make_shared<PressureSigma>(a, b, 1000);
  auto vmr = boost::make_shared<AbsorberVmrLevel>(p, v, "CO2");
  const AutoDerivative<double> p600(600);
  BOOST_CHECK_CLOSE(vmr->volume_mixing_ratio(p600).value(), 2.0, 1e-10);
  p->set_surface_pressure(2000);
  BOOST_CHECK_CLOSE(vmr->volume_mixing_ratio(p600).value(), 1.0, 1e-10);
  // Also after a round trip through an archive
  auto m = boost::make_shared<GenericObjectMap>();
  (*m)["p"] = p;
  (*m)["v"] = vmr;
  auto l = serialize_read_string<GenericObjectMap>(serialize_write_string(m));
  auto p2 = boost::dynamic_pointer_cast<PressureSigma>((*l)["p"]);
  auto v2 = boost::dynamic_pointer_cast<AbsorberVmrLevel>((*l)["v"]);
  BOOST_CHECK_CLOSE(v2->volume_mixing_ratio(p600).value(), 1.0, 1e-10);
  p2->set_surface_pressure(1000);
  BOOST_CHECK_CLOSE(v2->volume_mixing_ratio(p600).value(), 2.0, 1e-10);
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_index)
{
  // Python can call these with any index
  Array<double, 1> vmr(19);
  vmr = 1e-4;
  auto avmr = boost::make_shared<AbsorberVmrLevel>(pressure, vmr, "CO2");
  for(int i : {-1, 19})
    CHECK_THROW_EXCEPTION_CONTAINS(avmr->state_vector_name_i(i),
                                   "Value:           " + std::to_string(i));
}

BOOST_AUTO_TEST_SUITE_END()

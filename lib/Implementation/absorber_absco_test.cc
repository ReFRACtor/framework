#include "absorber_absco.h"
#include "serialized_configuration_fixture.h"
#include "unit_test_support.h"
#include "atmosphere_fixture.h"
#include "serialize_all_instances.h"
#include "snapshot_test_support.h"
#include "absco_hdf.h"
#include "default_constant.h"
#include "altitude.h"
#include "absorber_vmr_level.h"
#include <cstdlib>

using namespace FullPhysics;
using namespace blitz;

namespace {
// A table that reports a broadener AbsorberAbsco doesn't support.
class OtherBroadenerAbsco : public AbscoHdf {
public:
  explicit OtherBroadenerAbsco(const std::string& Fname) : AbscoHdf(Fname) {}
  std::string broadener_name(int) const override { return "n2"; }
};

// Not an Absco.
class PlainGasAbsorption : public GasAbsorption {
public:
  bool have_data(double) const override { return true; }
  std::string broadener_name(int) const override { return ""; }
  DoubleWithUnit
  absorption_cross_section(double, const DoubleWithUnit&, const DoubleWithUnit&,
                           const ArrayWithUnit<double, 1>&) const override
  {
    return DoubleWithUnit(1e-25, "cm^2");
  }
  AutoDerivativeWithUnit<double>
  absorption_cross_section(double, const DoubleWithUnit&,
                           const AutoDerivativeWithUnit<double>&,
                           const ArrayAdWithUnit<double, 1>&) const override
  {
    return AutoDerivativeWithUnit<double>(1e-25, "cm^2");
  }
};

// Value of an ArrayAd, and the jacobian summed over the first axis (the
// whole jacobian is large).
void snap_ad(const std::string& Name, const ArrayAd<double, 1>& V)
{
  REFRACTOR_CHECK_SNAPSHOT(Name + "_value", V.value());
  if(V.number_variable() > 0) {
    Array<double, 1> js(V.number_variable()), scale(js.shape());
    js = 0;
    scale = 0;
    for(int i = 0; i < V.rows(); ++i)
      for(int j = 0; j < js.rows(); ++j) {
        js(j) += V.jacobian()(i, j);
        scale(j) += std::abs(V.jacobian()(i, j));
      }
    REFRACTOR_CHECK_SNAPSHOT_SCALE(Name + "_jacobian_sum", js, 1e-10, scale);
  }
}
}

BOOST_FIXTURE_TEST_SUITE(absorber_absco, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(optical_depth_each_layer)
{
  secondIndex i2;
  IfstreamCs expected_data(test_data_dir() +
                           "expected/absorber_absco/optical_depth_each_layer");
  Absorber& a = *config_absorber;
  Array<double, 1> od_expect;
  expected_data >> od_expect;
  Array<double, 1> od_calc_1(
      sum(a.optical_depth_each_layer(12929.94, 0).value(), i2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_1, od_expect, 1e-10);
  expected_data >> od_expect;
  Array<double, 1> od_calc_2(
      sum(a.optical_depth_each_layer(12930.30, 0).value(), i2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_2, od_expect, 1e-10);
  if(false) {
    std::cerr << setprecision(20) << std::scientific << "# od_expect 12929.94"
              << '\n'
              << od_calc_1 << '\n'
              << "# od_expect 12930.30" << '\n'
              << od_calc_2 << '\n';
  }
}

BOOST_AUTO_TEST_CASE(optical_depth_each_layer_direct_integrate)
{
  secondIndex i2;
  IfstreamCs expected_data(test_data_dir() +
                           "expected/absorber_absco/optical_depth_each_layer");
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  Array<double, 1> od_expect;
  expected_data >> od_expect;
  Array<double, 1> od_calc_1(
      sum(a.optical_depth_each_layer_direct_integrate(12929.94, 0), i2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_1, od_expect, 1e-8);
  expected_data >> od_expect;
  Array<double, 1> od_calc_2(
      sum(a.optical_depth_each_layer_direct_integrate(12930.30, 0), i2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_2, od_expect, 1e-8);
}

BOOST_AUTO_TEST_CASE(press_wf)
{
  IfstreamCs expected_data(test_data_dir() +
                           "expected/absorber_absco/pressure_wf");
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  Array<double, 1> press_wf_lay_expect, press_wf_lev_expect;
  expected_data >> press_wf_lay_expect >> press_wf_lev_expect;
  BOOST_CHECK_MATRIX_CLOSE(a.pressure_weighting_function_layer(0).value(),
                           press_wf_lay_expect);
  BOOST_CHECK_MATRIX_CLOSE(a.pressure_weighting_function_grid(0).value(),
                           press_wf_lev_expect);
  BOOST_CHECK_CLOSE(a.xgas(0, "CO2").value(), 0.00039670981755915669, 1e-4);
  if(false) {
    std::cerr << setprecision(20) << std::scientific
              << "# Expected pressure weighting function for layers." << '\n'
              << a.pressure_weighting_function_layer(0).value() << '\n'
              << "# Expected pressure weighting function for levels" << '\n'
              << a.pressure_weighting_function_grid(0).value() << '\n';
  }
}

BOOST_AUTO_TEST_CASE(gas_column_thickness)
{
  // Make sure that wet - dry column == h2o column as it should
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  Array<double, 1> wet_col(a.wet_air_number_density_layer(0).value.value());
  Array<double, 1> dry_col(a.dry_air_number_density_layer(0).value.value());
  Array<double, 1> h2o_col(
      a.gas_column_thickness_layer(0, "H2O").value.value());
  // The two comparison values are on the order of 1e23 so must have a higher tol here
  BOOST_CHECK_MATRIX_CLOSE_TOL(wet_col - dry_col, h2o_col, 1e13);

  // Check that dry / column(O2) = vmr
  Array<double, 1> o2_col(a.gas_column_thickness_layer(0, "O2").value.value());
  Array<double, 1> o2_vmr(o2_col.rows());
  o2_vmr = a.average_vmr("O2").value();
  BOOST_CHECK_MATRIX_CLOSE(o2_col / dry_col, o2_vmr);
}

BOOST_AUTO_TEST_CASE(jacobian)
{
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  // Pick an band where we have some CO2, so varying the VMR of CO2 affects
  // the results.
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 2> od = a.optical_depth_each_layer(wn, spec_index);
  Array<double, 2> od0(od.shape());
  od0 = od.value();
  Array<double, 3> jac = od.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(od0.shape());
    jacfd =
        (a.optical_depth_each_layer_nder(wn, spec_index) - od0) / epsilon(i);
    if(false) { // Can turn this off to dump values,
                // if needed for debugging
      double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
      if(diff > 0)
        std::cerr << i << ": " << jac(Range::all(), Range::all(), i) << "\n"
                  << jacfd << "\n"
                  << diff << "\n";
    }
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), Range::all(), i), jacfd,
                                 1e-8);
  }
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(column_and_sublayer_diagnostics)
{
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  AutoDerivativeWithUnit<double> tc = a.gas_total_column_thickness(0, "CO2");
  BOOST_CHECK(tc.units == a.gas_column_thickness_layer(0, "CO2").units);
  BOOST_CHECK_CLOSE(tc.value.value(),
                    sum(a.gas_column_thickness_layer(0, "CO2").value.value()),
                    1e-8);
  check_snapshot_ad("total_column_thickness_co2", tc.value);
  ArrayAdWithUnit<double, 2> nd = a.gas_number_density_layer(0);
  BOOST_CHECK_EQUAL(nd.value.rows(), a.number_layer());
  BOOST_CHECK_EQUAL(nd.value.cols(), a.number_species());
  REFRACTOR_CHECK_SNAPSHOT("number_density_value", nd.value.value());
  BOOST_CHECK(nd.units == a.gas_column_thickness_layer(0, "CO2").units);
  // The sublayers all have the same size
  int nsub = a.pressure_sublayer().value.rows();
  BOOST_CHECK(nsub >= a.number_layer());
  REFRACTOR_CHECK_SNAPSHOT("pressure_sublayer", a.pressure_sublayer().value);
  BOOST_CHECK_EQUAL(a.gravity_sublayer(0).value.rows(), nsub);
  BOOST_CHECK_EQUAL(a.vmr_sublayer("CO2").value.rows(), nsub);
  BOOST_CHECK_EQUAL(a.temperature_sublayer().value.rows(), nsub);
  BOOST_CHECK_EQUAL(a.h2o_vmr_sublayer().value.rows(), nsub);
  BOOST_CHECK_EQUAL(a.o2_vmr_sublayer().value.rows(), nsub);
  snap_ad("gravity_sublayer", a.gravity_sublayer(0).value);
  snap_ad("vmr_sublayer_co2", a.vmr_sublayer("CO2").value);
  snap_ad("temperature_sublayer", a.temperature_sublayer().value);
  snap_ad("h2o_vmr_sublayer", a.h2o_vmr_sublayer().value);
  snap_ad("o2_vmr_sublayer", a.o2_vmr_sublayer().value);
  boost::shared_ptr<GasAbsorption> ga = a.gas_absorption_ptr("CO2");
  BOOST_REQUIRE(ga);
  BOOST_CHECK(boost::dynamic_pointer_cast<Absco>(ga));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(error_checks)
{
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  CHECK_THROW_EXCEPTION_CONTAINS(a.vmr_sublayer("XYZ"),
                                 "Gas named XYZ not present");
  CHECK_THROW_EXCEPTION_CONTAINS(a.absorber_vmr("XYZ"),
                                 "Gas named XYZ not present");
  CHECK_THROW_EXCEPTION_CONTAINS(a.gas_absorption_ptr("XYZ"),
                                 "Gas named XYZ not present");
  boost::shared_ptr<Altitude> alt = fixture_find<Altitude>(
      "lambertian_example_config.bin.gz", "AltitudeHydrostatic");
  std::vector<boost::shared_ptr<Altitude>> altv(1, alt);
  boost::shared_ptr<Constant> c = boost::make_shared<DefaultConstant>();
  std::vector<boost::shared_ptr<AbsorberVmr>> vmrv(1, a.absorber_vmr("CO2"));
  // VMR and the tables must match
  CHECK_THROW_EXCEPTION_CONTAINS(
      AbsorberAbsco(vmrv, config_pressure, config_temperature, altv,
                    std::vector<boost::shared_ptr<GasAbsorption>>(), c),
      "VMR and Gas_absorption need to be the same size");
  // Only h2o and o2 are supported as broadeners
  std::vector<boost::shared_ptr<GasAbsorption>> gav(
      1, boost::make_shared<OtherBroadenerAbsco>(
             absco_data_dir() +
             "/legacy/o2_v151005_cia_mlawer_v151005r1_narrow.h5"));
  CHECK_THROW_EXCEPTION_CONTAINS(
      AbsorberAbsco(vmrv, config_pressure, config_temperature, altv, gav, c),
      "we only support H2O and O2 as a broadener");
  // The tables have to be Absco
  std::vector<boost::shared_ptr<GasAbsorption>> gap(
      1, boost::make_shared<PlainGasAbsorption>());
  AbsorberAbsco ap(vmrv, config_pressure, config_temperature, altv, gap, c);
  CHECK_THROW_EXCEPTION_CONTAINS(ap.optical_depth_each_layer(6200.0, 0),
                                 "AbsorberAbsco requires Absco");
}

// Origin: F0 step 9, bug 100
BOOST_AUTO_TEST_CASE(spectrometer_index_out_of_range)
{
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  for(int spec : {-1, a.number_spectrometer()}) {
    std::string v = "Value:           " + std::to_string(spec);
    CHECK_THROW_EXCEPTION_CONTAINS(a.optical_depth_each_layer(13000.0, spec),
                                   v);
    CHECK_THROW_EXCEPTION_CONTAINS(
        a.optical_depth_each_layer_nder(13000.0, spec), v);
    CHECK_THROW_EXCEPTION_CONTAINS(a.total_air_number_density_layer(spec), v);
    CHECK_THROW_EXCEPTION_CONTAINS(a.gas_number_density_layer(spec), v);
  }
}

// Origin: F0 step 9, bug 103
BOOST_AUTO_TEST_CASE(wavenumber_not_finite)
{
  // A NaN wavenumber gave zero optical depth: no table has data there
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  for(double wn : {std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::infinity()}) {
    CHECK_THROW_EXCEPTION_CONTAINS(a.optical_depth_each_layer(wn, 0),
                                   "is not finite");
    CHECK_THROW_EXCEPTION_CONTAINS(a.optical_depth_each_layer_nder(wn, 0),
                                   "is not finite");
  }
}

BOOST_AUTO_TEST_CASE(serialization)
{
  secondIndex i2;

  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  serialize_write("absorber_absco.xml", config_absorber);
  add_file_to_cleanup("absorber_absco.xml");
  std::string d = serialize_write_string(config_absorber);
  if(false)
    std::cerr << d;
  boost::shared_ptr<AbsorberAbsco> ar = serialize_read_string<AbsorberAbsco>(d);
  Array<double, 1> od_calc_1_1(
      sum(a.optical_depth_each_layer(12929.94, 0).value(), i2));
  Array<double, 1> od_calc_1_2(
      sum(ar->optical_depth_each_layer(12929.94, 0).value(), i2));
  Array<double, 1> od_calc_1_3(
      sum(a.optical_depth_each_layer_direct_integrate(12929.94, 0), i2));
  Array<double, 1> od_calc_1_4(
      sum(ar->optical_depth_each_layer_direct_integrate(12929.94, 0), i2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_1_1, od_calc_1_2, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_1_1, od_calc_1_3, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_1_1, od_calc_1_4, 1e-10);
  Array<double, 1> od_calc_2_1(
      sum(a.optical_depth_each_layer(12930.30, 0).value(), i2));
  Array<double, 1> od_calc_2_2(
      sum(a.optical_depth_each_layer(12930.30, 0).value(), i2));
  Array<double, 1> od_calc_2_3(
      sum(a.optical_depth_each_layer_direct_integrate(12930.30, 0), i2));
  Array<double, 1> od_calc_2_4(
      sum(ar->optical_depth_each_layer_direct_integrate(12930.30, 0), i2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_2_1, od_calc_2_2, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_2_1, od_calc_2_3, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_calc_2_1, od_calc_2_4, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE(a.pressure_weighting_function_layer(0).value(),
                           ar->pressure_weighting_function_layer(0).value());
  BOOST_CHECK_MATRIX_CLOSE(a.pressure_weighting_function_grid(0).value(),
                           ar->pressure_weighting_function_grid(0).value());

  BOOST_CHECK_MATRIX_CLOSE(a.wet_air_number_density_layer(0).value.value(),
                           ar->wet_air_number_density_layer(0).value.value());
  BOOST_CHECK_MATRIX_CLOSE(a.dry_air_number_density_layer(0).value.value(),
                           ar->dry_air_number_density_layer(0).value.value());
  BOOST_CHECK_MATRIX_CLOSE(a.total_air_number_density_layer(0).value.value(),
                           ar->total_air_number_density_layer(0).value.value());
  BOOST_CHECK_MATRIX_CLOSE(
      a.gas_column_thickness_layer(0, "H2O").value.value(),
      ar->gas_column_thickness_layer(0, "H2O").value.value());
  BOOST_CHECK_MATRIX_CLOSE(
      a.gas_column_thickness_layer(0, "O2").value.value(),
      ar->gas_column_thickness_layer(0, "O2").value.value());
  // Pick an band where we have some CO2, so varying the VMR of CO2 affects
  // the results.
  int spec_index = 2;
  double wn = 4820.0;
  ArrayAd<double, 2> od_1 = a.optical_depth_each_layer(wn, spec_index);
  ArrayAd<double, 2> od_2 = ar->optical_depth_each_layer(wn, spec_index);
  BOOST_CHECK_MATRIX_CLOSE(od_1.jacobian(), od_2.jacobian());
}
// Origin: review pass 1, A9
BOOST_AUTO_TEST_CASE(settings_that_change_the_answer)
{
  AbsorberAbsco& a = dynamic_cast<AbsorberAbsco&>(*config_absorber);
  boost::shared_ptr<Altitude> alt = fixture_find<Altitude>(
      "lambertian_example_config.bin.gz", "AltitudeHydrostatic");
  std::vector<boost::shared_ptr<Altitude>> altv(1, alt);
  boost::shared_ptr<Constant> c = boost::make_shared<DefaultConstant>();
  auto absorber = [&](const std::string& Water_name, int Nsub) {
    std::vector<boost::shared_ptr<AbsorberVmr>> vmrv;
    std::vector<boost::shared_ptr<GasAbsorption>> gav;
    for(const char* g : {"CO2", "H2O"}) {
      std::string name = (std::string(g) == "H2O" ? Water_name : g);
      vmrv.emplace_back(boost::make_shared<AbsorberVmrLevel>(
          config_pressure,
          a.absorber_vmr(g)->vmr_grid(*config_pressure).value(), name));
      gav.push_back(a.gas_absorption_ptr(g));
    }
    return boost::make_shared<AbsorberAbsco>(
        vmrv, config_pressure, config_temperature, altv, gav, c, Nsub);
  };
  // Without two sublayers the optical depth was zero
  for(int nsub : {-4, 0, 1})
    CHECK_THROW_EXCEPTION_CONTAINS(absorber("H2O", nsub),
                                   "needs to be at least 2, but it is " +
                                       std::to_string(nsub));
  // An odd number is rounded down
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      absorber("H2O", 3)->optical_depth_each_layer_nder(6200, 0),
      absorber("H2O", 2)->optical_depth_each_layer_nder(6200, 0), 1e-14);
  // Water in lower case is water
  auto upper = absorber("H2O", 10), lower = absorber("h2o", 10);
  Array<double, 1> wet(upper->specific_humidity_layer().value.value());
  BOOST_REQUIRE(max(wet) > 0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(lower->specific_humidity_layer().value.value(),
                               wet, 1e-14);
  BOOST_CHECK_MATRIX_CLOSE_TOL(lower->h2o_vmr_sublayer().value.value(),
                               upper->h2o_vmr_sublayer().value.value(), 1e-14);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(absorber_absco_aer, TwoBroadenerConfigurationFixture)
BOOST_AUTO_TEST_CASE(two_broadener_optical_depth_each_layer)
{
  // A two broadener table (O2 at 6200.1), a one broadener table and a
  // gas without a table go through different code. The one with derivatives
  // and the one without must agree.
  // The two broadener table's own values are checked in absco_aer_test.cc:
  // its cross sections at 6200.1 cm^-1 are so small that the optical depth
  // is 0.
  // Origin: review pass 1, T7 (the values were only printed)
  AbsorberAbsco& a =
      *(boost::dynamic_pointer_cast<AbsorberAbsco>(config_absorber));
  Array<double, 2> od_1(a.optical_depth_each_layer(6200.10, 0).value().copy());
  Array<double, 2> od_1_nder(a.optical_depth_each_layer_nder(6200.10, 0));
  BOOST_CHECK_EQUAL(od_1.rows(), a.number_layer());
  BOOST_CHECK_EQUAL(od_1.cols(), a.number_species());
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_1, od_1_nder, 1e-14);
  Array<double, 2> od_2(a.optical_depth_each_layer(4820.0, 2).value().copy());
  Array<double, 2> od_2_nder(a.optical_depth_each_layer_nder(4820.0, 2));
  BOOST_CHECK(max(od_2) > 1e-4);
  BOOST_CHECK_MATRIX_CLOSE_TOL(od_2, od_2_nder, 1e-12 * max(od_2));
}
BOOST_AUTO_TEST_SUITE_END()

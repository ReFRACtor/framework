#include "unit_test_support.h"
#include "global_fixture.h"
#include "fp_serialize_support.h"

#include "absorber_xsec.h"
#include "atmosphere_standard.h"
#include "ascii_table_file.h"
#include "snapshot_test_support.h"
#include "fe_disable_exception.h"
#include "absorber_vmr_level.h"
#include "altitude_hydrostatic.h"
#include "deep_copy.h"
#include "default_constant.h"
#include "pressure_sigma.h"
#include "pressure_with_cloud_handling.h"
#include "rayleigh_bodhaine.h"
#include "relative_humidity.h"
#include "temperature_level.h"
#include "xsec_table_simple.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(absorber_xsec, GlobalFixture)

BOOST_AUTO_TEST_CASE(optical_depth)
{
  // This unit test relies upon serialized data created by the Python
  // creator system The serialized data is recreated by this script:
  // test/unit/serialization/serialize_uv_atmosphere.py Changes that
  // do not impact the stored data do not require serialization to be
  // rerun.  But if data variables are added or the type of dimensions
  // change then the serialization will be rerun.  Remember that the
  // data is the only thing serialized, the current code is always
  // rerun. Serialization just makes it easier to set up a class
  // hiearchy with canned data.
  //
  // The expected data here comes from the uvvis_od_calc repository

  std::string atmosphere_serialized_fn =
      test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz";
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(atmosphere_serialized_fn);
  boost::shared_ptr<AbsorberXSec> abs_xsec =
      boost::dynamic_pointer_cast<AbsorberXSec>(uv_atmosphere->absorber_ptr());

  // Only 1 sensor defined in uv_atmosphere_config.py
  int sensor_idx = 0;

  // Preload the expected data, the first column is the grid, rest of columns are value per layer
  std::vector<Array<double, 2>> expected_data;

  // Expected values from from the uvvis_od_calc repository
  int expt_number_cols = -1;
  for(int gas_idx = 0; gas_idx < abs_xsec->number_species(); gas_idx++) {
    std::string gas_name = abs_xsec->gas_name(gas_idx);
    std::string gas_expt_fn = test_data_dir() +
                              "expected/cross_section/absorber_od_" + gas_name +
                              ".dat";
    AsciiTableFile expt_file(gas_expt_fn);
    expected_data.push_back(expt_file.data());

    // Check that all data has same number of columns
    if(expt_number_cols < 0) {
      expt_number_cols = expt_file.data().cols();
    } else if(expt_number_cols != expt_file.data().cols()) {
      Exception err;
      err << "File " << gas_expt_fn << " has " << expt_file.data().cols()
          << " columns instead of the expected " << expt_number_cols;
      throw err;
    }
  }

  // Each expected file contains the grid, pull the grid from the first file and first column
  Array<double, 1> grid_nm(expected_data[0](Range::all(), 0));
  Range expt_data_cols(1, expt_number_cols - 1);

  if(grid_nm.rows() == 0 || expt_number_cols == 0) {
    throw Exception("Error loading expected results data");
  }

  for(int grid_idx = 0; grid_idx < grid_nm.rows(); grid_idx++) {
    float wn = static_cast<float>(DoubleWithUnit(grid_nm(grid_idx), Unit("nm"))
                                      .convert_wave(units::inv_cm)
                                      .value);
    ArrayAdWithUnit<double, 2> comp_abs_od =
        abs_xsec->optical_depth_each_layer(wn, sensor_idx);

    for(int gas_idx = 0; gas_idx < abs_xsec->number_species(); gas_idx++) {
      Array<double, 1> gas_expt_abs_od(
          expected_data[static_cast<std::size_t>(gas_idx)](grid_idx,
                                                           expt_data_cols));
      Array<double, 1> gas_comp_abs_od(
          comp_abs_od.value.value()(Range::all(), gas_idx));
      BOOST_CHECK_MATRIX_CLOSE_TOL(gas_expt_abs_od, gas_comp_abs_od, 6e-5);
    }
  }
}

BOOST_AUTO_TEST_CASE(density)
{
  std::string atmosphere_serialized_fn =
      test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz";
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(atmosphere_serialized_fn);
  boost::shared_ptr<AbsorberXSec> abs_xsec =
      boost::dynamic_pointer_cast<AbsorberXSec>(uv_atmosphere->absorber_ptr());

  // Compare total air density against offline code, make sure we have commensurate units by converting our results
  // to those of the expected values
  std::string total_density_expt_fn =
      test_data_dir() + "expected/cross_section/total_air_density.dat";
  AsciiTableFile total_air_expt_file(total_density_expt_fn);

  // Comparison data in the second column
  Array<double, 1> total_air_expt(total_air_expt_file.data()(Range::all(), 1));
  Array<double, 1> total_air_calc(abs_xsec->total_air_number_density_level()
                                      .convert(Unit("cm^-3"))
                                      .value.value());

  // Normalize values so we are not comparing large numbers
  total_air_expt = total_air_expt / max(total_air_expt);
  total_air_calc = total_air_calc / max(total_air_calc);

  BOOST_CHECK_MATRIX_CLOSE_TOL(total_air_expt, total_air_calc, 1e-8);

  // Check per gas density values
  Array<double, 2> gas_density_expt(abs_xsec->number_layer() + 1,
                                    abs_xsec->number_species());
  for(int gas_idx = 0; gas_idx < abs_xsec->number_species(); gas_idx++) {
    std::string gas_name = abs_xsec->gas_name(gas_idx);
    std::string gas_expt_fn = test_data_dir() +
                              "expected/cross_section/gas_air_density_" +
                              gas_name + ".dat";
    AsciiTableFile expt_file(gas_expt_fn);

    // Expected values in second column
    gas_density_expt(Range::all(), gas_idx) = expt_file.data()(Range::all(), 1);
  }

  Array<double, 2> gas_density_calc(abs_xsec->gas_number_density_level()
                                        .convert(Unit("cm^-3"))
                                        .value.value());

  // Normalize values so we are not comparing large numbers
  gas_density_expt = gas_density_expt / max(gas_density_expt);
  gas_density_calc = gas_density_calc / max(gas_density_calc);

  BOOST_CHECK_MATRIX_CLOSE_TOL(gas_density_expt, gas_density_calc, 1e-8);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(layer_density_and_lookup)
{
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(
          test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz");
  boost::shared_ptr<AbsorberXSec> a =
      boost::dynamic_pointer_cast<AbsorberXSec>(uv_atmosphere->absorber_ptr());
  ArrayAdWithUnit<double, 2> d = a->gas_number_density_layer(0);
  BOOST_CHECK_EQUAL(d.value.rows(), a->number_layer());
  BOOST_CHECK_EQUAL(d.value.cols(), a->number_species());
  BOOST_CHECK(d.units == Unit("cm^-2"));
  check_snapshot_ad("gas_number_density_layer", d.value);
  std::string g = a->gas_name(0);
  BOOST_CHECK_EQUAL(a->absorber_vmr(g)->gas_name(), g);
  BOOST_CHECK(a->xsec_table(g));
  BOOST_CHECK_EQUAL(a->pressure()->number_layer(), a->number_layer());
  BOOST_CHECK_MATRIX_CLOSE(
      a->temperature()->temperature_grid(*a->pressure()).value.value(),
      uv_atmosphere->temperature_ptr()
          ->temperature_grid(*uv_atmosphere->pressure_ptr())
          .value.value());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(error_checks)
{
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(
          test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz");
  boost::shared_ptr<AbsorberXSec> a =
      boost::dynamic_pointer_cast<AbsorberXSec>(uv_atmosphere->absorber_ptr());
  CHECK_THROW_EXCEPTION_CONTAINS(a->absorber_vmr("XYZ"),
                                 "Gas named XYZ not present");
  CHECK_THROW_EXCEPTION_CONTAINS(a->xsec_table("XYZ"),
                                 "Gas named XYZ not present");
  // The constructor needs one table for each VMR
  std::vector<boost::shared_ptr<AbsorberVmr>> vmr;
  std::vector<boost::shared_ptr<XSecTable>> xsec;
  std::vector<boost::shared_ptr<Altitude>> alt;
  CHECK_THROW_EXCEPTION_CONTAINS(
      AbsorberXSec(vmr, a->pressure(), a->temperature(), alt, xsec),
      "No vmr objects passed");
  vmr.push_back(a->absorber_vmr(a->gas_name(0)));
  CHECK_THROW_EXCEPTION_CONTAINS(
      AbsorberXSec(vmr, a->pressure(), a->temperature(), alt, xsec),
      "No cross section tables passed");
  xsec.push_back(a->xsec_table(a->gas_name(0)));
  xsec.push_back(a->xsec_table(a->gas_name(0)));
  CHECK_THROW_EXCEPTION_CONTAINS(
      AbsorberXSec(vmr, a->pressure(), a->temperature(), alt, xsec),
      "Number of AbsorberVmr objects: 1 does not match the number of XSecTable "
      "objects: 2");
}

// Origin: F0 step 9, bug 100
BOOST_AUTO_TEST_CASE(spectrometer_index_out_of_range)
{
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(
          test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz");
  boost::shared_ptr<AbsorberXSec> a =
      boost::dynamic_pointer_cast<AbsorberXSec>(uv_atmosphere->absorber_ptr());
  for(int spec : {-1, a->number_spectrometer()}) {
    std::string v = "Value:           " + std::to_string(spec);
    CHECK_THROW_EXCEPTION_CONTAINS(a->total_air_number_density_layer(spec), v);
    CHECK_THROW_EXCEPTION_CONTAINS(a->gas_number_density_layer(spec), v);
    CHECK_THROW_EXCEPTION_CONTAINS(a->optical_depth_each_layer(30000.0, spec),
                                   v);
  }
}

// Origin: F0 step 9, bug 103
BOOST_AUTO_TEST_CASE(wavenumber_not_finite)
{
  // A NaN wavenumber gave NaN, an infinite one a finite optical depth
  // extrapolated from the tables
  FeDisableException disable_fp;
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(
          test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz");
  boost::shared_ptr<AbsorberXSec> a =
      boost::dynamic_pointer_cast<AbsorberXSec>(uv_atmosphere->absorber_ptr());
  for(double wn : {std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::infinity()})
    CHECK_THROW_EXCEPTION_CONTAINS(a->optical_depth_each_layer(wn, 0),
                                   "is not finite");
}

namespace {
// A small atmosphere with one gas and a cross section table, where the
// state vector holds the inputs but not the atmosphere. Kept as one object
// for the archive, so the parts are shared after a load too.
struct XSecSystem {
  boost::shared_ptr<PressureSigma> p;
  boost::shared_ptr<PressureWithCloudHandling> pcloud;
  boost::shared_ptr<TemperatureLevel> t;
  boost::shared_ptr<AbsorberVmrLevel> v;
  boost::shared_ptr<AtmosphereStandard> atm;
  boost::shared_ptr<StateVector> sv;
};

XSecSystem xsec_system(bool Increasing)
{
  firstIndex i1;
  const int nlev = 6;
  Array<double, 1> plev(nlev), tlev(nlev), vlev(nlev), zero(nlev);
  plev = 1e3 + i1 * (99e3 / (nlev - 1));
  tlev = 220 + i1 * 14.0;
  vlev = 1e-6 * (1 + i1);
  Array<double, 1> b(nlev);
  zero = 0;
  b = plev / 100e3;
  if(!Increasing) {
    b.reverseSelf(firstDim);
    tlev.reverseSelf(firstDim);
    vlev.reverseSelf(firstDim);
  }
  XSecSystem r;
  r.p = boost::make_shared<PressureSigma>(
      zero, b, 100e3,
      Increasing ? Pressure::PREFER_INCREASING_PRESSURE
                 : Pressure::PREFER_DECREASING_PRESSURE);
  r.pcloud = boost::make_shared<PressureWithCloudHandling>(r.p, 50e3);
  r.t = boost::make_shared<TemperatureLevel>(tlev, r.p);
  r.v = boost::make_shared<AbsorberVmrLevel>(r.p, vlev, "O3");
  auto alt = boost::make_shared<AltitudeHydrostatic>(
      r.pcloud, r.t, DoubleWithUnit(10, "deg"), DoubleWithUnit(0, "m"));
  Array<double, 1> grid(2);
  grid = 300, 340;
  Array<double, 2> xsec(2, 1);
  xsec = 4e-19, 1e-21;
  auto table = boost::make_shared<XSecTableSimple>(
      ArrayWithUnit<double, 1>(grid, "nm"),
      ArrayWithUnit<double, 2>(xsec, "cm^2"), 1.0);
  std::vector<boost::shared_ptr<AbsorberVmr>> vmrs{r.v};
  std::vector<boost::shared_ptr<Altitude>> alts{alt};
  std::vector<boost::shared_ptr<XSecTable>> tables{table};
  auto absorber =
      boost::make_shared<AbsorberXSec>(vmrs, r.pcloud, r.t, alts, tables);
  boost::shared_ptr<Constant> c = boost::make_shared<DefaultConstant>();
  auto rayleigh = boost::make_shared<RayleighBodhaine>(r.pcloud, alts, c);
  auto rh = boost::make_shared<RelativeHumidity>(absorber, r.t, r.pcloud);
  r.atm = boost::make_shared<AtmosphereStandard>(absorber, r.pcloud, r.t,
                                                 rayleigh, nullptr, rh, nullptr,
                                                 nullptr, alts, c);
  r.sv = boost::make_shared<StateVector>();
  r.sv->add_observer(*r.v);
  r.sv->add_observer(*r.t);
  r.sv->add_observer(*r.p);
  Array<double, 1> x(2 * nlev + 1);
  x(Range(0, nlev - 1)) = vlev;
  x(Range(nlev, 2 * nlev - 1)) = tlev;
  x(2 * nlev) = 100e3;
  r.sv->update_state(x);
  return r;
}

Array<double, 1> xsec_optical_depth(const XSecSystem& S)
{
  // number_layer() first, as an RT asks it
  BOOST_CHECK_EQUAL(S.atm->number_layer(), S.pcloud->number_layer());
  return S.atm->optical_depth_wrt_rt(1e7 / 320, 0).value().copy();
}

// The optical depth after a change is what a system that never calculated
// anything before the change gives.
void check_xsec_changes(XSecSystem& S, bool Increasing)
{
  const int nlev = 6;
  const Array<double, 1> x0(S.sv->state().copy());
  xsec_optical_depth(S);
  for(int what = 0; what < 4; ++what) {
    BOOST_TEST_CONTEXT("change " << what << ", increasing " << Increasing)
    {
      Array<double, 1> x(x0.copy());
      if(what == 0)
        x(Range(0, nlev - 1)) *= 3;
      if(what == 1)
        x(Range(nlev, 2 * nlev - 1)) *= 1.1;
      if(what == 2)
        x(2 * nlev) = 80e3;
      XSecSystem fresh = xsec_system(Increasing);
      fresh.sv->update_state(x);
      fresh.pcloud->do_cloud(what == 3);
      const Array<double, 1> before(xsec_optical_depth(S));
      S.sv->update_state(x);
      S.pcloud->do_cloud(what == 3);
      const Array<double, 1> after(xsec_optical_depth(S));
      BOOST_CHECK_MATRIX_CLOSE_TOL(after, xsec_optical_depth(fresh), 1e-12);
      // and the change is one that shows (least for the temperature: the
      // hydrostatic altitudes nearly cancel it)
      BOOST_CHECK(after.rows() != before.rows() ||
                  max(abs(after - before)) > 1e-4 * max(before));
      S.sv->update_state(x0);
      S.pcloud->do_cloud(false);
      xsec_optical_depth(S);
    }
  }
}
} // namespace

// Origin: review pass 1, DP2 (bug 239)
BOOST_AUTO_TEST_CASE(tells_what_depends_on_it)
{
  for(bool increasing : {true, false}) {
    XSecSystem s = xsec_system(increasing);
    check_xsec_changes(s, increasing);
    // A component's own setter, without the state vector
    const Array<double, 1> before(xsec_optical_depth(s));
    s.p->set_surface_pressure(80e3);
    const Array<double, 1> after(xsec_optical_depth(s));
    BOOST_CHECK(max(abs(after - before)) > 1e-2 * max(before));
    // The same parts in a new atmosphere, which has nothing cached. (Not a
    // new system: the profiles on levels keep their old levels, bug 30.)
    s.atm = boost::make_shared<AtmosphereStandard>(
        s.atm->absorber_ptr(), s.atm->pressure_ptr(), s.atm->temperature_ptr(),
        s.atm->rayleigh_ptr(), nullptr, s.atm->relative_humidity_ptr(), nullptr,
        nullptr, s.atm->altitude_ptr(), s.atm->constant_ptr());
    BOOST_CHECK_MATRIX_CLOSE_TOL(after, xsec_optical_depth(s), 1e-12);
  }
}

// Origin: review pass 1, A1 and A2 (bugs 237 and 238)
BOOST_AUTO_TEST_CASE(follows_the_state_after_a_load)
{
  for(bool increasing : {true, false}) {
    XSecSystem s = xsec_system(increasing);
    const Array<double, 1> expect(xsec_optical_depth(s));
    auto all = boost::make_shared<GenericObjectMap>();
    (*all)["p"] = s.p;
    (*all)["pcloud"] = s.pcloud;
    (*all)["t"] = s.t;
    (*all)["v"] = s.v;
    (*all)["atm"] = s.atm;
    (*all)["sv"] = s.sv;
    auto l = deep_copy(all);
    XSecSystem r;
    r.p = boost::dynamic_pointer_cast<PressureSigma>((*l)["p"]);
    r.pcloud =
        boost::dynamic_pointer_cast<PressureWithCloudHandling>((*l)["pcloud"]);
    r.t = boost::dynamic_pointer_cast<TemperatureLevel>((*l)["t"]);
    r.v = boost::dynamic_pointer_cast<AbsorberVmrLevel>((*l)["v"]);
    r.atm = boost::dynamic_pointer_cast<AtmosphereStandard>((*l)["atm"]);
    r.sv = boost::dynamic_pointer_cast<StateVector>((*l)["sv"]);
    BOOST_REQUIRE(r.p && r.pcloud && r.t && r.v && r.atm && r.sv);
    BOOST_CHECK_EQUAL(r.pcloud->type_preference(), r.p->type_preference());
    BOOST_CHECK_MATRIX_CLOSE_TOL(xsec_optical_depth(r), expect, 1e-12);
    check_xsec_changes(r, increasing);
  }
}

// Origin: review pass 1, A10
BOOST_AUTO_TEST_CASE(outside_of_table)
{
  boost::shared_ptr<AtmosphereStandard> uv_atmosphere =
      serialize_read_binary<AtmosphereStandard>(
          test_data_dir() + "in/uv_atmosphere/uv_atmosphere.bin.gz");
  // Far in the infrared, the ultraviolet tables gave a number
  BOOST_CHECK_EXCEPTION(
      uv_atmosphere->absorber_ptr()->optical_depth_each_layer(1000.0, 0),
      FullPhysics::Exception, [&](const FullPhysics::Exception& e) {
        std::string m = e.what();
        return m.contains("the optical depth of " +
                          uv_atmosphere->absorber_ptr()->gas_name(0)) &&
               m.contains("The cross section table has data from") &&
               m.contains("but it is asked for 10000 nm");
      });
}

BOOST_AUTO_TEST_SUITE_END()

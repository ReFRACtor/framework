#include "refractive_index.h"
#include "unit_test_support.h"
#include "atmosphere_fixture.h"
#include "array_ad.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(refractive_index_free_funcs, GlobalFixture)

BOOST_AUTO_TEST_CASE(simple_method)
{
  AutoDerivative<double> press, temp;
  press = 100000.0;
  temp = 298.0;

  AutoDerivative<double> res = refr_index_rs(0.000288, press, temp);
  BOOST_CHECK_CLOSE(res.value(), 1.00026054138371, 1e-8);
}

BOOST_AUTO_TEST_CASE(oco_method)
{

  Array<double, 2> expected;

  IfstreamCs expected_data(test_data_dir() +
                           "expected/refractive_index/oco_method_free_func");

  AutoDerivative<double> pressure, temperature, vmr_co2, vmr_h2o;
  pressure = 100000.0;
  temperature = 298.0;
  vmr_co2 = 380.0e-6;
  vmr_h2o = 2.427e-6;

  expected_data >> expected;
  for(int i = 0; i < 16; i++) {
    double wl = 0.757 + 0.001 * double(i);
    AutoDerivative<double> n =
        refr_index_vn(wl, pressure, temperature, vmr_co2, vmr_h2o);
    BOOST_CHECK_CLOSE(expected(i, 0), wl, 1e-8);
    BOOST_CHECK_CLOSE(expected(i, 1), n.value(), 1e-8);
  }

  expected_data >> expected;
  for(int i = 0; i < 31; i++) {
    double wl = 1.59 + 0.001 * double(i);
    AutoDerivative<double> n =
        refr_index_vn(wl, pressure, temperature, vmr_co2, vmr_h2o);
    BOOST_CHECK_CLOSE(expected(i, 0), wl, 1e-8);
    BOOST_CHECK_CLOSE(expected(i, 1), n.value(), 1e-8);
  }

  expected_data >> expected;
  for(int i = 0; i < 41; i++) {
    double wl = 2.04 + 0.001 * double(i);
    AutoDerivative<double> n =
        refr_index_vn(wl, pressure, temperature, vmr_co2, vmr_h2o);
    BOOST_CHECK_CLOSE(expected(i, 0), wl, 1e-8);
    BOOST_CHECK_CLOSE(expected(i, 1), n.value(), 1e-8);
  }
}

// Origin: plan FT9 step 4f, bug list row 140
BOOST_AUTO_TEST_CASE(outside_bands_message)
{
  AutoDerivative<double> pressure(100000.0), temperature(298.0),
      vmr_co2(380.0e-6), vmr_h2o(2.427e-6);
  CHECK_THROW_EXCEPTION_CONTAINS(
      refr_index_vn(1.0, pressure, temperature, vmr_co2, vmr_h2o),
      "at wavelength 1 micron");
}

// Origin: review pass 1, A15 and VA1
BOOST_AUTO_TEST_CASE(pure_water_vapor)
{
  // At the pressure and temperature that each table is for, vapor alone has
  // to give the value of the table
  AutoDerivative<double> co2(400e-6), one(1.0);
  AutoDerivative<double> p1(1333.0), t1(293.15);
  for(double wl : {0.757, 0.77}) {
    double nw = calc_nw(1 / (wl * wl));
    BOOST_CHECK_CLOSE(refr_index_vn(wl, p1, t1, co2, one).value() - 1, nw - 1,
                      0.01);
  }
  AutoDerivative<double> p2(410.0), t2(293.16);
  BOOST_CHECK_CLOSE(refr_index_vn(1.6, p2, t2, co2, one).value() - 1, 9.154e-7,
                    0.01);
  BOOST_CHECK_CLOSE(refr_index_vn(2.05, p2, t2, co2, one).value() - 1, 9.076e-7,
                    0.01);
}

// Origin: review pass 1, A15 and VA1
BOOST_AUTO_TEST_CASE(moist_over_dry)
{
  // Vapor refracts a little less than the dry air it takes the place of, in
  // the three bands nearly the same
  AutoDerivative<double> p(1e5), t(295.0), co2(400e-6), wet(0.03), dry(0.0);
  for(double wl : {0.765, 1.6, 2.05}) {
    double r = (refr_index_vn(wl, p, t, co2, wet).value() - 1) /
               (refr_index_vn(wl, p, t, co2, dry).value() - 1);
    BOOST_TEST_CONTEXT("wavelength " << wl << " ratio " << r)
    BOOST_CHECK(r > 0.994 && r < 0.998);
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(refractive_index_classes, AtmosphereFixture)

BOOST_AUTO_TEST_CASE(simple_method)
{
  IfstreamCs expected_data(test_data_dir() +
                           "expected/refractive_index/simple_method_class");

  Array<double, 1> lev_expected, lay_expected;
  expected_data >> lev_expected >> lay_expected;

  Array<AutoDerivative<double>, 1> press_grid(
      atm->pressure_ptr()->pressure_grid().value.to_array());
  Array<AutoDerivative<double>, 1> temp_grid(press_grid.rows());
  for(int i = 0; i < temp_grid.rows(); ++i)
    temp_grid(i) = atm->temperature_ptr()
                       ->temperature(AutoDerivativeWithUnit<double>(
                           press_grid(i), units::Pa))
                       .convert(units::K)
                       .value;
  double rfindex_param = 0.000288;
  SimpleRefractiveIndex refr_index(rfindex_param, press_grid, temp_grid);

  ArrayAd<double, 1> lev_values(refr_index.level_values());
  BOOST_CHECK_MATRIX_CLOSE(lev_expected, lev_values.value());

  ArrayAd<double, 1> lay_values(refr_index.layer_midpoint_values());
  BOOST_CHECK_MATRIX_CLOSE(lay_expected, lay_values.value());
}

BOOST_AUTO_TEST_CASE(oco_method)
{
  IfstreamCs expected_data(test_data_dir() +
                           "expected/refractive_index/oco_method_class");

  Array<double, 1> lev_expected, lay_expected;
  expected_data >> lev_expected >> lay_expected;

  Array<AutoDerivative<double>, 1> press_grid(
      atm->pressure_ptr()->pressure_grid().value.to_array());
  Array<AutoDerivative<double>, 1> temp_grid(press_grid.rows());
  Array<AutoDerivative<double>, 1> co2_vmr(press_grid.rows());
  Array<AutoDerivative<double>, 1> h2o_vmr(press_grid.rows());
  for(int i = 0; i < temp_grid.rows(); ++i) {
    temp_grid(i) = atm->temperature_ptr()
                       ->temperature(AutoDerivativeWithUnit<double>(
                           press_grid(i), units::Pa))
                       .convert(units::K)
                       .value;
    co2_vmr(i) = atm->absorber_ptr()->absorber_vmr("CO2")->volume_mixing_ratio(
        press_grid(i));
    h2o_vmr(i) = atm->absorber_ptr()->absorber_vmr("H2O")->volume_mixing_ratio(
        press_grid(i));
  }

  double ref_wvl = 0.757;
  OcoRefractiveIndex refr_index(ref_wvl, press_grid, temp_grid, co2_vmr,
                                h2o_vmr);

  ArrayAd<double, 1> lev_values(refr_index.level_values());
  BOOST_CHECK_MATRIX_CLOSE(lev_expected, lev_values.value());

  ArrayAd<double, 1> lay_values(refr_index.layer_midpoint_values());
  BOOST_CHECK_MATRIX_CLOSE(lay_expected, lay_values.value());
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(layer_midpoint)
{
  Array<AutoDerivative<double>, 1> press_grid(
      atm->pressure_ptr()->pressure_grid().value.to_array());
  Array<AutoDerivative<double>, 1> temp_grid(press_grid.rows());
  for(int i = 0; i < temp_grid.rows(); ++i)
    temp_grid(i) = atm->temperature_ptr()
                       ->temperature(AutoDerivativeWithUnit<double>(
                           press_grid(i), units::Pa))
                       .convert(units::K)
                       .value;
  SimpleRefractiveIndex refr_index(0.000288, press_grid, temp_grid);
  // One layer at a time gives the same as all layers together
  ArrayAd<double, 1> lay_values(refr_index.layer_midpoint_values());
  for(int i = 0; i < refr_index.number_layer(); ++i)
    BOOST_CHECK_CLOSE(refr_index.at_layer_midpoint(i).value(),
                      lay_values.value()(i), 1e-10);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(size_checks)
{
  Array<AutoDerivative<double>, 1> p(3), t(2), c(3), h(3);
  p = 1e5, 5e4, 1e4;
  t = 280, 270;
  c = 380e-6;
  h = 1e-3;
  CHECK_THROW_EXCEPTION_CONTAINS(SimpleRefractiveIndex(0.000288, p, t),
                                 "Number of pressure layers 3 does not match "
                                 "number of temperature layers 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      OcoRefractiveIndex(0.757, p, t, c, h),
      "Number of pressure layers 3 and number of temperature layers 2 and "
      "number of CO2 layers 3 and number of H2O layers 3 must all be the same "
      "size.");
}

// Origin: F0 step 9, bug 163
BOOST_AUTO_TEST_CASE(layer_ends)
{
  // The interpolation value runs from 0 (the level below the layer) to
  // 1 (the level above it), both ends included.
  Array<AutoDerivative<double>, 1> p(3), t(3), c(3), h(3);
  p = 1e5, 5e4, 1e4;
  t = 280, 270, 250;
  c = 380e-6;
  h = 1e-3;
  SimpleRefractiveIndex s(0.000288, p, t);
  OcoRefractiveIndex o(0.757, p, t, c, h);
  for(int i = 0; i < 2; ++i) {
    BOOST_CHECK_CLOSE(s.at_layer(i, 1.0).value(), s.at_level(i).value(), 1e-12);
    BOOST_CHECK_CLOSE(s.at_layer(i, 0.0).value(), s.at_level(i + 1).value(),
                      1e-12);
    BOOST_CHECK_CLOSE(o.at_layer(i, 1.0).value(), o.at_level(i).value(), 1e-12);
    BOOST_CHECK_CLOSE(o.at_layer(i, 0.0).value(), o.at_level(i + 1).value(),
                      1e-12);
  }
  CHECK_THROW_EXCEPTION_CONTAINS(s.at_layer(0, 1.001),
                                 "Value:           1.001");
  CHECK_THROW_EXCEPTION_CONTAINS(o.at_layer(0, -0.001),
                                 "Value:           -0.001");
  BOOST_CHECK_THROW(s.at_layer(0, std::numeric_limits<double>::quiet_NaN()),
                    Exception);
  BOOST_CHECK_THROW(o.at_layer(0, std::numeric_limits<double>::quiet_NaN()),
                    Exception);
}

BOOST_AUTO_TEST_SUITE_END()

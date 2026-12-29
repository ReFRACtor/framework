#include "aerosol_property_rh_hdf.h"
#include "atmosphere_fixture.h"
#include "pressure_sigma.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(aerosol_property_rh_hdf, AtmosphereFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  HdfFile h(test_data_dir() + "in/aerosol/l2_merra_aerosol_RH.h5");
  AerosolPropertyRhHdf a(h, "SS/Properties", atm->pressure_ptr(),
                         atm->relative_humidity_ptr());
  BOOST_CHECK_CLOSE(a.extinction_coefficient_each_layer(13000).value()(0),
                    96.103672325921167, 1e-8);
  BOOST_CHECK_CLOSE(a.extinction_coefficient_each_layer(13000).value()(17),
                    262.38294394587894, 1e-8);
  BOOST_CHECK_CLOSE(a.scattering_coefficient_each_layer(13000).value()(0),
                    96.092536042985984, 1e-8);
  BOOST_CHECK_CLOSE(a.scattering_coefficient_each_layer(13000).value()(17),
                    262.38294394587894, 1e-8);
  // Phase function is large, so we just check the first couple of moments.
  Array<double, 2> pf_expect(2, 6);
  pf_expect = 1, 0.005262347806, 0.9134154949, 0.01427147261, 1, 0.9134154949,
  2.379920891, 0.07394483817, 2.449384416, -0.06270726266, 2.379920891,
  2.449384416;

  if(false)
    std::cerr << std::setprecision(10)
              << a.phase_function_moment_each_layer(13000).value()(
                     Range(0, 1), 0, Range::all())
              << "\n";
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      a.phase_function_moment_each_layer(13000).value()(Range(0, 1), 0,
                                                        Range::all()),
      pf_expect, 1e-5);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(print)
{
  HdfFile h(test_data_dir() + "in/aerosol/l2_merra_aerosol_RH.h5");
  AerosolPropertyRhHdf a(h, "SS/Properties", atm->pressure_ptr(),
                         atm->relative_humidity_ptr());
  std::string p = a.print_to_string();
  BOOST_CHECK(p.contains("AerosolPropertyRhHdf"));
  BOOST_CHECK(p.contains("SS/Properties"));
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(one_relative_humidity)
{
  // The size was taken from the second humidity, which this file doesn't have
  add_file_to_cleanup("aerosol_property_one_rh.h5");
  HdfFile h("aerosol_property_one_rh.h5", HdfFile::CREATE);
  Array<double, 1> wn(2), rhv(1);
  wn = 6000, 13000;
  rhv = 50;
  Array<double, 2> q(2, 1);
  q = 1.5;
  Array<double, 4> pf(2, 1, 3, 1);
  pf = 0.25;
  h.write_field("P/wave_number", wn);
  h.write_field("P/relative_humidity", rhv);
  h.write_field("P/scattering_coefficient", q);
  h.write_field("P/extinction_coefficient", q);
  h.write_field("P/phase_function_moment", pf);
  AerosolPropertyRhHdf a(h, "P", atm->pressure_ptr(),
                         atm->relative_humidity_ptr());
  ArrayAd<double, 3> m = a.phase_function_moment_each_layer(7000);
  BOOST_CHECK_EQUAL(m.rows(), 3);
  BOOST_CHECK_EQUAL(m.cols(), atm->pressure_ptr()->number_layer());
  BOOST_CHECK_EQUAL(m.depth(), 1);
  BOOST_CHECK_CLOSE(max(m.value()), 0.25, 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()

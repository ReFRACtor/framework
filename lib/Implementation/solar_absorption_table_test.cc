#include "solar_absorption_table.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include <iostream>
#include <cstdio>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(solar_absorption_table, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  HdfFile hdf_static_input(test_data_dir() +
                           "../../../input/common/input/l2_solar_model.h5");
  SolarAbsorptionTable s(hdf_static_input, "Solar/Absorption/Absorption_1");

  blitz::Array<double, 1> wn(5);
  // Nothing special about these values, they came from a test case I
  // grabbed the expected results from.
  wn = 12929.919173650407, 12979.909093131146, 13029.909012595777,
  13129.908851525041, 13179.908770989672;
  blitz::Array<double, 1> res(
      s.solar_absorption_spectrum(wn).spectral_range().data());
  BOOST_CHECK_CLOSE(res(0), 0.99090748937659368, 1e-4);
  BOOST_CHECK_CLOSE(res(1), 0.99993366957501828, 1e-4);
  BOOST_CHECK_CLOSE(res(2), 0.99298689477847302, 1e-4);
  BOOST_CHECK_CLOSE(res(3), 0.99961021753588042, 1e-4);
  BOOST_CHECK_CLOSE(res(4), 0.99750431717341081, 1e-4);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(table_checks)
{
  // A table with the wrong units for the spectrum, and one with a
  // spectrum of a different size than the wavenumbers
  std::string fname = "solar_absorption_table_test.h5";
  {
    HdfFile h(fname, HdfFile::CREATE);
    blitz::Array<double, 1> wn(3), sp(3), sp2(2);
    wn = 12900.0, 13000.0, 13100.0;
    sp = 1.0;
    sp2 = 1.0;
    h.write_field("Bad_units/wavenumber", wn);
    h.write_attribute("Bad_units/wavenumber/Units", "cm^-1");
    h.write_field("Bad_units/spectrum", sp);
    h.write_attribute("Bad_units/spectrum/Units", "W");
    h.write_field("Bad_size/wavenumber", wn);
    h.write_attribute("Bad_size/wavenumber/Units", "cm^-1");
    h.write_field("Bad_size/spectrum", sp2);
    h.write_attribute("Bad_size/spectrum/Units", "dimensionless");
  }
  HdfFile f(fname);
  CHECK_THROW_EXCEPTION_CONTAINS(
      SolarAbsorptionTable(f, "Bad_units"),
      "Solar absorption spectrum units need to be dimensionless");
  CHECK_THROW_EXCEPTION_CONTAINS(
      SolarAbsorptionTable(f, "Bad_size"),
      "wavenumber and spectrum need to be the same size");
  std::remove(fname.c_str());
}

BOOST_AUTO_TEST_SUITE_END()

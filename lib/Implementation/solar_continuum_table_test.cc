#include "solar_continuum_table.h"
#include "unit_test_support.h"
#include "fp_exception.h"
#include <iostream>
#include <cstdio>
using namespace FullPhysics;
using namespace units;

BOOST_FIXTURE_TEST_SUITE(solar_continuum_table, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  HdfFile h(test_data_dir() + "../../../input/common/input/l2_solar_model.h5");
  SolarContinuumTable s(h, "/Solar/Continuum/Continuum_1");
  blitz::Array<double, 1> wn(6);
  wn = 12929.919173650407, 12979.909093131146, 13029.909012595777,
  13079.908932060409, 13129.908851525041, 13179.908770989672;
  blitz::Array<double, 1> res(
      s.solar_continuum_spectrum(wn).spectral_range().data());
  BOOST_CHECK_CLOSE(res(0), 0.074169317782375899, 1e-8);
  BOOST_CHECK_CLOSE(res(1), 0.074112833998416228, 1e-8);
  BOOST_CHECK_CLOSE(res(2), 0.074054291569607758, 1e-8);
  BOOST_CHECK_CLOSE(res(3), 0.073993710700748422, 1e-8);
  BOOST_CHECK_CLOSE(res(4), 0.073931101048918979, 1e-8);
  BOOST_CHECK_CLOSE(res(5), 0.073866472747803183, 1e-8);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(table_checks)
{
  // A table with the wrong units for the spectrum, and one with a
  // spectrum of a different size than the wavenumbers
  std::string fname = "solar_continuum_table_test.h5";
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
    h.write_attribute("Bad_size/spectrum/Units", "ph / s / m^2 / micron");
  }
  HdfFile f(fname);
  CHECK_THROW_EXCEPTION_CONTAINS(SolarContinuumTable(f, "Bad_units", false),
                                 "Solar continuum spectrum units need to be "
                                 "commensurate with ph / (s * m * m * micron)");
  CHECK_THROW_EXCEPTION_CONTAINS(
      SolarContinuumTable(f, "Bad_size", false),
      "wavenumber and spectrum need to be the same size");
  std::remove(fname.c_str());
}

BOOST_AUTO_TEST_SUITE_END()

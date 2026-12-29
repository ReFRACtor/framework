#include "xsec_table_temp_dep.h"
#include "global_fixture.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "ascii_table_file.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(xsec_table_temp_dep, GlobalFixture)

const boost::shared_ptr<XSecTableTempDep>
construct_xsec_temp_dep(const std::string& filename)
{
  // Open cross section table file and read into appropriate values
  AsciiTableFile xsec_table_file(filename);

  Array<double, 2> xsec_table_values(xsec_table_file.data());

  ArrayWithUnit<double, 1> spectral_grid(xsec_table_values(Range::all(), 0),
                                         Unit("nm"));
  ArrayWithUnit<double, 2> xsec_values(
      xsec_table_values(Range::all(), Range(1, 3)), Unit("cm^2"));

  double conversion_factor = 1e20;

  boost::shared_ptr<XSecTableTempDep> xsec_temp_dep(
      new XSecTableTempDep(spectral_grid, xsec_values, conversion_factor));

  return xsec_temp_dep;
}

void check_xsec_temp_dep(
    const boost::shared_ptr<XSecTableTempDep>& xsec_temp_dep,
    const std::string& expt_filename)
{
  AsciiTableFile expected_interp(expt_filename);
  Array<double, 2> expected_data(expected_interp.data());

  double sum_sq = 0;
  for(int grid_idx = 0; grid_idx < expected_data.rows(); grid_idx++) {
    DoubleWithUnit spectral_point(expected_data(grid_idx, 0), Unit("nm"));
    DoubleWithUnit xsec_value =
        xsec_temp_dep->cross_section_value(spectral_point);

    // Scale up to get a more comparable RMS value
    sum_sq +=
        pow(expected_data(grid_idx, 1) * 1e20 - xsec_value.value * 1e20, 2);

    BOOST_CHECK_CLOSE(expected_data(grid_idx, 1), xsec_value.value, 8.8e-2);
  }

  double rms = sqrt(sum_sq / expected_data.rows());

  // Check that RMS difference mathches this threshold
  BOOST_CHECK_LT(rms, 8e-3);
}

BOOST_AUTO_TEST_CASE(basic)
{
  boost::shared_ptr<XSecTableTempDep> xsec_temp_dep = construct_xsec_temp_dep(
      input_dir() + "cross_sections/o3abs_brion_195_660_vacfinal.dat");
  check_xsec_temp_dep(xsec_temp_dep,
                      test_data_dir() +
                          "expected/cross_section/o3_xsec_interp_value.dat");
}

BOOST_AUTO_TEST_CASE(serialization)
{
  boost::shared_ptr<XSecTableTempDep> xsec_orig = construct_xsec_temp_dep(
      input_dir() + "cross_sections/o3abs_brion_195_660_vacfinal.dat");
  std::string serial_str = serialize_write_string(xsec_orig);
  boost::shared_ptr<XSecTableTempDep> xsec_reconstructed =
      serialize_read_string<XSecTableTempDep>(serial_str);
  check_xsec_temp_dep(xsec_reconstructed,
                      test_data_dir() +
                          "expected/cross_section/o3_xsec_interp_value.dat");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(od_checks)
{
  Array<double, 1> grid(3);
  grid = 300.0, 310.0, 320.0;
  Array<double, 2> vals2(3, 2), vals3(3, 3);
  vals2 = 1e-20;
  vals3 = 1e-20;
  ArrayWithUnit<double, 1> sgrid(grid, Unit("nm"));
  XSecTableTempDep two_col(sgrid, ArrayWithUnit<double, 2>(vals2, Unit("cm^2")),
                           1.0);
  XSecTableTempDep three_col(
      sgrid, ArrayWithUnit<double, 2>(vals3, Unit("cm^2")), 1.0);
  DoubleWithUnit pt(305.0, Unit("nm"));
  ArrayAdWithUnit<double, 1> dens(ArrayAd<double, 1>(3, 0), Unit("m^-2"));
  dens.value.value() = 1e20, 2e20, 3e20;
  ArrayAdWithUnit<double, 1> temp(ArrayAd<double, 1>(3, 0), units::K);
  temp.value.value() = 280.0, 270.0, 260.0;
  // A coefficient is needed for the temperature (two in the table
  // are one coefficient)
  CHECK_THROW_EXCEPTION_CONTAINS(
      two_col.optical_depth_each_layer_unweighted(pt, dens, temp),
      "Only 1 cross section coefficients returned, need at least 2");
  // Temperatures are in K
  ArrayAdWithUnit<double, 1> temp_pa(temp.value, units::Pa);
  CHECK_THROW_EXCEPTION_CONTAINS(
      three_col.optical_depth_each_layer_unweighted(pt, dens, temp_pa),
      "Expected temperature levels to be in units of K instead of");
}

// Origin: review pass 1, A10
BOOST_AUTO_TEST_CASE(outside_of_table)
{
  // The grid is in wavenumbers here
  Array<double, 1> grid(3);
  grid = 30000.0, 31000.0, 32000.0;
  Array<double, 2> v(3, 3);
  v = 1e-20;
  XSecTableTempDep t(ArrayWithUnit<double, 1>(grid, units::inv_cm),
                     ArrayWithUnit<double, 2>(v, Unit("cm^2")), 1.0);
  DoubleWithUnit pt(340.0, Unit("nm"));
  CHECK_THROW_EXCEPTION_CONTAINS(t.cross_section_value(pt),
                                 "has data from 30000 to 32000");
  CHECK_THROW_EXCEPTION_CONTAINS(t.cross_section_coefficients(pt),
                                 "has data from 30000 to 32000");
}

BOOST_AUTO_TEST_SUITE_END()

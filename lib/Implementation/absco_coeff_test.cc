#include "absco_coeff.h"
#include "unit_test_support.h"
#include "ifstream_cs.h"
#include "spectral_bound.h"
#include <boost/filesystem.hpp>
#include <boost/timer/timer.hpp>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(absco_coeff, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  std::string NO2_absco_coeff_path =
      absco_data_dir() + "/coeff/NO2_19840-37879_v0.0_init_new.nc";
  REFRACTOR_SKIP_UNLESS(
      boost::filesystem::exists(NO2_absco_coeff_path),
      "coeff/NO2_19840-37879_v0.0_init_new.nc not found under "
      "abscodir (the full ABSCO tables)");
  IfstreamCs expected_data(test_data_dir() + "expected/absco_coeff/basic");
  AbscoCoeff f(NO2_absco_coeff_path);
  // Note scale here is a nonsense value
  double table_scale = 1.2;
  AbscoCoeff fscale(absco_data_dir() +
                        "/coeff/NO2_19840-37879_v0.0_init_new.nc",
                    table_scale);
  BOOST_CHECK_EQUAL(f.number_broadener(), 0);
  // Origin: plan FT9 step 4c (these run only with the full tables)
  BOOST_CHECK_EQUAL(f.file_name(), NO2_absco_coeff_path);
  BOOST_CHECK(f.wavenumber_grid().rows() > 1);
  BOOST_CHECK_EQUAL(f.pressure_grid().rows(), f.number_layer());
  BOOST_CHECK_EQUAL(f.temperature_grid().cols(), f.number_temperature());
  BOOST_CHECK(f.print_to_string().contains("AbscoCoeff"));
  if(false) {
    std::cerr << setprecision(20) << std::scientific
              << "# This is the expected pressure grid.\n"
              << f.pressure_grid() << "\n"
              << "# This is tsub_expect\n"
              << f.temperature_grid()(53, Range(0, 7)) << "\n"
              << "# This is readsub_expect\n"
              << f.read<double, 3>(19858.94)(53, Range(0, 7), 0) << "\n";
  }
  Array<double, 1> pgrid_expect;
  expected_data >> pgrid_expect;
  BOOST_CHECK_MATRIX_CLOSE(f.pressure_grid(), pgrid_expect);
  // f->temperature_grid is big, so we just select a single pressure
  // and check the temperature grid. No significance to the row picked
  // - I just grabbed a number.
  Array<double, 1> tsub(f.temperature_grid()(53, Range(0, 7)));
  Array<double, 1> tsub_expect;
  expected_data >> tsub_expect;
  BOOST_CHECK_MATRIX_CLOSE(tsub, tsub_expect);
  // Same thing with reading the data.
  Array<double, 1> readsub(f.read<double, 3>(19858.94)(53, Range(0, 7), 0));
  Array<double, 1> readsub_expect;
  expected_data >> readsub_expect;
  // Numbers are very small, so we have a small tolerance.
  BOOST_CHECK_MATRIX_CLOSE_TOL(readsub, readsub_expect, 1e-35);
  BOOST_CHECK(f.have_data(19858.94));
  BOOST_CHECK(!f.have_data(100));
  ArrayWithUnit<double, 1> pv, tv;
  ArrayWithUnit<double, 2> bv;
  pv.value.resize(3);
  pv.value = 11459.857421875, 12250.0, 13516.7548828125;
  pv.units = units::Pa;
  tv.value.resize(3);
  tv.value = 183.2799987792969, 192.0, 193.2799987792969;
  tv.units = units::K;
  bv.value.resize(1, 3);
  bv.value = 0, 0, 0;
  bv.units = units::dimensionless;
  Array<double, 1> abs_expect(3);
  abs_expect = 2.0582147030446068e-19, 2.0586911035762673e-19,
  2.0590768499973998e-19;
  for(int i = 0; i < 3; ++i) {
    ArrayWithUnit<double, 1> bva;
    bva.value.resize(1);
    bva.value(0) = bv.value(0, i);
    bva.units = bv.units;
    BOOST_CHECK_CLOSE(
        f.absorption_cross_section(19858.94, pv(i), tv(i), bva).value,
        abs_expect(i), 1e-4);
  }
  for(int i = 0; i < 3; ++i) {
    ArrayWithUnit<double, 1> bva;
    bva.value.resize(1);
    bva.value(0) = bv.value(0, i);
    bva.units = bv.units;
    BOOST_CHECK_CLOSE(
        fscale.absorption_cross_section(19858.94, pv(i), tv(i), bva).value,
        abs_expect(i) * table_scale, 1e-4);
  }
  DoubleWithUnit pvd(pv.value(1), pv.units);
  AutoDerivativeWithUnit<double> tvd(AutoDerivative<double>(tv.value(1), 0, 2),
                                     tv.units);
  ArrayAdWithUnit<double, 1> bvd;
  bvd.value.resize(1, 2);
  bvd.value(0) = AutoDerivative<double>(bv.value(0, 1), 1, 2);
  bvd.units = bv.units;
  AutoDerivative<double> absv =
      f.absorption_cross_section(19858.94, pvd, tvd, bvd).value;
  AutoDerivative<double> absvscale =
      fscale.absorption_cross_section(19858.94, pvd, tvd, bvd).value;
  BOOST_CHECK_CLOSE(absv.value(), abs_expect(1), 1e-3);
  BOOST_CHECK_CLOSE(absvscale.value(), abs_expect(1) * table_scale, 1e-3);
  double epsilon = 1e-3;
  tvd.value += epsilon;
  double dabs_dt =
      (f.absorption_cross_section(19858.94, pvd, tvd, bvd).value.value() -
       absv.value()) /
      epsilon;
  tvd.value -= epsilon;
  bvd.value(0) = bvd.value(0) + epsilon;
  double dabs_db =
      (f.absorption_cross_section(19858.94, pvd, tvd, bvd).value.value() -
       absv.value()) /
      epsilon;
  BOOST_CHECK_CLOSE(absv.gradient()(0), dabs_dt, 1e-4);
  BOOST_CHECK_CLOSE(absv.gradient()(1), dabs_db, 1e-4);
  BOOST_CHECK_CLOSE(absvscale.gradient()(0), dabs_dt * table_scale, 1e-4);
  BOOST_CHECK_CLOSE(absvscale.gradient()(1), dabs_db * table_scale, 1e-4);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  std::string NO2_absco_coeff_path =
      absco_data_dir() + "/coeff/NO2_19840-37879_v0.0_init_new.nc";
  REFRACTOR_SKIP_UNLESS(
      boost::filesystem::exists(NO2_absco_coeff_path),
      "coeff/NO2_19840-37879_v0.0_init_new.nc not found under "
      "abscodir (the full ABSCO tables)");
  boost::shared_ptr<AbscoCoeff> a =
      boost::make_shared<AbscoCoeff>(NO2_absco_coeff_path);
  std::string d = serialize_write_string(a);
  if(false)
    std::cerr << d;
  boost::shared_ptr<AbscoCoeff> ar = serialize_read_string<AbscoCoeff>(d);
  BOOST_CHECK_MATRIX_CLOSE(a->pressure_grid(), ar->pressure_grid());
  // This has nans, so we can't check this
  //BOOST_CHECK_MATRIX_CLOSE(a->temperature_grid(),
  //			   ar->temperature_grid());
  ArrayWithUnit<double, 1> pv, tv;
  ArrayWithUnit<double, 2> bv;
  pv.value.resize(3);
  pv.value = 11459.857421875, 12250.0, 13516.7548828125;
  pv.units = units::Pa;
  tv.value.resize(3);
  tv.value = 183.2799987792969, 192.0, 193.2799987792969;
  tv.units = units::K;
  bv.value.resize(1, 3);
  bv.value(0, 0) = 0;
  bv.value(0, 1) = 0.01;
  bv.value(0, 2) = 0.05;
  bv.units = units::dimensionless;
  for(int i = 0; i < 3; ++i) {
    ArrayWithUnit<double, 1> bva;
    bva.value.resize(1);
    bva.value(0) = bv.value(0, i);
    bva.units = bv.units;
    BOOST_CHECK_CLOSE(
        a->absorption_cross_section(19858.94, pv(i), tv(i), bva).value,
        ar->absorption_cross_section(19858.94, pv(i), tv(i), bva).value, 1e-4);
  }
}
namespace {
// A table with the wavenumbers 1000, 1001, ... 1009 and a cross section of
// 1, 2, ... 10 (1e-20 cm^2) at the top pressure and twice that at 1000 hPa.
void write_coeff_table(const std::string& Fname, double Top_pressure,
                       bool With_extent, bool With_broadener)
{
  HdfFile h(Fname, HdfFile::CREATE);
  Array<double, 2> p(2, 2), t(2, 2), rep(1, 10);
  p = Top_pressure, Top_pressure, 100000, 100000;
  t = 200, 300, 200, 300;
  Array<double, 1> wn(10);
  for(int i = 0; i < 10; ++i) {
    wn(i) = 1000 + i;
    rep(0, i) = (i + 1) * 1e-20;
  }
  Array<double, 3> coeff(1, 2, 2);
  coeff(0, Range::all(), 0) = 1;
  coeff(0, Range::all(), 1) = 2;
  h.write_field("P_layer", p);
  h.write_attribute("P_layer/Units", std::string("Pa"));
  h.write_field("T_layer", t);
  h.write_attribute("T_layer/Units", std::string("K"));
  h.write_field("Spectral_Grid", wn);
  h.write_attribute("Spectral_Grid/Units", std::string("cm^-1"));
  h.write_field("Cross_Section_coeffs", coeff);
  h.write_field("Cross_Section_repvecs", rep);
  if(With_extent) {
    Array<double, 2> er(2, 2);
    er = 1000, 1004, 1005, 1009;
    Array<int, 2> ei(2, 2);
    ei = 0, 4, 5, 9;
    h.write_field("Extent_Ranges", er);
    h.write_field("Extent_Indices", ei);
  }
  if(With_broadener) {
    Array<double, 1> b(2);
    b = 0, 0.05;
    h.write_field("H2O_VMR", b);
  }
}
}

// Origin: review pass 1, A6
BOOST_AUTO_TEST_CASE(start_of_extent)
{
  add_file_to_cleanup("absco_coeff_extent.nc");
  write_coeff_table("absco_coeff_extent.nc", 10000, true, false);
  AbscoCoeff f("absco_coeff_extent.nc");
  int wi;
  double frac;
  // The first point of the second extent gave the first point of the table
  f.wn_index(1005, wi, frac);
  BOOST_CHECK_EQUAL(wi, 5);
  BOOST_CHECK_EQUAL(frac, 0.0);
  BOOST_CHECK_CLOSE(f.read_double(1005)(0, 0, 0), 6e-20, 1e-10);
  BOOST_CHECK_CLOSE(f.read_double(1000)(0, 0, 0), 1e-20, 1e-10);
  BOOST_CHECK_CLOSE(f.read_double(1005.5)(0, 0, 0), 6.5e-20, 1e-10);
}

// Origin: review pass 1, A18
BOOST_AUTO_TEST_CASE(load_another_file)
{
  add_file_to_cleanup("absco_coeff_first.nc");
  add_file_to_cleanup("absco_coeff_second.nc");
  add_file_to_cleanup("absco_coeff_third.nc");
  write_coeff_table("absco_coeff_first.nc", 10000, true, false);
  write_coeff_table("absco_coeff_second.nc", 10000, false, true);
  write_coeff_table("absco_coeff_third.nc", 50000, false, false);
  AbscoCoeff f("absco_coeff_first.nc");
  DoubleWithUnit p(60000, "Pa"), t(250, "K");
  Array<double, 1> b(1);
  b = 0;
  ArrayWithUnit<double, 1> bv(b, units::dimensionless);
  BOOST_CHECK_CLOSE(f.absorption_cross_section(1002, p, t, bv).value,
                    3e-20 * (1 + 50000.0 / 90000), 1e-8);
  // Between two extents there is no data
  BOOST_CHECK(!f.have_data(1004.5));
  f.load_file("absco_coeff_second.nc");
  BOOST_CHECK(f.have_data(1004.5));
  BOOST_CHECK_EQUAL(f.number_broadener(), 1);
  // The broadener was added a second time
  f.load_file("absco_coeff_second.nc");
  BOOST_CHECK_EQUAL(f.number_broadener(), 1);
  f.load_file("absco_coeff_third.nc");
  BOOST_CHECK_EQUAL(f.number_broadener(), 0);
  // The pressure grid was still that of the first file
  BOOST_CHECK_CLOSE(f.absorption_cross_section(1002, p, t, bv).value,
                    3e-20 * (1 + 10000.0 / 50000), 1e-8);
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(cache_size)
{
  add_file_to_cleanup("absco_coeff_cache.nc");
  write_coeff_table("absco_coeff_cache.nc", 10000, false, false);
  // Was a division by zero at the first read
  CHECK_THROW_EXCEPTION_CONTAINS(AbscoCoeff("absco_coeff_cache.nc", 1.0, 0),
                                 "Cache_nline needs to be at least 1");
  AbscoCoeff f("absco_coeff_cache.nc", 1.0, 1);
  BOOST_CHECK_CLOSE(f.read_double(1005)(0, 0, 0), 6e-20, 1e-10);
}

BOOST_AUTO_TEST_SUITE_END()

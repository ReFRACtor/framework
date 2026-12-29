#include "absco_aer.h"
#include "fe_disable_exception.h"
#include "unit_test_support.h"
#include "ifstream_cs.h"
#include "spectral_bound.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(absco_aer, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  IfstreamCs expected_data(test_data_dir() + "expected/absco_aer/basic");
  AbscoAer f(absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc");
  // Note scale here is a nonsense value
  double table_scale = 1.2;
  AbscoAer fscale(absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc",
                  table_scale);
  AbscoAer f2(absco_data_dir() + "/aer/CH4_06200-06201_v0.0_init.nc");
  BOOST_CHECK_EQUAL(f.broadener_name(0), "h2o");
  BOOST_CHECK_EQUAL(f.number_broadener_vmr(0), 2);
  BOOST_CHECK_EQUAL(f.broadener_vmr_grid(0).rows(), 2);
  BOOST_CHECK_EQUAL(f2.number_broadener(), 0);
  if(false) {
    std::cerr << setprecision(20) << std::scientific
              << "# This is the expected pressure grid.\n"
              << f.pressure_grid() << "\n"
              << "# This is tsub_expect\n"
              << f.temperature_grid()(53, Range(0, 7)) << "\n"
              << "# This is readsub_expect\n"
              << f.read<double, 3>(6200.1)(53, Range(0, 7), 0) << "\n";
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
  Array<double, 1> readsub(f.read<double, 3>(6200.10)(53, Range(0, 7), 0));
  Array<double, 1> readsub_expect;
  expected_data >> readsub_expect;
  // Numbers are very small, so we have a small tolerance.
  BOOST_CHECK_MATRIX_CLOSE_TOL(readsub, readsub_expect, 1e-30);
  BOOST_CHECK(f.have_data(6200.10));
  BOOST_CHECK(!f.have_data(100));
  ArrayWithUnit<double, 1> pv, tv;
  ArrayWithUnit<double, 2> bv;
  pv.value.resize(3);
  pv.value = 76000, 66000, 40000;
  pv.units = units::Pa;
  tv.value.resize(3);
  tv.value = 183.2799987792969, 190.0, 193.2799987792969;
  tv.units = units::K;
  bv.value.resize(1, 3);
  bv.value = 0, 0, 0;
  bv.units = units::dimensionless;
  Array<double, 1> abs_expect(3);
  abs_expect = 2.6803475812001801e-26, 2.5272292479482228e-26,
  1.971516790175277e-26;
  for(int i = 0; i < 3; ++i) {
    ArrayWithUnit<double, 1> bva;
    bva.value.resize(1);
    bva.value(0) = bv.value(0, i);
    bva.units = bv.units;
    BOOST_CHECK_CLOSE(
        f.absorption_cross_section(6200.1, pv(i), tv(i), bva).value,
        abs_expect(i), 1e-4);
  }
  for(int i = 0; i < 3; ++i) {
    ArrayWithUnit<double, 1> bva;
    bva.value.resize(1);
    bva.value(0) = bv.value(0, i);
    bva.units = bv.units;
    BOOST_CHECK_CLOSE(
        fscale.absorption_cross_section(6200.1, pv(i), tv(i), bva).value,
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
      f.absorption_cross_section(6200.1, pvd, tvd, bvd).value;
  AutoDerivative<double> absvscale =
      fscale.absorption_cross_section(6200.1, pvd, tvd, bvd).value;
  BOOST_CHECK_CLOSE(absv.value(), abs_expect(1), 1e-3);
  BOOST_CHECK_CLOSE(absvscale.value(), abs_expect(1) * table_scale, 1e-3);
  double epsilon = 1e-3;
  tvd.value += epsilon;
  double dabs_dt =
      (f.absorption_cross_section(6200.1, pvd, tvd, bvd).value.value() -
       absv.value()) /
      epsilon;
  tvd.value -= epsilon;
  bvd.value(0) = bvd.value(0) + epsilon;
  double dabs_db =
      (f.absorption_cross_section(6200.1, pvd, tvd, bvd).value.value() -
       absv.value()) /
      epsilon;
  BOOST_CHECK_CLOSE(absv.gradient()(0), dabs_dt, 1e-3);
  BOOST_CHECK_CLOSE(absv.gradient()(1), dabs_db, 1.0);
  BOOST_CHECK_CLOSE(absvscale.gradient()(0), dabs_dt * table_scale, 1e-3);
  BOOST_CHECK_CLOSE(absvscale.gradient()(1), dabs_db * table_scale, 1.0);
}

BOOST_AUTO_TEST_CASE(interpolation)
{
  AbscoAer f(absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc");
  // For the given table, we determined a wavenumber that is not on
  // the grid, and the closest point on the grid.
  double wn_not_on_grid = 6200.025;
  double wn_closest = 6200.0;
  DoubleWithUnit press(12250, "Pa");
  DoubleWithUnit temp(190, "K");
  blitz::Array<double, 1> bvalue(1);
  bvalue(0) = 0;
  ArrayWithUnit<double, 1> broadener(bvalue, "dimensionless");
  // Default behavior is to throw an error
  BOOST_CHECK_EQUAL(f.interpolation_type(),
                    AbscoAer::THROW_ERROR_IF_NOT_ON_WN_GRID);
  BOOST_CHECK_THROW(
      f.absorption_cross_section(wn_not_on_grid, press, temp, broadener),
      Exception);
  // Check that nearest neighbor returns closest point.
  f.interpolation_type(AbscoAer::NEAREST_NEIGHBOR_WN);
  double t1 =
      f.absorption_cross_section(wn_not_on_grid, press, temp, broadener).value;
  double t2 =
      f.absorption_cross_section(wn_closest, press, temp, broadener).value;
  BOOST_CHECK_CLOSE(t1, t2, 1e-4);
  // Check that interpolation returns something other than closest
  // point.
  f.interpolation_type(AbscoAer::INTERPOLATE_WN);
  BOOST_CHECK_EQUAL(f.interpolation_type(), AbscoAer::INTERPOLATE_WN);
  t1 = f.absorption_cross_section(wn_not_on_grid, press, temp, broadener).value;
  BOOST_CHECK(fabs(t1 - t2) > 1e-29);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(error_checks)
{
  std::string fname = absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc";
  AbscoAer f(fname);
  DoubleWithUnit press(12250, "Pa");
  DoubleWithUnit temp(190, "K");
  blitz::Array<double, 1> bvalue(1);
  bvalue(0) = 0;
  ArrayWithUnit<double, 1> broadener(bvalue, "dimensionless");
  // A wavenumber outside the table
  CHECK_THROW_EXCEPTION_CONTAINS(
      f.absorption_cross_section(100.0, press, temp, broadener),
      "wavenumber: 100");
  // One table scale for each spectrometer, exactly one without
  ArrayWithUnit<double, 2> sbd;
  sbd.units = units::inv_cm;
  sbd.value.resize(2, 2);
  sbd.value = 6200.0, 6201.0, 6166.0, 6286.0;
  SpectralBound sb(sbd);
  std::vector<double> one(1, 1.0);
  CHECK_THROW_EXCEPTION_CONTAINS(AbscoAer(fname, sb, one),
                                 "Table_scale size needs to match");
  std::vector<double> two(2, 1.0);
  CHECK_THROW_EXCEPTION_CONTAINS(AbscoAer(fname, SpectralBound(), two),
                                 "Table_scale size needs to be exactly 1");
}

// Origin: plan FT4, bug 35 (the case computed a value and checked
// nothing). O2 has 2 broadeners and the table must be read with both.
// Changed 2026-12-08: the case checked that the value read is 0, which
// holds only for the O2 table of the full ABSCO tables (all its finite
// values are 0); the reduced table of test/unit/data/in/absco, the
// default abscodir, has values up to 1.2e-36. It now checks what holds
// for both: the value is finite and not negative, and since the
// interpolation is linear in the broadener VMR, the value at 0.21 is
// the mean of the values at the grid points 0.19 and 0.23.
BOOST_AUTO_TEST_CASE(read_o2)
{
  AbscoAer f(absco_data_dir() + "/aer/O2_06200-06201_v0.0_init.nc");
  BOOST_CHECK_EQUAL(f.number_broadener(), 2);
  BOOST_CHECK_EQUAL(f.broadener_name(0), "h2o");
  BOOST_CHECK_EQUAL(f.broadener_name(1), "o2");
  Array<double, 1> o2vmr(f.broadener_vmr_grid(1));
  BOOST_REQUIRE_EQUAL(o2vmr.rows(), 2);
  // The file has ppmv (190000, 230000); the reader gives a fraction
  BOOST_CHECK_CLOSE(o2vmr(0), 0.19, 1e-8);
  BOOST_CHECK_CLOSE(o2vmr(1), 0.23, 1e-8);
  double wn = 6200;
  DoubleWithUnit press(12250, "Pa");
  DoubleWithUnit temp(190, "K");
  blitz::Array<double, 1> bvalue(2);
  bvalue = 0, 0.21;
  std::vector<double> v;
  for(double o2 : {0.19, 0.21, 0.23}) {
    bvalue(1) = o2;
    ArrayWithUnit<double, 1> broadener(bvalue, "dimensionless");
    DoubleWithUnit t = f.absorption_cross_section(wn, press, temp, broadener);
    BOOST_CHECK(t.units == Unit("cm^2"));
    BOOST_CHECK_MESSAGE(std::isfinite(t.value) && t.value >= 0,
                        "O2 VMR " << o2 << ": " << t.value);
    v.push_back(t.value);
  }
  BOOST_CHECK_MESSAGE(std::abs(v[1] - (v[0] + v[2]) / 2) <=
                          1e-10 * std::max(std::abs(v[0]), std::abs(v[2])),
                      "values " << v[0] << " " << v[1] << " " << v[2]);
}

// Origin: plan FT4, bug 35 (the case was an immediate "return": the
// table it read, CO2_04760-06300, isn't in the test data). Rewritten on
// the H2O table (the CO2 one is all zero): every point of its wavenumber
// grid gives a finite, positive cross section, and the
// interpolation in wavenumber gives the same value as the grid point.
BOOST_AUTO_TEST_CASE(full_wn_range)
{
  AbscoAer a(absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc");
  AbscoAer ai(absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc", 1.0, 5000,
              AbscoAer::INTERPOLATE_WN);
  DoubleWithUnit press(12250, "Pa");
  DoubleWithUnit temp(190, "K");
  blitz::Array<double, 1> bvalue(a.number_broadener());
  bvalue = 0;
  ArrayWithUnit<double, 1> broadener(bvalue, "dimensionless");
  Array<double, 1> wn(a.wavenumber_grid());
  BOOST_REQUIRE(wn.rows() > 2);
  int npos = 0;
  for(int i = 0; i < wn.rows(); ++i) {
    double v = a.absorption_cross_section(wn(i), press, temp, broadener).value;
    BOOST_CHECK_MESSAGE(std::isfinite(v) && v > 0,
                        "point " << i << " (" << wn(i) << "): " << v);
    if(v > 0)
      ++npos;
    double vi =
        ai.absorption_cross_section(wn(i), press, temp, broadener).value;
    BOOST_CHECK_CLOSE(vi, v, 1e-8);
  }
  BOOST_CHECK_EQUAL(npos, wn.rows());
}

BOOST_AUTO_TEST_CASE(serialization)
{
  boost::shared_ptr<AbscoAer> a = boost::make_shared<AbscoAer>(
      absco_data_dir() + "/aer/H2O_06200-06201_v0.0_init.nc");
  std::string d = serialize_write_string(a);
  if(false)
    std::cerr << d;
  boost::shared_ptr<AbscoAer> ar = serialize_read_string<AbscoAer>(d);
  BOOST_CHECK_EQUAL(a->broadener_name(0), ar->broadener_name(0));
  BOOST_CHECK_EQUAL(a->number_broadener_vmr(0), ar->number_broadener_vmr(0));
  BOOST_CHECK_MATRIX_CLOSE(a->broadener_vmr_grid(0), ar->broadener_vmr_grid(0));
  BOOST_CHECK_MATRIX_CLOSE(a->pressure_grid(), ar->pressure_grid());
  Array<double, 1> tsub1(a->temperature_grid()(53, Range(0, 7)));
  Array<double, 1> tsub2(ar->temperature_grid()(53, Range(0, 7)));
  BOOST_CHECK_MATRIX_CLOSE(tsub1, tsub2);
  ArrayWithUnit<double, 1> pv, tv;
  ArrayWithUnit<double, 2> bv;
  pv.value.resize(3);
  pv.value = 76000, 66000, 40000;
  pv.units = units::Pa;
  tv.value.resize(3);
  tv.value = 183.2799987792969, 190.0, 193.2799987792969;
  tv.units = units::K;
  bv.value.resize(1, 3);
  bv.value = 0, 0, 0;
  bv.units = units::dimensionless;
  for(int i = 0; i < 3; ++i) {
    ArrayWithUnit<double, 1> bva;
    bva.value.resize(1);
    bva.value(0) = bv.value(0, i);
    bva.units = bv.units;
    BOOST_CHECK_CLOSE(
        a->absorption_cross_section(6200.1, pv(i), tv(i), bva).value,
        ar->absorption_cross_section(6200.1, pv(i), tv(i), bva).value, 1e-4);
  }
}

// Origin: plan FT4, triage A8 (refractor-muses constructs AbscoAer).
// The two broadener table, the read cache when it has to be reloaded,
// the per spectrometer scale and the error paths.
namespace {
std::string aer_file(const std::string& Dir, const std::string& Gas)
{
  return Dir + "/aer/" + Gas + "_06200-06201_v0.0_init.nc";
}

// The tables hold NaN for the pressure and temperature pairs they don't
// cover: equal means NaN in the same places and the other values within
// Rel of the largest.
template<int D>
boost::test_tools::assertion_result same_table(const Array<double, D>& A,
                                               const Array<double, D>& B,
                                               double Rel = 1e-12)
{
  boost::test_tools::assertion_result res(false);
  if(A.size() != B.size() || A.size() == 0) {
    res.message() << "sizes " << A.size() << " and " << B.size();
    return res;
  }
  Array<double, D> a(A.shape()), b(B.shape());
  a = A;
  b = B;
  double scale = 0, diff = 0;
  int nnan = 0;
  for(auto i = a.begin(), j = b.begin(); i != a.end(); ++i, ++j) {
    if(std::isnan(*i) != std::isnan(*j)) {
      res.message() << "NaN in one and not the other at " << i.position();
      return res;
    }
    if(std::isnan(*i)) {
      ++nnan;
      continue;
    }
    scale = std::max(scale, std::abs(*j));
    diff = std::max(diff, std::abs(*i - *j));
  }
  if(nnan == static_cast<int>(a.size()) || diff > Rel * scale) {
    res.message() << "largest difference " << diff << " of " << scale << ", "
                  << nnan << " NaN";
    return res;
  }
  return boost::test_tools::assertion_result(true);
}
}

BOOST_AUTO_TEST_CASE(two_broadeners)
{
  AbscoAer f(aer_file(absco_data_dir(), "O2"));
  BOOST_CHECK_EQUAL(f.number_broadener(), 2);
  BOOST_CHECK_EQUAL(f.broadener_vmr_grid(1).rows(), 2);
  BOOST_CHECK(!f.is_float());
  // The table as stored is (wavenumber, temperature, pressure,
  // broadener 1, broadener 2); read_double_2b gives (pressure,
  // temperature, broadener 1, broadener 2) for one wavenumber.
  HdfFile h(aer_file(absco_data_dir(), "O2"));
  Array<double, 5> xs = h.read_field<double, 5>("Cross_Section");
  // The reader sets the values outside the table's valid_range to 0
  // (the reduced O2 table has a few small negative ones, about -2e-42,
  // at its last wavenumber; the full one has none). Changed 2026-12-08:
  // the case compared with the raw file, which matches only the full
  // tables.
  if(h.has_attribute("Cross_Section/valid_range")) {
    Array<double, 1> vr =
        h.read_attribute<double, 1>("Cross_Section/valid_range");
    BOOST_REQUIRE_EQUAL(vr.rows(), 2);
    for(auto i = xs.begin(); i != xs.end(); ++i)
      if(std::isless(*i, vr(0)) || std::isgreater(*i, vr(1)))
        *i = 0;
  }
  for(int wi : {0, 4, 10}) {
    Array<double, 4> r = f.read_double_2b(f.wavenumber_grid()(wi));
    BOOST_REQUIRE_EQUAL(r.extent(firstDim), xs.extent(thirdDim));
    BOOST_REQUIRE_EQUAL(r.extent(secondDim), xs.extent(secondDim));
    Array<double, 4> e(
        xs(wi, Range::all(), Range::all(), Range::all(), Range::all())
            .transpose(secondDim, firstDim, thirdDim, fourthDim));
    BOOST_CHECK(same_table(r, e));
  }
  BOOST_CHECK_THROW(f.broadener_name(2), Exception);
}

BOOST_AUTO_TEST_CASE(small_cache)
{
  // A cache of 2 lines is reloaded as the wavenumbers move around; the
  // values are those of the default cache.
  AbscoAer big(aer_file(absco_data_dir(), "H2O"));
  AbscoAer small(aer_file(absco_data_dir(), "H2O"), 1.0, 2);
  AbscoAer big2(aer_file(absco_data_dir(), "O2"));
  AbscoAer small2(aer_file(absco_data_dir(), "O2"), 1.0, 2);
  for(int wi : {0, 5, 1, 10, 9, 3}) {
    double wn = big.wavenumber_grid()(wi);
    BOOST_CHECK(same_table(small.read_double(wn), big.read_double(wn)));
    BOOST_CHECK(same_table(small2.read_double_2b(wn), big2.read_double_2b(wn)));
  }
  // Interpolating in wavenumber, between lines in the same cache block
  // (across blocks: interpolate_across_cache_blocks).
  big.interpolation_type(AbscoAer::INTERPOLATE_WN);
  small.interpolation_type(AbscoAer::INTERPOLATE_WN);
  big2.interpolation_type(AbscoAer::INTERPOLATE_WN);
  small2.interpolation_type(AbscoAer::INTERPOLATE_WN);
  Array<double, 1> g = big.wavenumber_grid();
  for(int wi : {0, 4, 8}) {
    double wn = 0.3 * g(wi) + 0.7 * g(wi + 1);
    Array<double, 3> e(0.3 * big.read_double(g(wi)) +
                       0.7 * big.read_double(g(wi + 1)));
    BOOST_CHECK(same_table(big.read_double(wn), e));
    BOOST_CHECK(same_table(small.read_double(wn), e));
    BOOST_CHECK(same_table(small2.read_double_2b(wn), big2.read_double_2b(wn)));
  }
}

// Origin: F0 step 9, bug 118. With INTERPOLATE_WN a wavenumber between
// the last line of a cache block and the first of the next read one line
// past the cache (a Debug build aborts on a Blitz bounds check). A cache
// of 2 lines puts a block end after every odd line.
BOOST_AUTO_TEST_CASE(interpolate_across_cache_blocks)
{
  AbscoAer big(aer_file(absco_data_dir(), "H2O"));
  AbscoAer small(aer_file(absco_data_dir(), "H2O"), 1.0, 2,
                 AbscoAer::INTERPOLATE_WN);
  AbscoAer big2(aer_file(absco_data_dir(), "O2"));
  AbscoAer small2(aer_file(absco_data_dir(), "O2"), 1.0, 2,
                  AbscoAer::INTERPOLATE_WN);
  Array<double, 1> g = big.wavenumber_grid();
  Array<double, 1> g2 = big2.wavenumber_grid();
  for(int wi : {1, 3, 0, 9, 5}) {
    BOOST_TEST_CONTEXT("line " << wi)
    {
      double wn = 0.3 * g(wi) + 0.7 * g(wi + 1);
      Array<double, 3> e(0.3 * big.read_double(g(wi)) +
                         0.7 * big.read_double(g(wi + 1)));
      // f comes from the wavenumber: equal to rounding, not exactly 0.7
      BOOST_CHECK(same_table(small.read_double(wn), e, 1e-10));
      double wn2 = 0.3 * g2(wi) + 0.7 * g2(wi + 1);
      Array<double, 4> e2(0.3 * big2.read_double_2b(g2(wi)) +
                          0.7 * big2.read_double_2b(g2(wi + 1)));
      BOOST_CHECK(same_table(small2.read_double_2b(wn2), e2, 1e-10));
      // The tables are double: HDF5 converting them to float raises
      // floating point exceptions (their NaN and out of range values),
      // which the test traps.
      FeDisableException disable_fp;
      Array<double, 3> rf(cast<double>(small.read_float(wn)));
      BOOST_CHECK(same_table(rf, e, 1e-6));
      Array<double, 4> rf2(cast<double>(small2.read_float_2b(wn2)));
      BOOST_CHECK(same_table(rf2, e2, 1e-6));
    }
  }
}

BOOST_AUTO_TEST_CASE(spectral_bound_scale)
{
  // A table scale for each of two spectrometers.
  std::vector<DoubleWithUnit> lb = {DoubleWithUnit(6000, units::inv_cm),
                                    DoubleWithUnit(6200.05, units::inv_cm)};
  std::vector<DoubleWithUnit> ub = {DoubleWithUnit(6200.05, units::inv_cm),
                                    DoubleWithUnit(6300, units::inv_cm)};
  SpectralBound sb(lb, ub);
  std::vector<double> scale = {1.5, 2.0};
  AbscoAer f(aer_file(absco_data_dir(), "H2O"), sb, scale);
  AbscoAer f1(aer_file(absco_data_dir(), "H2O"));
  Array<double, 1> g = f.wavenumber_grid();
  BOOST_CHECK_CLOSE(f.table_scale(g(0)), 1.5, 1e-12);
  BOOST_CHECK_CLOSE(f.table_scale(g(10)), 2.0, 1e-12);
  BOOST_CHECK(f.print_to_string().contains("[1.5, 2]"));
  BOOST_CHECK(f1.print_to_string().contains("Scale factor: 1"));
  BOOST_CHECK_EQUAL(f.file_name(), aer_file(absco_data_dir(), "H2O"));
  BOOST_CHECK(f.have_data(g(3)));
  BOOST_CHECK(!f.have_data(7000));
  // A scale for each spectrometer is needed.
  std::vector<double> scale1 = {1.5};
  BOOST_CHECK_THROW(AbscoAer(aer_file(absco_data_dir(), "H2O"), sb, scale1),
                    Exception);
  // load_file again keeps the scale.
  f.load_file(aer_file(absco_data_dir(), "CO2"));
  BOOST_CHECK_EQUAL(f.file_name(), aer_file(absco_data_dir(), "CO2"));
  BOOST_CHECK_CLOSE(f.table_scale(g(10)), 2.0, 1e-12);
  double x, y;
  f.wn_extent(g(3), x, y);
  BOOST_CHECK(x <= g(3) && g(3) <= y);
  BOOST_CHECK_THROW(f.wn_extent(7000.0, x, y), Exception);
}

// Origin: review pass 1, A17 and A18
BOOST_AUTO_TEST_CASE(cache_size_and_second_load)
{
  std::string fname = absco_data_dir() + "/aer/CO2_06200-06201_v0.0_init.nc";
  // Was a division by zero at the first read
  CHECK_THROW_EXCEPTION_CONTAINS(AbscoAer(fname, 1.0, 0),
                                 "Cache_nline needs to be at least 1");
  AbscoAer f(fname);
  int nb = f.number_broadener();
  BOOST_REQUIRE(nb > 0);
  // The broadeners were added a second time
  f.load_file(fname);
  BOOST_CHECK_EQUAL(f.number_broadener(), nb);
}

// Origin: review pass 1, A17
BOOST_AUTO_TEST_CASE(no_broadener_given)
{
  // A table without broadener needs no broadener VMR
  AbscoAer f(absco_data_dir() + "/aer/CH4_06200-06201_v0.0_init.nc");
  BOOST_REQUIRE_EQUAL(f.number_broadener(), 0);
  DoubleWithUnit p(50000, "Pa"), t(250, "K");
  Array<double, 1> one(1), none(0);
  one = 0.01;
  double expected =
      f.absorption_cross_section(
           6200.5, p, t, ArrayWithUnit<double, 1>(one, units::dimensionless))
          .value;
  BOOST_CHECK(expected > 0);
  BOOST_CHECK_CLOSE(
      f.absorption_cross_section(
           6200.5, p, t, ArrayWithUnit<double, 1>(none, units::dimensionless))
          .value,
      expected, 1e-10);
  AutoDerivativeWithUnit<double> td(AutoDerivative<double>(250, 0, 1),
                                    units::K);
  AutoDerivative<double> r =
      f.absorption_cross_section(
           6200.5, p, td,
           ArrayAdWithUnit<double, 1>(ArrayAd<double, 1>(0, 1),
                                      units::dimensionless))
          .value;
  BOOST_CHECK_CLOSE(r.value(), expected, 1e-10);
  BOOST_CHECK_EQUAL(r.number_variable(), 1);
}

BOOST_AUTO_TEST_SUITE_END()

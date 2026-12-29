#include "spectral_domain.h"
#include "fp_exception.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(spectral_domain, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  Array<double, 1> wavenumber(5);
  wavenumber = 1000, 1000.5, 1001, 1001.5, 1002;
  Array<double, 1> wavelength(5);
  wavelength = 1e4 / wavenumber;
  SpectralDomain wn(wavenumber);
  SpectralDomain wl(wavelength, units::micron);
  BOOST_CHECK_MATRIX_CLOSE(wn.data(), wavenumber);
  BOOST_CHECK_EQUAL(wn.units().name(), "cm^-1");
  BOOST_CHECK_EQUAL(wn.type_preference(), SpectralDomain::PREFER_WAVENUMBER);
  BOOST_CHECK_MATRIX_CLOSE(wn.wavenumber(), wavenumber);
  BOOST_CHECK_MATRIX_CLOSE(wn.wavelength(), wavelength);
  BOOST_CHECK_MATRIX_CLOSE(wn.wavenumber(1 / units::m), wavenumber * 100.0);
  BOOST_CHECK_MATRIX_CLOSE(wn.wavelength(units::nm), wavelength * 1e3);
  BOOST_CHECK_MATRIX_CLOSE(wl.data(), wavelength);
  BOOST_CHECK_EQUAL(wl.units().name(), "micron");
  BOOST_CHECK_EQUAL(wl.type_preference(), SpectralDomain::PREFER_WAVELENGTH);
  BOOST_CHECK_MATRIX_CLOSE(wl.wavenumber(), wavenumber);
  BOOST_CHECK_MATRIX_CLOSE(wl.wavelength(), wavelength);
  BOOST_CHECK_MATRIX_CLOSE(wl.wavenumber(1 / units::m), wavenumber * 100.0);
  BOOST_CHECK_MATRIX_CLOSE(wl.wavelength(units::nm), wavelength * 1e3);
}

BOOST_AUTO_TEST_CASE(padding)
{
  Array<double, 1> expt_grid_fwd(90);
  double nm = 300;
  double spacing = 0.1;
  int num_jac = 5;

  for(int idx = 0; idx < expt_grid_fwd.rows(); idx++) {
    expt_grid_fwd(idx) = nm;
    nm += spacing;
  }

  Array<double, 2> expt_jac(90, num_jac);
  expt_jac(Range::all(), Range::all()) = 0.0;
  expt_jac(Range(30, 59), Range::all()) = 1.0;

  // Check increasing order
  ArrayAd<double, 1> inp_grid_fwd(expt_grid_fwd(Range(30, 59)), num_jac);
  inp_grid_fwd.jacobian() = 1.0;

  SpectralDomain inp_sd_fwd = SpectralDomain(inp_grid_fwd, units::nm);

  SpectralDomain padded_fwd = inp_sd_fwd.add_padding(
      DoubleWithUnit(expt_grid_fwd(30) - expt_grid_fwd(0), units::nm));

  BOOST_CHECK_MATRIX_CLOSE(expt_grid_fwd, padded_fwd.data());
  BOOST_CHECK_MATRIX_CLOSE(expt_jac, padded_fwd.data_ad().jacobian());

  // Check decreasing order
  Array<double, 1> expt_grid_rev = expt_grid_fwd.reverse(firstDim);

  ArrayAd<double, 1> inp_grid_rev(expt_grid_rev(Range(30, 59)), num_jac);
  inp_grid_rev.jacobian() = 1.0;

  SpectralDomain inp_sd_rev = SpectralDomain(inp_grid_rev, units::nm);

  SpectralDomain padded_sd = inp_sd_rev.add_padding(
      DoubleWithUnit(expt_grid_rev(0) - expt_grid_rev(30), units::nm));

  BOOST_CHECK_MATRIX_CLOSE(expt_grid_rev, padded_sd.data());
  BOOST_CHECK_MATRIX_CLOSE(expt_jac, padded_fwd.data_ad().jacobian());
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(with_units_and_comparison)
{
  Array<double, 1> w(3);
  w = 1.0, 2.0, 3.0;
  ArrayWithUnit<double, 1> wu(w, units::micron);
  SpectralDomain a(wu);
  BOOST_CHECK_EQUAL(a.size(), 3);
  BOOST_CHECK_EQUAL(a.rows(), 3);
  Array<int, 1> si(3);
  si = 0, 1, 2;
  SpectralDomain b(wu, si);
  BOOST_CHECK_EQUAL(b.size(), 3);
  BOOST_CHECK(a == SpectralDomain(w, units::micron));
  BOOST_CHECK(!(a != SpectralDomain(w, units::micron)));
  Array<double, 1> w2(w.copy());
  w2(1) = 2.5;
  BOOST_CHECK(a != SpectralDomain(w2, units::micron));
  BOOST_CHECK(a != SpectralDomain(w, units::nm));
  Array<int, 1> si_bad(2);
  si_bad = 0, 1;
  BOOST_CHECK_THROW(SpectralDomain(wu, si_bad), Exception);
  ArrayWithUnit<double, 1> bad_units(w, units::K);
  BOOST_CHECK_THROW(SpectralDomain a2(bad_units), Exception);
  BOOST_CHECK_THROW(SpectralDomain a3(bad_units, si), Exception);
}

// Origin: plan FT9 step 4f, bug list rows 144 and 154
BOOST_AUTO_TEST_CASE(padding_too_few_points)
{
  // Padding continues the spacing at both ends, which needs 2 points
  Array<double, 1> w0(0), w1(1);
  w1 = 1.0;
  SpectralDomain d0(w0, units::micron), d1(w1, units::micron);
  CHECK_THROW_EXCEPTION_CONTAINS(
      d0.add_padding(DoubleWithUnit(1, units::micron)),
      "SpectralDomain with 0 points can not be padded");
  CHECK_THROW_EXCEPTION_CONTAINS(
      d1.add_padding(DoubleWithUnit(1, units::micron)),
      "SpectralDomain with 1 points can not be padded");
  // Different sizes compare unequal
  BOOST_CHECK(d0 != d1);
  BOOST_CHECK(!(d1 == d0));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  // Wavelength or wavenumber, in each of the constructors
  Array<double, 1> d(3);
  d = 1.0, 2.0, 3.0;
  Array<int, 1> si3(3), si2(2);
  si3 = 0, 1, 2;
  si2 = 0, 1;
  Unit bad("kg");
  const char* units_msg =
      "The units passed to SpectralDomain must be Length or Length^-1.";
  CHECK_THROW_EXCEPTION_CONTAINS(SpectralDomain(ArrayAd<double, 1>(d), bad),
                                 units_msg);
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(ArrayAd<double, 1>(d), si3, bad), units_msg);
  CHECK_THROW_EXCEPTION_CONTAINS(SpectralDomain(d, bad), units_msg);
  CHECK_THROW_EXCEPTION_CONTAINS(SpectralDomain(d, si3, bad), units_msg);
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(ArrayWithUnit<double, 1>(d, bad)), units_msg);
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(ArrayWithUnit<double, 1>(d, bad), si3), units_msg);
  // The sample index has an entry for each point
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(ArrayAd<double, 1>(d), si2, units::micron),
      "Data and Sindex must be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(SpectralDomain(d, si2, units::micron),
                                 "Data and Sindex must be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(ArrayWithUnit<double, 1>(d, units::micron), si2),
      "Data and Sindex must be the same size");
  // The conversion has to be to units of the same kind
  SpectralDomain sd(d, units::micron);
  CHECK_THROW_EXCEPTION_CONTAINS(
      sd.wavenumber(units::micron),
      "Supplied units: micron are not commensurate with target units: cm^-1");
  CHECK_THROW_EXCEPTION_CONTAINS(
      sd.wavelength(units::inv_cm),
      "Supplied units: cm^-1 are not commensurate with target units: micron");
}

// Origin: review pass 1, S22. The end with the smaller spacing was extended
// by less than the padding.
BOOST_AUTO_TEST_CASE(padding_uneven_grid)
{
  Array<double, 1> g(4);
  g = 1.0, 1.1, 1.3, 1.7;
  for(bool decreasing : {false, true}) {
    Array<double, 1> gg(decreasing ? g.reverse(firstDim).copy() : g.copy());
    SpectralDomain sd(gg, units::nm);
    SpectralDomain p = sd.add_padding(DoubleWithUnit(1.05, units::nm));
    BOOST_CHECK(min(p.data()) <= 1.0 - 1.05);
    BOOST_CHECK(max(p.data()) >= 1.7 + 1.05);
    // 11 points of 0.1 at one end and 3 of 0.4 at the other
    BOOST_CHECK_EQUAL(p.data().rows(), 4 + 11 + 3);
    const int start = (decreasing ? 3 : 11);
    for(int i = 0; i < p.data().rows(); ++i)
      if(i >= start && i < start + 4) {
        BOOST_CHECK_EQUAL(p.sample_index()(i), i - start);
        BOOST_CHECK_EQUAL(p.data()(i), gg(i - start));
      } else
        BOOST_CHECK_EQUAL(p.sample_index()(i), -1);
  }
}

// Origin: review pass 1, S22. Both ended the process in a debug build.
BOOST_AUTO_TEST_CASE(padding_bad_input)
{
  Array<double, 1> g(3), g2(3);
  g = 1, 2, 3;
  g2 = 1, 1, 2;
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(g, units::nm).add_padding(DoubleWithUnit(-1, units::nm)),
      "can not be padded by -1");
  CHECK_THROW_EXCEPTION_CONTAINS(
      SpectralDomain(g2, units::nm).add_padding(DoubleWithUnit(1, units::nm)),
      "two points at an end of it are the same");
  BOOST_CHECK_EQUAL(SpectralDomain(g, units::nm)
                        .add_padding(DoubleWithUnit(0, units::nm))
                        .data()
                        .rows(),
                    3);
}

BOOST_AUTO_TEST_SUITE_END()

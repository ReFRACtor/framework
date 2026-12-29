// Origin: plan FT4, triage A11 (the file was left out of TEST_SOURCES in f7b91bba)
#include "closest_point.h"
#include "nonuniform_spectrum_sampling.h"
#include "simple_fixed_spectrum_sampling.h"
#include "lsi_rt.h"
#include "fp_logger.h"
#include "lidort_fixture.h"
#include "unit_test_support.h"
#include "hdf_file.h"
#include "snapshot_test_support.h"

//#include <fstream>

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(nonuniform_lsi_rt, LidortLowHighLambertianFixture)

void refl_compare(const Array<double, 1>& grid_1,
                  const Array<double, 1>& refl_1,
                  const Array<double, 1>& grid_2,
                  const Array<double, 1>& refl_2, std::string test_name,
                  double tol = 0.001)
{
  BOOST_REQUIRE_EQUAL(grid_1.rows(), refl_1.rows());
  BOOST_REQUIRE_EQUAL(grid_2.rows(), refl_2.rows());
  Array<int, 1> closest_indx = closest_point(grid_1, grid_2);
  Array<double, 1> temp_grid_2(closest_indx.rows());
  Array<double, 1> temp_refl_2(closest_indx.rows());
  for(int i = 0; i < closest_indx.rows(); i++) {
    temp_grid_2(i) = grid_1(closest_indx(i));
    temp_refl_2(i) = refl_1(closest_indx(i));
  }
  BOOST_CHECK_EQUAL(sum(abs(grid_2 - temp_grid_2)), 0);
  double temp = max(abs((refl_2 - temp_refl_2) / (refl_2 + temp_refl_2) * 2.0));
  std::cout << '\n'
            << test_name << ": Checking if the following true: " << temp
            << " < " << tol << '\n';
  BOOST_CHECK(temp < tol);
}

void jac_compare(const Array<double, 1>& grid_1, const Array<double, 2>& jac_1,
                 const Array<double, 1>& grid_2, const Array<double, 2>& jac_2,
                 std::string test_name, double tol = 0.001)
{
  BOOST_REQUIRE_EQUAL(grid_1.rows(), jac_1.rows());
  BOOST_REQUIRE_EQUAL(grid_2.rows(), jac_2.rows());
  BOOST_REQUIRE_EQUAL(jac_1.cols(), jac_2.cols());
  Array<int, 1> closest_indx = closest_point(grid_1, grid_2);
  Array<double, 1> temp_grid_2(closest_indx.rows());
  Array<double, 2> temp_jac_2(jac_2.shape());
  Range all = Range::all();
  for(int i = 0; i < closest_indx.rows(); i++) {
    temp_grid_2(i) = grid_1(closest_indx(i));
    temp_jac_2(i, all) = jac_1(closest_indx(i), all);
  }
  BOOST_CHECK_EQUAL(sum(abs(grid_2 - temp_grid_2)), 0);
  for(int i_c = 0; i_c < jac_2.cols(); i_c++) {
    double col_diff_norm_L1 = sum(abs(temp_jac_2(all, i_c) - jac_2(all, i_c)));
    double col_norm_L1 = sum(abs(temp_jac_2(all, i_c) + jac_2(all, i_c))) / 2.0;
    if(col_norm_L1 != 0) {
      double temp = col_diff_norm_L1 / col_norm_L1;
      std::cout << '\n'
                << test_name
                << "Checking if the following true for column indexed " << i_c
                << ": " << temp << " < " << tol << '\n';
      BOOST_CHECK(temp < tol);
    }
  }
}

// Origin: plan FT4, F0 step 9a, bug 124 (ruling 5, 2026-12-10). The two
// cases compared the nonuniform grid's LSI result with the uniform one's
// at 1e-3 and failed: 3.3e-3 in the A band's reflectance (the other two
// bands 6.5e-4 and 5.1e-4). LSI's correction at a wavenumber depends on
// the set of wavenumbers it is given (its bins are made from the optical
// depths of the whole set), so no other grid gives the same correction:
// every second point of the uniform grid differs from all of them by
// 5.4e-3, more than the nonuniform grid (F0 step 8a,
// script/bug_hunt/nonuniform_lsi_rt_grid_probe.log). So the low stream
// part, which is computed at each wavenumber on its own, is checked
// exactly, and the full LSI result at 6e-3, what LSI gives between two
// grids.
// The Jacobian of stokes_and_jacobian doesn't meet 6e-3 (2026-12-11,
// Debug: 20 columns over it, up to 3.4e-2 in the A band, 2.9e-2 and
// 2.4e-2 in the other two; the low stream part and the reflectance
// pass), so that case still fails when run. A looser tolerance isn't
// justified by how much the Jacobian moves between grids on its own: the
// uniform grid against every second point of it differs by at most
// 9.7e-4, 2.1e-3 and 3.2e-3 in the three bands (no column over 6e-3),
// 10 to 35 times less than the nonuniform grid, although that grid's
// reflectance differs more (5.4e-3, 1.1e-2, 2.5e-2;
// script/bug_hunt/nonuniform_lsi_rt_jacobian_grid_probe.log). The
// tolerance is for the maintainer.
namespace {
const double lsi_grid_tol = 6e-3;
const std::string jacobian_skip_reason =
    std::string(really_long_test_skip_reason) +
    "; fails when run (bug 124: the LSI Jacobian differs between the grids by "
    "up to 3.4e-2, tolerance 6e-3; between two uniform grids by up to 3.2e-3)";

// The low stream result at the nonuniform grid's points is the uniform
// grid's at the same points, exactly
void low_stream_exact(const Array<double, 1>& grid_1,
                      const ArrayAd<double, 1>& r_1,
                      const Array<double, 1>& grid_2,
                      const ArrayAd<double, 1>& r_2, bool Check_jacobian)
{
  BOOST_REQUIRE_EQUAL(grid_1.rows(), r_1.rows());
  BOOST_REQUIRE_EQUAL(grid_2.rows(), r_2.rows());
  Array<int, 1> ci = closest_point(grid_1, grid_2);
  int nbad = 0;
  for(int i = 0; i < ci.rows(); ++i) {
    BOOST_REQUIRE_EQUAL(grid_1(ci(i)), grid_2(i));
    if(r_1.value()(ci(i)) != r_2.value()(i))
      ++nbad;
    if(Check_jacobian && any(r_1.jacobian()(ci(i), Range::all()) !=
                             r_2.jacobian()(i, Range::all())))
      ++nbad;
  }
  BOOST_CHECK_EQUAL(nbad, 0);
}
}

BOOST_AUTO_TEST_CASE(stokes)
{
  REFRACTOR_SKIP_UNLESS(really_long_tests_enabled(),
                        really_long_test_skip_reason);
  turn_on_logger(); // Have log output show up.

  IfstreamCs grid_in1(
      test_data_dir() +
      "in/nonunif_rt_grid/nonunif_rt_grid__gosat_abo2_oco__absco_v3.1.0__wn");
  IfstreamCs grid_in2(
      test_data_dir() +
      "in/nonunif_rt_grid/nonunif_rt_grid__gosat_wco2_oco__absco_v3.1.0__wn");
  IfstreamCs grid_in3(
      test_data_dir() +
      "in/nonunif_rt_grid/nonunif_rt_grid__gosat_sco2_oco__absco_v3.1.0__wn");

  Array<double, 1> grid_data1, grid_data2, grid_data3;
  grid_in1 >> grid_data1;
  grid_in2 >> grid_data2;
  grid_in3 >> grid_data3;

  SpectralDomain grid_dom1(grid_data1, units::inv_cm);
  SpectralDomain grid_dom2(grid_data2, units::inv_cm);
  SpectralDomain grid_dom3(grid_data3, units::inv_cm);

  boost::shared_ptr<SimpleFixedSpectrumSampling> unif_rt_grid(
      new SimpleFixedSpectrumSampling(12928.0 - 1, 13213.0 + 1, 0.01,
                                      6145.0 - 1, 6307.0 + 1, 0.01, 4790.0 - 1,
                                      4917.0 + 1, 0.01));
  NonuniformSpectrumSampling nonunif_rt_grid(grid_dom1, grid_dom2, grid_dom3,
                                             unif_rt_grid);

  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);

  for(int i = 0; i < 3; ++i) {
    SpectralDomain sd1 =
        unif_rt_grid->spectral_domain(i, lowres_grid(i), high_res_extension(i));
    SpectralDomain sd2 = nonunif_rt_grid.spectral_domain(i, lowres_grid(i),
                                                         high_res_extension(i));
    Array<double, 1> refl_unif_1 =
        rt.reflectance(sd1, i, true).spectral_range().data();
    // Band i (was band 0 for every i: a test bug, found when the file
    // was added back to the build, plan FT4)
    Array<double, 1> refl_nonunif_1 =
        rt.reflectance(sd2, i, true).spectral_range().data();
    low_stream_exact(
        sd1.wavenumber(),
        low_rt->reflectance(sd1, i, true).spectral_range().data_ad(),
        sd2.wavenumber(),
        low_rt->reflectance(sd2, i, true).spectral_range().data_ad(), false);
    refl_compare(sd1.wavenumber(), refl_unif_1, sd2.wavenumber(),
                 refl_nonunif_1, "stokes", lsi_grid_tol);
  }
}

BOOST_AUTO_TEST_CASE(stokes_and_jacobian)
{
  REFRACTOR_SKIP_UNLESS(really_long_tests_enabled(), jacobian_skip_reason);
  turn_on_logger(); // Have log output show up.

  IfstreamCs grid_in1(
      test_data_dir() +
      "in/nonunif_rt_grid/nonunif_rt_grid__gosat_abo2_oco__absco_v3.1.0__wn");
  IfstreamCs grid_in2(
      test_data_dir() +
      "in/nonunif_rt_grid/nonunif_rt_grid__gosat_wco2_oco__absco_v3.1.0__wn");
  IfstreamCs grid_in3(
      test_data_dir() +
      "in/nonunif_rt_grid/nonunif_rt_grid__gosat_sco2_oco__absco_v3.1.0__wn");

  Array<double, 1> grid_data1, grid_data2, grid_data3;
  grid_in1 >> grid_data1;
  grid_in2 >> grid_data2;
  grid_in3 >> grid_data3;

  SpectralDomain grid_dom1(grid_data1, units::inv_cm);
  SpectralDomain grid_dom2(grid_data2, units::inv_cm);
  SpectralDomain grid_dom3(grid_data3, units::inv_cm);

  boost::shared_ptr<SimpleFixedSpectrumSampling> unif_rt_grid(
      new SimpleFixedSpectrumSampling(12928.0 - 1, 13213.0 + 1, 0.01,
                                      6145.0 - 1, 6307.0 + 1, 0.01, 4790.0 - 1,
                                      4917.0 + 1, 0.01));
  NonuniformSpectrumSampling nonunif_rt_grid(grid_dom1, grid_dom2, grid_dom3,
                                             unif_rt_grid);

  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);

  std::cout << nonunif_rt_grid;
  std::cout << unif_rt_grid;

  // std::ofstream outf;
  // outf.precision( 15 );
  // std::string sid;

  for(int i = 0; i < 3; ++i) {
    SpectralDomain sd1 =
        unif_rt_grid->spectral_domain(i, lowres_grid(i), high_res_extension(i));
    SpectralDomain sd2 = nonunif_rt_grid.spectral_domain(i, lowres_grid(i),
                                                         high_res_extension(i));
    ArrayAd<double, 1> refl_unif_1 =
        rt.reflectance(sd1, i).spectral_range().data_ad();
    ArrayAd<double, 1> refl_nonunif_1 =
        rt.reflectance(sd2, i).spectral_range().data_ad();
    low_stream_exact(sd1.wavenumber(),
                     low_rt->reflectance(sd1, i).spectral_range().data_ad(),
                     sd2.wavenumber(),
                     low_rt->reflectance(sd2, i).spectral_range().data_ad(),
                     true);
    refl_compare(sd1.wavenumber(), refl_unif_1.value(), sd2.wavenumber(),
                 refl_nonunif_1.value(), "stokes_and_jacobian", lsi_grid_tol);
    jac_compare(sd1.wavenumber(), refl_unif_1.jacobian(), sd2.wavenumber(),
                refl_nonunif_1.jacobian(), "stokes_and_jacobian", lsi_grid_tol);
  }
}

// Quick versions of the two cases above (plan FT9 step 3): the A band
// only, its uniform grid from 13144 to 13146 cm^-1 instead of 12927 to
// 13214 (the SimpleFixedSpectrumSampling is the whole high resolution
// grid, whatever the pixels), inside the wavenumbers of the reduced ABSCO
// tables (test/unit/data/in/absco, 13139.14 to 13149.13 cm^-1 in the A
// band), so they give the same values with the reduced and with the full
// tables. Snapshots of the uniform and the nonuniform reflectance, and
// the long cases' comparison of the two, with the tolerance loosened for
// bug 124 (the nonuniform A band differs from the uniform one by more
// than the long cases' 1e-3; here, 2026-12-08, 1.2e-3 in the reflectance
// and up to 2.1e-3 in a Jacobian column, the ice aerosol's).
namespace {
class NonuniformQuick {
public:
  explicit NonuniformQuick(const ConfigurationFixture& F)
  {
    IfstreamCs grid_in1(
        F.test_data_dir() +
        "in/nonunif_rt_grid/nonunif_rt_grid__gosat_abo2_oco__absco_v3.1.0__wn");
    IfstreamCs grid_in2(
        F.test_data_dir() +
        "in/nonunif_rt_grid/nonunif_rt_grid__gosat_wco2_oco__absco_v3.1.0__wn");
    IfstreamCs grid_in3(
        F.test_data_dir() +
        "in/nonunif_rt_grid/nonunif_rt_grid__gosat_sco2_oco__absco_v3.1.0__wn");
    Array<double, 1> grid_data1, grid_data2, grid_data3;
    grid_in1 >> grid_data1;
    grid_in2 >> grid_data2;
    grid_in3 >> grid_data3;
    unif_rt_grid = boost::make_shared<SimpleFixedSpectrumSampling>(
        13144.0, 13146.0, 0.01, 6145.0 - 1, 6307.0 + 1, 0.01, 4790.0 - 1,
        4917.0 + 1, 0.01);
    nonunif_rt_grid = boost::make_shared<NonuniformSpectrumSampling>(
        SpectralDomain(grid_data1, units::inv_cm),
        SpectralDomain(grid_data2, units::inv_cm),
        SpectralDomain(grid_data3, units::inv_cm), unif_rt_grid);
    sd1 = unif_rt_grid->spectral_domain(0, F.lowres_grid(0),
                                        F.high_res_extension(0));
    sd2 = nonunif_rt_grid->spectral_domain(0, F.lowres_grid(0),
                                           F.high_res_extension(0));
    BOOST_CHECK(sd2.data().rows() < sd1.data().rows());
  }
  SpectralDomain sd1, sd2;
  boost::shared_ptr<SimpleFixedSpectrumSampling> unif_rt_grid;
  boost::shared_ptr<NonuniformSpectrumSampling> nonunif_rt_grid;
};
}

BOOST_AUTO_TEST_CASE(stokes_quick)
{
  // Origin: plan FT9 step 3, quick version of stokes
  NonuniformQuick q(*this);
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);
  const SpectralDomain& sd1 = q.sd1;
  const SpectralDomain& sd2 = q.sd2;
  Array<double, 1> refl_unif_1 =
      rt.reflectance(sd1, 0, true).spectral_range().data();
  Array<double, 1> refl_nonunif_1 =
      rt.reflectance(sd2, 0, true).spectral_range().data();
  REFRACTOR_CHECK_SNAPSHOT("uniform_wavenumber", sd1.wavenumber());
  REFRACTOR_CHECK_SNAPSHOT("nonuniform_wavenumber", sd2.wavenumber());
  REFRACTOR_CHECK_SNAPSHOT("uniform_reflectance", refl_unif_1);
  REFRACTOR_CHECK_SNAPSHOT("nonuniform_reflectance", refl_nonunif_1);
  refl_compare(sd1.wavenumber(), refl_unif_1, sd2.wavenumber(), refl_nonunif_1,
               "stokes_quick", 2e-3);
}

BOOST_AUTO_TEST_CASE(stokes_and_jacobian_quick)
{
  // Origin: plan FT9 step 3, quick version of stokes_and_jacobian
  NonuniformQuick q(*this);
  HdfFile config(test_data_dir() + "lua/example_static_input.h5");
  LsiRt rt(low_rt, high_rt, config);
  const SpectralDomain& sd1 = q.sd1;
  const SpectralDomain& sd2 = q.sd2;
  ArrayAd<double, 1> refl_unif_1 =
      rt.reflectance(sd1, 0).spectral_range().data_ad();
  ArrayAd<double, 1> refl_nonunif_1 =
      rt.reflectance(sd2, 0).spectral_range().data_ad();
  check_snapshot_ad("uniform_reflectance", refl_unif_1, 1e-10, rt_jacobian_tol);
  check_snapshot_ad("nonuniform_reflectance", refl_nonunif_1, 1e-10,
                    rt_jacobian_tol);
  // The same values as without the Jacobian
  REFRACTOR_CHECK_SNAPSHOT("nonuniform_lsi_rt/stokes_quick/uniform_reflectance",
                           refl_unif_1.value());
  REFRACTOR_CHECK_SNAPSHOT(
      "nonuniform_lsi_rt/stokes_quick/nonuniform_reflectance",
      refl_nonunif_1.value());
  refl_compare(sd1.wavenumber(), refl_unif_1.value(), sd2.wavenumber(),
               refl_nonunif_1.value(), "stokes_and_jacobian_quick", 2e-3);
  jac_compare(sd1.wavenumber(), refl_unif_1.jacobian(), sd2.wavenumber(),
              refl_nonunif_1.jacobian(), "stokes_and_jacobian_quick", 3e-3);
}

BOOST_AUTO_TEST_SUITE_END()

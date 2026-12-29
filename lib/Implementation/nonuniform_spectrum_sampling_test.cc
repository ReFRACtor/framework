#include "nonuniform_spectrum_sampling.h"
#include "simple_fixed_spectrum_sampling.h"
#include "unit_test_support.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(nonuniform_spectrum_sampling, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic_test)
{
  IfstreamCs grid_in1(test_data_dir() +
                      "in/nonunif_rt_grid/nonunif_rt_grid_abo2");
  IfstreamCs grid_in2(test_data_dir() +
                      "in/nonunif_rt_grid/nonunif_rt_grid_wco2");
  IfstreamCs grid_in3(test_data_dir() +
                      "in/nonunif_rt_grid/nonunif_rt_grid_sco2");

  IfstreamCs grid_in3_sorted(test_data_dir() +
                             "in/nonunif_rt_grid/nonunif_rt_grid_sco2_sorted");

  Array<double, 1> grid_data1, grid_data2, grid_data3, grid_data3_sorted;
  grid_in1 >> grid_data1;
  grid_in2 >> grid_data2;
  grid_in3 >> grid_data3;
  grid_in3_sorted >> grid_data3_sorted;

  SpectralDomain grid_dom1(grid_data1, units::inv_cm);
  SpectralDomain grid_dom2(grid_data2, units::inv_cm);
  SpectralDomain grid_dom3(grid_data3, units::inv_cm);
  SpectralDomain grid_dom3_sorted(grid_data3_sorted, units::inv_cm);

  boost::shared_ptr<SpectrumSampling> interpolated_spec(
      new SimpleFixedSpectrumSampling(31.8, 34.5, 0.05, 1.5, 10.5, 0.05, 21.7,
                                      26.3, 0.05));
  boost::shared_ptr<SpectrumSampling> interpolated_spec1(
      new SimpleFixedSpectrumSampling(31.8, 34.5, 0.05));
  boost::shared_ptr<SpectrumSampling> interpolated_spec2(
      new SimpleFixedSpectrumSampling(1.5, 10.5, 0.05));
  boost::shared_ptr<SpectrumSampling> interpolated_spec3(
      new SimpleFixedSpectrumSampling(21.7, 26.3, 0.05));
  NonuniformSpectrumSampling nonunif_rt_grid(grid_dom1, grid_dom2, grid_dom3,
                                             interpolated_spec);
  NonuniformSpectrumSampling nonunif_rt_grid_1(grid_dom1, interpolated_spec1);
  NonuniformSpectrumSampling nonunif_rt_grid_2(grid_dom2, interpolated_spec2);
  NonuniformSpectrumSampling nonunif_rt_grid_3_srtd(grid_dom3_sorted,
                                                    interpolated_spec3);

  if(false) { // Can turn on debugging messages if desired.
    std::cout << nonunif_rt_grid << "\n"
              << nonunif_rt_grid_1 << "\n"
              << nonunif_rt_grid_2 << "\n"
              << nonunif_rt_grid_3_srtd << "\n";
  }

  SpectralDomain dummy; // Not used by SimpleFixedSpectrumSampling
  DoubleWithUnit dummy2;
  BOOST_CHECK_EQUAL(
      nonunif_rt_grid.spectral_domain(0, dummy, dummy2).wavenumber().size(), 7);
  BOOST_CHECK_EQUAL(
      nonunif_rt_grid.spectral_domain(1, dummy, dummy2).wavenumber().size(),
      10);
  BOOST_CHECK_EQUAL(
      nonunif_rt_grid.spectral_domain(2, dummy, dummy2).wavenumber().size(), 9);

  BOOST_CHECK_EQUAL(
      nonunif_rt_grid_1.spectral_domain(0, dummy, dummy2).wavenumber().size(),
      7);
  BOOST_CHECK_EQUAL(
      nonunif_rt_grid_2.spectral_domain(0, dummy, dummy2).wavenumber().size(),
      10);
  BOOST_CHECK_EQUAL(nonunif_rt_grid_3_srtd.spectral_domain(0, dummy, dummy2)
                        .wavenumber()
                        .size(),
                    9);

  BOOST_CHECK_EQUAL(
      sum(abs(nonunif_rt_grid.spectral_domain(2, dummy, dummy2).wavenumber() -
              nonunif_rt_grid_3_srtd.spectral_domain(0, dummy, dummy2)
                  .wavenumber())),
      0.0);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(subobjects)
{
  Array<double, 1> g(3);
  g = 10.0, 11.0, 12.0;
  SpectralDomain dom(g, units::inv_cm);
  boost::shared_ptr<SpectrumSampling> interpolated_spec(
      new SimpleFixedSpectrumSampling(31.8, 34.5, 0.05));
  NonuniformSpectrumSampling s(dom, interpolated_spec);
  std::vector<boost::shared_ptr<GenericObject>> sub = s.subobject_list();
  BOOST_CHECK_EQUAL(static_cast<int>(sub.size()), 1);
  BOOST_CHECK(sub[0] == interpolated_spec);
}

// The copy Blitz makes of a reversed array is reversed too, so sorting it
// from its first element ran outside of it
// Origin: F1 step 5, bug 234
BOOST_AUTO_TEST_CASE(reversed_grid)
{
  Array<double, 1> g(5);
  g = 14.0, 10.0, 12.0, 11.0, 13.0;
  Array<double, 1> r(g.reverse(firstDim));
  boost::shared_ptr<SpectrumSampling> interpolated_spec(
      new SimpleFixedSpectrumSampling(9.0, 15.0, 0.05));
  NonuniformSpectrumSampling s(SpectralDomain(r, units::inv_cm),
                               interpolated_spec);
  NonuniformSpectrumSampling s2(SpectralDomain(g, units::inv_cm),
                                interpolated_spec);
  BOOST_CHECK_EQUAL(s.print_to_string(), s2.print_to_string());
  SpectralDomain dummy;
  DoubleWithUnit dummy2;
  BOOST_CHECK_MATRIX_CLOSE(s.spectral_domain(0, dummy, dummy2).data(),
                           s2.spectral_domain(0, dummy, dummy2).data());
}

// A grid point above the last point of the interpolated grid went one past
// the end of a map. It takes the last point.
// Origin: review pass 1, I24
BOOST_AUTO_TEST_CASE(point_above_the_grid)
{
  Array<double, 1> g(2), expect(2);
  g = 1.02, 7.0;
  expect = 1.0, 2.0;
  NonuniformSpectrumSampling s(
      SpectralDomain(g, units::inv_cm),
      boost::make_shared<SimpleFixedSpectrumSampling>(1.0, 2.0, 0.1));
  BOOST_CHECK_MATRIX_CLOSE(
      s.spectral_domain(0, SpectralDomain(), DoubleWithUnit()).data(), expect);
}

BOOST_AUTO_TEST_SUITE_END()

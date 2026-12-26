#include "forward_model_spectral_grid.h"
#include "unit_test_support.h"
#include "spectral_window_range.h"
#include "serialized_configuration_fixture.h"
#include <fstream>

#include "nonuniform_spectrum_sampling.h"
#include "simple_fixed_spectrum_sampling.h"

#define OUTPUT_EXPECTED false

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(forward_model_spectral_grid,
                         LambertianConfigurationFixture)

// Use to print out expected values
void print_grid(std::ostream& out, std::vector<SpectralDomain>& grid)
{
  out << std::setprecision(20);
  for(int spec_idx = 0; spec_idx < static_cast<int>(grid.size()); spec_idx++) {
    out << "# Spectrometer: " << spec_idx << '\n'
        << grid[static_cast<std::size_t>(spec_idx)].data() << '\n';
  }
}

void print_pixel_list(std::ostream& out, std::vector<std::vector<int>>& plist)
{
  for(int spec_idx = 0; spec_idx < static_cast<int>(plist.size()); spec_idx++) {
    out << "# Spectrometer: " << spec_idx << '\n'
        << plist[static_cast<std::size_t>(spec_idx)].size() << '\n';
    for(int pix : plist[static_cast<std::size_t>(spec_idx)]) {
      out << pix << " ";
    }
    out << '\n';
  }
}

void check_expected_grid(std::string filename,
                         std::vector<SpectralDomain>& calc_grids)
{
  IfstreamCs expected_inputs(filename);

  for(const auto& calc_grid : calc_grids) {
    blitz::Array<double, 1> expt_grid;
    expected_inputs >> expt_grid;

    BOOST_CHECK_MATRIX_CLOSE(expt_grid, calc_grid.data());
  }
}

void check_expected_pixel_list(std::string filename,
                               std::vector<std::vector<int>>& calc_lists)
{
  IfstreamCs expected_inputs(filename);

  for(auto& calc_list : calc_lists) {
    int num_pix;
    expected_inputs >> num_pix;

    std::vector<int> plist;
    for(int pix = 0; pix < num_pix; pix++) {
      int pix_value;
      expected_inputs >> pix_value;

      BOOST_CHECK_EQUAL(pix_value, calc_list[static_cast<std::size_t>(pix)]);
    }
  }
}

BOOST_AUTO_TEST_CASE(low_resolution_grid)
{
  std::string expected_file =
      test_data_dir() +
      "expected/forward_model_spectral_grid/low_resolution_grid";

  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              config_spectrum_sampling);

  std::vector<SpectralDomain> lgrid_calc;
  lgrid_calc.reserve(static_cast<std::size_t>(fg.number_spectrometer()));
  for(int spec_idx = 0; spec_idx < fg.number_spectrometer(); spec_idx++) {
    lgrid_calc.emplace_back(fg.low_resolution_grid(spec_idx).data());
  }

  check_expected_grid(expected_file, lgrid_calc);

  if(OUTPUT_EXPECTED) {
    std::ofstream save(expected_file.c_str());
    print_grid(save, lgrid_calc);
  }
}

BOOST_AUTO_TEST_CASE(high_resolution_grid)
{
  std::string expected_file =
      test_data_dir() +
      "expected/forward_model_spectral_grid/high_resolution_grid";

  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              config_spectrum_sampling);

  std::vector<SpectralDomain> hgrid_calc;
  hgrid_calc.reserve(static_cast<std::size_t>(fg.number_spectrometer()));
  for(int spec_idx = 0; spec_idx < fg.number_spectrometer(); spec_idx++) {
    hgrid_calc.emplace_back(fg.high_resolution_grid(spec_idx).data());
  }
  check_expected_grid(expected_file, hgrid_calc);

  if(OUTPUT_EXPECTED) {
    std::ofstream save(expected_file.c_str());
    print_grid(save, hgrid_calc);
  }
}

BOOST_AUTO_TEST_CASE(high_resolution_interpolated_grid)
{
  std::string expected_file =
      test_data_dir() +
      "expected/forward_model_spectral_grid/high_resolution_interpolated_grid";

  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              config_spectrum_sampling);

  std::vector<SpectralDomain> hgrid_interp_calc;
  hgrid_interp_calc.reserve(static_cast<std::size_t>(fg.number_spectrometer()));
  for(int spec_idx = 0; spec_idx < fg.number_spectrometer(); spec_idx++) {
    hgrid_interp_calc.emplace_back(
        fg.high_resolution_interpolated_grid(spec_idx).data());
  }

  check_expected_grid(expected_file, hgrid_interp_calc);

  if(OUTPUT_EXPECTED) {
    std::ofstream save(expected_file.c_str());
    print_grid(save, hgrid_interp_calc);
  }
}

BOOST_AUTO_TEST_CASE(pixel_grid)
{
  std::string expected_file =
      test_data_dir() + "expected/forward_model_spectral_grid/pixel_grid";

  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              config_spectrum_sampling);

  std::vector<std::vector<int>> plist_expt;
  plist_expt.reserve(static_cast<std::size_t>(fg.number_spectrometer()));
  for(int spec_idx = 0; spec_idx < fg.number_spectrometer(); spec_idx++) {
    plist_expt.push_back(fg.pixel_list(spec_idx));
  }

  check_expected_pixel_list(expected_file, plist_expt);

  if(OUTPUT_EXPECTED) {
    std::ofstream save(expected_file.c_str());
    print_pixel_list(save, plist_expt);
  }
}

BOOST_AUTO_TEST_CASE(interpolate_spectrum)
{
  std::string expected_file =
      test_data_dir() +
      "expected/forward_model_spectral_grid/interpolate_spectrum";

  std::ofstream save;
  IfstreamCs expected_inputs(expected_file);
  if(OUTPUT_EXPECTED) {
    save.open(expected_file.c_str());
  }

  // Use non uniform sampling so that interpolated_spectrum will actually do something other than
  // return the high res spectrum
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

  boost::shared_ptr<SpectrumSampling> interpolated_spec(
      new SimpleFixedSpectrumSampling(12963.0, 13171.0, 0.05, 6182, 6256.0,
                                      0.05, 4809.0, 4882.0, 0.05));

  boost::shared_ptr<SpectrumSampling> non_uni_spec_samp(
      new NonuniformSpectrumSampling(grid_dom1, grid_dom2, grid_dom3,
                                     interpolated_spec));

  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              non_uni_spec_samp);

  for(int spec_idx = 0; spec_idx < fg.number_spectrometer(); spec_idx++) {
    SpectralDomain lgrid(fg.low_resolution_grid(spec_idx)
                             .convert_wave(units::inv_cm)
                             .reverse(firstDim),
                         units::inv_cm);

    // Create a new grid of some arbitrary size with the end points of the low resolution grid
    Array<double, 1> new_grid(1000);
    Array<double, 1> grid_data(new_grid.rows());

    double delta = (lgrid.data()(lgrid.data().rows() - 1) - lgrid.data()(0)) /
                   new_grid.rows();
    for(int gidx = 0; gidx < new_grid.rows(); gidx++) {
      new_grid(gidx) = lgrid.data()(0) + delta * gidx;
      grid_data(gidx) = gidx;
    }

    SpectralDomain spec_dom(new_grid, units::inv_cm);
    SpectralRange spec_range(grid_data, Unit("W / cm^2 / sr / cm^-1"));

    Spectrum spec_in(spec_dom, spec_range);

    Spectrum spec_out = fg.interpolate_spectrum(spec_in, spec_idx);

    if(OUTPUT_EXPECTED) {
      save << std::setprecision(20);
      save << "# Spectrometer: " << spec_idx << ", SpectralDomain" << '\n';
      save << spec_out.spectral_domain().data() << '\n';
      save << "# Spectrometer: " << spec_idx << ", SpectralRange" << '\n';
      save << spec_out.spectral_range().data() << '\n';
    } else {
      Array<double, 1> expected_spec_domain, expected_spec_range;
      expected_inputs >> expected_spec_domain >> expected_spec_range;

      BOOST_CHECK_MATRIX_CLOSE(expected_spec_domain,
                               spec_out.spectral_domain().data());
      BOOST_CHECK_MATRIX_CLOSE(expected_spec_range,
                               spec_out.spectral_range().data());
    }
  }
}

// Origin: plan FT4, DR4 (design review 2026-12-07). A band with no
// sample in the window: the grids are empty, in the unit of the band's
// pixel grid (it was cm^-1 whatever the instrument's).
BOOST_AUTO_TEST_CASE(empty_band_unit)
{
  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3, 1, 2);
  // A band only: the other two windows empty.
  swind.value = 13000.0, 13003.0, 0, 0, 0, 0;
  boost::shared_ptr<SpectralWindow> swin =
      boost::make_shared<SpectralWindowRange>(swind);
  ForwardModelSpectralGrid fg(config_instrument, swin,
                              config_spectrum_sampling);
  Unit inst_unit = config_instrument->pixel_spectral_domain(1).units();
  // The fixture's instrument works in micron, so the check means something
  BOOST_REQUIRE(inst_unit == units::micron);
  BOOST_CHECK(fg.low_resolution_grid(0).data().rows() > 0);
  BOOST_CHECK(fg.low_resolution_grid(0).units() ==
              config_instrument->pixel_spectral_domain(0).units());
  SpectralDomain empty = fg.low_resolution_grid(1);
  BOOST_CHECK_EQUAL(empty.data().rows(), 0);
  BOOST_CHECK_MESSAGE(empty.units() == inst_unit,
                      "empty band's domain is in " << empty.units().name()
                                                   << ", the instrument's in "
                                                   << inst_unit.name());
  BOOST_CHECK(fg.high_resolution_grid(1).units() == inst_unit);
  BOOST_CHECK(fg.high_resolution_interpolated_grid(1).units() == inst_unit);
}

BOOST_AUTO_TEST_SUITE_END()

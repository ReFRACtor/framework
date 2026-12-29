#include "dispersion_polynomial.h"
#include "spectral_window_range.h"
#include <boost/foreach.hpp>
#include "hdf_file.h"
#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(spectral_window_range, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(grid_indexes)
{
    std::vector<int> pix =
        config_spectral_window->grid_indexes(config_instrument->pixel_spectral_domain(0), 0);
    BOOST_CHECK_EQUAL((int) pix.size(), 836);
    BOOST_CHECK_EQUAL(pix.front(), 89);
    BOOST_CHECK_EQUAL(pix.back(), 924);

    pix =
        config_spectral_window->grid_indexes(config_instrument->pixel_spectral_domain(1), 1);
    BOOST_CHECK_EQUAL((int) pix.size(), 653);
    BOOST_CHECK_EQUAL(pix.front(), 210);
    BOOST_CHECK_EQUAL(pix.back(), 862);

    pix =
        config_spectral_window->grid_indexes(config_instrument->pixel_spectral_domain(2), 2);
    BOOST_CHECK_EQUAL((int) pix.size(), 812);
    BOOST_CHECK_EQUAL(pix.front(), 99);
    BOOST_CHECK_EQUAL(pix.back(), 910);
}

BOOST_AUTO_TEST_CASE(apply)
{
    SpectralDomain sdall = config_instrument->pixel_spectral_domain(0);
    SpectralDomain sd = config_spectral_window->apply(sdall, 0);
    BOOST_CHECK_CLOSE(FullPhysics::conversion(sdall.units(), sd.units()), 1.0, 1e-8);
    BOOST_CHECK_MATRIX_CLOSE(sd.data(), sdall.data()(Range(89, 924)));
}

BOOST_AUTO_TEST_CASE(apply_multi)
{
    HdfFile h(test_data_dir() + "/in/spectral_window_range/l2_multimicrowindow.h5");
    SpectralWindowRange swin(h.read_field_with_unit<double, 3>
                             ("Spectral_Window/microwindow"));
    std::vector<int> pix =
        swin.grid_indexes(config_instrument->pixel_spectral_domain(0), 0);

    std::cerr << std::endl << *config_instrument << std::endl;
    BOOST_CHECK_EQUAL((int) pix.size(), 880);
    BOOST_CHECK_EQUAL(pix.front(), 29);
    BOOST_CHECK_EQUAL(pix.back(), 984);
    pix = swin.grid_indexes(config_instrument->pixel_spectral_domain(1), 1);
    BOOST_CHECK_EQUAL((int) pix.size(), 835);
    BOOST_CHECK_EQUAL(pix.front(), 7);
    BOOST_CHECK_EQUAL(pix.back(), 1015);
    pix = swin.grid_indexes(config_instrument->pixel_spectral_domain(2), 2);
    BOOST_CHECK_EQUAL((int) pix.size(), 732);
    BOOST_CHECK_EQUAL(pix.front(), 0);
    BOOST_CHECK_EQUAL(pix.back(), 887);
}

BOOST_AUTO_TEST_CASE(wavelength_file)
{
    HdfFile h(test_data_dir() + "/in/spectral_window_range/l2_ocowin.h5");
    SpectralWindowRange swin(h.read_field_with_unit<double, 3>
                             ("Spectral_Window/microwindow"));
    Array<double, 2> expect_range(3, 2);
    expect_range =
        0.755, 0.785,
        1.58, 1.65,
        2.03, 2.09;
    SpectralBound sb = swin.spectral_bound();
    for (int i = 0; i < expect_range.rows(); i++) {
        BOOST_CHECK_EQUAL(sb.lower_bound(i).value, expect_range(i, 0));
        BOOST_CHECK_EQUAL(sb.upper_bound(i).value, expect_range(i, 1));
        BOOST_CHECK_EQUAL(sb.lower_bound(i).convert_wave(units::micron).value,
                          expect_range(i, 0));
        BOOST_CHECK_EQUAL(sb.upper_bound(i).convert_wave(units::micron).value,
                          expect_range(i, 1));
    }

}

BOOST_AUTO_TEST_CASE(hdf_read)
{
  Array<double, 2> expect_range(3, 2);
  expect_range =
    0.75918488928043171, 0.77146052770058471,
    1.5979769247163076, 1.6177916201995313,
    2.0476615743155038, 2.0797545539697246;

  SpectralBound sb = config_spectral_window->spectral_bound();
  for (int i = 0; i < expect_range.rows(); i++) {
    BOOST_REQUIRE(sb.lower_bound(i).units.name() == "micron");
    BOOST_CHECK_CLOSE(sb.lower_bound(i).value, expect_range(i, 0), 1e-6);
    BOOST_CHECK_CLOSE(sb.upper_bound(i).value, expect_range(i, 1), 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(bounds_ordering)
{
  SpectralBound sb = config_spectral_window->spectral_bound();
  for(int i = 0; i < 3; i++) {
    BOOST_REQUIRE(sb.lower_bound(i) < sb.upper_bound(i));
    BOOST_REQUIRE(sb.lower_bound(i, units::inv_cm) < 
                  sb.upper_bound(i, units::inv_cm));
    }
}

BOOST_AUTO_TEST_CASE(bad_sample_mask_constructor_1)
{
    // Use the typical OCO all band ranges
    Array<double, 3> win_ranges(3, 1, 2);
    win_ranges =
        0.755, 0.785,
        1.58, 1.65,
        2.03, 2.09;

    // Use a double to replicate what would come from L1B file in snr_coeff,
    // No reason we couldn't just use a bool mask
    Array<bool, 2> bad_sample_mask(3, 1016);
    bad_sample_mask = false;

    // Mark some bad samples
    bad_sample_mask(0, Range(0,100)) = true;
    bad_sample_mask(1, Range(10,20)) = true;
    bad_sample_mask(2, Range(0, 9)) = true;
    bad_sample_mask(2, Range(1006, 1015)) = true;

    SpectralWindowRange spec_win_range(ArrayWithUnit<double, 3>(win_ranges, Unit("um")), bad_sample_mask);

    std::vector<int> pix = spec_win_range.grid_indexes(config_instrument->pixel_spectral_domain(0), 0);
    BOOST_CHECK_EQUAL((int) pix.size(), 1016-101);
    for(int i = 0; i < (int) pix.size(); i++) {
        BOOST_CHECK_EQUAL(pix[i], i+101);
    }

    pix = spec_win_range.grid_indexes(config_instrument->pixel_spectral_domain(1), 1);
    BOOST_CHECK_EQUAL((int) pix.size(), 1016-11);
    for(int i = 0; i < (int) pix.size(); i++) {
        if(i < 10) {
            BOOST_CHECK_EQUAL(pix[i], i);
        } else {
            BOOST_CHECK_EQUAL(pix[i], i+11);
        }
    }

    pix = spec_win_range.grid_indexes(config_instrument->pixel_spectral_domain(2), 2);
    BOOST_CHECK_EQUAL((int) pix.size(), 1016-20);
    for(int i = 0; i < (int) pix.size(); i++) {
        BOOST_CHECK_EQUAL(pix[i], i+10);
    }

}

BOOST_AUTO_TEST_CASE(bad_sample_mask_constructor_2)
{
    // Use the typical OCO all band ranges
    Array<double, 3> win_ranges(3, 1, 2);
    win_ranges =
        0.755, 0.785,
        1.58, 1.65,
        2.03, 2.09;

    // Use a double to replicate what would come from L1B file in snr_coeff,
    // No reason we couldn't just use a bool mask
    Array<bool, 1> bad_sample_mask_1(1016);
    bad_sample_mask_1 = false;

    Array<bool, 1> bad_sample_mask_2(1016);
    bad_sample_mask_2 = false;

    Array<bool, 1> bad_sample_mask_3(1016);
    bad_sample_mask_3 = false;

    // Mark some bad samples
    bad_sample_mask_1(Range(0,100)) = true;
    bad_sample_mask_2(Range(10,20)) = true;
    bad_sample_mask_3(Range(0, 9)) = true;
    bad_sample_mask_3(Range(1006, 1015)) = true;

    std::vector<Array<bool, 1> > bad_sample_mask;
    bad_sample_mask.push_back(bad_sample_mask_1);
    bad_sample_mask.push_back(bad_sample_mask_2);
    bad_sample_mask.push_back(bad_sample_mask_3);

    SpectralWindowRange spec_win_range(ArrayWithUnit<double, 3>(win_ranges, Unit("um")), bad_sample_mask);

    std::vector<int> pix = spec_win_range.grid_indexes(config_instrument->pixel_spectral_domain(0), 0);
    BOOST_CHECK_EQUAL((int) pix.size(), 1016-101);
    for(int i = 0; i < (int) pix.size(); i++) {
        BOOST_CHECK_EQUAL(pix[i], i+101);
    }

    pix = spec_win_range.grid_indexes(config_instrument->pixel_spectral_domain(1), 1);
    BOOST_CHECK_EQUAL((int) pix.size(), 1016-11);
    for(int i = 0; i < (int) pix.size(); i++) {
        if(i < 10) {
            BOOST_CHECK_EQUAL(pix[i], i);
        } else {
            BOOST_CHECK_EQUAL(pix[i], i+11);
        }
    }

    pix = spec_win_range.grid_indexes(config_instrument->pixel_spectral_domain(2), 2);
    BOOST_CHECK_EQUAL((int) pix.size(), 1016-20);
    for(int i = 0; i < (int) pix.size(); i++) {
        BOOST_CHECK_EQUAL(pix[i], i+10);
    }

}


BOOST_AUTO_TEST_CASE(empty_spectral_bounds)
{
  // Test that when we have empty spectral bounds that there is no error
  // just because they are zeroed out
  Array<double, 3> win_range(3, 1, 2);
  win_range =
      -1, -1,
      0, 0,
      1, 1;

  // Create dispersion vector
  std::vector<boost::shared_ptr<SampleGrid> > spec_disp;
  Array<double, 1> disp_coeff(2);

  Array<double, 1> disp_var(1016);
  firstIndex i1;
  disp_var = i1 + 1;

  disp_coeff = 0.757691, 1.74757e-05;
  spec_disp.push_back(boost::shared_ptr<DispersionPolynomial>(new DispersionPolynomial(disp_coeff, units::micron, disp_var, "ABO2")));

  disp_coeff = 1.59071, 3.62647e-05;
  spec_disp.push_back(boost::shared_ptr<DispersionPolynomial>(new DispersionPolynomial(disp_coeff, units::micron, disp_var, "WCO2")));

  disp_coeff = 2.04325, 4.69383e-05;
  spec_disp.push_back(boost::shared_ptr<DispersionPolynomial>(new DispersionPolynomial(disp_coeff, units::micron, disp_var, "SCO2")));


  SpectralWindowRange spec_win = SpectralWindowRange(ArrayWithUnit<double, 3>(win_range, units::sample_index));
  spec_win.dispersion(spec_disp);

  SpectralBound sb = spec_win.spectral_bound();
  for (int i = 0; i < win_range.rows(); i++) {
    BOOST_REQUIRE(sb.lower_bound(i).units.name() == "micron");
    BOOST_CHECK_EQUAL(sb.lower_bound(i).value - sb.upper_bound(i).value, 0);
  }

}

// Origin: plan FT9 step 4f, bug list row 128
BOOST_AUTO_TEST_CASE(bad_sample_mask_one_channel)
{
  // A mask set for one channel only leaves the other channels without
  // one; they have to be used as if no mask were given at all.
  Array<double, 3> win_ranges(3, 1, 2);
  win_ranges =
    0.755, 0.785,
    1.58, 1.65,
    2.03, 2.09;
  SpectralWindowRange swin(ArrayWithUnit<double, 3>(win_ranges, Unit("um")));
  SpectralWindowRange swin_nomask(ArrayWithUnit<double, 3>(win_ranges, Unit("um")));
  Array<bool, 1> mask(1016);
  mask = false;
  mask(Range(0, 100)) = true;
  swin.bad_sample_mask(mask, 0);
  BOOST_CHECK_EQUAL((int) swin.grid_indexes(config_instrument->pixel_spectral_domain(0), 0).size(),
                    1016 - 101);
  std::vector<int> pix1 = swin.grid_indexes(config_instrument->pixel_spectral_domain(1), 1);
  std::vector<int> pix1_expect = swin_nomask.grid_indexes(config_instrument->pixel_spectral_domain(1), 1);
  BOOST_CHECK(pix1 == pix1_expect);
  // Origin: plan FT9 step 4f, bug list row 140
  SpectralWindowRange swin2(ArrayWithUnit<double, 3>(win_ranges, Unit("um")));
  BOOST_CHECK_EXCEPTION(swin2.bad_sample_mask(mask, 5), Exception,
                          MessageContains("Bad sensor index 5, out of range of the number of spectrometers: 3"));
}

// Origin: plan FT9 step 4f, bug list row 135
BOOST_AUTO_TEST_CASE(range_array_setter)
{
  Array<double, 3> win_ranges(3, 1, 2);
  win_ranges =
    0.755, 0.785,
    1.58, 1.65,
    2.03, 2.09;
  SpectralWindowRange swin(ArrayWithUnit<double, 3>(win_ranges, Unit("um")));
  // Depth 1 (no upper bound) is refused as the constructors do, and
  // the object keeps its ranges.
  Array<double, 3> bad(3, 1, 1);
  bad = 0.755, 1.58, 2.03;
  BOOST_CHECK_EXCEPTION(swin.range_array(ArrayWithUnit<double, 3>(bad, Unit("um"))), Exception,
                          MessageContains("Found depth of 1"));
  BOOST_CHECK_EQUAL(swin.range_array().value.depth(), 2);
  // A bad sample mask is per channel, so a new number of channels
  // can't keep it.
  Array<bool, 2> mask(3, 1016);
  mask = false;
  SpectralWindowRange swin_mask(ArrayWithUnit<double, 3>(win_ranges, Unit("um")), mask);
  Array<double, 3> two(2, 1, 2);
  two = 0.755, 0.785,
        1.58, 1.65;
  BOOST_CHECK_EXCEPTION(swin_mask.range_array(ArrayWithUnit<double, 3>(two, Unit("um"))), Exception,
                          MessageContains("bad sample mask has 3 channels"));
  BOOST_CHECK_EQUAL(swin_mask.number_spectrometer(), 3);
  // Same number of channels is fine
  Array<double, 3> narrower(win_ranges.copy());
  narrower(0, 0, 1) = 0.77;
  swin_mask.range_array(ArrayWithUnit<double, 3>(narrower, Unit("um")));
  BOOST_CHECK_CLOSE(swin_mask.range_array().value(0, 0, 1), 0.77, 1e-12);
}

// Origin: review pass 1 of 2026-12, I7
BOOST_AUTO_TEST_CASE(bound_without_unused_microwindows)
{
  // A microwindow of 0 to 0 only fills the array. It used to make the
  // lower bound 0.
  Array<double, 3> w(2, 2, 2);
  w = 13000, 13100, 0, 0,
      6200, 6250, 6150, 6180;
  SpectralBound b(SpectralWindowRange(ArrayWithUnit<double, 3>(w, units::inv_cm)).spectral_bound());
  BOOST_CHECK_EQUAL(b.lower_bound(0).value, 13000);
  BOOST_CHECK_EQUAL(b.upper_bound(0).value, 13100);
  BOOST_CHECK_EQUAL(b.lower_bound(1).value, 6150);
  BOOST_CHECK_EQUAL(b.upper_bound(1).value, 6250);
}

BOOST_AUTO_TEST_SUITE_END()

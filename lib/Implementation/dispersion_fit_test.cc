#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "dispersion_fit.h"
#include "polynomial_eval.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(dispersion_fit, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  DoubleWithUnit solar_line_location(0.77010968653012513, units::micron);
  DoubleWithUnit solar_line_width(pow(1.6e-5, 2), units::micron);
  DoubleWithUnit search_width(1.682e-4, units::micron);
  DoubleWithUnit ils_offset(0, units::micron);

  ArrayWithUnit<double, 1> offset_scaling;
  offset_scaling.value.resize(3);
  offset_scaling.value = 1, 0.48, 0.38;
  offset_scaling.units = Unit("cm^-1");

  Array<double, 2> disp_expt(3, 5);
  disp_expt = 7.5740854222e-01, 1.7355000000e-05, -2.7849100000e-09,
  0.0000000000e+00, 0.0000000000e+00, 1.5899286603e+00, 3.6268600000e-05,
  -5.7611500000e-09, -4.3324500000e-14, 0.0000000000e+00, 2.0412031060e+00,
  4.7006100000e-05, -8.3350800000e-09, 8.1447200000e-13, -1.7970000000e-16;

  Array<double, 2> disp_initial(disp_expt.shape());
  disp_initial = disp_expt;
  disp_initial(Range::all(), 0) += 1e-4 * offset_scaling.value(Range::all());
  ;

  DispersionFit disp_fit = DispersionFit(config_level_1b);
  Array<double, 2> disp_sol =
      disp_fit.fit(disp_initial, solar_line_location, solar_line_width,
                   search_width, ils_offset, offset_scaling);

  BOOST_CHECK_MATRIX_CLOSE_TOL(disp_expt(Range::all(), 0),
                               disp_sol(Range::all(), 0), 2e-6);

  if(false) {
    Array<double, 1> diff(disp_sol(Range::all(), 0) -
                          disp_expt(Range::all(), 0));
    std::cout << std::setprecision(10) << std::scientific
              << "Dispersion solution: " << std::endl
              << disp_sol << std::endl
              << "Diff: " << diff << std::endl;
  }
}

// Origin: plan FT9 step 4f, bug list row 127
BOOST_AUTO_TEST_CASE(empty_search_window)
{
  // The pixels are about 1.7e-5 micron apart; a search window of 1e-9
  // micron around the line holds none, and one past the last pixel
  // neither. Both have to say so, not fit to a point outside the window.
  DoubleWithUnit solar_line_width(pow(1.6e-5, 2), units::micron);
  DoubleWithUnit search_width(1e-9, units::micron);
  DoubleWithUnit ils_offset(0, units::micron);
  ArrayWithUnit<double, 1> offset_scaling;
  offset_scaling.value.resize(3);
  offset_scaling.value = 1, 0.48, 0.38;
  offset_scaling.units = Unit("cm^-1");
  Array<double, 2> disp_initial(3, 5);
  disp_initial = 7.5740854222e-01, 1.7355000000e-05, -2.7849100000e-09,
  0.0000000000e+00, 0.0000000000e+00, 1.5899286603e+00, 3.6268600000e-05,
  -5.7611500000e-09, -4.3324500000e-14, 0.0000000000e+00, 2.0412031060e+00,
  4.7006100000e-05, -8.3350800000e-09, 8.1447200000e-13, -1.7970000000e-16;
  DispersionFit disp_fit(config_level_1b);
  // Halfway between pixels 744 and 745 (1-based), so no pixel is
  // within 1e-9 micron of it.
  Poly1d p(disp_initial(0, Range::all()).reverse(firstDim));
  DoubleWithUnit between((p(744.0) + p(745.0)) / 2, units::micron);
  CHECK_THROW_EXCEPTION_CONTAINS(disp_fit.fit(disp_initial, between,
                                              solar_line_width, search_width,
                                              ils_offset, offset_scaling),
                                 "Could not find any points");
  DoubleWithUnit past_end(1.0, units::micron);
  CHECK_THROW_EXCEPTION_CONTAINS(disp_fit.fit(disp_initial, past_end,
                                              solar_line_width, search_width,
                                              ils_offset, offset_scaling),
                                 "Could not find any points");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(print)
{
  DispersionFit disp_fit(config_level_1b);
  BOOST_CHECK_EQUAL(disp_fit.print_to_string(), "DispersionFit\n");
}

BOOST_AUTO_TEST_SUITE_END()

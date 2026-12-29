#include "uniform_spectrum_sampling.h"
#include "unit_test_support.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(uniform_spectrum_sampling, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> spacing(1);
  spacing = 0.5;

  UniformSpectrumSampling uniform_samp(
      ArrayWithUnit<double, 1>(spacing, Unit("cm^-1")));

  Array<double, 1> low_res(5);
  low_res = 1, 2, 3, 4, 5;
  SpectralDomain low_res_sd(low_res, Unit("cm^-1"));

  DoubleWithUnit high_res_extension(0.5, Unit("cm^-1"));

  Array<double, 1> expect(11);
  expect = 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5;

  BOOST_CHECK_EQUAL(uniform_samp.number_spectrometer(), 1);
  BOOST_CHECK_MATRIX_CLOSE(
      uniform_samp.spectral_domain(0, low_res_sd, high_res_extension)
          .wavenumber(),
      expect);
}

// An edge extension in cm^-1 for a grid in micron was converted like a
// position
// Origin: review pass 1, I8
BOOST_AUTO_TEST_CASE(edge_extension_units)
{
  Array<double, 1> spacing(1), low_res(3), expect(5);
  spacing = 0.5;
  low_res = 10, 10.5, 11;
  expect = 9.5, 10, 10.5, 11, 11.5;
  UniformSpectrumSampling u(ArrayWithUnit<double, 1>(spacing, units::micron));
  SpectralDomain g(low_res, units::micron);
  CHECK_THROW_EXCEPTION_CONTAINS(
      u.spectral_domain(0, g, DoubleWithUnit(20, units::inv_cm)),
      "is not commensurate with the units of the spectrum spacing");
  BOOST_CHECK_MATRIX_CLOSE(
      u.spectral_domain(0, g, DoubleWithUnit(500, units::nm)).data(), expect);
  // 0 is 0 in any unit
  Array<double, 1> no_edge(expect(Range(1, 3)));
  BOOST_CHECK_MATRIX_CLOSE(
      u.spectral_domain(0, g, DoubleWithUnit(0, units::inv_cm)).data(),
      no_edge);
}

BOOST_AUTO_TEST_SUITE_END()

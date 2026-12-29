#include "spectrum_sampling_fixed_spacing.h"
#include "simple_fixed_spectrum_sampling.h"
#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(spectrum_sampling_fixed_spacing,
                         LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  blitz::Array<double, 1> spec_spac_val(3);
  spec_spac_val = 0.01;
  ArrayWithUnit<double, 1> spec_spac_awu(spec_spac_val, units::inv_cm);
  SpectrumSamplingFixedSpacing ssamp(spec_spac_awu);

  // Hardcoded results that we expect;
  SimpleFixedSpectrumSampling sexpect(12955.55, 13179.13, 0.01, 6177.14,
                                      6262.15, 0.01, 4805.02, 4886.97, 0.01);

  // For debugging //config_spectral_window,
  if(false) {
    for(int i = 0; i < 3; i++) {
      Array<double, 1> wn(
          ssamp.spectral_domain(i, lowres_grid(i), high_res_extension(i))
              .wavenumber());
      std::cerr << std::setprecision(8) << wn(wn.rows() - 1) << ", " << wn(0)
                << '\n';
    }
  }
  for(int i = 0; i < 3; ++i) {
    Array<double, 1> expect_wl;
    expect_wl.reference(
        sexpect.spectral_domain(i, lowres_grid(i), high_res_extension(i))
            .wavelength());
    expect_wl.reverseSelf(firstDim);

    BOOST_CHECK_MATRIX_CLOSE_TOL(
        ssamp.spectral_domain(i, lowres_grid(i), high_res_extension(i))
            .wavelength(),
        expect_wl, 1e-6);
  }
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(unit_check)
{
  blitz::Array<double, 1> spec_spac_val(3);
  spec_spac_val = 0.01;
  SpectrumSamplingFixedSpacing ssamp(
      ArrayWithUnit<double, 1>(spec_spac_val, units::inv_cm));
  // The edge extension has to be a wave quantity as the low res grid
  CHECK_THROW_EXCEPTION_CONTAINS(
      ssamp.spectral_domain(0, lowres_grid(0), DoubleWithUnit(1.0, units::K)),
      "are not commensurate with ils half width units:");
}

// An edge extension of 0 is 0 in any unit. IdentityIls has 0 nm by default,
// which a grid in cm^-1 refused.
// Origin: review pass 1, I8
BOOST_AUTO_TEST_CASE(no_edge_extension)
{
  blitz::Array<double, 1> spacing(1), low_res(2), expect(2);
  spacing = 1;
  low_res = 100, 101;
  expect = 100, 101;
  SpectrumSamplingFixedSpacing s(
      ArrayWithUnit<double, 1>(spacing, units::inv_cm));
  BOOST_CHECK_MATRIX_CLOSE(
      s.spectral_domain(0, SpectralDomain(low_res, units::inv_cm),
                        DoubleWithUnit(0, units::nm))
          .data(),
      expect);
}

BOOST_AUTO_TEST_SUITE_END()

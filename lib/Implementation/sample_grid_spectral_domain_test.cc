#include "sample_grid_spectral_domain.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(sample_grid_spectral_domain, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> sample_wavenumbers(4);
  // 200nm, 400m, 600nm, 800nm
  sample_wavenumbers = 50000.0, 50000.0 / 2.0, 50000.0 / 3.0, 50000.0 / 4.0;
  SpectralDomain spec_domain(sample_wavenumbers, units::inv_cm);
  SampleGridSpectralDomain samp_grid(spec_domain, "Test band");
  SpectralDomain sg = samp_grid.sample_grid();
  BOOST_CHECK_MATRIX_CLOSE(sg.data(), sample_wavenumbers);
  BOOST_CHECK_EQUAL(sg.units().name(), units::inv_cm.name());
  Array<double, 1> nm(4);
  nm = 200, 400, 600, 800;
  BOOST_CHECK_MATRIX_CLOSE(sg.convert_wave(units::nm), nm);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(identifier)
{
  Array<double, 1> sample_wavenumbers(2);
  sample_wavenumbers = 50000.0, 25000.0;
  SampleGridSpectralDomain samp_grid(
      SpectralDomain(sample_wavenumbers, units::inv_cm), "Test band");
  BOOST_CHECK_EQUAL(samp_grid.sub_state_identifier(), "sample_grid/Test band");
  BOOST_CHECK(
      check_snapshot("sub_state_identifier", samp_grid.sub_state_identifier()));
}

BOOST_AUTO_TEST_SUITE_END()

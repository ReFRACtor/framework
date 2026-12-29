#include "instrument_doppler.h"
#include <sstream>
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "simple_fixed_spectrum_sampling.h"
#include "forward_model_spectral_grid.h"
#include "old_constant.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(instrument_doppler, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(wavenumber)
{
  DoubleWithUnit rel_vel(100, "m / s");

  InstrumentDoppler inst_dopp(rel_vel);

  SimpleFixedSpectrumSampling grid(12930.15, 13209.94, 0.01);
  SpectralDomain sd(
      grid.spectral_domain(0, lowres_grid(0), high_res_extension(0)));
  Array<double, 1> range_vals(sd.data().rows());
  range_vals = 0;
  Spectrum spec(sd, SpectralRange(range_vals, units::dimensionless));
  Array<double, 1> spec_domain_expt(sd.wavenumber());

  ForwardModelSpectralGrid ignored;
  inst_dopp.apply_effect(spec, ignored);

  spec_domain_expt = spec_domain_expt *
                     (1.0 + rel_vel.value / OldConstant::speed_of_light.value);

  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_domain_expt, spec.spectral_domain().data(),
                               1e-10);
}

BOOST_AUTO_TEST_CASE(wavelength)
{
  DoubleWithUnit rel_vel(100, "m / s");

  InstrumentDoppler inst_dopp(rel_vel);

  SimpleFixedSpectrumSampling grid(12930.15, 13209.94, 0.01);
  SpectralDomain sd(
      grid.spectral_domain(0, lowres_grid(0), high_res_extension(0)));
  Array<double, 1> range_vals(sd.data().rows());
  range_vals = 0;
  Spectrum spec(SpectralDomain(sd.wavelength(), units::micron),
                SpectralRange(range_vals, units::dimensionless));
  Array<double, 1> spec_domain_expt(sd.wavelength());

  ForwardModelSpectralGrid ignored;
  inst_dopp.apply_effect(spec, ignored);

  spec_domain_expt = spec_domain_expt /
                     (1.0 + rel_vel.value / OldConstant::speed_of_light.value);

  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_domain_expt, spec.spectral_domain().data(),
                               1e-10);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(string_constructor_and_names)
{
  // The constructor with the units as a string gives the same effect
  InstrumentDoppler a(DoubleWithUnit(100, "m / s"));
  InstrumentDoppler b(100.0, "m / s");
  BOOST_CHECK_CLOSE(b.coefficient().value()(0), a.coefficient().value()(0),
                    1e-10);
  BOOST_CHECK_EQUAL(b.sub_state_identifier(), "instrument_doppler");
  BOOST_CHECK_EQUAL(b.state_vector_name_i(0),
                    "Instrument Doppler Correction 1");
  BOOST_CHECK_EQUAL(b.name(), "instrument_doppler");
  // InstrumentDoppler::print(Os) hides SpectrumEffect::print(Os, bool)
  // rather than overriding it (known, F0 step 9), so call it by name
  std::ostringstream os;
  b.InstrumentDoppler::print(os);
  BOOST_CHECK(check_snapshot("print", os.str()));
}

// A velocity in km / s was used as if it were in m / s
// Origin: review pass 1, I5
BOOST_AUTO_TEST_CASE(velocity_units)
{
  InstrumentDoppler m(DoubleWithUnit(7000, "m / s"));
  InstrumentDoppler km(DoubleWithUnit(7, "km / s"));
  InstrumentDoppler km2(7, "km / s");
  Array<double, 1> wn(2), zero(2);
  wn = 13000, 13100;
  zero = 0;
  auto shifted = [&](const InstrumentDoppler& D) {
    Spectrum s(SpectralDomain(wn.copy(), units::inv_cm),
               SpectralRange(zero.copy(), units::dimensionless));
    ForwardModelSpectralGrid ignored;
    D.apply_effect(s, ignored);
    return Array<double, 1>(s.spectral_domain().data().copy());
  };
  Array<double, 1> expect(wn * (1 + 7000 / 299792458.0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(shifted(m), expect, 1e-9);
  BOOST_CHECK_MATRIX_CLOSE_TOL(shifted(km), expect, 1e-9);
  BOOST_CHECK_MATRIX_CLOSE_TOL(shifted(km2), expect, 1e-9);
  // The state vector element is in m / s
  BOOST_CHECK_CLOSE(km.coefficient().value()(0), 7000, 1e-10);
  BOOST_CHECK_THROW(InstrumentDoppler(DoubleWithUnit(1, "m")), Exception);
}

BOOST_AUTO_TEST_SUITE_END()

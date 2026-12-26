#include "solar_absorption_and_continuum.h"
#include "solar_absorption_table.h"
#include "solar_continuum_polynomial.h"
#include "solar_continuum_table.h"
#include "solar_doppler_shift_polynomial.h"
#include "global_fixture.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "solar_doppler_shift_distance_velocity.h"
#include "fp_exception.h"
#include <iostream>
#include <sstream>
#include "default_constant.h"
#include "old_constant.h"

using namespace FullPhysics;
using namespace boost::posix_time;
using namespace boost::gregorian;
using namespace blitz;
using namespace units;

namespace {
// Constant spectra with the units given
class ConstantAbsorption : public SolarAbsorptionSpectrum {
public:
  ConstantAbsorption(const Unit& U) : units(U) {}
  Spectrum solar_absorption_spectrum(const SpectralDomain& D) const override
  {
    Array<double, 1> v(D.data().rows());
    v = 0.5;
    return Spectrum(D, SpectralRange(v, units));
  }
  Unit units;
};
class ConstantContinuum : public SolarContinuumSpectrum {
public:
  Spectrum solar_continuum_spectrum(const SpectralDomain& D) const override
  {
    Array<double, 1> v(D.data().rows());
    v = 4.0;
    return Spectrum(D, SpectralRange(v, Unit("ph / s / m^2 / micron")));
  }
};
}

BOOST_FIXTURE_TEST_SUITE(solar_absorption_and_continuum, GlobalFixture)

BOOST_AUTO_TEST_CASE(solspec_comparison)
{

  Array<double, 1> max_rel_diff(3);
  max_rel_diff = 0.033, 0.055, 0.059;

  Array<double, 1> max_rms_diff(3);
  max_rms_diff = 0.0073, 0.016, 0.0065;

  ptime time(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;

  // Solar doppler is just here to satisfy the interface,
  // doppler shift won't be applied
  boost::shared_ptr<SolarDopplerShift> doppler(new SolarDopplerShiftPolynomial(
      time, lat, solar_zen, solar_az, elevation, constant, false));

  HdfFile hdf_abs_table(test_data_dir() +
                        "in/solar/smoothed_pseudo_trans_spectra.h5");
  HdfFile hdf_cont_table(test_data_dir() +
                         "../../../input/common/input/l2_solar_model.h5");

  for(int spec = 0; spec < 3; spec++) {
    // Read in and use smoothed pseudo transmission spectrum that matches the SOLSPEC resolution
    std::stringstream abs_ds_name;
    abs_ds_name << "Solar/Absorption/Absorption_" << (spec + 1);
    boost::shared_ptr<SolarAbsorptionTable> sabs(
        new SolarAbsorptionTable(hdf_abs_table, abs_ds_name.str()));

    // Read in the continuum model we want to test
    std::stringstream cont_ds_name;
    cont_ds_name << "Solar/Continuum/Continuum_" << (spec + 1);
    boost::shared_ptr<SolarContinuumTable> scont(
        new SolarContinuumTable(hdf_cont_table, cont_ds_name.str(), false));

    SolarAbsorptionAndContinuum sol_mod(doppler, sabs, scont);

    // Read SOLSPEC values
    std::stringstream off_fn;
    off_fn << "expected/solar_absorption_and_continuum/solspec_cont_band_"
           << (spec + 1);
    IfstreamCs soff_file(test_data_dir() + off_fn.str());
    Array<double, 2> off_wn_cont;
    soff_file >> off_wn_cont;

    Array<double, 1> wl(off_wn_cont(Range::all(), 0));
    Array<double, 1> wn(1e7 / wl);

    // Input units = "microW / cm^2 / sr / nm"
    // Convert to same units as solar model
    // 1e-9 wraps up uW -> W, cm^2 -> m^2, nm -> um conversions
    // Converts to ph / m^2 / sr / micron
    Array<double, 1> solspec(
        off_wn_cont(Range::all(), 1) * 1e-9 *
        (wl / (OldConstant::speed_of_light.value * OldConstant::planck.value)));

    // Push through a empty array to get what the solar model
    // would be with just the irradiance and continuum applied to it
    ArrayAd<double, 1> rad(wn.rows(), 0);
    rad.value() = 1.0;
    SpectralRange sr(rad, units::inv_sr);

    Array<double, 1> sol_calc(
        sol_mod.apply_solar_model(Spectrum(wn, sr)).spectral_range().data());

    // Compare relative difference between two models
    Array<double, 1> abs_diff(solspec - sol_calc);
    Array<double, 1> rel_diff(abs(abs_diff) / max(max(solspec), max(sol_calc)));

    double rms_diff = sqr(mean(sqrt(rel_diff)));

    BOOST_CHECK_LT(max(rel_diff), max_rel_diff(spec));
    BOOST_CHECK_LT(rms_diff, max_rms_diff(spec));
  }
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(accessors_print_and_spectrum)
{
  boost::shared_ptr<SolarDopplerShift> doppler(
      new SolarDopplerShiftDistanceVelocity(
          DoubleWithUnit(2.0, OldConstant::AU),
          DoubleWithUnit(0.0, OldConstant::AU / units::day)));
  boost::shared_ptr<SolarAbsorptionSpectrum> sabs(
      new ConstantAbsorption(units::dimensionless));
  boost::shared_ptr<SolarContinuumSpectrum> scont(new ConstantContinuum);
  SolarAbsorptionAndContinuum sol_mod(doppler, sabs, scont);
  BOOST_CHECK(sol_mod.doppler_shift_ptr() == doppler);
  BOOST_CHECK(sol_mod.absorption_spectrum_ptr() == sabs);
  BOOST_CHECK(sol_mod.continuum_spectrum_ptr() == scont);
  // The print(Os) hides SpectrumEffect::print(Os, bool) rather than
  // overriding it (known, bug 79), so call it by name
  std::ostringstream os;
  sol_mod.SolarAbsorptionAndContinuum::print(os);
  std::string pr = os.str();
  BOOST_CHECK(pr.find("SolarAbsorptionAndContinuum:") == 0);
  BOOST_CHECK(pr.find("SolarDopplerShiftDistanceVelocity") !=
              std::string::npos);
  BOOST_CHECK(pr.find("SolarAbsorptionSpectrum") != std::string::npos);
  BOOST_CHECK(pr.find("SolarContinuumSpectrum") != std::string::npos);
  BOOST_CHECK(check_snapshot("print", pr));
  // 0.5 * 4 / 2^2 for the solar distance of 2 AU
  Array<double, 1> wn(2);
  wn = 13000.0, 13100.0;
  Spectrum sp(sol_mod.solar_spectrum(SpectralDomain(wn, units::inv_cm)));
  Array<double, 1> expect(2);
  expect = 0.5;
  BOOST_CHECK_MATRIX_CLOSE(sp.spectral_range().data(), expect);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(absorption_units)
{
  boost::shared_ptr<SolarDopplerShift> doppler(
      new SolarDopplerShiftDistanceVelocity(
          DoubleWithUnit(1.0, OldConstant::AU),
          DoubleWithUnit(0.0, OldConstant::AU / units::day)));
  boost::shared_ptr<SolarAbsorptionSpectrum> sabs(
      new ConstantAbsorption(Unit("W")));
  boost::shared_ptr<SolarContinuumSpectrum> scont(new ConstantContinuum);
  SolarAbsorptionAndContinuum sol_mod(doppler, sabs, scont);
  Array<double, 1> wn(2);
  wn = 13000.0, 13100.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      sol_mod.solar_spectrum(SpectralDomain(wn, units::inv_cm)),
      "Absorption spectrum should be dimensionless.");
}

BOOST_AUTO_TEST_SUITE_END()

#include "cloud_3d_effect.h"
#include "lsi_rt.h"
#include "fp_logger.h"
#include "lidort_fixture.h"
#include "solar_absorption_and_continuum.h"
#include "solar_absorption_table.h"
#include "solar_continuum_polynomial.h"
#include "solar_doppler_shift_polynomial.h"
#include "standard_forward_model.h"
#include "spectral_window_range.h"
#include "unit_test_support.h"
#include "default_constant.h"
#include "derivative_test_support.h"
#include "serialized_configuration_fixture.h"
#include "small_window_forward_model_fixture.h"
#include "snapshot_test_support.h"
#include "spectrum_sampling_fixed_spacing.h"
#include "accumulated_timer.h"
#include <chrono>

using namespace FullPhysics;
using namespace blitz;
using namespace boost::posix_time;
using namespace boost::gregorian;
using namespace units;

BOOST_FIXTURE_TEST_SUITE(standard_forward_model, LidortLowHighLambertianFixture)

BOOST_AUTO_TEST_CASE(radiance)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  turn_on_logger(); // Have log output show up.

  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3, 1, 2);
  // Note we really do mean have the second two spectral windows 0.
  // This has the effect of only including a single band in the
  // forward model calculation.
  swind.value = 12950.0, 13190.0, 0, 0, 0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));
  IfstreamCs expected(test_data_dir() +
                      "expected/standard_forward_model/radiance_and_jacobian");
  HdfFile cfg(test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(low_rt, high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift> doppler(new SolarDopplerShiftPolynomial(
      t, lat, solar_zen, solar_az, elevation, constant));
  HdfFile hdf_static_input(test_data_dir() +
                           "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(
      new SolarAbsorptionTable(hdf_static_input,
                               "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial> continuum(
      new SolarContinuumPolynomial(param));

  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> spec_effect;
  for(int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect>> spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(
        new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }

  StandardForwardModel fm(config_instrument, swin, rt, config_spectrum_sampling,
                          spec_effect);
  Array<double, 1> rad_expect;
  expected >> rad_expect;
  Array<double, 1> rad(fm.radiance_all(true).spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad, rad_expect, 1e-7);
}

BOOST_AUTO_TEST_CASE(radiance_and_jacobian)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  turn_on_logger(); // Have log output show up.

  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3, 1, 2);
  // Note we really do mean have the second two spectral windows 0.
  // This has the effect of only including a single band in the
  // forward model calculation.
  swind.value = 12950.0, 13190.0, 0, 0, 0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));

  IfstreamCs expected(test_data_dir() +
                      "expected/standard_forward_model/radiance_and_jacobian");
  HdfFile cfg(test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(low_rt, high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift> doppler(new SolarDopplerShiftPolynomial(
      t, lat, solar_zen, solar_az, elevation, constant));
  HdfFile hdf_static_input(test_data_dir() +
                           "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(
      new SolarAbsorptionTable(hdf_static_input,
                               "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial> continuum(
      new SolarContinuumPolynomial(param));

  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> spec_effect;
  for(int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect>> spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(
        new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }

  StandardForwardModel fm(config_instrument, swin, rt, config_spectrum_sampling,
                          spec_effect);
  ArrayAd<double, 1> rad(fm.radiance_all().spectral_range().data_ad());
  if(false) { // Print out in case we need to update
              // expected results
    std::ofstream expt_out(
        test_data_dir() +
        "expected/standard_forward_model/radiance_and_jacobian");
    expt_out << std::setprecision(20) << std::scientific << "# Radiance" << '\n'
             << rad.value() << '\n'
             << "# Jacobian" << '\n'
             << rad.jacobian() << '\n';
  }
  Array<double, 1> rad_expect;
  Array<double, 2> jac_expect;
  expected >> rad_expect >> jac_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad.value(), rad_expect, 1e-7);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad.jacobian(), jac_expect, 1e-5);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3, 1, 2);
  // Note we really do mean have the second two spectral windows 0.
  // This has the effect of only including a single band in the
  // forward model calculation.
  swind.value = 12950.0, 13190.0, 0, 0, 0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));
  IfstreamCs expected(test_data_dir() +
                      "expected/standard_forward_model/radiance_and_jacobian");
  HdfFile cfg(test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(low_rt, high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift> doppler(new SolarDopplerShiftPolynomial(
      t, lat, solar_zen, solar_az, elevation, constant));
  HdfFile hdf_static_input(test_data_dir() +
                           "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(
      new SolarAbsorptionTable(hdf_static_input,
                               "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial> continuum(
      new SolarContinuumPolynomial(param));

  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> spec_effect;
  for(int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect>> spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(
        new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }

  boost::shared_ptr<StandardForwardModel> fm =
      boost::make_shared<StandardForwardModel>(
          config_instrument, swin, rt, config_spectrum_sampling, spec_effect);
  Array<double, 1> rad_expect;
  expected >> rad_expect;
  // XML is a bit larger here, because the particular object has
  // the solar model as full tables rather than pointing to a
  // file. Use the binary version here instead.
  std::string d = serialize_write_binary(fm);
  if(false)
    std::cerr << d;
  boost::shared_ptr<StandardForwardModel> fmr =
      boost::dynamic_pointer_cast<StandardForwardModel>(
          serialize_read_binary(d));
  turn_on_logger(); // Have log output show up.
  Array<double, 1> rad(fmr->radiance_all(true).spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad, rad_expect, 1e-7);
}

// Quick versions of radiance, radiance_and_jacobian and serialization
// (plan FT9 step 3): the same forward model (LsiRt, the solar model) on
// the A band's pixels from 13143 to 13145.5 cm^-1 instead of 12950 to
// 13190, a high resolution spacing of 0.05 cm^-1 instead of 0.01, with the ILS half width cut to 6e-5 um (about 1 cm^-1, as
// python/tests/heritage_strategy_executor_test.py) so that the high resolution grid
// stays inside the wavenumbers of the reduced ABSCO tables
// (test/unit/data/in/absco, 13139.14 to 13149.13 cm^-1 in the A band) and
// the reduced and the full tables give the same values. Snapshots of
// today's code (bug 12, the long case's expected file predating
// 48356a2d, didn't change them).
namespace {
// The configuration's SpectrumSamplingFixedSpacing with 0.05 cm^-1
// instead of 0.01 (as python/tests/heritage_strategy_executor_test.py): a fifth of
// the RT calculations.
boost::shared_ptr<SpectrumSampling> quick_spectrum_sampling()
{
  ArrayWithUnit<double, 1> spacing;
  spacing.value.resize(3);
  spacing.value = 0.05;
  spacing.units = units::inv_cm;
  return boost::make_shared<SpectrumSamplingFixedSpacing>(spacing);
}

boost::shared_ptr<StandardForwardModel>
quick_lsi_forward_model(LidortLowHighLambertianFixture& F)
{
  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3, 1, 2);
  swind.value = 13143.0, 13145.5, 0, 0, 0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));
  DoubleWithUnit ext(6e-5, units::micron);
  F.config_instrument = F.instrument_with_extension(0, ext);
  HdfFile cfg(F.test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(F.low_rt, F.high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift> doppler(new SolarDopplerShiftPolynomial(
      t, lat, solar_zen, solar_az, elevation, constant));
  HdfFile hdf_static_input(F.test_data_dir() +
                           "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(
      new SolarAbsorptionTable(hdf_static_input,
                               "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial> continuum(
      new SolarContinuumPolynomial(param));
  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> spec_effect;
  for(int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect>> spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(
        new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }
  auto fm = boost::make_shared<StandardForwardModel>(
      F.config_instrument, swin, rt, quick_spectrum_sampling(), spec_effect);
  // The high resolution grid inside the reduced tables
  Array<double, 1> hres =
      fm->spectral_grid()->high_resolution_grid(0).wavenumber();
  BOOST_CHECK(min(hres) > 13139.2);
  BOOST_CHECK(max(hres) < 13149.1);
  return fm;
}
}

BOOST_AUTO_TEST_CASE(radiance_quick)
{
  // Origin: plan FT9 step 3, quick version of radiance
  boost::shared_ptr<StandardForwardModel> fm = quick_lsi_forward_model(*this);
  Spectrum rad = fm->radiance_all(true);
  REFRACTOR_CHECK_SNAPSHOT("wavenumber", rad.spectral_domain().wavenumber());
  REFRACTOR_CHECK_SNAPSHOT("radiance", rad.spectral_range().data());
}

BOOST_AUTO_TEST_CASE(radiance_and_jacobian_quick)
{
  // Origin: plan FT9 step 3, quick version of radiance_and_jacobian
  boost::shared_ptr<StandardForwardModel> fm = quick_lsi_forward_model(*this);
  ArrayAd<double, 1> rad(fm->radiance_all().spectral_range().data_ad());
  check_snapshot_ad("radiance", rad, 1e-10, rt_jacobian_tol);
  // The same value as without the Jacobian
  REFRACTOR_CHECK_SNAPSHOT("standard_forward_model/radiance_quick/radiance",
                           rad.value());
}

BOOST_AUTO_TEST_CASE(serialization_quick)
{
  // Origin: plan FT9 step 3, quick version of serialization
  boost::shared_ptr<StandardForwardModel> fm = quick_lsi_forward_model(*this);
  std::string d = serialize_write_binary(fm);
  boost::shared_ptr<StandardForwardModel> fmr =
      boost::dynamic_pointer_cast<StandardForwardModel>(
          serialize_read_binary(d));
  BOOST_REQUIRE(fmr);
  Array<double, 1> rad(fmr->radiance_all(true).spectral_range().data());
  REFRACTOR_CHECK_SNAPSHOT("standard_forward_model/radiance_quick/radiance",
                           rad);
}

// Origin: plan FT4, triage A6. The forward model's own work (the high
// resolution grid, the spectrum effects, the instrument model, the
// stacking of bands) on a small window of the A band from the Lambertian
// configuration fixture, against finite differences
// (small_window_forward_model_fixture.h has the setup and why its RT is a
// stand-in).
namespace {
// Records the names of the spectra the forward model announces.
class SpectrumNames : public Observer<boost::shared_ptr<NamedSpectrum>> {
public:
  void notify_update(const boost::shared_ptr<NamedSpectrum>& S) override
  {
    name.push_back(S->name());
    size.push_back(S->spectral_range().data().rows());
  }
  std::vector<std::string> name;
  std::vector<int> size;
};

// Keeps the spectra, and what they were when announced.
class KeepSpectrum : public Observer<boost::shared_ptr<NamedSpectrum>> {
public:
  void notify_update(const boost::shared_ptr<NamedSpectrum>& S) override
  {
    kept.push_back(S);
    then.push_back(S->spectral_range().data().copy());
  }
  std::vector<boost::shared_ptr<NamedSpectrum>> kept;
  std::vector<Array<double, 1>> then;
};

// The first state vector element whose name contains each string.
Array<double, 1> step_for(const StateVector& Sv, const Array<double, 1>& Eps,
                          const std::vector<std::string>& Names)
{
  Array<double, 1> step(Eps.shape());
  step = 0;
  Array<std::string, 1> nm = Sv.state_vector_name();
  for(const auto& n : Names) {
    bool found = false;
    for(int i = 0; i < nm.rows() && !found; ++i)
      if(nm(i).contains(n)) {
        step(i) = Eps(i);
        found = true;
      }
    BOOST_CHECK_MESSAGE(found, "no state vector element named " << n);
  }
  return step;
}
}

BOOST_FIXTURE_TEST_CASE(small_window_jacobian, LambertianConfigurationFixture)
{
  auto start = std::chrono::steady_clock::now();
  SmallWindowFm s(*this);
  // The albedo (through the RT) and a CO2 element (the stand-in RT
  // doesn't see the atmosphere: 0) to 1e-6; the dispersion (through the
  // instrument and the solar model's grid) to 2%: the radiance is
  // piecewise linear in the dispersion offset (linear interpolation onto
  // the shifted pixel grid), so its finite difference moves with the
  // step (with 0.01, 0.1 and 1 times the fixture's epsilon it gave
  // 1.0315, 1.0406 and 1.0469e24 where the Jacobian is 1.0398e24).
  Array<double, 1> step =
      step_for(*config_state_vector, epsilon,
               {"Ground Lambertian A-Band Albedo Parm 1",
                "Ground Lambertian A-Band Albedo Parm 2", "CO2"});
  Array<double, 1> step_disp = step_for(
      *config_state_vector, epsilon, {"Instrument Dispersion A-Band Offset"});
  // The first and last pixels are left out: their instrument line shape
  // reaches past the high resolution grid of so small a window (the
  // instrument logs "ILS center range ... exceeds the bounds").
  int npix = s.fm->spectral_domain(0).data().rows();
  BOOST_REQUIRE(npix > 4);
  Range inner(1, npix - 2);
  auto f = [&] {
    ArrayAd<double, 1> r(s.fm->radiance_all().spectral_range().data_ad());
    return ArrayAd<double, 1>(r(inner)).copy();
  };
  auto v = [&] {
    Array<double, 1> r(s.fm->radiance_all(true).spectral_range().data());
    return Array<double, 1>(r(inner).copy());
  };
  Array<double, 1> x0 = config_state_vector->state().copy();
  check_state_vector_jacobian(
      *config_state_vector, x0, step,
      std::vector<StateVectorJacobianCheck>{
          {.name = "StandardForwardModel radiance, albedo",
           .f = f,
           .rel_tol = 1e-6,
           .abs_tol = 1e-12,
           .value = v}});
  check_state_vector_jacobian(
      *config_state_vector, x0, step_disp,
      std::vector<StateVectorJacobianCheck>{
          {.name = "StandardForwardModel radiance, dispersion",
           .f = f,
           .rel_tol = 2e-2,
           .abs_tol = 1e-12,
           .value = v}});
  BOOST_TEST_MESSAGE(
      "small_window_jacobian "
      << std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
             .count()
      << " s");
}

// An effect that changes the spectrum in place changed the spectra announced
// before it too.
// Origin: FD7 (DR26), review pass 1 DC9 and I14 (b)
BOOST_FIXTURE_TEST_CASE(announced_spectra_stay, LambertianConfigurationFixture)
{
  SmallWindowFm s(*this);
  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> effect(3);
  effect[0].emplace_back(boost::make_shared<Cloud3dEffect>(1.0, 0.0, "A-Band"));
  StandardForwardModel fm(config_instrument, s.swin, s.rt,
                          config_spectrum_sampling, effect);
  KeepSpectrum obs;
  fm.add_observer(obs);
  fm.radiance(0, true);
  BOOST_REQUIRE(obs.kept.size() >= 3u);
  for(std::size_t i = 0; i < obs.kept.size(); ++i)
    BOOST_TEST_CONTEXT(obs.kept[i]->name())
    {
      BOOST_CHECK(all(obs.kept[i]->spectral_range().data() == obs.then[i]));
    }
  // The effect doubles what it is given
  BOOST_CHECK_CLOSE(obs.then[2](0), 2 * obs.then[1](0), 1e-10);
}

BOOST_FIXTURE_TEST_CASE(small_window_behaviour, LambertianConfigurationFixture)
{
  SmallWindowFm s(*this);
  StandardForwardModel& fm = *s.fm;
  BOOST_CHECK_EQUAL(fm.num_channels(), 3);
  BOOST_CHECK(fm.instrument() == config_instrument);
  BOOST_CHECK(fm.spectral_window() == s.swin);
  BOOST_CHECK(fm.radiative_transfer() == s.rt);
  BOOST_CHECK(fm.spectrum_sampling() == config_spectrum_sampling);
  BOOST_CHECK(fm.spectral_grid());
  // The pixels of the window, and only band 0 has any.
  SpectralDomain sd = fm.spectral_domain(0);
  BOOST_CHECK(sd.data().rows() > 0);
  BOOST_CHECK(min(sd.wavenumber()) >= 13000.0 - 1e-6);
  BOOST_CHECK(max(sd.wavenumber()) <= 13003.0 + 1e-6);
  BOOST_CHECK(!fm.stacked_pixel_range(1));
  BOOST_CHECK(!fm.stacked_pixel_range(2));
  // The spectra announced to observers, in order: the RT on the high
  // resolution grid, interpolated, after each spectrum effect, convolved.
  SpectrumNames obs;
  fm.add_observer(obs);
  Spectrum r0 = fm.radiance(0, true);
  fm.remove_observer(obs);
  BOOST_REQUIRE(obs.name.size() >= 3);
  BOOST_CHECK_EQUAL(obs.name.front(), "high_res_rt");
  BOOST_CHECK_EQUAL(obs.name[1], "high_res_interpolated");
  BOOST_CHECK_EQUAL(obs.name.back(), "convolved");
  int neffect = 0;
  for(const auto& e : fm.spectrum_effect()[0])
    if(e)
      ++neffect;
  BOOST_CHECK_EQUAL(static_cast<int>(obs.name.size()), 3 + neffect);
  for(int i = 2; i < 2 + neffect; ++i)
    BOOST_CHECK(obs.name[static_cast<std::size_t>(i)].find(
                    "high_res_spec_effect_") == 0);
  BOOST_CHECK_EQUAL(obs.size.back(), sd.data().rows());
  // radiance_all is band 0 alone; with and without Jacobian the same.
  Spectrum all = fm.radiance_all(true);
  BOOST_CHECK_MATRIX_CLOSE(all.spectral_range().data(),
                           r0.spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE(fm.radiance_all().spectral_range().data(),
                           r0.spectral_range().data());
  // Without the Jacobian there is none left from the instrument and the
  // spectrum effects either, which have state vector elements of their own.
  // Origin: plan FD4, bug 166 (JPL #83)
  Spectrum rj = fm.radiance(0);
  BOOST_CHECK(!rj.spectral_range().data_ad().is_constant());
  BOOST_CHECK(r0.spectral_range().data_ad().is_constant());
  BOOST_CHECK(r0.spectral_domain().data_ad().is_constant());
  BOOST_CHECK(all.spectral_range().data_ad().is_constant());
  BOOST_CHECK_MATRIX_CLOSE(rj.spectral_range().data(),
                           r0.spectral_range().data());
  // apply_spectrum_corrections on the RT's output gives the radiance.
  Spectrum hres =
      s.rt->reflectance(fm.spectral_grid()->high_resolution_grid(0), 0, true);
  BOOST_CHECK_MATRIX_CLOSE(
      fm.apply_spectrum_corrections(hres, 0).spectral_range().data(),
      r0.spectral_range().data());
  BOOST_CHECK_THROW(fm.radiance(3), Exception);
  BOOST_CHECK(fm.print_to_string().find("StandardForwardModel") == 0);
  BOOST_CHECK(fm.subobject_list().size() >= 5);
  // Ready to use once constructed, setup_grid does nothing (DR13).
  StandardForwardModel fm2(config_instrument, s.swin, s.rt,
                           config_spectrum_sampling);
  BOOST_CHECK_EQUAL(static_cast<int>(fm2.spectrum_effect().size()), 3);
  const auto g2 = fm2.spectral_grid();
  BOOST_REQUIRE(g2);
  fm2.setup_grid();
  BOOST_CHECK(fm2.spectral_grid() == g2);
  BOOST_CHECK_MATRIX_CLOSE(fm2.spectral_domain(0).data(), sd.data());
  BOOST_CHECK_MATRIX_CLOSE(
      fm2.apply_spectrum_corrections(hres, 0).spectral_range().data(),
      fm2.radiance(0, true).spectral_range().data());
  // The setters. One for a part of the grid makes a new grid, with it.
  fm2.spectral_grid(fm.spectral_grid());
  BOOST_CHECK(fm2.spectral_grid() == fm.spectral_grid());
  fm2.radiative_transfer(s.rt);
  BOOST_CHECK(fm2.spectral_grid() == fm.spectral_grid());
  Array<double, 3> wrange(3, 1, 2);
  wrange = 0;
  wrange(0, 0, Range::all()) = 13000, 13001;
  fm2.spectral_window(boost::make_shared<SpectralWindowRange>(
      ArrayWithUnit<double, 3>(wrange, units::inv_cm)));
  BOOST_CHECK(fm2.spectral_grid() != fm.spectral_grid());
  const int nsmall = fm2.spectral_domain(0).data().rows();
  BOOST_CHECK_GT(nsmall, 0);
  BOOST_CHECK_LT(nsmall, sd.data().rows());
  fm2.instrument(config_instrument);
  fm2.spectrum_sampling(config_spectrum_sampling);
  BOOST_CHECK_EQUAL(fm2.spectral_domain(0).data().rows(), nsmall);
  // An archive from before 2.0 can be of a model whose grid wasn't made (with
  // a real RT: the stand-in can't be archived)
  fm2.radiative_transfer(config_rt);
  fm2.spectral_grid(boost::shared_ptr<ForwardModelSpectralGrid>());
  auto fmr = serialize_read_string<StandardForwardModel>(serialize_write_string(
      boost::shared_ptr<StandardForwardModel>(to_ptr(fm2))));
  BOOST_REQUIRE(fmr->spectral_grid());
  BOOST_CHECK_EQUAL(fmr->spectral_domain(0).data().rows(), nsmall);
  // Spectrum effects for 2 bands where there are 3.
  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> se(2);
  BOOST_CHECK_THROW(StandardForwardModel(config_instrument, s.swin, s.rt,
                                         config_spectrum_sampling, se),
                    Exception);
}

BOOST_AUTO_TEST_SUITE_END()

// Origin: plan F0 step 8, the timing baseline. A whole configuration's
// forward model, radiance and Jacobian of every channel, the same work
// script/numerical_baseline.py and script/timing_baseline.py do from Python,
// so the cost of the bindings is the difference of the two.
BOOST_FIXTURE_TEST_SUITE(standard_forward_model_timing,
                         LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(timing)
{
  REFRACTOR_SKIP_UNLESS(timing_tests_enabled(), timing_test_skip_reason);
  AccumulatedTimer tm("Forward model, every channel, with Jacobian");
  for(int i = 0; i < config_forward_model->num_channels(); ++i) {
    FunctionTimer ft = tm.function_timer();
    Spectrum s = config_forward_model->radiance(i, false);
    BOOST_CHECK(s.spectral_range().data_ad().number_variable() > 0);
  }
  std::cout << tm << "\n";
}

BOOST_AUTO_TEST_SUITE_END()

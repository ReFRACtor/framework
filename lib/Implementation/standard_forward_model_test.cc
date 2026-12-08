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
  turn_on_logger();                // Have log output show up.

  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3,1,2);
  // Note we really do mean have the second two spectral windows 0. 
  // This has the effect of only including a single band in the
  // forward model calculation.
  swind.value = 
    12950.0, 13190.0,
    0, 0,
    0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));
  IfstreamCs expected(test_data_dir() + "expected/standard_forward_model/radiance_and_jacobian");
  HdfFile cfg(test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(low_rt, high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift>
    doppler(new SolarDopplerShiftPolynomial(t, lat, solar_zen, solar_az,
                                            elevation, constant));
  HdfFile hdf_static_input(test_data_dir() + "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(new SolarAbsorptionTable(hdf_static_input, "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22 ;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial>
    continuum(new SolarContinuumPolynomial(param));

  std::vector<std::vector<boost::shared_ptr<SpectrumEffect> > > spec_effect;
  for (int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect> > spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }

  StandardForwardModel fm(config_instrument, swin, rt, config_spectrum_sampling, spec_effect);
  fm.setup_grid();
  Array<double, 1> rad_expect;
  expected >> rad_expect;
  Array<double, 1> rad(fm.radiance_all(true).spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad, rad_expect, 1e-7);
}

BOOST_AUTO_TEST_CASE(radiance_and_jacobian)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  turn_on_logger();                // Have log output show up.

  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3,1,2);
  // Note we really do mean have the second two spectral windows 0. 
  // This has the effect of only including a single band in the
  // forward model calculation.
  swind.value = 
    12950.0, 13190.0,
    0, 0,
    0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));

  IfstreamCs expected(test_data_dir() + "expected/standard_forward_model/radiance_and_jacobian");
  HdfFile cfg(test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(low_rt, high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift>
    doppler(new SolarDopplerShiftPolynomial(t, lat, solar_zen, solar_az,
                                            elevation, constant));
  HdfFile hdf_static_input(test_data_dir() + "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(new SolarAbsorptionTable(hdf_static_input, "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22 ;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial>
    continuum(new SolarContinuumPolynomial(param));

  std::vector<std::vector<boost::shared_ptr<SpectrumEffect> > > spec_effect;
  for (int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect> > spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }

  StandardForwardModel fm(config_instrument, swin, rt, config_spectrum_sampling, spec_effect);
  fm.setup_grid();
  ArrayAd<double, 1> rad(fm.radiance_all().spectral_range().data_ad());
  if(false) {                        // Print out in case we need to update
                                // expected results
    std::ofstream expt_out(test_data_dir() + "expected/standard_forward_model/radiance_and_jacobian");
    expt_out << std::setprecision(20) << std::scientific
             << "# Radiance" << std::endl
             << rad.value() << std::endl
             << "# Jacobian" << std::endl
             << rad.jacobian() << std::endl;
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
  if(!have_serialize_supported())
    return;
  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3,1,2);
  // Note we really do mean have the second two spectral windows 0. 
  // This has the effect of only including a single band in the
  // forward model calculation.
  swind.value = 
    12950.0, 13190.0,
    0, 0,
    0, 0;
  boost::shared_ptr<SpectralWindow> swin(new SpectralWindowRange(swind));
  IfstreamCs expected(test_data_dir() + "expected/standard_forward_model/radiance_and_jacobian");
  HdfFile cfg(test_data_dir() + "lua/example_static_input.h5");
  boost::shared_ptr<RadiativeTransfer> rt(new LsiRt(low_rt, high_rt, cfg));
  ptime t(date(2006, 9, 14), time_duration(12, 27, 22, 1000));
  DoubleWithUnit lat(77.1828918457, units::deg);
  DoubleWithUnit solar_zen(74.128288269, units::deg);
  DoubleWithUnit solar_az(167.495071411, units::deg);
  DoubleWithUnit elevation(416, units::m);
  DefaultConstant constant;
  boost::shared_ptr<SolarDopplerShift>
    doppler(new SolarDopplerShiftPolynomial(t, lat, solar_zen, solar_az,
                                            elevation, constant));
  HdfFile hdf_static_input(test_data_dir() + "../../../input/common/input/l2_solar_model.h5");
  boost::shared_ptr<SolarAbsorptionSpectrum> absorption(new SolarAbsorptionTable(hdf_static_input, "Solar/Absorption/Absorption_1"));
  ArrayWithUnit<double, 1> param;
  param.value.resize(6);
  param.value(0) = 8.83596E21;
  param.value(1) = -9.48206E20;
  param.value(2) = -1.517E22;
  param.value(3) = 1.74114E22 ;
  param.value(4) = -7.73485E21;
  param.value(5) = 1.2313E21;
  param.units = ph / (s * m * m * micron);
  boost::shared_ptr<SolarContinuumPolynomial>
    continuum(new SolarContinuumPolynomial(param));

  std::vector<std::vector<boost::shared_ptr<SpectrumEffect> > > spec_effect;
  for (int sidx = 0; sidx < swind.value.rows(); sidx++) {
    std::vector<boost::shared_ptr<SpectrumEffect> > spec_sp_eff;
    boost::shared_ptr<SpectrumEffect> solar_model(new SolarAbsorptionAndContinuum(doppler, absorption, continuum));
    spec_sp_eff.push_back(solar_model);
    spec_effect.push_back(spec_sp_eff);
  }

  boost::shared_ptr<StandardForwardModel> fm =
    boost::make_shared<StandardForwardModel>(config_instrument, swin, rt,
					     config_spectrum_sampling,
					     spec_effect);
  fm->setup_grid();
  Array<double, 1> rad_expect;
  expected >> rad_expect;
  // XML is a bit larger here, because the particular object has
  // the solar model as full tables rather than pointing to a
  // file. Use the binary version here instead.
  std::string d = serialize_write_binary(fm);
  if(false)
    std::cerr << d;
  boost::shared_ptr<StandardForwardModel> fmr =
    boost::dynamic_pointer_cast<StandardForwardModel>(serialize_read_binary(d));
  turn_on_logger();                // Have log output show up.
  Array<double, 1> rad(fmr->radiance_all(true).spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE_TOL(rad, rad_expect, 1e-7);
}


// Origin: plan FT4, triage A6. The forward model's own work (the high
// resolution grid, the spectrum effects, the instrument model, the
// stacking of bands) on a small window of the A band from the Lambertian
// configuration fixture, against finite differences. The RT is a small
// stand-in whose reflectance is the fixture ground's albedo times a
// smooth function of wavenumber: an RT with the atmosphere takes seconds
// per radiance in Debug, and the RTs have their own derivative tests
// (derivative_all/rt).
namespace {
class AlbedoRt : public RadiativeTransfer {
public:
  AlbedoRt(const boost::shared_ptr<Ground>& G) : ground(G) {}
  virtual int number_stokes() const { return 1; }
  virtual int number_spectrometer() const { return 3; }
  virtual ArrayAd<double, 2> stokes_and_jacobian
  (const SpectralDomain& Spec_domain, int Spec_index) const
  {
    Array<double, 1> wn(Spec_domain.wavenumber());
    ArrayAd<double, 2> res;
    for(int i = 0; i < wn.rows(); ++i) {
      AutoDerivative<double> a = ground->surface_parameter(wn(i), Spec_index)(0);
      if(i == 0)
        res.resize(wn.rows(), 1, a.number_variable());
      res(i, 0) = a * (1 + 0.1 * sin(wn(i) / 3));
    }
    return res;
  }
  virtual Array<double, 2> stokes(const SpectralDomain& Spec_domain,
                                  int Spec_index) const
  { return stokes_and_jacobian(Spec_domain, Spec_index).value(); }
  virtual Spectrum reflectance(const SpectralDomain& Spec_domain,
                               int Spec_index, bool Skip_jacobian = false)
    const
  {
    ArrayAd<double, 2> s = stokes_and_jacobian(Spec_domain, Spec_index);
    ArrayAd<double, 1> r(s(Range::all(), 0));
    if(Skip_jacobian)
      r = ArrayAd<double, 1>(r.value().copy());
    return Spectrum(Spec_domain, SpectralRange(r.copy(), Unit("sr^-1")));
  }
  virtual void print(std::ostream& Os, bool UNUSED(Short_form) = false) const
  { Os << "AlbedoRt"; }
  boost::shared_ptr<Ground> ground;
};

class SmallWindowFm {
public:
  SmallWindowFm(const ConfigurationFixture& F)
  {
    ArrayWithUnit<double, 3> swind;
    swind.units = units::inv_cm;
    swind.value.resize(3, 1, 2);
    // A band only: the other two windows empty.
    swind.value = 13000.0, 13003.0,
                  0, 0,
                  0, 0;
    swin = boost::make_shared<SpectralWindowRange>(swind);
    rt = boost::make_shared<AlbedoRt>(F.config_ground);
    auto cfm = boost::dynamic_pointer_cast<StandardForwardModel>
      (F.config_forward_model);
    BOOST_REQUIRE(cfm);
    fm = boost::make_shared<StandardForwardModel>
      (F.config_instrument, swin, rt, F.config_spectrum_sampling,
       cfm->spectrum_effect());
    fm->setup_grid();
  }
  boost::shared_ptr<SpectralWindow> swin;
  boost::shared_ptr<RadiativeTransfer> rt;
  boost::shared_ptr<StandardForwardModel> fm;
};

// Records the names of the spectra the forward model announces.
class SpectrumNames : public Observer<boost::shared_ptr<NamedSpectrum> > {
public:
  virtual void notify_update(const boost::shared_ptr<NamedSpectrum>& S)
  { name.push_back(S->name()); size.push_back(S->spectral_range().data().rows()); }
  std::vector<std::string> name;
  std::vector<int> size;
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
      if(nm(i).find(n) != std::string::npos) {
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
  Array<double, 1> step_disp =
    step_for(*config_state_vector, epsilon,
             {"Instrument Dispersion A-Band Offset"});
  // The first and last pixels are left out: their instrument line shape
  // reaches past the high resolution grid of so small a window (the
  // instrument logs "ILS center range ... exceeds the bounds").
  int npix = s.fm->spectral_domain(0).data().rows();
  BOOST_REQUIRE(npix > 4);
  Range inner(1, npix - 2);
  auto f = [&] {
    ArrayAd<double, 1> r(s.fm->radiance_all().spectral_range().data_ad());
    return ArrayAd<double, 1>(r(inner)).copy(); };
  auto v = [&] {
    Array<double, 1> r(s.fm->radiance_all(true).spectral_range().data());
    return Array<double, 1>(r(inner).copy()); };
  Array<double, 1> x0 = config_state_vector->state().copy();
  check_state_vector_jacobian(*config_state_vector, x0, step,
     std::vector<StateVectorJacobianCheck>{
       {"StandardForwardModel radiance, albedo", f, 1e-6, 1e-12, v}});
  check_state_vector_jacobian(*config_state_vector, x0, step_disp,
     std::vector<StateVectorJacobianCheck>{
       {"StandardForwardModel radiance, dispersion", f, 2e-2, 1e-12, v}});
  BOOST_TEST_MESSAGE("small_window_jacobian "
     << std::chrono::duration<double>(std::chrono::steady_clock::now()
                                      - start).count() << " s");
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
  BOOST_CHECK_EQUAL(fm.spectral_domain_type_preference(),
                    config_instrument->pixel_spectral_domain(0)
                    .type_preference());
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
  BOOST_CHECK_EQUAL((int) obs.name.size(), 3 + neffect);
  for(int i = 2; i < 2 + neffect; ++i)
    BOOST_CHECK(obs.name[i].find("high_res_spec_effect_") == 0);
  BOOST_CHECK_EQUAL(obs.size.back(), sd.data().rows());
  // radiance_all is band 0 alone; with and without Jacobian the same.
  Spectrum all = fm.radiance_all(true);
  BOOST_CHECK_MATRIX_CLOSE(all.spectral_range().data(), r0.spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE(fm.radiance_all().spectral_range().data(),
                           r0.spectral_range().data());
  // apply_spectrum_corrections on the RT's output gives the radiance.
  Spectrum hres = s.rt->reflectance(fm.spectral_grid()->high_resolution_grid(0),
                                    0, true);
  BOOST_CHECK_MATRIX_CLOSE(fm.apply_spectrum_corrections(hres, 0)
                           .spectral_range().data(), r0.spectral_range().data());
  BOOST_CHECK_THROW(fm.radiance(3), Exception);
  BOOST_CHECK(fm.print_to_string().find("StandardForwardModel") == 0);
  BOOST_CHECK(fm.subobject_list().size() >= 5);
  // Without setup_grid nothing can be computed.
  StandardForwardModel fm2(config_instrument, s.swin, s.rt,
                           config_spectrum_sampling);
  BOOST_CHECK_EQUAL((int) fm2.spectrum_effect().size(), 3);
  BOOST_CHECK_THROW(fm2.spectral_domain(0), Exception);
  BOOST_CHECK_THROW(fm2.radiance(0), Exception);
  BOOST_CHECK_THROW(fm2.apply_spectrum_corrections(hres, 0), Exception);
  // The setters.
  fm2.spectral_grid(fm.spectral_grid());
  BOOST_CHECK_MATRIX_CLOSE(fm2.spectral_domain(0).data(), sd.data());
  fm2.instrument(config_instrument);
  fm2.spectral_window(s.swin);
  fm2.radiative_transfer(s.rt);
  fm2.spectrum_sampling(config_spectrum_sampling);
  // Spectrum effects for 2 bands where there are 3.
  std::vector<std::vector<boost::shared_ptr<SpectrumEffect> > > se(2);
  BOOST_CHECK_THROW(StandardForwardModel(config_instrument, s.swin, s.rt,
                                         config_spectrum_sampling, se),
                    Exception);
}

BOOST_AUTO_TEST_SUITE_END()

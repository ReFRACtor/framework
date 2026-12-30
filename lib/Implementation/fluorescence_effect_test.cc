#include "fluorescence_effect.h"
#include <sstream>
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include "state_mapping_log.h"
#include "state_mapping_linear.h"
#include "serialized_configuration_fixture.h"
#include <boost/shared_ptr.hpp>
#include "simple_fixed_spectrum_sampling.h"
#include "fluorescence_fixture.h"
// Origin: F0 step 9, bug 183 (a sibling): a second inclusion checks the
// include guard
#include "fluorescence_fixture.h"
#include "forward_model_spectral_grid.h"
#include "stokes_coefficient_constant.h"
#include "deep_copy.h"
#include "fp_exception.h"
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(fluorescence_effect, FluorescenceFixture)

BOOST_AUTO_TEST_CASE(creation)
{

  Array<double, 1> coeff(2);
  coeff = -1.35039e-09, 0.0016;
  DoubleWithUnit lza(0, units::deg);
  int sensor_index = 0;
  DoubleWithUnit reference_wn(13245.0, units::inv_cm);
  Unit conv_unit("W / cm^2 / sr / cm^-1");
  Array<double, 2> stokes_coeff_v(4, 3);
  stokes_coeff_v = 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0;
  boost::shared_ptr<StokesCoefficient> stokes_coeff(
      new StokesCoefficientConstant(stokes_coeff_v));
  FluorescenceEffect fluor_created(
      coeff, boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere),
      stokes_coeff, lza, sensor_index, reference_wn, conv_unit);

  BOOST_CHECK_MATRIX_CLOSE(config_fluor->coefficient().value(),
                           fluor_created.coefficient().value());
}

BOOST_AUTO_TEST_CASE(small_range)
{
  Array<double, 1> coeff(2);
  coeff = -1.35039e-09, 0.0016;
  DoubleWithUnit lza(0, units::deg);
  int sensor_index = 0;
  DoubleWithUnit reference_wn(13245.0, units::inv_cm);
  Unit conv_unit("W / cm^2 / sr / cm^-1");

  // Loop over small range of wavenumbers
  boost::shared_ptr<SpectrumSampling> spec_samp(new SimpleFixedSpectrumSampling(
      12930.15, 12931.14, 0.01, 12930.15, 12931.14, 0.01, 12930.15, 12931.14,
      0.01));
  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              spec_samp);
  int num_jac = 2;
  SpectralDomain sd =
      spec_samp->spectral_domain(0, lowres_grid(0), high_res_extension(0));
  ArrayAd<double, 1> spec_range(sd.data().rows(), num_jac);
  spec_range.value() = 0.0;
  spec_range.jacobian() = 0.0;

  // Units as they weould be after solar model SpectrumEffect has run before FluorescenceEffect
  Unit rad_units(
      "ph / s / m^2 / micron W / (cm^-1) / (ph / (s) / (micron)) sr^-1");
  Spectrum spec(sd, SpectralRange(spec_range, rad_units));

  Array<double, 2> stokes_coeff_v(4, 3);
  stokes_coeff_v = 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0;

  boost::shared_ptr<StokesCoefficient> stokes_coeff(
      new StokesCoefficientConstant(stokes_coeff_v));
  // We copy the atmosphere. This has the effect of creating an
  // atmosphere in the same state, but not attached to a state
  // vector. Since we are going to create our own state vector
  // shortly, this is what we want.
  boost::shared_ptr<AtmosphereStandard> config_atm_oco =
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  boost::shared_ptr<AtmosphereStandard> atm =
      detached_copy(config_atm_oco, config_state_vector);
  FluorescenceEffect fluor_created(coeff, atm, stokes_coeff, lza, sensor_index,
                                   reference_wn, conv_unit);

  // Set up statevector stuff so that we can properly
  // test the jacobians going through our created fluorescence
  // class
  StateVector sv;
  sv.add_observer(fluor_created);
  Array<double, 1> x(num_jac);
  x(Range(0, 1)) = coeff(Range::all());
  sv.update_state(x);

  fluor_created.apply_effect(spec, fg);

  IfstreamCs expt_contrib_file(test_data_dir() +
                               "expected/fluorescence_effect/fluor_contrib");
  Array<double, 1> expt_contrib;
  expt_contrib_file >> expt_contrib;

  BOOST_CHECK_MATRIX_CLOSE_TOL(fluor_created.contribution().value(),
                               expt_contrib, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(spec.spectral_range().data_ad().value(),
                               expt_contrib, 1e-12);

  IfstreamCs expt_jac_file(
      test_data_dir() + "expected/fluorescence_effect/fluor_contrib_jacobian");
  Array<double, 2> expt_jacobian;
  expt_jac_file >> expt_jacobian;

  BOOST_CHECK_MATRIX_CLOSE_TOL(fluor_created.contribution().jacobian(),
                               expt_jacobian, 1e-8);
}

BOOST_AUTO_TEST_CASE(timing)
{
  REFRACTOR_SKIP_UNLESS(timing_tests_enabled(), timing_test_skip_reason);
  ForwardModelSpectralGrid fg(config_instrument, config_spectral_window,
                              config_spectrum_sampling);
  AtmosphereStandard& atm =
      dynamic_cast<AtmosphereStandard&>(*config_atmosphere);
  SpectralDomain sd = config_spectrum_sampling->spectral_domain(
      0, lowres_grid(0), high_res_extension(0));
  blitz::Array<double, 1> wn_arr(sd.data());

  for(int i = 0; i < wn_arr.rows(); i++) {
    ArrayAd<double, 1> od = atm.optical_depth_wrt_rt(wn_arr(i), 0);
    if(i % 1000 == 0)
      std::cerr << "Done with " << i << "\n" << atm.timer_info() << "\n";
  }

  // As many Jacobian columns as the configuration's state vector (the
  // fixed 114 of an older configuration no longer matched: a Blitz shape
  // check failed when the fluorescence's Jacobian was added)
  int num_jac = config_state_vector->state().rows();
  ArrayAd<double, 1> spec_range(wn_arr.rows(), num_jac);
  spec_range.value() = 0.0;
  spec_range.jacobian() = 0.0;

  // Origin: F0 step 9a, bug 5. Units as they are in this configuration
  // after its solar model has run (its fluorescence is retrieved in
  // "ph / s / m^2 / micron sr^-1", fluorescence_example_config.py). The
  // case had small_range's units, those of a solar model in W: not
  // commensurate with this configuration's retrieval unit, so
  // apply_effect threw "Units that are not commensurate".
  Unit conv_unit("ph / s / m^2 / micron sr^-1");
  Spectrum spec(SpectralDomain(wn_arr), SpectralRange(spec_range, conv_unit));

  AccumulatedTimer tm("FluorescenceEffect");
  {
    FunctionTimer ft = tm.function_timer();
    config_fluor->apply_effect(spec, fg);
  }
  std::cerr << tm << "\n";
  // The fluorescence was added to the zero spectrum
  BOOST_CHECK(max(abs(spec.spectral_range().data())) > 0);
}

namespace {
// small_range's setup, for the cases below
class FluorSetup {
public:
  explicit FluorSetup(const FluorescenceFixture& F)
  {
    spec_samp.reset(new SimpleFixedSpectrumSampling(12930.15, 12931.14, 0.01,
                                                    12930.15, 12931.14, 0.01,
                                                    12930.15, 12931.14, 0.01));
    fg.reset(new ForwardModelSpectralGrid(F.config_instrument,
                                          F.config_spectral_window, spec_samp));
    sd = spec_samp->spectral_domain(0, F.lowres_grid(0),
                                    F.high_res_extension(0));
    Array<double, 2> stokes_coeff_v(3, 4);
    stokes_coeff_v = 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0;
    stokes_coeff.reset(new StokesCoefficientConstant(stokes_coeff_v));
    atm = detached_copy(
        boost::dynamic_pointer_cast<AtmosphereStandard>(F.config_atmosphere),
        F.config_state_vector);
  }
  boost::shared_ptr<FluorescenceEffect>
  create(const Array<double, 1>& Coeff,
         const boost::shared_ptr<StateMapping>& Map =
             boost::make_shared<StateMappingLinear>())
  {
    return boost::make_shared<FluorescenceEffect>(
        Coeff, atm, stokes_coeff, DoubleWithUnit(0, units::deg), 0,
        DoubleWithUnit(13245.0, units::inv_cm), Unit("W / cm^2 / sr / cm^-1"),
        Map);
  }
  // The effect applied to a zero spectrum with N Jacobian columns
  Spectrum apply(const FluorescenceEffect& F, int N)
  {
    ArrayAd<double, 1> r(sd.data().rows(), N);
    r.value() = 0;
    r.jacobian() = 0;
    Spectrum spec(sd, SpectralRange(r, Unit("ph / s / m^2 / micron W / (cm^-1) "
                                            "/ (ph / (s) / (micron)) sr^-1")));
    F.apply_effect(spec, *fg);
    return spec;
  }
  boost::shared_ptr<SpectrumSampling> spec_samp;
  boost::shared_ptr<ForwardModelSpectralGrid> fg;
  SpectralDomain sd;
  boost::shared_ptr<StokesCoefficient> stokes_coeff;
  boost::shared_ptr<AtmosphereStandard> atm;
};
}

// Origin: plan FT4, triage A13. Names, identifier, the accessors and
// their uncertainties.
BOOST_AUTO_TEST_CASE(names_and_accessors)
{
  FluorSetup s(*this);
  Array<double, 1> coeff(2);
  coeff = -1.35039e-09, 0.0016;
  boost::shared_ptr<FluorescenceEffect> f = s.create(coeff);
  BOOST_CHECK_EQUAL(f->sub_state_identifier(), "fluorescence");
  BOOST_CHECK_EQUAL(f->name(), "fluorescence_effect");
  BOOST_CHECK_EQUAL(f->fluorescence_at_reference(), coeff(0));
  BOOST_CHECK_EQUAL(f->fluorescence_slope(), coeff(1));
  // Not attached: no uncertainty
  BOOST_CHECK_EQUAL(f->fluorescence_at_reference_uncertainty(), 0);
  BOOST_CHECK_EQUAL(f->fluorescence_slope_uncertainty(), 0);
  StateVector sv;
  sv.add_observer(*f);
  Array<double, 1> x(2);
  x = -2e-9, 0.002;
  Array<double, 2> cov(2, 2);
  cov = 4e-20, 0, 0, 9e-8;
  sv.update_state(x, cov);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "Fluorescence Surface Coefficient 1");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(1),
                    "Fluorescence Surface Coefficient 2");
  BOOST_CHECK_EQUAL(f->fluorescence_at_reference(), -2e-9);
  BOOST_CHECK_EQUAL(f->fluorescence_slope(), 0.002);
  BOOST_CHECK_CLOSE(f->fluorescence_at_reference_uncertainty(), 2e-10, 1e-10);
  BOOST_CHECK_CLOSE(f->fluorescence_slope_uncertainty(), 3e-4, 1e-10);
  // The contribution is fs_ref * (1 + slope * (wn - ref)) times the O2
  // transmission: doubling fs_ref doubles it
  Array<double, 1> c1(s.apply(*f, 2).spectral_range().data().copy());
  BOOST_CHECK(max(abs(c1)) > 0);
  x(0) *= 2;
  sv.update_state(x, cov);
  Array<double, 1> c2(s.apply(*f, 2).spectral_range().data().copy());
  BOOST_CHECK_MATRIX_CLOSE_TOL(c2, (Array<double, 1>(2.0 * c1)),
                               1e-12 * max(abs(c2)));
}

// Origin: FT4 part 2; F0 step 9, bug 122. FluorescenceEffect took a
// StateMapping and never applied it: apply_effect and the accessors used
// the retrieval view, so with StateMappingLog the fluorescence added was
// log(F). Shown with a positive F (the log needs one): the effect with
// the log mapping equals the one with the linear mapping for the same F.
BOOST_AUTO_TEST_CASE(log_mapping)
{
  FluorSetup s(*this);
  Array<double, 1> coeff(2);
  coeff = 1.35039e-09, 0.0016;
  boost::shared_ptr<FluorescenceEffect> flin = s.create(coeff);
  boost::shared_ptr<FluorescenceEffect> flog =
      s.create(coeff, boost::make_shared<StateMappingLog>());
  // The retrieval view is the log, as the mapping says
  BOOST_CHECK_CLOSE(flog->coefficient().value()(0), log(coeff(0)), 1e-10);
  BOOST_CHECK_CLOSE(flog->fluorescence_at_reference(), coeff(0), 1e-8);
  BOOST_CHECK_CLOSE(flog->fluorescence_slope(), coeff(1), 1e-8);
  Array<double, 1> clin(s.apply(*flin, 0).spectral_range().data().copy());
  Array<double, 1> clog(s.apply(*flog, 0).spectral_range().data().copy());
  BOOST_CHECK(max(abs(clin)) > 0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(clog, clin, 1e-8 * max(abs(clin)));
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(print_and_subobjects)
{
  // FluorescenceEffect::print(Os) hides SpectrumEffect::print(Os, bool)
  // rather than overriding it (known, F0 step 9), so call it by name
  std::ostringstream os;
  config_fluor->FluorescenceEffect::print(os);
  BOOST_CHECK(os.str().find("FluorescenceEffect") == 0);
  BOOST_CHECK(os.str().contains("Zenith angle"));
  BOOST_CHECK(check_snapshot("print", os.str()));
  std::vector<boost::shared_ptr<GenericObject>> sub =
      config_fluor->subobject_list();
  BOOST_REQUIRE_EQUAL(sub.size(), 2u);
  BOOST_CHECK(sub[0] ==
              boost::dynamic_pointer_cast<GenericObject>(config_atmosphere));
}

// An atmosphere of another class was a null pointer that apply_effect used,
// and one coefficient was read as two.
// Origin: review pass 1, I24
BOOST_AUTO_TEST_CASE(constructor_checks)
{
  Array<double, 1> coeff(2), one(1);
  coeff = -1.35039e-09, 0.0016;
  one = 1;
  Array<double, 2> stokes(1, 3);
  stokes = 1, 0, 0;
  auto sc = boost::make_shared<StokesCoefficientConstant>(stokes);
  DoubleWithUnit lza(0, units::deg), ref(13245.0, units::inv_cm);
  Unit u("W / cm^2 / sr / cm^-1");
  CHECK_THROW_EXCEPTION_CONTAINS(
      FluorescenceEffect(coeff, boost::shared_ptr<AtmosphereStandard>(), sc,
                         lza, 0, ref, u),
      "needs an AtmosphereStandard");
  CHECK_THROW_EXCEPTION_CONTAINS(
      FluorescenceEffect(
          one,
          boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere),
          sc, lza, 0, ref, u),
      "needs 2 coefficients, got 1");
}

BOOST_AUTO_TEST_SUITE_END()

#include "unit.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "serialized_configuration_fixture.h"

#include "hdf_file.h"
#include "raman_sioris.h"

#include "standard_forward_model.h"
#include "simple_fixed_spectrum_sampling.h"
#include "ground_lambertian.h"
#include "default_constant.h"
#include "absorber_absco.h"
#include "state_mapping_log.h"
#include "solar_absorption_and_continuum.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Gives the test the protected apply_raman_effect, as a Python subclass
// (refractor-muses' MusesRaman) has it.
class RamanSiorisEffectOpen : public RamanSiorisEffect {
public:
  using RamanSiorisEffect::apply_raman_effect;
  using RamanSiorisEffect::RamanSiorisEffect;
};

// The configuration's solar tables have 12700 to 13300 cm^-1. The grids of
// these tests are wider, for which the tables throw. This continues a table
// with the straight line through its last two points.
template<class F>
Spectrum continue_table(const SpectralDomain& Spec_domain, F Table)
{
  const double lo = 12700, hi = 13300, step = 1e-3;
  Array<double, 1> wn(Spec_domain.wavenumber());
  Array<double, 1> end(4), inside(wn.shape());
  end = lo, lo + step, hi - step, hi;
  inside = where(wn < lo, lo, where(wn > hi, hi, wn));
  Array<double, 1> yend(
      Table(SpectralDomain(end, units::inv_cm)).spectral_range().data());
  SpectralRange r(
      Table(SpectralDomain(inside, units::inv_cm)).spectral_range());
  Array<double, 1> y(r.data().copy());
  y += where(wn < lo, (yend(1) - yend(0)) / step * (wn - lo), 0.0) +
       where(wn > hi, (yend(3) - yend(2)) / step * (wn - hi), 0.0);
  return Spectrum(Spec_domain, SpectralRange(y, r.units()));
}

class WideSolarContinuum : public SolarContinuumSpectrum {
public:
  explicit WideSolarContinuum(
      const boost::shared_ptr<SolarContinuumSpectrum>& Table)
    : table(Table)
  {
  }
  Spectrum
  solar_continuum_spectrum(const SpectralDomain& Spec_domain) const override
  {
    return continue_table(Spec_domain, [this](const SpectralDomain& D) {
      return table->solar_continuum_spectrum(D);
    });
  }

private:
  boost::shared_ptr<SolarContinuumSpectrum> table;
};

class WideSolarAbsorption : public SolarAbsorptionSpectrum {
public:
  explicit WideSolarAbsorption(
      const boost::shared_ptr<SolarAbsorptionSpectrum>& Table)
    : table(Table)
  {
  }
  Spectrum
  solar_absorption_spectrum(const SpectralDomain& Spec_domain) const override
  {
    return continue_table(Spec_domain, [this](const SpectralDomain& D) {
      return table->solar_absorption_spectrum(D);
    });
  }

private:
  boost::shared_ptr<SolarAbsorptionSpectrum> table;
};

boost::shared_ptr<SolarModel>
wide_solar_model(const boost::shared_ptr<SpectrumEffect>& Solar)
{
  auto s = boost::dynamic_pointer_cast<SolarAbsorptionAndContinuum>(Solar);
  BOOST_REQUIRE(s);
  return boost::make_shared<SolarAbsorptionAndContinuum>(
      s->doppler_shift_ptr(),
      boost::make_shared<WideSolarAbsorption>(s->absorption_spectrum_ptr()),
      boost::make_shared<WideSolarContinuum>(s->continuum_spectrum_ptr()));
}
}

BOOST_FIXTURE_TEST_SUITE(raman_sioris, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(offline_data)
{
  // Unit test data was converted from test_raman_input.dat file from MUSES OMI code in idl-retrieve
  // that was originally provided by Xiong Liu
  HdfFile offline_file(test_data_dir() +
                       "/in/raman_sioris/offline_test_data.h5");

  [[maybe_unused]] int nw = offline_file.read_field<int>("/nw");
  [[maybe_unused]] int nz = offline_file.read_field<int>("/nz");
  double sza = offline_file.read_field<double>("/sza");
  double vza = offline_file.read_field<double>("/vza");
  double sca = offline_file.read_field<double>("/sca");

  Array<double, 1> ts = offline_file.read_field<double, 1>("/ts");
  Array<double, 1> rhos = offline_file.read_field<double, 1>("/rhos");

  Array<double, 1> wave = offline_file.read_field<double, 1>("/wave");
  Array<double, 1> sol = offline_file.read_field<double, 1>("/sol");

  Array<double, 2> taus = offline_file.read_field<double, 2>("/taus");

  bool do_upwelling = true;
  double albedo = 0.5;

  SpectralDomain wave_sd(wave, units::nm);

  Array<double, 1> rspec_calc =
      FullPhysics::compute_raman_sioris(sza, vza, sca, albedo, do_upwelling, ts,
                                        rhos, wave_sd, wave_sd, sol, taus);

  Array<double, 1> rspec_expt = offline_file.read_field<double, 1>("rspec");

  BOOST_CHECK_MATRIX_CLOSE_TOL(rspec_expt, rspec_calc, 1e-6);

  // Origin: plan FT9 step 4f, bug list row 149: the message gives the
  // number of layers of total_optical_depth (its columns), not its rows
  Array<double, 2> taus_short(taus(Range::all(), Range(0, taus.cols() - 2)));
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::compute_raman_sioris(sza, vza, sca, albedo, do_upwelling, ts,
                                        rhos, wave_sd, wave_sd, sol,
                                        taus_short),
      "Number of total_optical_depth layers: " +
          std::to_string(taus.cols() - 1) + " does not match");
}

BOOST_AUTO_TEST_CASE(effect)
{
  int channel_idx = 0;
  double scale_factor = 1.9;

  // Convert this so we can access ->spectrum_effect
  boost::shared_ptr<StandardForwardModel> fm =
      boost::dynamic_pointer_cast<StandardForwardModel>(config_forward_model);

  // This is highly dependent on the solar model being the SpectrumEffect at this index
  boost::shared_ptr<SolarModel> solar_model =
      wide_solar_model(fm->spectrum_effect()[0][0]);

  // Cast to the object we need
  boost::shared_ptr<AtmosphereStandard> atm =
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);

  // Construct a rayleigh only atmosphere since we only need rayleigh scattering for Raman scattering
  boost::shared_ptr<Constant> constant(new DefaultConstant());
  boost::shared_ptr<AbsorberAbsco> absorber(new AbsorberAbsco(
      std::vector<boost::shared_ptr<AbsorberVmr>>(), atm->pressure_ptr(),
      atm->temperature_ptr(), atm->altitude_ptr(),
      std::vector<boost::shared_ptr<Absco>>(), constant));

  boost::shared_ptr<AtmosphereStandard> atm_rayleigh(new AtmosphereStandard(
      absorber, atm->pressure_ptr(), atm->temperature_ptr(),
      atm->rayleigh_ptr(), nullptr, atm->relative_humidity_ptr(), atm->ground(),
      nullptr, atm->altitude_ptr(), constant));
  auto g = boost::dynamic_pointer_cast<GroundLambertian>(atm->ground());
  // Set albedo to 1.0, to match expected test results.
  g->sub_state_vector_values()(0) = 1.0;
  g->sub_state_vector_values()(1) = 0;
  g->sub_state_vector_values()(2) = 1.0;
  g->sub_state_vector_values()(3) = 0;
  g->sub_state_vector_values()(4) = 1.0;
  g->sub_state_vector_values()(5) = 0;

  // Pull out angles we need
  DoubleWithUnit solar_zenith = config_level_1b->solar_zenith(channel_idx);
  DoubleWithUnit observation_zenith =
      config_level_1b->sounding_zenith(channel_idx);
  DoubleWithUnit relative_azimuth =
      config_level_1b->relative_azimuth(channel_idx);

  // Make a grid from 740 to 770 nm
  // The grid must be wide enough for the RamanSioris code to calculate any values
  Array<double, 1> grid_vals(30);
  double wave_nm = 740;
  for(int grid_idx = 0; grid_idx < grid_vals.rows(); grid_idx++) {
    grid_vals(grid_idx) = wave_nm++;
  }
  SpectralDomain sd = SpectralDomain(grid_vals, units::nm);
  double pad_amount = 0.1 * (sd.data()(sd.rows() - 1) - sd.data()(0));
  SpectralDomain padded_grid =
      sd.add_padding(DoubleWithUnit(pad_amount, units::nm));
  RamanSiorisEffect raman = RamanSiorisEffect(
      padded_grid, scale_factor, channel_idx, solar_zenith, observation_zenith,
      relative_azimuth, atm_rayleigh, solar_model);

  ForwardModelSpectralGrid fm_spec_grid(
      config_instrument, config_spectral_window, config_spectrum_sampling);

  int num_jac = 10;
  ArrayAd<double, 1> spec_range(sd.data().rows(), num_jac);
  spec_range.value() = 1.0;
  spec_range.jacobian() = 0.0;

  // Units don't matter here, but lets just assign something reasonable
  Unit rad_units(
      "ph / s / m^2 / micron W / (cm^-1) / (ph / (s) / (micron)) sr^-1");
  Spectrum spec(sd, SpectralRange(spec_range, rad_units));

  // Set up statevector stuff so that we can properly
  // test the jacobians going through our created fluorescence
  // class
  StateVector sv;
  sv.add_observer(raman);
  Array<double, 1> x(num_jac);
  x(Range(0, 0)) = scale_factor;
  sv.update_state(x);

  // Apply effect
  raman.apply_effect(spec, fm_spec_grid);

  Array<double, 1> applied_effect = spec.spectral_range().data();
  Array<double, 2> calc_jac(spec.spectral_range().data_ad().jacobian());

  // These are not special vals, just values computed after other testing looked okay and captured
  // for automatic testing. In fact this set up is probably not optimal as this feature should
  // be wider and not have so much null values on either end
  Array<double, 1> expt_vals(30);
  expt_vals = 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1.0409, 1.07519, 1.15625, 1.1122,
  1.07699, 1.06549, 1.02736, 1.01291, 1.00533, 1.00195, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1;

  BOOST_CHECK_MATRIX_CLOSE_TOL(expt_vals, applied_effect, 1e-5);

  // Check jacobian by doing and outside perturbation and comparing
  double perturbation = 0.001;

  ArrayAd<double, 1> spec_range_pert(sd.data().rows(), 0);
  spec_range_pert.value() = 1.0;
  Spectrum spec_pert(
      sd, SpectralRange(spec_range_pert, spec.spectral_range().units()));

  x(Range(0, 0)) = scale_factor + perturbation;
  sv.update_state(x);

  raman.apply_effect(spec_pert, fm_spec_grid);

  Array<double, 1> pert_effect = spec_pert.spectral_range().data();

  Array<double, 1> expt_jac((pert_effect - applied_effect) / perturbation);
  BOOST_CHECK_MATRIX_CLOSE_TOL(expt_jac, calc_jac(Range::all(), 0), 1e-10);

  // Origin: plan FT9 step 4d
  BOOST_CHECK_EQUAL(raman.sub_state_identifier(), "raman_sioris_1");
  BOOST_CHECK_EQUAL(raman.state_vector_name_i(0),
                    "Raman Sioris Scale Factor, Channel #1");
  BOOST_CHECK_EQUAL(raman.name(), "raman_sioris");
  std::vector<boost::shared_ptr<GenericObject>> sub = raman.subobject_list();
  BOOST_CHECK_EQUAL(sub.size(), 2u);
  BOOST_CHECK(sub[0] == atm_rayleigh);
  BOOST_CHECK(sub[1] == solar_model);
  // The class's own print, also through the generic one (os << raman),
  // which gave "SpectrumEffectImpBase" until the print override matched
  // the base's signature (F0 step 9)
  std::ostringstream os;
  raman.print(os);
  BOOST_CHECK(os.str().contains("RamanSiorisEffect"));
  BOOST_CHECK(check_snapshot("print", os.str()));
  std::ostringstream os2;
  os2 << raman;
  BOOST_CHECK_EQUAL(os2.str(), os.str());

  // Origin: F0 step 9, bug 122 (a sibling): apply_effect used the
  // retrieval view of the scale factor; with StateMappingLog it scaled
  // by log(scale factor), with a Jacobian with respect to the log. The
  // effect must be the linear one's, and the Jacobian the linear one's
  // times the scale factor (d s / d log(s) = s).
  {
    RamanSiorisEffect raman_log(padded_grid, scale_factor, channel_idx,
                                solar_zenith, observation_zenith,
                                relative_azimuth, atm_rayleigh, solar_model,
                                boost::make_shared<StateMappingLog>());
    StateVector sv_log;
    sv_log.add_observer(raman_log);
    Array<double, 1> xl(num_jac);
    xl = 0;
    xl(0) = log(scale_factor);
    sv_log.update_state(xl);
    ArrayAd<double, 1> spec_range_log(sd.data().rows(), num_jac);
    spec_range_log.value() = 1.0;
    spec_range_log.jacobian() = 0.0;
    Spectrum spec_log(sd, SpectralRange(spec_range_log, rad_units));
    raman_log.apply_effect(spec_log, fm_spec_grid);
    BOOST_CHECK_MATRIX_CLOSE_TOL(spec_log.spectral_range().data(),
                                 applied_effect, 1e-10);
    Array<double, 1> jlin(calc_jac(Range::all(), 0) * scale_factor);
    Array<double, 1> jlog(
        spec_log.spectral_range().data_ad().jacobian()(Range::all(), 0));
    BOOST_CHECK_MATRIX_CLOSE_TOL(jlog, jlin, 1e-10);
  }

  // Origin: plan FT9 step 4g
  // The Jacobian of the spectrum has the variables of the scale factor
  ArrayAd<double, 1> spec_range_bad(sd.data().rows(), num_jac - 3);
  spec_range_bad.value() = 1.0;
  spec_range_bad.jacobian() = 0.0;
  Spectrum spec_bad(
      sd, SpectralRange(spec_range_bad, spec.spectral_range().units()));
  CHECK_THROW_EXCEPTION_CONTAINS(raman.apply_effect(spec_bad, fm_spec_grid),
                                 "Need to have the same number of variables "
                                 "for Spec jacobian and scale_factor");
  // And the grid of the solar spectrum has at least two points
  Array<double, 1> one_wn(1);
  one_wn = 750.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      RamanSiorisEffect(SpectralDomain(one_wn, units::nm), scale_factor,
                        channel_idx, solar_zenith, observation_zenith,
                        relative_azimuth, atm_rayleigh, solar_model),
      "Solar_and_odepth_spec_domain too small, must be at least 2 points");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(compute_raman_sioris_checks)
{
  HdfFile offline_data(test_data_dir() +
                       "/in/raman_sioris/offline_test_data.h5");
  double sza = offline_data.read_field<double>("/sza");
  double vza = offline_data.read_field<double>("/vza");
  double sca = offline_data.read_field<double>("/sca");
  Array<double, 1> ts = offline_data.read_field<double, 1>("/ts");
  Array<double, 1> rhos = offline_data.read_field<double, 1>("/rhos");
  Array<double, 1> wave = offline_data.read_field<double, 1>("/wave");
  Array<double, 1> sol = offline_data.read_field<double, 1>("/sol");
  Array<double, 2> taus = offline_data.read_field<double, 2>("/taus");
  SpectralDomain wave_sd(wave, units::nm);
  int nz = ts.rows();
  int nw = wave.rows();
  // Each array has the number of layers or grid points of the others
  Array<double, 1> rhos_short(rhos(Range(0, nz - 2)));
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::compute_raman_sioris(sza, vza, sca, 0.5, true, ts,
                                        rhos_short, wave_sd, wave_sd, sol,
                                        taus),
      "Number of air_number_density layers: " + std::to_string(nz - 1) +
          " does not match the number of layers specified by the temperature "
          "layers: " +
          std::to_string(nz));
  Array<double, 1> sol_short(sol(Range(0, nw - 2)));
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::compute_raman_sioris(sza, vza, sca, 0.5, true, ts, rhos,
                                        wave_sd, wave_sd, sol_short, taus),
      "Number of solar_irradiance grid points: " + std::to_string(nw - 1) +
          " does not match the number of grid points: " + std::to_string(nw));
  Array<double, 2> taus_short(taus(Range(0, nw - 2), Range::all()));
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::compute_raman_sioris(sza, vza, sca, 0.5, true, ts, rhos,
                                        wave_sd, wave_sd, sol, taus_short),
      "Number of total_optical_depth grid points: " + std::to_string(nw - 1) +
          " does not match the number of grid points: " + std::to_string(nw));
  // A grid narrower than the edge the code needs
  Array<double, 1> narrow(2);
  narrow = 750.0, 750.1;
  Array<double, 1> sol2(2);
  sol2 = 1.0;
  Array<double, 2> taus2(2, nz);
  taus2 = 0.1;
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::compute_raman_sioris(
          sza, vza, sca, 0.5, true, ts, rhos, SpectralDomain(narrow, units::nm),
          SpectralDomain(narrow, units::nm), sol2, taus2),
      "The Solar_and_odepth_spec_domain is too small for the raman code");
  // and one of exactly the edge (review pass 1, R16)
  narrow = 1e7 / 13318.5, 1e7 / 13100.5;
  CHECK_THROW_EXCEPTION_CONTAINS(
      FullPhysics::compute_raman_sioris(
          sza, vza, sca, 0.5, true, ts, rhos, SpectralDomain(narrow, units::nm),
          SpectralDomain(narrow, units::nm), sol2, taus2),
      "It has to be greater than: 218");
}

// apply_raman_effect takes a temperature for each layer: one more or one
// fewer is refused (a Debug build aborted on Blitz's shape check, an
// optimized one read outside the array).
// Origin: F0 step 9, bug 91
BOOST_AUTO_TEST_CASE(apply_raman_effect_temperature_size)
{
  boost::shared_ptr<StandardForwardModel> fm =
      boost::dynamic_pointer_cast<StandardForwardModel>(config_forward_model);
  boost::shared_ptr<SolarModel> solar_model =
      wide_solar_model(fm->spectrum_effect()[0][0]);
  boost::shared_ptr<AtmosphereStandard> atm =
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  boost::shared_ptr<Constant> constant(new DefaultConstant());
  boost::shared_ptr<AbsorberAbsco> absorber(new AbsorberAbsco(
      std::vector<boost::shared_ptr<AbsorberVmr>>(), atm->pressure_ptr(),
      atm->temperature_ptr(), atm->altitude_ptr(),
      std::vector<boost::shared_ptr<Absco>>(), constant));
  boost::shared_ptr<AtmosphereStandard> atm_rayleigh(new AtmosphereStandard(
      absorber, atm->pressure_ptr(), atm->temperature_ptr(),
      atm->rayleigh_ptr(), nullptr, atm->relative_humidity_ptr(), atm->ground(),
      nullptr, atm->altitude_ptr(), constant));
  Array<double, 1> grid_vals(30);
  for(int i = 0; i < grid_vals.rows(); ++i)
    grid_vals(i) = 740 + i;
  SpectralDomain sd(grid_vals, units::nm);
  SpectralDomain padded_grid = sd.add_padding(DoubleWithUnit(2.9, units::nm));
  RamanSiorisEffectOpen raman(
      padded_grid, 1.9, 0, config_level_1b->solar_zenith(0),
      config_level_1b->sounding_zenith(0), config_level_1b->relative_azimuth(0),
      atm_rayleigh, solar_model);
  Array<double, 1> ones(sd.rows());
  ones = 1.0;
  int nlay = atm->pressure_ptr()->number_layer();
  for(int n : {nlay + 1, nlay - 1}) {
    Spectrum spec(sd, SpectralRange(ones.copy(), Unit("sr^-1")));
    Array<double, 1> t(n);
    t = 250;
    CHECK_THROW_EXCEPTION_CONTAINS(
        raman.apply_raman_effect(spec, t, 0.5),
        "Number of temperature layers: " + std::to_string(n) +
            " does not match the number of atmosphere layers: " +
            std::to_string(nlay));
  }
  Spectrum spec(sd, SpectralRange(ones.copy(), Unit("sr^-1")));
  Array<double, 1> t(nlay);
  t = 250;
  raman.apply_raman_effect(spec, t, 0.5);
  // The right number is taken and gives a finite effect
  for(int i = 0; i < spec.spectral_range().data().rows(); ++i)
    BOOST_CHECK(std::isfinite(spec.spectral_range().data()(i)));
  BOOST_CHECK(blitz::any(spec.spectral_range().data() != 1.0));
}

BOOST_AUTO_TEST_SUITE_END()

// Derivatives against finite differences (plan FT3 (c)): every class that
// returns an ArrayAd or AutoDerivative after a state vector update, run
// through a table. Each entry is a function returning the value with its
// Jacobian with respect to the state vector; check_state_vector_jacobian
// (derivative_test_support.h) moves each state vector element by a small
// step and compares the central difference with the Jacobian.
//
// The values are read through one small function per interface (the
// ad_* functions below), so when Phase FD narrows an interface or renames
// a function only that function changes, not the table.
//
// Not here, for bugs already recorded: RamanSiorisEffect (bug 29, it
// doesn't follow the temperature, so its finite difference with respect
// to the temperature would be 0). A spectrum without a Jacobian into
// RamanSiorisEffect or InstrumentDoppler (bug 31) and a second spectral
// index on the same atmosphere (bug 39) have tests of their own
// (raman_sioris_test.py, instrument_doppler_test.py,
// atmosphere_standard/caches_follow_the_sensor).
#include "derivative_test_support.h"
#include "expected_failure_support.h"
#include "serialized_configuration_fixture.h"
#include "fluorescence_fixture.h"
#include "aerosol_extinction_level.h"
#include "aerosol_extinction_log.h"
#include "aerosol_optical.h"
#include "atmosphere_standard.h"
#include "cloud_3d_effect.h"
#include "empirical_orthogonal_function.h"
#include "first_order_rt.h"
#include "forward_model_with_cloud_handling.h"
#include "ground_brdf.h"
#include "ground_coxmunk.h"
#include "ground_coxmunk_plus_lambertian.h"
#include "ground_emissivity_piecewise.h"
#include "ground_emissivity_polynomial.h"
#include "ground_lambertian.h"
#include "ground_lambertian_piecewise.h"
#include "ground_ross_li.h"
#include "ground_with_cloud_handling.h"
#include "hres_wrapper.h"
#include "ils_grating.h"
#include "ils_instrument.h"
#include "instrument_doppler.h"
#include "l_rad_rt.h"
#include "lidort_rt.h"
#include "lsi_rt.h"
#include "pcloud_direct.h"
#include "pressure_sigma.h"
#include "pressure_with_cloud_handling.h"
#include "radiance_scaling_sv_fit.h"
#include "radiance_scaling_sv_muses_fit.h"
#include "scale_cloud_direct.h"
#include "simple_fixed_spectrum_sampling.h"
#include "solar_absorption_and_continuum.h"
#include "standard_forward_model.h"
#include "state_mapping_basis_matrix.h"
#include "state_mapping_composite.h"
#include "state_mapping_gaussian.h"
#include "state_mapping_interpolate.h"
#include "state_mapping_linear.h"
#include "state_mapping_log.h"
#include "state_mapping_offset.h"
#include "state_mapping_scale.h"
#include "stokes_coefficient_constant.h"
#include "stokes_coefficient_fraction.h"
#include "surface_temperature_direct.h"
#include "temperature_level.h"
#include "temperature_level_offset.h"
#include "twostream_rt.h"
#include "vlidort_rt.h"
#include <chrono>

using namespace FullPhysics;
using namespace blitz;

namespace {
// The wavenumber and spectral index the optical properties and RTs are
// evaluated at. CO2 doesn't absorb in the O2 A band (its ABSCO table doesn't
// cover it), so its columns are 0 there: the strong CO2 band is where the
// derivative with respect to the CO2 is checked.
struct SpectralPoint {
  double wn;
  int sensor_index;
};
const SpectralPoint a_band = {.wn = 13000.0, .sensor_index = 0};
const SpectralPoint strong_co2 = {.wn = 4820.0, .sensor_index = 2};

//-----------------------------------------------------------------------
// One function per interface: the value, with its Jacobian, as a rank 1
// ArrayAd.
//-----------------------------------------------------------------------

ArrayAd<double, 1> ad_pressure(const Pressure& P)
{
  return P.pressure_grid().value;
}
ArrayAd<double, 1> ad_temperature(const Temperature& T, const Pressure& P)
{
  return T.temperature_grid(P).value;
}
ArrayAd<double, 1> ad_vmr(const AbsorberVmr& V, const Pressure& P)
{
  return V.vmr_grid(P);
}
ArrayAd<double, 1> ad_altitude(const Altitude& A, const Pressure& P)
{
  return A.altitude_grid(P).value;
}
ArrayAd<double, 1> ad_absorber(const Absorber& A, const SpectralPoint& P)
{
  return flatten(A.optical_depth_each_layer(P.wn, P.sensor_index));
}
ArrayAd<double, 1> ad_aerosol_extinction(const Aerosol& A,
                                         const SpectralPoint& P)
{
  return flatten(A.extinction_optical_depth_each_layer(P.wn));
}
ArrayAd<double, 1> ad_aerosol_scattering(const Aerosol& A,
                                         const SpectralPoint& P)
{
  return flatten(A.scattering_optical_depth_each_layer(P.wn));
}
ArrayAd<double, 1> ad_aerosol_property(const AerosolProperty& A,
                                       const SpectralPoint& P)
{
  return A.extinction_coefficient_each_layer(P.wn);
}
ArrayAd<double, 1> ad_aerosol_ext(const AerosolExtinctionImpBase& A)
{
  return A.aerosol_extinction();
}
ArrayAd<double, 1> ad_rayleigh(const Rayleigh& R, const SpectralPoint& P)
{
  return R.optical_depth_each_layer(P.wn, P.sensor_index);
}
ArrayAd<double, 1> ad_ground(const Ground& G, const SpectralPoint& P)
{
  return G.surface_parameter(P.wn, P.sensor_index);
}
ArrayAd<double, 1> ad_atm_od(const AtmosphereStandard& A,
                             const SpectralPoint& P)
{
  return A.optical_depth_wrt_state_vector(P.wn, P.sensor_index);
}
ArrayAd<double, 1> ad_atm_ssa(const AtmosphereStandard& A,
                              const SpectralPoint& P)
{
  return A.single_scattering_albedo_wrt_state_vector(P.wn, P.sensor_index);
}
ArrayAd<double, 1> ad_rt(const RadiativeTransferSingleWn& R,
                         const SpectralPoint& P)
{
  return R.stokes_and_jacobian_single_wn(P.wn, P.sensor_index);
}
Array<double, 1> rt_value(const RadiativeTransferSingleWn& R,
                          const SpectralPoint& P)
{
  return R.stokes_single_wn(P.wn, P.sensor_index);
}
ArrayAd<double, 1> ad_sample_grid(const SampleGrid& S)
{
  return S.pixel_grid().data_ad();
}
ArrayAd<double, 1> ad_instrument(const Instrument& I)
{
  return I.pixel_spectral_domain(0).data_ad();
}
ArrayAd<double, 1> ad_stokes(const StokesCoefficient& S)
{
  return flatten(S.stokes_coefficient());
}
ArrayAd<double, 1> ad_scalar(const AutoDerivative<double>& V)
{
  ArrayAd<double, 1> r(1, V.number_variable());
  r(0) = V;
  return r;
}

// A sample spectrum of 5 points in band 0, with a Jacobian of Nvar
// columns (zero).
Spectrum sample_spectrum(int Nvar, const Unit& U)
{
  Array<double, 1> g(5);
  g = 12950, 12950.5, 12951, 12951.5, 12952;
  ArrayAd<double, 1> r(5, Nvar);
  r.value() = 1.0, 1.1, 1.2, 1.1, 1.0;
  r.jacobian() = 0;
  return Spectrum(SpectralDomain(g, units::inv_cm), SpectralRange(r, U));
}

ArrayAd<double, 1> ad_spectrum_effect(const SpectrumEffect& E, int Nvar,
                                      const ForwardModelSpectralGrid& G,
                                      const Unit& U)
{
  Spectrum s = sample_spectrum(Nvar, U);
  E.apply_effect(s, G);
  return s.spectral_range().data_ad();
}

ArrayAd<double, 1> ad_instrument_correction(const InstrumentCorrection& C,
                                            int Nvar)
{
  Spectrum s = sample_spectrum(Nvar, Unit("W / cm^2 / sr / cm^-1"));
  SpectralRange r = s.spectral_range();
  std::vector<int> pl = {0, 1, 2, 3, 4};
  C.apply_correction(s.spectral_domain(), pl, r);
  return r.data_ad();
}

//-----------------------------------------------------------------------
// The table: an entry names the class and gives the function, and the
// tolerances (relative to each column's largest derivative, and the
// absolute floor for a column that is about 0).
//-----------------------------------------------------------------------

using DerivativeEntry = StateVectorJacobianCheck;

void run_table(StateVector& Sv, const Array<double, 1>& X,
               const Array<double, 1>& Step,
               const std::vector<DerivativeEntry>& T)
{
  auto start = std::chrono::steady_clock::now();
  check_state_vector_jacobian(Sv, X, Step, T);
  BOOST_TEST_MESSAGE(
      "derivative table of "
      << T.size() << " entries "
      << std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
             .count()
      << " s");
}

// The fixture's stokes coefficients (those its RTs use), for the RTs
// built here.
Array<double, 2> rt_stokes_coefficient(const ConfigurationFixture& F)
{
  auto r = boost::dynamic_pointer_cast<LsiRt>(F.config_rt);
  auto low =
      boost::dynamic_pointer_cast<RadiativeTransferFixedStokesCoefficient>(
          r->low_stream_radiative_transfer());
  return low->stokes_coefficient()->stokes_coefficient().value().copy();
}

// Elements of the lambertian fixture's state vector, one of each kind.
const int sv_co2 = 10; // in the middle of the profile
const int sv_h2o = 20;
const int sv_psurf = 21;
const int sv_temperature = 22;
const int sv_aerosol = 24; // kahn_2b
const int sv_ice = 34;
const int sv_albedo_a_band = 35;
const int sv_albedo_strong_co2 = 39;
const int sv_dispersion = 41;

// The lambertian fixture's epsilon for a sample of its 47 state vector
// elements, 0 for the others, which leaves them out: the finite difference
// costs two evaluations per element, each about 0.2 s in Debug when it
// includes the gas optical depth.
Array<double, 1> sample_columns(const Array<double, 1>& Eps,
                                const std::vector<int>& Columns = {
                                    sv_co2, sv_h2o, sv_psurf, sv_temperature,
                                    sv_aerosol, sv_ice, sv_albedo_a_band,
                                    sv_dispersion})
{
  Array<double, 1> r(Eps.shape());
  r = 0;
  for(int j : Columns)
    r(j) = Eps(j);
  return r;
}

// The same for the strong CO2 band.
std::vector<int> strong_co2_columns()
{
  return {sv_co2,
          sv_h2o,
          sv_psurf,
          sv_temperature,
          sv_aerosol,
          sv_ice,
          sv_albedo_strong_co2};
}

// The step for each element of a state vector: Rel times the size of the
// element, at least Rel.
Array<double, 1> relative_step(const Array<double, 1>& X, double Rel = 1e-6)
{
  Array<double, 1> r(X.shape());
  for(int i = 0; i < X.rows(); ++i)
    r(i) = Rel * std::max(1.0, std::abs(X(i)));
  return r;
}

// Hand built objects: attach to a state vector of their own and run the
// table at their current coefficients.
template<class T>
Array<double, 1> attach(StateVector& Sv, const boost::shared_ptr<T>& Obj)
{
  Sv.add_observer(*Obj);
  return Array<double, 1>(Obj->coefficient().value().copy());
}

Array<double, 1> concat(const std::vector<Array<double, 1>>& V)
{
  int n = 0;
  for(const auto& a : V)
    n += a.rows();
  Array<double, 1> r(n);
  int i = 0;
  for(const auto& a : V)
    for(int j = 0; j < a.rows(); ++j)
      r(i++) = a(j);
  return r;
}

ArrayWithUnit<double, 1> ref_points()
{
  ArrayWithUnit<double, 1> r;
  r.value.resize(3);
  r.value = 0.77, 1.615, 2.06;
  r.units = units::micron;
  return r;
}

std::vector<std::string> band_names()
{
  return {"ABO2", "WCO2", "SCO2"};
}

boost::shared_ptr<PressureSigma> hand_pressure()
{
  Array<double, 1> a(6), b(6);
  a = 0, 0, 0, 0, 0, 0;
  b = 0.05, 0.2, 0.4, 0.6, 0.8, 1.0;
  return boost::make_shared<PressureSigma>(a, b, 98000.0);
}
}

//-----------------------------------------------------------------------
// The lambertian configuration fixture: one fresh copy per case.
//-----------------------------------------------------------------------

BOOST_FIXTURE_TEST_SUITE(derivative_all, LambertianConfigurationFixture)

namespace {
// The optical properties of the atmosphere at P, and the columns that must
// not be zero there: Gas, those of the gas absorption.
std::vector<DerivativeEntry>
optical_property_entries(const AtmosphereStandard& Atm, const SpectralPoint& P,
                         const std::vector<int>& Gas, int Albedo)
{
  const auto& abs = Atm.absorber_ptr();
  auto aer = boost::dynamic_pointer_cast<AerosolOptical>(Atm.aerosol_ptr());
  BOOST_REQUIRE(aer);
  std::vector<int> all(Gas);
  all.insert(all.end(), {sv_aerosol, sv_ice});
  return {
      // The surface pressure column of the optical depths agrees to about
      // 5e-4 (the others to 1e-6), hence 1e-3 here and below. Bug 157,
      // accepted by the maintainer 2026-12-13: AbsorberAbsco::tau_gas_der
      // differentiates the exact layer integral, the finite difference the
      // quadrature on sublayer points that move with the surface pressure
      // (script/bug_hunt/surface_pressure_fd_probe.py shows the gap shrink
      // with more sublayers).
      {.name = "AbsorberAbsco",
       .f = [=] { return ad_absorber(*abs, P); },
       .rel_tol = 1e-3,
       .abs_tol = 1e-10,
       .nonzero = Gas},
      {.name = "AerosolOptical extinction",
       .f = [=] { return ad_aerosol_extinction(*aer, P); },
       .rel_tol = 1e-4,
       .abs_tol = 1e-10,
       .nonzero = {sv_aerosol, sv_ice}},
      {.name = "AerosolOptical scattering",
       .f = [=] { return ad_aerosol_scattering(*aer, P); },
       .rel_tol = 1e-4,
       .abs_tol = 1e-10,
       .nonzero = {sv_aerosol, sv_ice}},
      {.name = "AerosolPropertyHdf",
       .f = [=] { return ad_aerosol_property(*aer->aerosol_property(0), P); },
       .rel_tol = 1e-4,
       .abs_tol = 1e-10,
       .zero_because = "its table depends on the wavenumber only"},
      {.name = "RayleighYoung",
       .f = [&Atm, P] { return ad_rayleigh(*Atm.rayleigh_ptr(), P); },
       .rel_tol = 1e-4,
       .abs_tol = 1e-10,
       .nonzero = {sv_psurf}},
      {.name = "GroundLambertian",
       .f = [&Atm, P] { return ad_ground(*Atm.ground(), P); },
       .rel_tol = 1e-6,
       .abs_tol = 1e-10,
       .nonzero = {Albedo}},
      {.name = "AtmosphereStandard optical depth",
       .f = [&Atm, P] { return ad_atm_od(Atm, P); },
       .rel_tol = 1e-3,
       .abs_tol = 1e-10,
       .nonzero = all},
      {.name = "AtmosphereStandard single scattering albedo",
       .f = [&Atm, P] { return ad_atm_ssa(Atm, P); },
       .rel_tol = 2e-3,
       .abs_tol = 1e-10,
       .nonzero = all},
  };
}
}

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(atmosphere)
{
  auto atm = boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  BOOST_REQUIRE(atm);
  auto p = atm->pressure_ptr();
  auto t = atm->temperature_ptr();
  auto abs = atm->absorber_ptr();
  auto aer = boost::dynamic_pointer_cast<AerosolOptical>(atm->aerosol_ptr());
  BOOST_REQUIRE(aer);
  std::vector<DerivativeEntry> tab = {
      {.name = "PressureSigma",
       .f = [&] { return ad_pressure(*p); },
       .rel_tol = 1e-6,
       .abs_tol = 1e-6,
       .nonzero = {sv_psurf}},
      {.name = "TemperatureMet",
       .f = [&] { return ad_temperature(*t, *p); },
       .rel_tol = 1e-5,
       .abs_tol = 1e-7,
       .nonzero = {sv_psurf, sv_temperature}},
      {.name = "AbsorberVmrLevel CO2",
       .f = [&] { return ad_vmr(*abs->absorber_vmr("CO2"), *p); },
       .rel_tol = 1e-5,
       .abs_tol = 1e-12,
       .nonzero = {sv_co2}},
      {.name = "AbsorberVmrMet H2O",
       .f = [&] { return ad_vmr(*abs->absorber_vmr("H2O"), *p); },
       .rel_tol = 1e-5,
       .abs_tol = 1e-12,
       .nonzero = {sv_h2o}},
      {.name = "AltitudeHydrostatic",
       .f = [&] { return ad_altitude(*atm->altitude_ptr()[0], *p); },
       .rel_tol = 1e-5,
       .abs_tol = 1e-6,
       .nonzero = {sv_psurf, sv_temperature}},
      {.name = "AerosolShapeGaussian",
       .f =
           [&] {
             return ad_aerosol_ext(
                 *boost::dynamic_pointer_cast<AerosolExtinctionImpBase>(
                     aer->aerosol_extinction(0)));
           },
       .rel_tol = 1e-4,
       .abs_tol = 1e-10,
       .nonzero = {sv_aerosol}},
  };
  for(const auto& e : optical_property_entries(
          *atm, a_band, {sv_h2o, sv_psurf, sv_temperature}, sv_albedo_a_band))
    tab.push_back(e);
  run_table(*config_state_vector, config_state_vector->state().copy(),
            sample_columns(epsilon), tab);
}

// The optical properties in a band where the CO2 absorbs.
// Origin: review pass 1, T5 (the CO2 columns above are 0 against 0)
BOOST_AUTO_TEST_CASE(atmosphere_strong_co2)
{
  auto atm = boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  BOOST_REQUIRE(atm);
  run_table(*config_state_vector, config_state_vector->state().copy(),
            sample_columns(epsilon, strong_co2_columns()),
            optical_property_entries(*atm, strong_co2,
                                     {sv_co2, sv_psurf, sv_temperature},
                                     sv_albedo_strong_co2));
}

BOOST_AUTO_TEST_SUITE_END()

// The RTs at one wavenumber: a suite of its own, so ctest runs it beside
// the others.
BOOST_FIXTURE_TEST_SUITE(derivative_all_rt, LambertianConfigurationFixture)

namespace {
// sample_columns for an RT. The step of the aerosol elements is ten times
// epsilon's 1e-8: the rounding error of a radiance of about 0.1 over the
// smaller step is 1e-9, a tenth of the surface pressure column (9e-9 for
// TwostreamRt), so the absolute tolerance would hide that column.
Array<double, 1> rt_columns(const Array<double, 1>& Eps,
                            const std::vector<int>& Columns)
{
  Array<double, 1> r = sample_columns(Eps, Columns);
  for(int j = sv_temperature + 1; j < sv_albedo_a_band; ++j)
    r(j) *= 10;
  return r;
}

const double rt_abs_tol = 2e-10;

DerivativeEntry rt_entry(const std::string& Name,
                         const boost::shared_ptr<RadiativeTransferSingleWn>& R,
                         const SpectralPoint& P,
                         const std::vector<int>& Nonzero)
{
  // 1e-3 of each column's largest derivative: the surface pressure column
  // agrees to about 5e-4, as the absorber's own optical depth does in
  // derivative_all/atmosphere.
  return {.name = Name,
          .f = [=] { return ad_rt(*R, P); },
          .rel_tol = 1e-3,
          .abs_tol = rt_abs_tol,
          .value = [=] { return rt_value(*R, P); },
          .nonzero = Nonzero};
}

boost::shared_ptr<VlidortRt> vlidort_rt_of(const ConfigurationFixture& F)
{
  auto atm =
      boost::dynamic_pointer_cast<AtmosphereStandard>(F.config_atmosphere);
  BOOST_REQUIRE(atm);
  auto stokes =
      boost::make_shared<StokesCoefficientConstant>(rt_stokes_coefficient(F));
  Array<double, 1> sza(3), zen(3), azm(3);
  sza = 30;
  zen = 10;
  azm = 20;
  return boost::make_shared<VlidortRt>(atm, stokes, sza, zen, azm, false, 4, 8,
                                       false);
}

// The RTs the fixture's two LRadRt wrap, and the first order one.
std::vector<DerivativeEntry> rt_entries(const ConfigurationFixture& F,
                                        const SpectralPoint& P,
                                        const std::vector<int>& Nonzero)
{
  auto atm =
      boost::dynamic_pointer_cast<AtmosphereStandard>(F.config_atmosphere);
  auto lsi = boost::dynamic_pointer_cast<LsiRt>(F.config_rt);
  BOOST_REQUIRE(atm && lsi);
  auto low_lrad =
      boost::dynamic_pointer_cast<LRadRt>(lsi->low_stream_radiative_transfer());
  auto hres = boost::dynamic_pointer_cast<HresWrapper>(
      lsi->high_stream_radiative_transfer());
  BOOST_REQUIRE(low_lrad && hres);
  auto high_lrad = boost::dynamic_pointer_cast<LRadRt>(hres->rt());
  BOOST_REQUIRE(high_lrad);
  auto stokes =
      boost::make_shared<StokesCoefficientConstant>(rt_stokes_coefficient(F));
  Array<double, 1> sza(3), zen(3), azm(3);
  sza = 30;
  zen = 10;
  azm = 20;
  return {rt_entry("TwostreamRt", low_lrad->radiative_transfer(), P, Nonzero),
          rt_entry("LidortRt", high_lrad->radiative_transfer(), P, Nonzero),
          rt_entry("FirstOrderRt",
                   boost::make_shared<FirstOrderRt>(atm, stokes, sza, zen, azm,
                                                    8, 16),
                   P, Nonzero)};
}
}

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(rt)
{
  std::vector<int> columns = {sv_co2,          sv_h2o,     sv_psurf,
                              sv_temperature,  sv_aerosol, sv_ice,
                              sv_albedo_a_band};
  std::vector<int> nonzero(columns.begin() + 1, columns.end()); // not the CO2
  run_table(*config_state_vector, config_state_vector->state().copy(),
            rt_columns(epsilon, columns), rt_entries(*this, a_band, nonzero));
}

// The same where the CO2 absorbs: its derivative through each RT.
// Origin: review pass 1, T5
BOOST_AUTO_TEST_CASE(rt_strong_co2)
{
  std::vector<int> columns = strong_co2_columns();
  run_table(*config_state_vector, config_state_vector->state().copy(),
            rt_columns(epsilon, columns),
            rt_entries(*this, strong_co2, columns));
}

// Origin: plan FT3(c)
// Origin: F0 step 9, bug 86. The derivative with respect to the aerosol
// was wrong (Q and U by a factor of up to 100 and of the wrong sign, I by
// 0.6 to 2%): 11 expected failures, the b1 element's relative derivative
// given VLIDORT with the wrong sign.
BOOST_AUTO_TEST_CASE(vlidort_rt)
{
  // The columns of two aerosol types, where it shows.
  std::vector<int> columns = {23, 24, 25, 26, 27, 28};
  run_table(*config_state_vector, config_state_vector->state().copy(),
            rt_columns(epsilon, columns),
            {rt_entry("VlidortRt", vlidort_rt_of(*this), a_band, columns)});
}

// Origin: review pass 1, T5
BOOST_AUTO_TEST_CASE(vlidort_rt_strong_co2)
{
  std::vector<int> columns = strong_co2_columns();
  run_table(*config_state_vector, config_state_vector->state().copy(),
            rt_columns(epsilon, columns),
            {rt_entry("VlidortRt", vlidort_rt_of(*this), strong_co2, columns)});
}

// bug 87: LRadRt's Jacobian with respect to the Lambertian albedo
// is off by 4% (the low stream LRadRt wrapping TwostreamRt: 0.04677
// against a finite difference of 0.04883 for the A band albedo) or 1.6%
// (the high stream one wrapping LidortRt: 0.04763 against 0.04838), and
// that of Q with respect to the aerosol by 1 to 2% (the ice aerosol: 4.042e-6
// against 4.094e-6), while the RT each wraps agrees to 2e-4
// (derivative_all_rt/rt). The maintainer ruled on 2026-12-08 that
// today's behaviour is the one to keep for the modernization (this case
// keeps it from changing); whether L_rad should do better is JPL issue
// #131, for after the plan. 3 elements fail in each.
// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(l_rad_rt, *boost::unit_test::expected_failures(6))
{
  auto lsi = boost::dynamic_pointer_cast<LsiRt>(config_rt);
  BOOST_REQUIRE(lsi);
  auto low = boost::dynamic_pointer_cast<RadiativeTransferSingleWn>(
      lsi->low_stream_radiative_transfer());
  auto hres = boost::dynamic_pointer_cast<HresWrapper>(
      lsi->high_stream_radiative_transfer());
  BOOST_REQUIRE(low && hres);
  auto high =
      boost::dynamic_pointer_cast<RadiativeTransferSingleWn>(hres->rt());
  BOOST_REQUIRE(high);
  // Two columns only: an LRadRt evaluation also computes the optical
  // properties at the edges of the band, about 1 s each in Debug.
  Array<double, 1> step(epsilon.shape());
  step = 0;
  for(int j : {34, 35})
    step(j) = epsilon(j);
  run_table(*config_state_vector, config_state_vector->state().copy(), step,
            {{.name = "LRadRt (low streams)",
              .f = [&] { return ad_rt(*low, a_band); },
              .rel_tol = 1e-3,
              .abs_tol = 2e-9,
              .value = [&] { return rt_value(*low, a_band); }},
             {.name = "LRadRt (high streams)",
              .f = [&] { return ad_rt(*high, a_band); },
              .rel_tol = 1e-3,
              .abs_tol = 2e-9,
              .value = [&] { return rt_value(*high, a_band); }}});
  check_expected_failures(6);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(derivative_all_instrument,
                         LambertianConfigurationFixture)

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(instrument)
{
  auto inst = boost::dynamic_pointer_cast<IlsInstrument>(config_instrument);
  BOOST_REQUIRE(inst);
  auto ils = boost::dynamic_pointer_cast<IlsGrating>(inst->ils(0));
  BOOST_REQUIRE(ils);
  auto fm =
      boost::dynamic_pointer_cast<StandardForwardModel>(config_forward_model);
  BOOST_REQUIRE(fm);
  int nvar = config_state_vector->observer_claimed_size();
  const ForwardModelSpectralGrid& g = *fm->spectral_grid();
  std::vector<DerivativeEntry> tab = {
      {.name = "DispersionPolynomial",
       .f = [&] { return ad_sample_grid(*ils->sample_grid()); },
       .rel_tol = 1e-6,
       .abs_tol = 1e-10,
       .nonzero = {sv_dispersion}},
      {.name = "IlsInstrument",
       .f = [&] { return ad_instrument(*inst); },
       .rel_tol = 1e-6,
       .abs_tol = 1e-10,
       .nonzero = {sv_dispersion}},
  };
  // The band's spectrum effects (solar model, instrument Doppler), applied
  // to a sample spectrum with a Jacobian.
  for(const auto& e : fm->spectrum_effect()[0])
    tab.push_back(
        {.name = e->name(),
         .f = [e, nvar,
               &g] { return ad_spectrum_effect(*e, nvar, g, Unit("sr^-1")); },
         .rel_tol = 1e-6,
         .abs_tol = 1e-10,
         .zero_because = "nothing of it is in this fixture's state vector"});
  run_table(*config_state_vector, config_state_vector->state().copy(),
            sample_columns(epsilon), tab);
}

BOOST_AUTO_TEST_SUITE_END()

//-----------------------------------------------------------------------
// The fluorescence fixture, the one with a FluorescenceEffect in its state
// vector.
//-----------------------------------------------------------------------

BOOST_FIXTURE_TEST_SUITE(derivative_all_fluorescence, FluorescenceFixture)

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(fluorescence_effect)
{
  // A 0.1 cm^-1 wide sampling (fluorescence_effect_test uses 1 cm^-1): the
  // effect computes the O2 column at each point of the high resolution
  // grid, and the full grid would take minutes here.
  auto samp = boost::make_shared<SimpleFixedSpectrumSampling>(
      12930.15, 12930.25, 0.01, 12930.15, 12930.25, 0.01, 12930.15, 12930.25,
      0.01);
  ForwardModelSpectralGrid g(config_instrument, config_spectral_window, samp);
  SpectralDomain sd =
      samp->spectral_domain(0, lowres_grid(0), high_res_extension(0));
  int nvar = config_state_vector->observer_claimed_size();
  // The fixture's retrieval unit (its configuration's cov_unit), so the
  // conversion factor is 1.
  Unit u("ph / s / m^2 / micron sr^-1");
  std::vector<DerivativeEntry> tab = {
      {.name = "FluorescenceEffect",
       .f =
           [&] {
             // 0, so the value is the fluorescence alone (with 1 here, the
             // finite difference would be the rounding error of 1)
             ArrayAd<double, 1> r(sd.data().rows(), nvar);
             r.value() = 0.0;
             r.jacobian() = 0;
             Spectrum s(sd, SpectralRange(r, u));
             config_fluor->apply_effect(s, g);
             return s.spectral_range().data_ad();
           },
       .rel_tol = 1e-5,
       .abs_tol = 1e-12},
  };
  // The fluorescence coefficients (the last elements of this fixture's
  // state vector), and those the O2 column depends on.
  Array<double, 1> steps(epsilon.shape());
  steps = 0;
  for(int j : {21, 22, 24})
    steps(j) = epsilon(j);
  int nf = config_fluor->coefficient().rows();
  for(int j = nvar - nf; j < nvar; ++j)
    steps(j) = epsilon(j);
  run_table(*config_state_vector, config_state_vector->state().copy(), steps,
            tab);
}

BOOST_AUTO_TEST_SUITE_END()

//-----------------------------------------------------------------------
// Classes built by hand, each on a state vector of its own.
//-----------------------------------------------------------------------

BOOST_FIXTURE_TEST_SUITE(derivative_all_hand_built, GlobalFixture)

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(ground)
{
  Array<double, 1> r(3);
  r = 1.331, 1.332, 1.334;
  Array<double, 2> lamb(3, 2);
  lamb = 0.1, 1e-4, 0.2, 1e-4, 0.3, 1e-4;
  Array<double, 2> brdf(3, 7);
  for(int i = 0; i < 3; ++i) {
    brdf(i, 0) = 1.0;
    brdf(i, 1) = 0.1 + 0.02 * i;
    brdf(i, 2) = 0.05;
    brdf(i, 3) = 0.75;
    brdf(i, 4) = 0.3;
    brdf(i, 5) = 1.0;
    brdf(i, 6) = 1e-4;
  }
  Array<double, 2> rossli(3, 3);
  rossli = 0.1, 0.05, 0.02, 0.2, 0.05, 0.02, 0.3, 0.05, 0.02;
  Array<double, 2> emis(3, 2);
  emis = 0.9, 1e-3, 0.8, 2e-3, 0.7, 3e-3;
  ArrayWithUnit<double, 1> pts;
  pts.value.resize(3);
  pts.value = 12900, 13000.5, 13100;
  pts.units = units::inv_cm;
  Array<double, 1> pv(3);
  pv = 0.1, 0.2, 0.3;
  std::vector<std::pair<std::string, boost::shared_ptr<Ground>>> grounds = {
      {"GroundLambertian",
       boost::make_shared<GroundLambertian>(lamb, ref_points(), band_names())},
      {"GroundCoxmunk", boost::make_shared<GroundCoxmunk>(7.0, r)},
      {"GroundBrdfVeg",
       boost::make_shared<GroundBrdfVeg>(brdf, ref_points(), band_names())},
      {"GroundBrdfSoil",
       boost::make_shared<GroundBrdfSoil>(brdf, ref_points(), band_names())},
      {"GroundRossLi",
       boost::make_shared<GroundRossLi>(rossli, ref_points(), band_names())},
      {"GroundEmissivityPolynomial",
       boost::make_shared<GroundEmissivityPolynomial>(emis, ref_points(),
                                                      band_names())},
      {"GroundLambertianPiecewise",
       boost::make_shared<GroundLambertianPiecewise>(pts, pv)},
      {"GroundEmissivityPiecewise",
       boost::make_shared<GroundEmissivityPiecewise>(pts, pv)},
  };
  for(auto& g : grounds) {
    StateVector sv;
    auto gi =
        boost::dynamic_pointer_cast<SubStateVectorArray<Ground>>(g.second);
    BOOST_REQUIRE(gi);
    Array<double, 1> x = attach(sv, gi);
    auto gp = g.second;
    run_table(sv, x, relative_step(x),
              {{.name = g.first,
                .f = [gp] { return ad_ground(*gp, a_band); },
                .rel_tol = 1e-5,
                .abs_tol = 1e-10}});
  }
  // The two that hold other grounds: the parts on one state vector.
  {
    StateVector sv;
    auto c = boost::make_shared<GroundCoxmunk>(7.0, r);
    auto l =
        boost::make_shared<GroundLambertian>(lamb, ref_points(), band_names());
    Array<double, 1> x = concat({attach(sv, c), attach(sv, l)});
    auto cl = boost::make_shared<GroundCoxmunkPlusLambertian>(c, l);
    auto wc = boost::make_shared<GroundWithCloudHandling>(c, l);
    run_table(sv, x, relative_step(x),
              {{.name = "GroundCoxmunkPlusLambertian",
                .f = [cl] { return ad_ground(*cl, a_band); },
                .rel_tol = 1e-5,
                .abs_tol = 1e-10},
               {.name = "GroundWithCloudHandling",
                .f = [wc] { return ad_ground(*wc, a_band); },
                .rel_tol = 1e-5,
                .abs_tol = 1e-10}});
  }
}

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(atmosphere_parts)
{
  StateVector sv;
  auto p = hand_pressure();
  Array<double, 1> tl(6), al(6);
  tl = 220, 230, 245, 260, 275, 290;
  al = 1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 6e-3;
  auto alev = boost::make_shared<AerosolExtinctionLevel>(p, al, "Kahn_2b");
  auto alog = boost::make_shared<AerosolExtinctionLog>(p, al, "Kahn_2b");
  auto pcl = boost::make_shared<PressureWithCloudHandling>(p, 60000, true);
  Array<double, 1> x =
      concat({attach(sv, p), attach(sv, alev), attach(sv, alog)});
  run_table(sv, x, relative_step(x),
            {
                {.name = "PressureSigma",
                 .f = [p] { return ad_pressure(*p); },
                 .rel_tol = 1e-6,
                 .abs_tol = 1e-6},
                {.name = "AerosolExtinctionLevel",
                 .f = [alev] { return ad_aerosol_ext(*alev); },
                 .rel_tol = 1e-6,
                 .abs_tol = 1e-12},
                {.name = "AerosolExtinctionLog",
                 .f = [alog] { return ad_aerosol_ext(*alog); },
                 .rel_tol = 1e-6,
                 .abs_tol = 1e-12},
                {.name = "PressureWithCloudHandling",
                 .f = [pcl] { return ad_pressure(*pcl); },
                 .rel_tol = 1e-6,
                 .abs_tol = 1e-6},
            });
}

// Origin: plan FT3(c)
// Origin: F0 step 9, bug 85. The temperature of each level got a
// derivative with respect to the surface pressure (slope * dp/dPs,
// 1.02e-4 K/Pa at level 1 here) where the finite difference gives 0: the
// interpolation's pressures had no derivatives. 12 expected failures.
BOOST_AUTO_TEST_CASE(temperature_level)
{
  StateVector sv;
  auto p = hand_pressure();
  Array<double, 1> tl(6);
  tl = 220, 230, 245, 260, 275, 290;
  auto t = boost::make_shared<TemperatureLevel>(tl, p);
  auto toff = boost::make_shared<TemperatureLevelOffset>(p, tl, 1.5);
  Array<double, 1> x = concat({attach(sv, p), attach(sv, t), attach(sv, toff)});
  run_table(sv, x, relative_step(x),
            {{.name = "TemperatureLevel",
              .f = [t, p] { return ad_temperature(*t, *p); },
              .rel_tol = 1e-6,
              .abs_tol = 1e-8},
             {.name = "TemperatureLevelOffset",
              .f = [toff, p] { return ad_temperature(*toff, *p); },
              .rel_tol = 1e-6,
              .abs_tol = 1e-8}});
}

// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(other_state_elements)
{
  StateVector sv;
  Array<double, 2> sp(3, 4);
  sp = 0.5, 0.5, 0, 0, 0.5, 0.4, 0, 0, 0.5, 0.3, 0, 0;
  Array<double, 1> f(3), sc(2), coeff(2);
  f = 0.1, 0.2, 0.3;
  sc = 1.1, 1.2;
  coeff = 1.1, 0.01;
  ArrayWithUnit<double, 1> st, pc;
  st.value.resize(2);
  st.value = 290, 295;
  st.units = units::K;
  pc.value.resize(2);
  pc.value = 50000, 60000;
  pc.units = units::Pa;
  auto stokes = boost::make_shared<StokesCoefficientFraction>(sp, f);
  auto surft = boost::make_shared<SurfaceTemperatureDirect>(st);
  auto pcloud = boost::make_shared<PcloudDirect>(pc);
  auto scloud = boost::make_shared<ScaleCloudDirect>(sc);
  auto cfrac = boost::make_shared<CloudFractionFromState>(0.35);
  auto c3d = boost::make_shared<Cloud3dEffect>(0.01, 1e-4, "ABO2");
  auto rsv = boost::make_shared<RadianceScalingSvFit>(
      coeff, DoubleWithUnit(0.77, units::micron), "ABO2");
  auto rsm = boost::make_shared<RadianceScalingSvMusesFit>(
      coeff, DoubleWithUnit(0.77, units::micron), "ABO2");
  ArrayWithUnit<double, 1> w;
  w.value.resize(5);
  w.value = 0.1, 0.2, 0.3, 0.2, 0.1;
  w.units = Unit("W / cm^2 / sr / cm^-1");
  auto eof = boost::make_shared<EmpiricalOrthogonalFunction>(1.5, w, 1, "ABO2");
  Array<double, 1> x =
      concat({attach(sv, stokes), attach(sv, surft), attach(sv, pcloud),
              attach(sv, scloud), attach(sv, cfrac), attach(sv, c3d),
              attach(sv, rsv), attach(sv, rsm), attach(sv, eof)});
  int nvar = x.rows();
  ForwardModelSpectralGrid g;
  run_table(
      sv, x, relative_step(x),
      {
          {.name = "StokesCoefficientFraction",
           .f = [stokes] { return ad_stokes(*stokes); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
          {.name = "SurfaceTemperatureDirect",
           .f =
               [surft] {
                 return ad_scalar(surft->surface_temperature(1).value);
               },
           .rel_tol = 1e-6,
           .abs_tol = 1e-10},
          {.name = "PcloudDirect",
           .f = [pcloud] { return ad_scalar(pcloud->pressure_cloud(1).value); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-6},
          {.name = "ScaleCloudDirect",
           .f = [scloud] { return ad_scalar(scloud->scale_cloud(1)); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
          {.name = "CloudFractionFromState",
           .f = [cfrac] { return ad_scalar(cfrac->cloud_fraction()); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
          {.name = "Cloud3dEffect",
           .f =
               [c3d, nvar, &g] {
                 return ad_spectrum_effect(*c3d, nvar, g,
                                           Unit("W / cm^2 / sr / cm^-1"));
               },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
          {.name = "RadianceScalingSvFit",
           .f = [rsv, nvar] { return ad_instrument_correction(*rsv, nvar); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
          {.name = "RadianceScalingSvMusesFit",
           .f = [rsm, nvar] { return ad_instrument_correction(*rsm, nvar); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
          {.name = "EmpiricalOrthogonalFunction",
           .f = [eof, nvar] { return ad_instrument_correction(*eof, nvar); },
           .rel_tol = 1e-6,
           .abs_tol = 1e-12},
      });
}

// The state mappings are functions of the retrieval values alone.
// Origin: plan FT3(c)
BOOST_AUTO_TEST_CASE(state_mapping)
{
  Array<double, 1> off(3);
  off = 1, 2, 3;
  Array<double, 2> basis(3, 2);
  basis = 1, 0, 0.5, 0.5, 0, 1;
  auto p = hand_pressure();
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.1, 0.5, 1.0;
  auto pfrom = boost::make_shared<PressureSigma>(a, b, 98000.0);
  std::vector<boost::shared_ptr<StateMapping>> comp = {
      boost::make_shared<StateMappingLog>(),
      boost::make_shared<StateMappingScale>(2.0, off)};
  std::vector<std::tuple<std::string, boost::shared_ptr<StateMapping>, int>>
      tab = {
          std::make_tuple("StateMappingLinear",
                          boost::make_shared<StateMappingLinear>(), 3),
          std::make_tuple("StateMappingLog",
                          boost::make_shared<StateMappingLog>(), 3),
          std::make_tuple("StateMappingOffset",
                          boost::make_shared<StateMappingOffset>(0.5, off), 1),
          std::make_tuple("StateMappingScale",
                          boost::make_shared<StateMappingScale>(1.5, off), 1),
          std::make_tuple("StateMappingBasisMatrix",
                          boost::make_shared<StateMappingBasisMatrix>(basis),
                          2),
          std::make_tuple("StateMappingComposite",
                          boost::make_shared<StateMappingComposite>(comp), 1),
          std::make_tuple("StateMappingGaussian",
                          boost::make_shared<StateMappingGaussian>(p, true), 3),
          std::make_tuple(
              "StateMappingInterpolateLinearLinear",
              boost::make_shared<StateMappingInterpolateLinearLinear>(p, pfrom),
              3),
          std::make_tuple(
              "StateMappingInterpolateLinearLog",
              boost::make_shared<StateMappingInterpolateLinearLog>(p, pfrom),
              3),
          std::make_tuple(
              "StateMappingInterpolateLogLinear",
              boost::make_shared<StateMappingInterpolateLogLinear>(p, pfrom),
              3),
          std::make_tuple(
              "StateMappingInterpolateLogLog",
              boost::make_shared<StateMappingInterpolateLogLog>(p, pfrom), 3),
      };
  for(const auto& e : tab) {
    auto m = std::get<1>(e);
    int n = std::get<2>(e);
    Array<double, 1> x(n);
    for(int i = 0; i < n; ++i)
      x(i) = 0.8 + 0.3 * i;
    check_derivative_array(
        [m](const ArrayAd<double, 1>& X) { return m->mapped_state(X); }, x,
        1e-6, 1e-6, std::get<0>(e));
  }
}

BOOST_AUTO_TEST_SUITE_END()

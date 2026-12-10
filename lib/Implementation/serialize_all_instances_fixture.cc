// Table entries for the classes found in the serialized configuration
// fixtures. The objects are found by walking each fixture's object graph
// (fixture_find), so an entry names only the class and the fixture.
#include "serialize_all_instances.h"
#include "absco_aer.h"
#include "absco_hdf.h"
#include "absorber_absco.h"
#include "absorber_vmr_level.h"
#include "absorber_vmr_met.h"
#include "aerosol_optical.h"
#include "aerosol_property_hdf.h"
#include "aerosol_shape_gaussian.h"
#include "altitude_hydrostatic.h"
#include "atmosphere_standard.h"
#include "composite_initial_guess.h"
#include "connor_convergence.h"
#include "connor_cost_function.h"
#include "connor_solver.h"
#include "dispersion_polynomial.h"
#include "example_level_1b.h"
#include "example_met_file.h"
#include "fluorescence_effect.h"
#include "ground_brdf.h"
#include "ground_coxmunk.h"
#include "ground_coxmunk_plus_lambertian.h"
#include "ground_lambertian.h"
#include "hres_wrapper.h"
#include "ils_grating.h"
#include "ils_instrument.h"
#include "ils_table.h"
#include "initial_guess_value.h"
#include "instrument_doppler.h"
#include "l_rad_rt.h"
#include "lidort_rt.h"
#include "lsi_rt.h"
#include "observation_level_1b.h"
#include "pressure_sigma.h"
#include "rayleigh_young.h"
#include "solar_absorption_and_continuum.h"
#include "solar_absorption_table.h"
#include "solar_continuum_table.h"
#include "solar_doppler_shift_polynomial.h"
#include "spectral_window_range.h"
#include "spectrum_sampling_fixed_spacing.h"
#include "standard_forward_model.h"
#include "stokes_coefficient_constant.h"
#include "temperature_met.h"
#include "twostream_rt.h"
#include "absorber_xsec.h"
#include "ground_with_cloud_handling.h"
#include "ils_imp_base.h"
#include "l_rad_driver.h"
#include "lidort_rt_driver.h"
#include "pressure_with_cloud_handling.h"
#include "raman_sioris.h"
#include "rayleigh_bodhaine.h"
#include "relative_humidity.h"
#include "sample_grid_spectral_domain.h"
#include "solar_reference_spectrum.h"
#include "spectrum_sampling.h"
#include "state_mapping_log.h"
#include "temperature_level.h"
#include "twostream_driver.h"
#include "xsec_table_simple.h"
#include "xsec_table_temp_dep.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

// Wavenumber in the first band (the O2 A band) of the fixtures.
const double wn = 13000.0;

const Pressure& press(const std::string& F)
{
  return *fixture_object<Pressure>(F, "pressure");
}

template<class T> SerializeInstance&
add_fx(SerializeInstanceTable& Tab, const std::string& Fname,
       const std::string& Cls)
{
  return add_object<T>(Tab, "fixture", Cls,
                [Fname, Cls] { return fixture_find<T>(Fname, Cls); });
}

template<class T, class Compare> SerializeInstance&
add_fx(SerializeInstanceTable& Tab, const std::string& Fname,
       const std::string& Cls, Compare Cmp)
{
  return add_object<T>(Tab, "fixture", Cls,
                [Fname, Cls] { return fixture_find<T>(Fname, Cls); }, Cmp);
}

void check_ground(const Ground& A, const Ground& B)
{
  BOOST_CHECK_MATRIX_CLOSE(A.surface_parameter(wn, 0).value(),
                           B.surface_parameter(wn, 0).value());
  BOOST_CHECK_MATRIX_CLOSE(A.surface_parameter(wn, 0).jacobian(),
                           B.surface_parameter(wn, 0).jacobian());
}

std::function<void(const AbsorberVmr&, const AbsorberVmr&)>
check_vmr(const std::string& F)
{
  return [F](const AbsorberVmr& A, const AbsorberVmr& B) {
    BOOST_CHECK_EQUAL(A.gas_name(), B.gas_name());
    BOOST_CHECK_MATRIX_CLOSE(A.vmr_grid(press(F)).value(),
                             B.vmr_grid(press(F)).value());
  };
}

void check_rt_single_wn(const RadiativeTransferSingleWn& A,
                        const RadiativeTransferSingleWn& B)
{
  BOOST_CHECK_MATRIX_CLOSE_TOL(A.stokes_single_wn(wn, 0),
                               B.stokes_single_wn(wn, 0), 1e-12);
}
}

void FullPhysics::add_serialize_instances_fixture(SerializeInstanceTable& T)
{
  // The whole object map of the lambertian fixture, the full graph in one
  // archive. The classes marked round_trip_in it below take a second or
  // more each on their own, so they are round tripped here only.
  const std::string whole = "GenericObjectMap_fixture";
  add_object<GenericObjectMap>(T, "fixture", whole,
    [] {
      return boost::const_pointer_cast<GenericObjectMap>
        (boost::shared_ptr<const GenericObjectMap>(&fixture_map(lamb),
                                     [](const GenericObjectMap*) {}));
    },
    [](const GenericObjectMap& A, const GenericObjectMap& B) {
      BOOST_CHECK(A.keys() == B.keys());
      auto ra = boost::dynamic_pointer_cast<LsiRt>(A.get_generic("rt"));
      auto rb = boost::dynamic_pointer_cast<LsiRt>(B.get_generic("rt"));
      BOOST_REQUIRE(ra && rb);
      check_rt_single_wn(*boost::dynamic_pointer_cast<RadiativeTransferSingleWn>
                         (ra->low_stream_radiative_transfer()),
                         *boost::dynamic_pointer_cast<RadiativeTransferSingleWn>
                         (rb->low_stream_radiative_transfer()));
      auto sa = boost::dynamic_pointer_cast<StateVector>(A.get_generic("state_vector"));
      auto sb = boost::dynamic_pointer_cast<StateVector>(B.get_generic("state_vector"));
      BOOST_CHECK_MATRIX_CLOSE(sa->state(), sb->state());
      BOOST_CHECK(all(sa->state_vector_name() == sb->state_vector_name()));
    }).print_name = "GenericObjectMap";

  add_fx<AtmosphereStandard>(T, lamb, "AtmosphereStandard",
    [](const AtmosphereStandard& A, const AtmosphereStandard& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.optical_depth_wrt_rt(wn, 0).value(),
                               B.optical_depth_wrt_rt(wn, 0).value());
      BOOST_CHECK_MATRIX_CLOSE(A.single_scattering_albedo_wrt_rt(wn, 0).value(),
                               B.single_scattering_albedo_wrt_rt(wn, 0).value());
    });
  // A state vector written alone comes back without its observers (they
  // are held by weak_ptr, kept only when the observer is in the same
  // archive), so without the names of its elements.
  {
    auto& e = add_object<StateVector>(T, "fixture", "StateVector",
      [] { return fixture_object<StateVector>(lamb, "state_vector"); });
    e.round_trip_in = whole;
    e.print_name = "*";     // A table of the state, no name
  }
  add_fx<PressureSigma>(T, lamb, "PressureSigma",
    [](const Pressure& A, const Pressure& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.pressure_grid().value.value(),
                               B.pressure_grid().value.value());
      BOOST_CHECK_MATRIX_CLOSE(A.pressure_grid().value.jacobian(),
                               B.pressure_grid().value.jacobian());
    });
  add_fx<TemperatureMet>(T, lamb, "TemperatureMet",
    [](const Temperature& A, const Temperature& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.temperature_grid(press(lamb)).value.value(),
                               B.temperature_grid(press(lamb)).value.value());
    });
  add_fx<AbsorberAbsco>(T, lamb, "AbsorberAbsco",
    [](const Absorber& A, const Absorber& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.optical_depth_each_layer(wn, 0).value(),
                               B.optical_depth_each_layer(wn, 0).value());
    });
  add_fx<AbsorberVmrLevel>(T, lamb, "AbsorberVmrLevel", check_vmr(lamb));
  add_fx<AbsorberVmrMet>(T, lamb, "AbsorberVmrMet", check_vmr(lamb));
  add_fx<AbscoHdf>(T, lamb, "AbscoHdf",
    [](const AbscoHdf& A, const AbscoHdf& B) {
      BOOST_CHECK_EQUAL(A.file_name(), B.file_name());
      BOOST_CHECK_MATRIX_CLOSE(A.pressure_grid(), B.pressure_grid());
    });
  add_fx<AerosolOptical>(T, lamb, "AerosolOptical",
    [](const Aerosol& A, const Aerosol& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.extinction_optical_depth_each_layer(wn).value(),
                               B.extinction_optical_depth_each_layer(wn).value());
    });
  add_fx<AerosolShapeGaussian>(T, lamb, "AerosolShapeGaussian",
    [](const AerosolExtinction& A, const AerosolExtinction& B) {
      BOOST_CHECK_EQUAL(A.aerosol_name(), B.aerosol_name());
      BOOST_CHECK_CLOSE(A.extinction_for_layer(5).value(),
                        B.extinction_for_layer(5).value(), 1e-10);
    }).print_name = "AerosolExtinctionLevel";
  add_fx<AerosolPropertyHdf>(T, lamb, "AerosolPropertyHdf",
    [](const AerosolProperty& A, const AerosolProperty& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.extinction_coefficient_each_layer(wn).value(),
                               B.extinction_coefficient_each_layer(wn).value());
    });
  add_fx<AltitudeHydrostatic>(T, lamb, "AltitudeHydrostatic",
    [](const Altitude& A, const Altitude& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.altitude_grid(press(lamb)).value.value(),
                               B.altitude_grid(press(lamb)).value.value());
    });
  add_fx<RayleighYoung>(T, lamb, "RayleighYoung",
    [](const Rayleigh& A, const Rayleigh& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.optical_depth_each_layer(wn, 0).value(),
                               B.optical_depth_each_layer(wn, 0).value());
    });
  add_fx<RelativeHumidity>(T, lamb, "RelativeHumidity",
    [](const RelativeHumidity& A, const RelativeHumidity& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.relative_humidity_grid().value(),
                               B.relative_humidity_grid().value());
    });
  add_fx<GroundLambertian>(T, lamb, "GroundLambertian", check_ground);
  add_fx<ExampleLevel1b>(T, lamb, "ExampleLevel1b",
    [](const Level1b& A, const Level1b& B) {
      BOOST_CHECK_CLOSE(A.latitude(0).value, B.latitude(0).value, 1e-12);
      BOOST_CHECK_MATRIX_CLOSE(A.radiance(0).data(), B.radiance(0).data());
    }).print_name = "ExampleL1b";
  add_fx<DispersionPolynomial>(T, lamb, "DispersionPolynomial",
    [](const SampleGrid& A, const SampleGrid& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.sample_grid().data(), B.sample_grid().data());
    });
  add_fx<SpectralWindowRange>(T, lamb, "SpectralWindowRange",
    [](const SpectralWindow& A, const SpectralWindow& B) {
      BOOST_CHECK_CLOSE(A.spectral_bound().upper_bound(0).value,
                        B.spectral_bound().upper_bound(0).value, 1e-12);
    });
  add_fx<SpectrumSamplingFixedSpacing>(T, lamb,
                                       "SpectrumSamplingFixedSpacing");
  add_fx<StokesCoefficientConstant>(T, lamb, "StokesCoefficientConstant",
    [](const StokesCoefficient& A, const StokesCoefficient& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.stokes_coefficient().value(),
                               B.stokes_coefficient().value());
    });
  // bug 79: SolarModel declares print(std::ostream&)
  // (solar_model.h:34), which hides SpectrumEffect::print(std::ostream&,
  // bool) (spectrum_effect.h:65) instead of overriding it, so
  // SolarAbsorptionAndContinuum and SolarReferenceSpectrum print
  // "SpectrumEffect". Shown by serialize_all/print_solar_model.
  add_fx<SolarAbsorptionAndContinuum>(T, lamb, "SolarAbsorptionAndContinuum")
    .known_print_bug = "79";
  add_fx<SolarAbsorptionTable>(T, lamb, "SolarAbsorptionTable");
  add_fx<SolarContinuumTable>(T, lamb, "SolarContinuumTable");
  add_fx<SolarDopplerShiftPolynomial>(T, lamb, "SolarDopplerShiftPolynomial",
    [](const SolarDopplerShift& A, const SolarDopplerShift& B) {
      BOOST_CHECK_CLOSE(A.solar_distance().value, B.solar_distance().value,
                        1e-12);
    });
  add_fx<InstrumentDoppler>(T, lamb, "InstrumentDoppler").known_print_bug =
    "F0 step 9, print overrides that don't override";
  add_fx<LRadDriver>(T, lamb, "LRadDriver");
  {
    auto& e = add_fx<LidortRtDriver>(T, lamb, "LidortRtDriver");
    e.print_name = "SpurrRtDriver";
    // Holds a Lidort_Lps_Masters, written as the bytes of a Fortran
    // unformatted file (see the interface entries in
    // serialize_all_instances_rt.cc).
    e.fresh_write_machine_dependent = "Fortran unformatted record image";
  }
  add_fx<HresWrapper>(T, lamb, "HresWrapper").print_name =
    "StokesCoefficientConstant";
  add_fx<CompositeInitialGuess>(T, lamb, "CompositeInitialGuess",
    [](const CompositeInitialGuess& A, const CompositeInitialGuess& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.initial_guess(), B.initial_guess());
      BOOST_CHECK_MATRIX_CLOSE(A.apriori_covariance(), B.apriori_covariance());
    }).print_name = "Composite Initial Guess";
  // The classes of the lambertian fixture whose own archive holds most
  // of the graph, or large tables.
  add_fx<StandardForwardModel>(T, lamb, "StandardForwardModel")
    .round_trip_in = whole;
  add_fx<ConnorSolver>(T, lamb, "ConnorSolver").round_trip_in = whole;
  add_fx<ConnorCostFunction>(T, lamb, "ConnorCostFunction")
    .round_trip_in = whole;
  add_fx<ConnorConvergence>(T, lamb, "ConnorConvergence")
    .round_trip_in = whole;
  add_fx<ObservationLevel1b>(T, lamb, "ObservationLevel1b")
    .round_trip_in = whole;
  add_fx<ForwardModelSpectralGrid>(T, lamb, "ForwardModelSpectralGrid")
    .round_trip_in = whole;
  add_fx<IlsInstrument>(T, lamb, "IlsInstrument").round_trip_in = whole;
  add_fx<IlsGrating>(T, lamb, "IlsGrating").round_trip_in = whole;
  {
    auto& e = add_fx<IlsTableLinear>(T, lamb, "IlsTableLinear");
    e.round_trip_in = whole;
    e.print_name = "IlsTable";
  }
  add_fx<LsiRt>(T, lamb, "LsiRt").round_trip_in = whole;
  add_fx<LRadRt>(T, lamb, "LRadRt").round_trip_in = whole;
  add_fx<LidortRt>(T, lamb, "LidortRt").round_trip_in = whole;
  add_fx<TwostreamRt>(T, lamb, "TwostreamRt").round_trip_in = whole;
  {
    auto& e = add_fx<TwostreamRtDriver>(T, lamb, "TwostreamRtDriver");
    e.round_trip_in = whole;
    e.print_name = "SpurrRtDriver";
  }
}

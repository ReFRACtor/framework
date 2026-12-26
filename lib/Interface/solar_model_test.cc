// The defaults of the solar model and spectrum sampling interfaces,
// called through configuration fixture objects.
#include "solar_model.h"
#include "solar_absorption_spectrum.h"
#include "solar_continuum_spectrum.h"
#include "solar_doppler_shift.h"
#include "spectrum_sampling.h"
#include "serialize_all_instances.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";
}

BOOST_FIXTURE_TEST_SUITE(solar_model, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(solar_prints)
{
  boost::shared_ptr<SolarModel> m =
      fixture_find<SolarModel>(lamb, "SolarAbsorptionAndContinuum");
  BOOST_CHECK_EQUAL(base_print<SolarModel>(*m), "SolarModel");
  boost::shared_ptr<SolarAbsorptionSpectrum> a =
      fixture_find<SolarAbsorptionSpectrum>(lamb, "SolarAbsorptionTable");
  BOOST_CHECK_EQUAL(base_print<SolarAbsorptionSpectrum>(*a),
                    "SolarAbsorptionSpectrum");
  boost::shared_ptr<SolarContinuumSpectrum> c =
      fixture_find<SolarContinuumSpectrum>(lamb, "SolarContinuumTable");
  BOOST_CHECK_EQUAL(base_print<SolarContinuumSpectrum>(*c),
                    "SolarContinuumSpectrum");
  boost::shared_ptr<SolarDopplerShift> d =
      fixture_find<SolarDopplerShift>(lamb, "SolarDopplerShiftPolynomial");
  BOOST_CHECK_EQUAL(base_print<SolarDopplerShift>(*d), "SolarDopplerShift");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(spectrum_sampling_print)
{
  boost::shared_ptr<SpectrumSampling> s =
      fixture_find<SpectrumSampling>(lamb, "SpectrumSamplingFixedSpacing");
  BOOST_CHECK_EQUAL(base_print<SpectrumSampling>(*s), "SpectrumSampling");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(apply_solar_model_units)
{
  boost::shared_ptr<SolarModel> m =
      fixture_find<SolarModel>(lamb, "SolarAbsorptionAndContinuum");
  Array<double, 1> wn(2), d(2);
  wn = 13145.0, 13146.0;
  d = 1.0;
  // Not inverse solid angle
  Spectrum bad(SpectralDomain(wn, units::inv_cm), SpectralRange(d, units::m));
  CHECK_THROW_EXCEPTION_CONTAINS(m->apply_solar_model(bad),
                                 "SolarModel::apply_solar_model expects the "
                                 "input spectrum to be in units of");
}

BOOST_AUTO_TEST_SUITE_END()

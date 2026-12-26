#ifndef CONFIGURATION_FIXTURE_H
#define CONFIGURATION_FIXTURE_H

#include "absorber.h"
#include "aerosol_optical.h"
#include "spectral_window.h"
#include "spectrum_sampling.h"
#include "level_1b_sample_coefficient.h"
#include "ils_grating.h"
#include "ils_instrument.h"
#include "instrument.h"
#include "sample_grid.h"
#include "rt_atmosphere.h"
#include "radiative_transfer.h"
#include "global_fixture.h"
#include "forward_model.h"
#include "observation.h"

namespace FullPhysics {
/****************************************************************/ /**
  There are a number of tests that need to use a 
  standard set of objects, similar to what we generate when running
  l2_fp. This is fairly expensive to create, so 
  this fixture creates one copy for all the tests and add handling for
  sharing it.

  Fixtures that are closely related to this one can derive from it and
  do things like change the config file to load (through the
  constructor argument), or individual values.
*******************************************************************/
class ConfigurationFixture : public GlobalFixture {
public:
  boost::shared_ptr<Absorber> config_absorber;
  boost::shared_ptr<Aerosol> config_aerosol;
  boost::shared_ptr<RtAtmosphere> config_atmosphere;
  boost::shared_ptr<StateVector> config_state_vector;
  boost::shared_ptr<SpectralWindow> config_spectral_window;
  boost::shared_ptr<Instrument> config_instrument;
  boost::shared_ptr<Pressure> config_pressure;
  boost::shared_ptr<Temperature> config_temperature;
  boost::shared_ptr<SpectrumSampling> config_spectrum_sampling;
  boost::shared_ptr<Level1bSampleCoefficient> config_level_1b;
  boost::shared_ptr<Ground> config_ground;
  boost::shared_ptr<ForwardModel> config_forward_model;
  boost::shared_ptr<Observation> config_observation;
  boost::shared_ptr<RadiativeTransfer> config_rt;

  /// Initial guess, a priori and a priori covariance of the retrieval.
  blitz::Array<double, 1> config_initial_guess;
  blitz::Array<double, 1> config_a_priori;
  blitz::Array<double, 2> config_covariance;

  /// Useful function that appears in a few tests, so collect here
  DoubleWithUnit high_res_extension(int Spec_index) const
  {
    return config_instrument->high_res_extension(Spec_index);
  }

  /// The configuration's instrument with another high resolution
  /// extension for one spectrometer (a small one makes a fast test). It
  /// shares the sample grids and ILS functions, so it follows the same
  /// state vector.
  boost::shared_ptr<Instrument>
  instrument_with_extension(int Spec_index,
                            const DoubleWithUnit& Extension) const
  {
    auto inst = boost::dynamic_pointer_cast<IlsInstrument>(config_instrument);
    if(!inst)
      throw Exception("The configuration's instrument isn't an IlsInstrument");
    auto ils = boost::dynamic_pointer_cast<IlsGrating>(inst->ils(Spec_index));
    if(!ils)
      throw Exception("The configuration's ILS isn't an IlsGrating");
    std::vector<boost::shared_ptr<Ils>> ils_list;
    std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>> corr;
    for(int i = 0; i < inst->number_spectrometer(); ++i) {
      ils_list.push_back(inst->ils(i));
      corr.push_back(inst->instrument_correction(i));
    }
    ils_list[static_cast<std::size_t>(Spec_index)] =
        boost::make_shared<IlsGrating>(ils->sample_grid(), ils->ils_function(),
                                       Extension);
    return boost::make_shared<IlsInstrument>(ils_list, corr);
  }

  SpectralDomain lowres_grid(int Spec_index) const
  {
    return config_spectral_window->apply(
        config_instrument->pixel_spectral_domain(Spec_index), Spec_index);
  }

  SpectralDomain highres_grid(int Spec_index) const
  {
    return config_spectrum_sampling->spectral_domain(
        Spec_index, lowres_grid(Spec_index), high_res_extension(Spec_index));
  }

  /// This is an epsilon that can be used to generate finite
  /// difference Jacobians for unit tests.
  blitz::Array<double, 1> epsilon;
protected:
  virtual void init_variables() = 0;
  virtual void init_epsilon() = 0;
};

}
#endif

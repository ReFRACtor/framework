#pragma once
// Test support: a retrieval with a known answer. The forward model is the
// lambertian configuration's own (atmosphere, LIDORT, instrument with
// dispersion and ILS, solar model) on 21 samples of the A band, about 13141.4
// to 13147 cm^-1, inside the reduced ABSCO tables. The RT is the LidortRt
// that the configuration's LsiRt uses for its high streams, alone: LsiRt takes
// five times as long. The measurement is the model's radiance, without
// noise, at a state x_true, and the retrieval starts at another one. The
// finite difference tests check the pieces one by one; this checks that
// solver, cost function, Jacobian, units and state vector work together.
//
// Used by connor_solver_map_test.cc.
// Origin: review pass 1, T13
#include "configuration_fixture.h"
#include "hres_wrapper.h"
#include "l_rad_rt.h"
#include "lsi_rt.h"
#include "model_measure_test_double.h"
#include "spectral_window_range.h"
#include "spectrum_sampling_fixed_spacing.h"
#include "standard_forward_model.h"
#include "unit_test_support.h"
#include <boost/make_shared.hpp>
#include <vector>

namespace FullPhysics {
class ClosedLoop {
public:
  explicit ClosedLoop(ConfigurationFixture& F) : sv(F.config_state_vector)
  {
    using blitz::Array;
    ArrayWithUnit<double, 3> swind;
    // By sample number, as a retrieval does: with wavenumbers the samples
    // inside the window would change with the retrieved dispersion.
    swind.units = units::sample_index;
    swind.value.resize(3, 1, 2);
    swind.value = 175, 195, -2, -1, -2, -1;
    // The ILS cut to about 1 cm^-1, to stay inside the tables
    F.config_instrument =
        F.instrument_with_extension(0, DoubleWithUnit(6e-5, units::micron));
    // 0.4 cm^-1 is too coarse to be accurate, but the measurement comes from
    // the same model.
    ArrayWithUnit<double, 1> spacing;
    spacing.value.resize(3);
    spacing.value = 0.4;
    spacing.units = units::inv_cm;
    auto cfm = boost::dynamic_pointer_cast<StandardForwardModel>(
        F.config_forward_model);
    auto lsi = boost::dynamic_pointer_cast<LsiRt>(F.config_rt);
    BOOST_REQUIRE(cfm && lsi);
    auto hres = boost::dynamic_pointer_cast<HresWrapper>(
        lsi->high_stream_radiative_transfer());
    BOOST_REQUIRE(hres);
    auto lrad = boost::dynamic_pointer_cast<LRadRt>(hres->rt());
    BOOST_REQUIRE(lrad);
    fm = boost::make_shared<StandardForwardModel>(
        F.config_instrument, boost::make_shared<SpectralWindowRange>(swind),
        lrad->radiative_transfer(),
        boost::make_shared<SpectrumSamplingFixedSpacing>(spacing),
        cfm->spectrum_effect());
    fm->setup_grid();

    // The elements the band has information on, and how far the truth is
    // from the start. The others stay where they are: their a priori sigma
    // is 1e-6 of the configuration's.
    x_start.reference(sv->state().copy());
    x_true.reference(x_start.copy());
    element = {20, 21, 35, 36, 41};
    std::vector<double> change = {0.3, 500.0, 0.2, 1e-4, -4e-6};
    std::vector<double> sigma = {0.5, 1000.0, 1.0, 1e-2, 1.5e-5};
    int n = x_start.rows();
    covariance.resize(n, n);
    covariance = 0;
    for(int i = 0; i < n; ++i)
      covariance(i, i) = 1e-12 * F.config_covariance(i, i);
    for(std::size_t i = 0; i < element.size(); ++i) {
      x_true(element[i]) += change[i];
      covariance(element[i], element[i]) = sigma[i] * sigma[i];
    }

    sv->update_state(x_true);
    Spectrum rad = fm->radiance_all(true);
    Array<double, 1> y(rad.spectral_range().data().copy());
    Array<double, 1> uncertainty(y.shape());
    // Small, so that the a priori doesn't pull the answer away from the
    // truth: the averaging kernel of the elements is 1 to 1e-3 or better.
    uncertainty = 1e-6 * max(y);
    observation = boost::make_shared<TestObservation>(
        y, uncertainty, rad.spectral_domain().wavenumber(),
        rad.spectral_range().units());
    sv->update_state(x_start);
  }

  boost::shared_ptr<StateVector> sv;
  boost::shared_ptr<StandardForwardModel> fm;
  boost::shared_ptr<TestObservation> observation;
  blitz::Array<double, 1> x_start, x_true;
  blitz::Array<double, 2> covariance;
  std::vector<int> element;
};
}

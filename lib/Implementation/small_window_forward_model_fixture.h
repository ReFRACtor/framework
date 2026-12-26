#ifndef SMALL_WINDOW_FORWARD_MODEL_FIXTURE_H
#define SMALL_WINDOW_FORWARD_MODEL_FIXTURE_H
// Test support: a StandardForwardModel on a 3 cm^-1 window of the A band
// of a configuration fixture. The RT is a small stand-in whose
// reflectance is the fixture ground's albedo times a smooth function of
// wavenumber: an RT with the atmosphere takes seconds per radiance in
// Debug, and the RTs have their own derivative tests
// (derivative_all/rt). Used by standard_forward_model_test.cc (plan FT4,
// triage A6) and fd_forward_model_test.cc (triage B6).
#include "configuration_fixture.h"
#include "radiative_transfer.h"
#include "ground.h"
#include "spectral_window_range.h"
#include "standard_forward_model.h"
#include "unit_test_support.h"
#include <boost/make_shared.hpp>

namespace FullPhysics {
class AlbedoRt : public RadiativeTransfer {
public:
  explicit AlbedoRt(const boost::shared_ptr<Ground>& G) : ground(G) {}
  int number_stokes() const override { return 1; }
  int number_spectrometer() const override { return 3; }
  ArrayAd<double, 2> stokes_and_jacobian(const SpectralDomain& Spec_domain,
                                         int Spec_index) const override
  {
    blitz::Array<double, 1> wn(Spec_domain.wavenumber());
    ArrayAd<double, 2> res;
    for(int i = 0; i < wn.rows(); ++i) {
      AutoDerivative<double> a =
          ground->surface_parameter(wn(i), Spec_index)(0);
      if(i == 0)
        res.resize(wn.rows(), 1, a.number_variable());
      res(i, 0) = a * (1 + 0.1 * sin(wn(i) / 3));
    }
    return res;
  }
  blitz::Array<double, 2> stokes(const SpectralDomain& Spec_domain,
                                 int Spec_index) const override
  {
    return stokes_and_jacobian(Spec_domain, Spec_index).value();
  }
  Spectrum reflectance(const SpectralDomain& Spec_domain, int Spec_index,
                       bool Skip_jacobian = false) const override
  {
    ArrayAd<double, 2> s = stokes_and_jacobian(Spec_domain, Spec_index);
    ArrayAd<double, 1> r(s(blitz::Range::all(), 0));
    if(Skip_jacobian)
      r = ArrayAd<double, 1>(r.value().copy());
    return Spectrum(Spec_domain, SpectralRange(r.copy(), Unit("sr^-1")));
  }
  void print(std::ostream& Os,
             [[maybe_unused]] bool Short_form = false) const override
  {
    Os << "AlbedoRt";
  }
  boost::shared_ptr<Ground> ground;
};

class SmallWindowFm {
public:
  explicit SmallWindowFm(const ConfigurationFixture& F)
  {
    ArrayWithUnit<double, 3> swind;
    swind.units = units::inv_cm;
    swind.value.resize(3, 1, 2);
    // A band only: the other two windows empty.
    swind.value = 13000.0, 13003.0, 0, 0, 0, 0;
    swin = boost::make_shared<SpectralWindowRange>(swind);
    rt = boost::make_shared<AlbedoRt>(F.config_ground);
    auto cfm = boost::dynamic_pointer_cast<StandardForwardModel>(
        F.config_forward_model);
    BOOST_REQUIRE(cfm);
    fm = boost::make_shared<StandardForwardModel>(F.config_instrument, swin, rt,
                                                  F.config_spectrum_sampling,
                                                  cfm->spectrum_effect());
    fm->setup_grid();
  }
  boost::shared_ptr<SpectralWindow> swin;
  boost::shared_ptr<RadiativeTransfer> rt;
  boost::shared_ptr<StandardForwardModel> fm;
};
}
#endif

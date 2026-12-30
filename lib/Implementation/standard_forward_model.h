#pragma once

#include "forward_model.h"
#include "forward_model_spectral_grid.h"
#include "radiative_transfer.h"
#include "spectrum_effect.h"
#include "named_spectrum.h"
#include "spectral_window.h"
#include "instrument.h"
#include "spectrum_sampling.h"
#include "observer.h"
#include <boost/make_shared.hpp>
#include <vector>

namespace FullPhysics {

/****************************************************************/ /**
  This is the forward model used form GOSAT/OCO. This is fairly
  general, we may want to rename this at some point if we use it for
  other instruments.
*******************************************************************/

class StandardForwardModel
  : public ForwardModel,
    public Observable<boost::shared_ptr<NamedSpectrum>> {
public:
  StandardForwardModel(
      const boost::shared_ptr<Instrument>& Inst,
      const boost::shared_ptr<SpectralWindow>& Spectral_window,
      const boost::shared_ptr<RadiativeTransfer>& Rt,
      const boost::shared_ptr<SpectrumSampling>& Spectrum_sampling,
      const std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>>&
          Spectrum_effect =
              std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>>());

  int num_channels() const override { return swin->number_spectrometer(); }

  SpectralDomain spectral_domain(int sensor_index) const override
  {
    return g->low_resolution_grid(sensor_index);
  }

  Spectrum radiance(int sensor_index,
                    bool Skip_jacobian = false) const override;

  void print(std::ostream& Os) const override;

  // These are useful for python, so make available here.
  const std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>>&
  spectrum_effect() const
  {
    return spec_effect;
  }

  const boost::shared_ptr<Instrument>& instrument() const { return inst; }

  void instrument(const boost::shared_ptr<Instrument>& V)
  {
    inst = V;
    make_grid();
  }

  const boost::shared_ptr<SpectralWindow>& spectral_window() const
  {
    return swin;
  }

  void spectral_window(const boost::shared_ptr<SpectralWindow>& V)
  {
    swin = V;
    make_grid();
  }

  const boost::shared_ptr<RadiativeTransfer>& radiative_transfer() const
  {
    return rt;
  }
  void radiative_transfer(const boost::shared_ptr<RadiativeTransfer>& V)
  {
    rt = V;
  }

  const boost::shared_ptr<SpectrumSampling>& spectrum_sampling() const
  {
    return spectrum_sampling_;
  }

  void spectrum_sampling(const boost::shared_ptr<SpectrumSampling>& V)
  {
    spectrum_sampling_ = V;
    make_grid();
  }

  virtual Spectrum apply_spectrum_corrections(const Spectrum& highres_spec,
                                              int sensor_index,
                                              bool Skip_jacobian = false) const;

  const boost::shared_ptr<ForwardModelSpectralGrid>& spectral_grid() const
  {
    return g;
  }

  void spectral_grid(const boost::shared_ptr<ForwardModelSpectralGrid>& V)
  {
    g = V;
  }

  /// Required observable functions
  void add_observer(Observer<boost::shared_ptr<NamedSpectrum>>& Obs) override
  {
    add_observer_do(Obs);
  }

  void remove_observer(Observer<boost::shared_ptr<NamedSpectrum>>& Obs) override
  {
    remove_observer_do(Obs);
  }

  void notify_spectrum_update(const Spectrum& updated_spec,
                              const std::string& spec_name,
                              int sensor_index) const;

  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override;
protected:
  StandardForwardModel() = default;
private:
  std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>> spec_effect;
  boost::shared_ptr<Instrument> inst;
  boost::shared_ptr<SpectralWindow> swin;
  boost::shared_ptr<RadiativeTransfer> rt;
  boost::shared_ptr<SpectrumSampling> spectrum_sampling_;
  boost::shared_ptr<ForwardModelSpectralGrid> g;
  // The grid of the parts, in place of one set with spectral_grid. It has no
  // values of its own, it asks the parts each time.
  void make_grid()
  {
    g = boost::make_shared<ForwardModelSpectralGrid>(inst, swin,
                                                     spectrum_sampling_);
  }
  FP_SERIALIZABLE_WITH_SPLIT();
};
}

FP_EXPORT_KEY(StandardForwardModel);

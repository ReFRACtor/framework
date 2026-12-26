#ifndef FORWARD_MODEL_SPECTRAL_GRID_H
#define FORWARD_MODEL_SPECTRAL_GRID_H
#include "printable.h"
#include "spectrum.h"
#include "instrument.h"
#include "spectral_window.h"
#include "spectrum_sampling.h"
#include "spectral_domain.h"

namespace FullPhysics {

/****************************************************************/ /**
  This is the Forward Model spectral grid. This is in a separate class
  because this is a bit complicated. We have 3 grids to worry about

  1. The low resolution grid, which is the ultimate output of the 
     ForwardModel.
  2. The high resolution grid, which is where we calculate the RT
     on. This is the spectrum before we have convolved it with Ils.
     Depending on the options used, this grid might be nonuniform.
  3. The high resolution grid we interpolate to. If we are *not*
     doing nonuniform sampling, then this is the same as the high
     resolution grid.

  Note that there are a few closely related classes, with similar 
  sounding names. See \ref spectrumdoxygen for a description of each
  of these.
*******************************************************************/
class ForwardModelSpectralGrid : public Printable<ForwardModelSpectralGrid> {
public:
  ForwardModelSpectralGrid(
      const boost::shared_ptr<Instrument>& Inst,
      const boost::shared_ptr<SpectralWindow>& Spectral_window,
      const boost::shared_ptr<SpectrumSampling>& Spectrum_sampling)
    : inst(Inst), spectral_window(Spectral_window),
      spectrum_sampling(Spectrum_sampling) {};

  ForwardModelSpectralGrid() = default;
  ~ForwardModelSpectralGrid() override = default;
  // The grid functions are virtual so a Python subclass (a SWIG
  // director) can change them for the C++ code that uses the grid,
  // including the functions here that call each other.
  virtual void print(std::ostream& Os) const
  {
    Os << "ForwardModelSpectralGrid";
  }

  //-----------------------------------------------------------------------
  /// Number of spectrometer.
  //-----------------------------------------------------------------------

  virtual int number_spectrometer() const
  {
    return spectral_window->number_spectrometer();
  }

  //-----------------------------------------------------------------------
  /// The low resolution grid.
  //-----------------------------------------------------------------------

  virtual SpectralDomain low_resolution_grid(int Spec_index) const;

  //-----------------------------------------------------------------------
  /// The high resolution grid, possibly nonuniform
  //-----------------------------------------------------------------------

  virtual SpectralDomain high_resolution_grid(int Spec_index) const;

  //-----------------------------------------------------------------------
  /// The high resolution grid, interpolated to be uniform.
  //-----------------------------------------------------------------------

  virtual SpectralDomain
  high_resolution_interpolated_grid(int Spec_index) const;

  virtual Spectrum interpolate_spectrum(const Spectrum& Spec_in,
                                        int Spec_index) const;

  //-----------------------------------------------------------------------
  /// Pixel indexes to use for low resolution grid.
  //-----------------------------------------------------------------------
  virtual std::vector<int> pixel_list(int Spec_index) const;
  virtual std::vector<boost::shared_ptr<GenericObject>> subobject_list() const
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(inst);
    res.emplace_back(spectral_window);
    res.emplace_back(spectrum_sampling);
    return res;
  }

private:
  boost::shared_ptr<Instrument> inst;
  boost::shared_ptr<SpectralWindow> spectral_window;
  boost::shared_ptr<SpectrumSampling> spectrum_sampling;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(ForwardModelSpectralGrid);
#endif

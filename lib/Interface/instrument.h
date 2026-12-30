#pragma once
#include "printable.h"
#include "spectral_window.h"
#include "array_ad.h"
#include "state_vector_observer.h"
#include "spectrum.h"
#include <blitz/array.h>
#include <boost/shared_ptr.hpp>
#include <vector>

namespace FullPhysics {
/****************************************************************/ /**
  This applies a instrument model to radiances.
*******************************************************************/

class Instrument : public Printable<Instrument>,
                   virtual public StateVectorObserver,
                   public Observable<Instrument> {
public:
  void add_observer(Observer<Instrument>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<Instrument>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Give number of spectrometers.
  //-----------------------------------------------------------------------

  virtual int number_spectrometer() const = 0;

  //-----------------------------------------------------------------------
  /// Apply the instrument model to both the radiance and derivatives.
  ///
  /// \param High_resolution_spectrum High resolution spectrum.
  /// \param Pixel_list List of pixels to include in radiance
  /// \param Sensor_index Spectral index
  /// \param Skip_jacobian If true, the result has no Jacobian, also when
  ///   the instrument itself has parameters that are retrieved.
  /// \return Spectrum with instrument model applied.
  //-----------------------------------------------------------------------

  virtual Spectrum
  apply_instrument_model(const Spectrum& High_resolution_spectrum,
                         const std::vector<int>& Pixel_list, int Sensor_index,
                         bool Skip_jacobian = false) const = 0;

  //-----------------------------------------------------------------------
  /// This is the pixel wavenumber/wavelength for each pixel.
  //-----------------------------------------------------------------------

  virtual SpectralDomain pixel_spectral_domain(int Sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// This is the amount of spectral points added on each edge of the
  /// monochromatic grid to allow for enough points for ILS convolution
  //-----------------------------------------------------------------------

  virtual DoubleWithUnit high_res_extension(int Sensor_index) const = 0;
  virtual void print(std::ostream& Os) const { Os << "Instrument"; }
private:
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(Instrument);
FP_EXPORT_OBSERVER_KEY(Instrument);

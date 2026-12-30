#pragma once
#include "printable.h"
#include "accumulated_timer.h"
#include "array_ad.h"
#include "spectrum.h"
#include <blitz/array.h>
#include <boost/timer/progress_display.hpp>
#include <boost/shared_ptr.hpp>
#include <boost/optional.hpp>

namespace FullPhysics {
/****************************************************************/ /**
  This runs a Radiative Transfer code to determine the reflectance for a
  given set of wavelengths.

  Thread safety: the timer is one static object, shared by every
  instance and changed without a lock by the calculations, const ones
  included, so two threads can't calculate at the same time even with
  separate objects.
*******************************************************************/

class RadiativeTransfer : public Printable<RadiativeTransfer> {
public:
  //-----------------------------------------------------------------------
  /// Calculate what the instrument is given for the set of
  /// wavenumbers/wavelengths. The name is the one of the solar radiative
  /// transfers, which return a reflectance. The thermal ones and OSS return
  /// a radiance, and ChapmanBoaRT a transmittance. The units of the
  /// Spectrum say which.
  ///
  /// \param Spec_domain List of wavenumber/wavelength to calculate for.
  /// \param Sensor_index The Spectral index
  /// \param Skip_jacobian If true, don't do the Jacobian
  /// calculation. Often this is significantly faster to calculate.
  /// \return The set of values.
  //-----------------------------------------------------------------------

  virtual Spectrum reflectance(const SpectralDomain& Spec_domain,
                               int Sensor_index,
                               bool Skip_jacobian = false) const = 0;

  //-----------------------------------------------------------------------
  /// Print to stream.
  //-----------------------------------------------------------------------

  virtual void print(std::ostream& Os,
                     [[maybe_unused]] bool Short_form = false) const
  {
    Os << "RadiativeTransfer";
  }

  //-----------------------------------------------------------------------
  /// We have some fairly nested object hierarchies. It can be useful to
  /// be able to search this for things (e.g., which Pressure object is
  /// used by a ForwardModel?). This returns a list of subobjects
  /// "owned" by this object.
  //-----------------------------------------------------------------------

  virtual std::vector<boost::shared_ptr<GenericObject>> subobject_list() const
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    return res;
  }
protected:
  static AccumulatedTimer timer;
  boost::shared_ptr<boost::timer::progress_display>
  progress_display(const blitz::Array<double, 1>& wn,
                   boost::optional<std::string> message =
                       boost::optional<std::string>()) const;
private:
  FP_SERIALIZABLE();
};

}

FP_EXPORT_KEY(RadiativeTransfer);

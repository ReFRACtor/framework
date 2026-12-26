#ifndef SOLAR_REF_SPEC_H
#define SOLAR_REF_SPEC_H

#include <boost/shared_ptr.hpp>

#include "solar_model.h"
#include "solar_doppler_shift.h"

#include "linear_interpolate.h"

namespace FullPhysics {
/****************************************************************/ /**
  This applies a solar model to radiances to model the incoming solar
  irradiance.

  This implementation uses reference solar spectrum data that 
  includes continuum and absorption effects together.

  Additionally a SolarDopplerShift object applies a correction for
  the distance from the sun.
*******************************************************************/

class SolarReferenceSpectrum : public virtual SolarModel {
public:
  //-----------------------------------------------------------------------
  /// Uses the supplied Spectrum object as the reference spectrum along
  /// along with an optional SolarDopplerShift object
  //-----------------------------------------------------------------------

  explicit SolarReferenceSpectrum(
      const boost::shared_ptr<Spectrum>& reference_spectrum,
      const boost::shared_ptr<SolarDopplerShift>& doppler_shift = nullptr);

  ~SolarReferenceSpectrum() override = default;

  //-----------------------------------------------------------------------
  /// The SolarDopplerShift object used by this class.
  //-----------------------------------------------------------------------

  virtual const boost::shared_ptr<SolarDopplerShift>& doppler_shift() const
  {
    return doppler_shift_;
  }

  //-----------------------------------------------------------------------
  /// The SolarContinuumSpectrum object used by this class, as a ptr.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os, bool Short_form = false) const override;
  Spectrum solar_spectrum(const SpectralDomain& spec_domain) const override;
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(ref_spec_orig);
    res.emplace_back(doppler_shift_);
    return res;
  }

private:
  boost::shared_ptr<Spectrum> ref_spec_orig; // Stored for cloning
  LinearInterpolate<double, double> ref_spec_interp;
  boost::shared_ptr<SolarDopplerShift> doppler_shift_;
  SolarReferenceSpectrum() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(SolarReferenceSpectrum);
#endif

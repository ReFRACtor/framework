#pragma once

#include "instrument_correction.h"
#include "sub_state_vector_array.h"
#include "double_with_unit.h"
#include "spectral_domain.h"
#include "spectral_range.h"
#include "printable.h"

namespace FullPhysics {

/****************************************************************/ /**
 This abstract class provides the generic capabilities for 
 applying a radiance scaling to a Radiance.

 The radiance scaling slope is referenced to a reference
 wavelength/wavenumber

 This class can support both a scale factor polynomial and a single
 radiance wide offset.
*******************************************************************/

class RadianceScaling : public InstrumentCorrection,
                        public Printable<RadianceScaling> {

public:
  RadianceScaling(const DoubleWithUnit& Band_ref, const std::string& Band_name)
    : offset(0), band_ref(Band_ref), band_name(Band_name)
  {
    // Put in a sane default value
    scaling_coeff.resize(2, 0);
    scaling_coeff(0) = 1.0;
    scaling_coeff(1) = 0.0;
  }

  // Create a RadianceScaling
  RadianceScaling(const ArrayAd<double, 1>& Scaling_coeff,
                  const DoubleWithUnit& Band_ref, const std::string& Band_name)
    : scaling_coeff(Scaling_coeff), offset(0), band_ref(Band_ref),
      band_name(Band_name)
  {
  }

  RadianceScaling(const ArrayAd<double, 1>& Scaling_coeff,
                  const AutoDerivative<double> Offset,
                  const DoubleWithUnit& Band_ref, const std::string& Band_name)
    : scaling_coeff(Scaling_coeff), offset(Offset), band_ref(Band_ref),
      band_name(Band_name)
  {
  }

  void print(std::ostream& Os) const override;

  /// Apply scaling and offset coefficients to Radiance
  virtual void apply_scaling(const SpectralDomain& Grid,
                             SpectralRange& Radiance) const;

  //-----------------------------------------------------------------------
  /// Return radiance scaling coefficients for the output file
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 1> radiance_scaling_coeff() const
  {
    return scaling_coeff.value();
  }

  //-----------------------------------------------------------------------
  /// Return radiance scaling coefficients uncertainty for the output file
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 1>
  radiance_scaling_coeff_uncertainty() const = 0;

  //-----------------------------------------------------------------------
  /// Return radiance scaling offset for the output file
  //-----------------------------------------------------------------------

  virtual double radiance_offset() const { return offset.value(); }

protected:
  RadianceScaling() : offset(0) {}

  SpectralDomain pixel_subset(const SpectralDomain& Pixel_grid,
                              const std::vector<int>& Pixel_list,
                              const SpectralRange& Radiance) const;
  void add_scaling_variables(const SpectralDomain& Grid,
                             SpectralRange& Radiance) const;
  void init(const ArrayAd<double, 1>& Scaling_coeff,
            const DoubleWithUnit& Band_ref, const std::string& Band_name)
  {
    scaling_coeff.reference(Scaling_coeff);
    band_ref = Band_ref;
    band_name = Band_name;
  }

  mutable ArrayAd<double, 1> scaling_coeff;
  mutable AutoDerivative<double> offset;
  DoubleWithUnit band_ref;
  std::string band_name;
private:
  FP_SERIALIZABLE();
};

//-----------------------------------------------------------------------
/// The base of a RadianceScaling with coefficients in the state vector.
/// Its observers are those of an InstrumentCorrection.
//-----------------------------------------------------------------------

using SubStateVectorArrayRadianceScaling =
    SubStateVectorArray<RadianceScaling, InstrumentCorrection>;
}

FP_EXPORT_KEY(RadianceScaling);
FP_EXPORT_KEY(SubStateVectorArrayRadianceScaling);

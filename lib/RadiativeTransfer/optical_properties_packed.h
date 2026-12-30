#pragma once

#include "aerosol_optical.h"
#include "optical_properties.h"

namespace FullPhysics {

/****************************************************************/ /**
  Optical properties that can be packed into an array, for the
  approximations that calculate with such arrays (LSI, PCA), and made
  from one again. The gases are packed together, so the optical depth of
  each gas is lost.
  *******************************************************************/

class OpticalPropertiesPacked : public OpticalProperties {
public:
  /// Convert optical properties into a packed array.
  static ArrayAd<double, 2>
  pack(const boost::shared_ptr<OpticalProperties>& source_properties);

  /// Always an error, see above.
  ArrayAd<double, 2> gas_optical_depth_per_particle() const override;

protected:
  OpticalPropertiesPacked(const ArrayAd<double, 2>& packed_properties,
                          double wavenumber,
                          const boost::shared_ptr<AerosolOptical>& aerosol,
                          int num_aerosol);
  OpticalPropertiesPacked() = default;

private:
  void
  compute_aerosol_scattering(double wavenumber,
                             const boost::shared_ptr<AerosolOptical>& aerosol);
  FP_SERIALIZABLE();
};

}

FP_EXPORT_KEY(OpticalPropertiesPacked);

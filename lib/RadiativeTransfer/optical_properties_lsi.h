#pragma once

#include "optical_properties_packed.h"

namespace FullPhysics {

/****************************************************************/ /**
  Optical properties from the packed arrays the LSI calculation makes.
  *******************************************************************/

class OpticalPropertiesLsi : public OpticalPropertiesPacked {
public:
  OpticalPropertiesLsi(const ArrayAd<double, 2>& packed_properties,
                       double wavenumber,
                       const boost::shared_ptr<AerosolOptical>& aerosol,
                       int num_gas, int num_aerosol);

protected:
  OpticalPropertiesLsi() = default;

private:
  FP_SERIALIZABLE();
};

}

FP_EXPORT_KEY(OpticalPropertiesLsi);

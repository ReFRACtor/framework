#include "optical_properties_lsi.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void OpticalPropertiesLsi::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(OpticalPropertiesPacked);
}

FP_IMPLEMENT(OpticalPropertiesLsi);

//-----------------------------------------------------------------------
/// The packed properties do not include the optical depth of each gas, so
/// num_gas isn't used. Only the total gas optical depth is available.
//-----------------------------------------------------------------------

OpticalPropertiesLsi::OpticalPropertiesLsi(
    const ArrayAd<double, 2>& packed_properties, double wavenumber,
    const boost::shared_ptr<AerosolOptical>& aerosol,
    [[maybe_unused]] int num_gas, int num_aerosol)
  : OpticalPropertiesPacked(packed_properties, wavenumber, aerosol, num_aerosol)
{
  if(packed_properties.jacobian().cols() != num_aerosol + 2) {
    Exception err;
    err << "Packed properties jacobian size is incorrect with "
        << packed_properties.jacobian().cols() << " variables. Expected "
        << (num_aerosol + 2) << " variables.";
    throw err;
  }
}

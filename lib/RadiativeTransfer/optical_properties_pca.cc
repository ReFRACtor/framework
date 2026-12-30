#include "optical_properties_pca.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void OpticalPropertiesPca::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(OpticalPropertiesPacked);
}

FP_IMPLEMENT(OpticalPropertiesPca);

//-----------------------------------------------------------------------
/// The packed properties do not include the optical depth of each gas, so
/// num_gas isn't used. Only the total gas optical depth is available.
//-----------------------------------------------------------------------

OpticalPropertiesPca::OpticalPropertiesPca(
    const ArrayAd<double, 2>& packed_properties, double wavenumber,
    const boost::shared_ptr<AerosolOptical>& aerosol,
    [[maybe_unused]] int num_gas, int num_aerosol)
  : OpticalPropertiesPacked(packed_properties, wavenumber, aerosol, num_aerosol)
{
}

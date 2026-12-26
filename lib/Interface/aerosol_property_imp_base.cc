#include "aerosol_property_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(AerosolProperty,
                                 SubStateVectorArrayAerosolProperty);

template<class Archive>
void AerosolPropertyImpBase::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArrayAerosolProperty);
}

FP_IMPLEMENT(AerosolPropertyImpBase);

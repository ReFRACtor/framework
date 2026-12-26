#include "radiative_transfer_imp_base.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(
    RadiativeTransferRetrievable,
    SubStateVectorArrayRadiativeTransferRetrievable);

template<class Archive>
void RadiativeTransferImpBase::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(
      SubStateVectorArrayRadiativeTransferRetrievable);
}

FP_IMPLEMENT(RadiativeTransferImpBase);

#include "ground_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(Ground, SubStateVectorArrayGround);

template<class Archive>
void GroundImpBase::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArrayGround);
}

FP_IMPLEMENT(GroundImpBase);

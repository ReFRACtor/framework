#include "state_mapping_linear.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void StateMappingLinear::serialize(Archive& ar,
                                   [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateMapping);
}

FP_IMPLEMENT(StateMappingLinear);

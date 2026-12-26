#include "state_mapping_log.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void StateMappingLog::serialize(Archive& ar,
                                [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateMapping);
}

FP_IMPLEMENT(StateMappingLog);

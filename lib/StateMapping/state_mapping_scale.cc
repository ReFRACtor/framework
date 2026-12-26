#include "state_mapping_scale.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void StateMappingScale::serialize(Archive& ar,
                                  [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateMapping) & FP_NVP(map_name) &
      FP_NVP_(initial_scale_factor) & FP_NVP_(scalee);
}

FP_IMPLEMENT(StateMappingScale);

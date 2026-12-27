#include "observation_sv.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void ObservationSv::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(StateVectorObserver) & FP_BASE_OBJECT_NVP(Observation);
}

FP_IMPLEMENT(ObservationSv);

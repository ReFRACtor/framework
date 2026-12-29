#include "state_vector_observer.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void StateVectorObserver::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(ObserverStateVector);
  // Before version 1 the names were lost.
  if(version > 0)
    ar& FP_NVP_(sv_name);
}

FP_IMPLEMENT(StateVectorObserver);

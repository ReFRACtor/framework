#include "state_vector_observer.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void StateVectorObserver::serialize(Archive& ar,
                                    [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObserverStateVector);
}

FP_IMPLEMENT(StateVectorObserver);

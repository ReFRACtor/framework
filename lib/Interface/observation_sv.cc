#include "observation_sv.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void ObservationSv::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(Observation);
}

FP_IMPLEMENT(ObservationSv);

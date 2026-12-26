#include "pcloud.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void Pcloud::serialize(Archive& ar,
			 [[maybe_unused]] const unsigned int version)
{
  ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver)
    & BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservablePcloud);
    
}

FP_IMPLEMENT(Pcloud);
FP_OBSERVER_SERIALIZE(Pcloud);

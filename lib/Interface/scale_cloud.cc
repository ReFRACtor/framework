#include "scale_cloud.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void ScaleCloud::serialize(Archive& ar,
                           [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableScaleCloud);
}

FP_IMPLEMENT(ScaleCloud);
FP_OBSERVER_SERIALIZE(ScaleCloud);

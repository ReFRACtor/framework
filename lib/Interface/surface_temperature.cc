#include "surface_temperature.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void SurfaceTemperature::serialize(Archive& ar,
                                   [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableSurfaceTemperature);
}

FP_IMPLEMENT(SurfaceTemperature);
FP_OBSERVER_SERIALIZE(SurfaceTemperature);

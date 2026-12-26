#include "radiative_transfer_retrievable.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void RadiativeTransferRetrievable::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(RadiativeTransfer) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(
          ObservableRadiativeTransferRetrievable);
}

FP_IMPLEMENT(RadiativeTransferRetrievable);
FP_OBSERVER_SERIALIZE(RadiativeTransferRetrievable);

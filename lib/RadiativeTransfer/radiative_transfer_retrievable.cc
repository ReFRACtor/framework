#include "radiative_transfer_retrievable.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void RadiativeTransferRetrievable::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(RadiativeTransfer) &
      FP_BASE_OBJECT_NVP(StateVectorObserver) &
      FP_BASE_OBJECT_NVP(ObservableRadiativeTransferRetrievable);
}

FP_IMPLEMENT(RadiativeTransferRetrievable);
FP_OBSERVER_SERIALIZE(RadiativeTransferRetrievable);

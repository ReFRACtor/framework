#include "observation_sv_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY2_SERIALIZE(ObservationSv, Observation,
                                  SubStateVectorArrayObservationSv);

template<class Archive>
void ObservationSvImpBase::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArrayObservationSv);
}

FP_IMPLEMENT(ObservationSvImpBase);

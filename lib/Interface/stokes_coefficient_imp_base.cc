#include "stokes_coefficient_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(StokesCoefficient,
                                 SubStateVectorArrayStokesCoefficient);

template<class Archive>
void StokesCoefficientImpBase::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArrayStokesCoefficient);
}

FP_IMPLEMENT(StokesCoefficientImpBase);

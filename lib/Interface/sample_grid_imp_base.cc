#include "sample_grid_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;


SUB_STATE_VECTOR_ARRAY_SERIALIZE(SampleGrid, SubStateVectorArraySampleGrid);

template<class Archive>
void SampleGridImpBase::serialize(Archive & ar,
                                  [[maybe_unused]] const unsigned int version)
{
  ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArraySampleGrid);
}

FP_IMPLEMENT(SampleGridImpBase);

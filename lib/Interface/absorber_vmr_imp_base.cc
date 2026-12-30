#include "absorber_vmr_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(AbsorberVmr, SubStateVectorArrayAbsorberVmr);

template<class Archive>
void AbsorberVmrImpBase::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SubStateVectorArrayAbsorberVmr) &
      FP_NVP(mapped_pressure) & FP_NVP_(gas_name);
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class Archive>
void AbsorberVmrImpBase::save([[maybe_unused]] Archive& ar,
                              [[maybe_unused]] const unsigned int version) const
{
}

// pressure_cache isn't in the archive, so the loaded pressure doesn't know it
template<class Archive>
void AbsorberVmrImpBase::load([[maybe_unused]] Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  watch_pressure();
}

FP_IMPLEMENT(AbsorberVmrImpBase);

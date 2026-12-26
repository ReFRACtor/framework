#include "spectrum_effect_imp_base.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(SpectrumEffect,
                                 SubStateVectorArraySpectrumEffect);

template<class Archive>
void SpectrumEffectImpBase::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SubStateVectorArraySpectrumEffect);
}

FP_IMPLEMENT(SpectrumEffectImpBase);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(SpectrumEffectImpBase, SpectrumEffect)
REGISTER_LUA_END()
// clang-format on
#endif

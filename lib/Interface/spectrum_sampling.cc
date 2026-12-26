#include "spectrum_sampling.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void SpectrumSampling::serialize(Archive& ar,
                                 [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(SpectrumSampling);
  ar& FP_NVP(nspectrometer);
}

template<class Archive>
void IdentitySpectrumSampling::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(SpectrumSampling);
}

FP_IMPLEMENT(SpectrumSampling);
FP_IMPLEMENT(IdentitySpectrumSampling);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(SpectrumSampling)
REGISTER_LUA_END()
// clang-format on
#endif

#include "max_likelihood.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void MaxLikelihood::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ModelMeasure);
}

FP_IMPLEMENT(MaxLikelihood);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(MaxLikelihood)
REGISTER_LUA_END()
// clang-format on
#endif

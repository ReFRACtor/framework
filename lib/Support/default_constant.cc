#include "default_constant.h"

using namespace FullPhysics;

#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void DefaultConstant::serialize(Archive& ar,
                                [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(Constant);
}

FP_IMPLEMENT(DefaultConstant);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(DefaultConstant, Constant)
.def(luabind::constructor<>())
REGISTER_LUA_END()
// clang-format on
#endif

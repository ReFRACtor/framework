#include "ground.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;


template<class Archive>
void Ground::serialize(Archive& ar,
			 [[maybe_unused]] const unsigned int version)
{
  ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver)
    & BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableGround);
    
}

FP_IMPLEMENT(Ground);
FP_OBSERVER_SERIALIZE(Ground);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(Ground)
REGISTER_LUA_END()
// clang-format on
#endif

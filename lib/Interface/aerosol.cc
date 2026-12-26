#include "aerosol.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void Aerosol::serialize(Archive& ar,
                        [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableAerosol);
}

FP_IMPLEMENT(Aerosol);
FP_OBSERVER_SERIALIZE(Aerosol);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(Aerosol)
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Timer for Aerosol
//-----------------------------------------------------------------------

AccumulatedTimer Aerosol::timer("Aerosol");

#include "rt_atmosphere.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void RtAtmosphere::serialize(Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(StateVectorObserver) &
      FP_BASE_OBJECT_NVP(ObservableRtAtmosphere);
}

FP_IMPLEMENT(RtAtmosphere);
FP_OBSERVER_SERIALIZE(RtAtmosphere);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(RtAtmosphere)
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Timer for RtAtmosphere.
//-----------------------------------------------------------------------

AccumulatedTimer RtAtmosphere::timer("RtAtmosphere calculations");

//-----------------------------------------------------------------------
/// Return timer information
//-----------------------------------------------------------------------

std::string RtAtmosphere::timer_info() const
{
  std::ostringstream os;
  os << timer;
  return os.str();
}

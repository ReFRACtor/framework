#include "solar_doppler_shift.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void SolarDopplerShift::serialize(Archive& ar,
                                  [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(SolarDopplerShift);

  // Dummy placeholder, just so we can have derived classes call
  // serialization of this. We use to have derived classes "know"
  // that the base class doesn't have anything. But seems better to
  // *always* have base classes do something, so we can add stuff in
  // the future w/o breaking a bunch of code.
  std::string p = "empty";
  ar& FP_NVP2("placeholder", p);
}

FP_IMPLEMENT(SolarDopplerShift);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(SolarDopplerShift)
.def("solar_distance", &SolarDopplerShift::solar_distance)
REGISTER_LUA_END()
// clang-format on
#endif

#include "instrument.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void Instrument::serialize(Archive& ar,
                           [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StateVectorObserver) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(ObservableInstrument);
}

FP_IMPLEMENT(Instrument);
FP_OBSERVER_SERIALIZE(Instrument);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(Instrument)
.def("number_spectrometer", &Instrument::number_spectrometer)
REGISTER_LUA_END()
// clang-format on
#endif

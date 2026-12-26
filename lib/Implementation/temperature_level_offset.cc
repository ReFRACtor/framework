#include "temperature_level_offset.h"
#include "fp_serialize_support.h"
#include "fp_exception.h"
#include "ostream_pad.h"
#include <boost/lexical_cast.hpp>
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void TemperatureLevelOffset::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(TemperatureOffset) &
      FP_NVP(temp_levels);
}

FP_IMPLEMENT(TemperatureLevelOffset);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(TemperatureLevelOffset, Temperature)
.def(luabind::constructor<const boost::shared_ptr<Pressure>&,
                          const blitz::Array<double, 1>&,
                          double>())
REGISTER_LUA_END()
// clang-format on
#endif

    //-----------------------------------------------------------------------
    /// Create an Temperature.
    //-----------------------------------------------------------------------

    TemperatureLevelOffset::TemperatureLevelOffset(
        const boost::shared_ptr<Pressure>& Press,
        const blitz::Array<double, 1>& Temp_levels, double Temp_offset)
  : TemperatureOffset(Press, Temp_offset),
temp_levels(Temp_levels)
{
}

void TemperatureLevelOffset::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "TemperatureLevelOffset:\n"
     << "  Temperature offset: " << coefficient()(0) << "\n"
     << "  Level Initial Guess:\n";
  opad << temp_levels << "\n";
  opad.strict_sync();
}

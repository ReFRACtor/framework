#include "aerosol_extinction_linear.h"
#include "fp_serialize_support.h"
#include "state_mapping_linear.h"
#include "fp_exception.h"
#include "ostream_pad.h"
#include <boost/lexical_cast.hpp>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void AerosolExtinctionLinear::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(AerosolExtinctionLevel);
}

FP_IMPLEMENT(AerosolExtinctionLinear);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(AerosolExtinctionLinear, AerosolExtinction)
.def(luabind::constructor<const boost::shared_ptr<Pressure>&,
                          const blitz::Array<double, 1>&,
                          const std::string&>())
REGISTER_LUA_END()
// clang-format on
#endif

            AerosolExtinctionLinear::AerosolExtinctionLinear(
                const boost::shared_ptr<Pressure>& Press,
                const blitz::Array<double, 1>& Aext,
                const std::string& Aerosol_name)
  : AerosolExtinctionLevel(Press, Aext, Aerosol_name,
                           boost::make_shared<StateMappingLinear>())
{
}

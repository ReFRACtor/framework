#include "aerosol_extinction_level.h"
#include "fp_serialize_support.h"
#include "fp_exception.h"
#include "ostream_pad.h"
#include <boost/lexical_cast.hpp>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void AerosolExtinctionLevel::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(AerosolExtinctionImpBase);
}

FP_IMPLEMENT(AerosolExtinctionLevel);

void AerosolExtinctionLevel::calc_aerosol_extinction() const
{
  aext = mapping->mapped_state(coeff);
}

void AerosolExtinctionLevel::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "AerosolExtinctionLevel" + mapping->name() + ":\n"
     << "  Aerosol name:       " << aerosol_name() << "\n"
     << "  Coefficient:\n";
  opad << coeff.value() << "\n";
  opad.strict_sync();
}

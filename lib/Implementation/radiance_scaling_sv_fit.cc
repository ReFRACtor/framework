#include "radiance_scaling_sv_fit.h"
#include "ostream_pad.h"
#include "fp_serialize_support.h"
#include <string>
#include <format>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void RadianceScalingSvFit::serialize(Archive& ar, const unsigned int version)
{
  // Before version 1 the class had two bases, RadianceScaling and
  // SubStateVectorArrayInstrumentCorrection.
  if(version < 1)
    throw Exception(
        "RadianceScalingSvFit: an archive from before ReFRACtor 2.0 can't "
        "be read, create the object again");
  ar& FP_BASE_OBJECT_NVP(SubStateVectorArrayRadianceScaling);
}

FP_IMPLEMENT(RadianceScalingSvFit);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(RadianceScalingSvFit, InstrumentCorrection)
.def(luabind::constructor<const blitz::Array<double, 1>&, 
                          const DoubleWithUnit&,
                          const std::string&>())
REGISTER_LUA_END()
// clang-format on
#endif

void RadianceScalingSvFit::apply_correction(const SpectralDomain& Pixel_grid,
                                            const std::vector<int>& Pixel_list,
                                            SpectralRange& Radiance) const
{
  apply_scaling(pixel_subset(Pixel_grid, Pixel_list, Radiance), Radiance);
}

std::string RadianceScalingSvFit::state_vector_name_i(int i) const
{
  std::string res = "Radiance Scaling " + band_name;
  if(i == 0)
    res += " Scale";
  else if(i == 1)
    // std::format, so that the name has the shortest digits that give the
    // value and is the same in every locale
    res += std::format(" Slope, Ref: {} {}", band_ref.value,
                       band_ref.units.name());
  else
    res += " Coefficient " + std::to_string(i + 1);
  return res;
}

void RadianceScalingSvFit::print(std::ostream& Os) const
{
  Os << "RadianceScalingSvFit:" << '\n';
  OstreamPad opad(Os, "    ");
  RadianceScaling::print(opad);
  opad.strict_sync();
}

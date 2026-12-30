#include "level_1b_scale_radiance.h"
#include "fp_exception.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void Level1bScaleRadiance::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(Level1b) & FP_NVP(l1b) & FP_NVP(scaling);
}

FP_IMPLEMENT(Level1bScaleRadiance);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(Level1bScaleRadiance, Level1b)
.def(luabind::constructor<const boost::shared_ptr<Level1b> &, const blitz::Array<double, 1>&>())
REGISTER_LUA_END()
// clang-format on
#endif

SpectralRange Level1bScaleRadiance::radiance(int Sensor_index) const
{
  range_check(Sensor_index, 0, scaling.rows());
  SpectralRange rad = l1b->radiance(Sensor_index);
  return SpectralRange(Array<double, 1>(rad.data() * scaling(Sensor_index)),
                       rad.units(), rad.uncertainty());
}

void Level1bScaleRadiance::print(std::ostream& Os) const
{
  Os << "Level1bScaleRadiance";
}

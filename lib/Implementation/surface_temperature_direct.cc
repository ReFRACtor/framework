#include "surface_temperature_direct.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(SurfaceTemperature,
                                 SubStateVectorArraySurfaceTemperature);

template<class Archive>
void SurfaceTemperatureDirect::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SubStateVectorArraySurfaceTemperature) & FP_NVP(units);
}

FP_IMPLEMENT(SurfaceTemperatureDirect);

SurfaceTemperatureDirect::SurfaceTemperatureDirect(
    const ArrayWithUnit<double, 1>& surf_temp,
    boost::shared_ptr<StateMapping> in_map)
{
  // Save units seperately so it can not be saved into the state vector coefficients
  units = surf_temp.units;

  init(surf_temp.value, in_map);
}

AutoDerivativeWithUnit<double>
SurfaceTemperatureDirect::surface_temperature(int sensor_index) const
{
  ArrayAd<double, 1> v(mapped_state());
  range_check(sensor_index, 0, v.rows());
  return AutoDerivativeWithUnit<double>(v(sensor_index), units);
}

std::string SurfaceTemperatureDirect::state_vector_name_i(int i) const
{
  std::stringstream sv_name;
  if(mapping->name() != "linear")
    sv_name << mapping->name() << " Surface Temperature for sensor index " << i;
  else
    sv_name << "Surface Temperature for sensor index " << i;
  return sv_name.str();
}

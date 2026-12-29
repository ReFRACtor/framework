#include "scale_cloud_direct.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

SUB_STATE_VECTOR_ARRAY_SERIALIZE(ScaleCloud, SubStateVectorArrayScaleCloud);

template<class Archive>
void ScaleCloudDirect::serialize(Archive& ar,
                                 [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SubStateVectorArrayScaleCloud);
}

FP_IMPLEMENT(ScaleCloudDirect);

ScaleCloudDirect::ScaleCloudDirect(const blitz::Array<double, 1>& scale_cloud,
                                   boost::shared_ptr<StateMapping> in_map)
{
  init(scale_cloud, in_map);
}

AutoDerivative<double> ScaleCloudDirect::scale_cloud(int sensor_index) const
{
  ArrayAd<double, 1> v(mapped_state());
  range_check(sensor_index, 0, v.rows());
  return v(sensor_index);
}

std::string ScaleCloudDirect::state_vector_name_i(int i) const
{
  std::stringstream sv_name;
  if(mapping->name() != "linear")
    sv_name << mapping->name() << " Scale Cloud for sensor index " << i;
  else
    sv_name << "Scale Cloud for sensor index " << i;
  return sv_name.str();
}

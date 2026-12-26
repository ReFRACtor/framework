#include "generic_object_map.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void GenericObjectMap::serialize(Archive& ar,
                                 [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(GenericObjectMap);
  using MapGenericObject =
      std::map<std::string, boost::shared_ptr<GenericObject>>;
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(MapGenericObject);
}

FP_IMPLEMENT(GenericObjectMap);

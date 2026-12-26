#include "generic_object_with_cloud_handling.h"
#include "fp_serialize_support.h"
#include <fp_exception.h>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void GenericObjectWithCloudHandling::serialize(Archive & ar,
			[[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(GenericObjectWithCloudHandling);
  ar & FP_NVP_(do_cloud);
}

FP_IMPLEMENT(GenericObjectWithCloudHandling);

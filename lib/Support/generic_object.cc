#include "generic_object.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void GenericObject::serialize([[maybe_unused]] Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  // Nothing to do
}

FP_IMPLEMENT(GenericObject);

#include "forward_model.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void ForwardModel::serialize(Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(StackedRadianceMixin);
}

FP_IMPLEMENT(ForwardModel);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(ForwardModel)
.def("setup_grid", &ForwardModel::setup_grid)
REGISTER_LUA_END()
// clang-format on
#endif

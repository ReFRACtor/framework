#include <cost_minimizer.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void CostMinimizer::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(IterativeSolver) & FP_NVP(P);
}

FP_IMPLEMENT(CostMinimizer);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(CostMinimizer, IterativeSolver)
REGISTER_LUA_END()
// clang-format on
#endif

#include <cost_func_diff.h>
#include <fp_exception.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void CostFuncDiff::serialize(Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(CostFunc) & FP_NVP(d_count);
}

FP_IMPLEMENT(CostFuncDiff);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(CostFuncDiff, CostFunc)
REGISTER_LUA_END()
// clang-format on
#endif

void CostFuncDiff::cost_gradient(double& c, Array<double, 1>& g)
{
  c = cost();
  g.reference(gradient());
}

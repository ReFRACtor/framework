#include <iterative_solver_der.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void IterativeSolverDer::serialize(Archive& ar,
                                   [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(IterativeSolver) &
      FP_NVP(Gradient_at_accepted_points);
}

FP_IMPLEMENT(IterativeSolverDer);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(IterativeSolverDer, IterativeSolver)
REGISTER_LUA_END()
// clang-format on
#endif

#include <nlls_solver_gsl_lmsder.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void NLLSSolverGSLLMSDER::serialize(Archive& ar,
                                    [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(NLLSSolverGSL);
}

FP_IMPLEMENT(NLLSSolverGSLLMSDER);

boost::shared_ptr<IterativeSolver>
nlls_solver_gsl_lmsder_create(const boost::shared_ptr<CostFunc>& NLLS,
                              int max_cost_function_calls, double dx_tol_abs,
                              double dx_tol_rel, double g_tol, bool vrbs)
{
  const boost::shared_ptr<NLLSProblem> nlls(
      boost::dynamic_pointer_cast<NLLSProblem>(NLLS));
  return boost::shared_ptr<IterativeSolver>(new NLLSSolverGSLLMSDER(
      nlls, max_cost_function_calls, dx_tol_abs, dx_tol_rel, g_tol, vrbs));
}

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(NLLSSolverGSLLMSDER, IterativeSolver)
.scope
[
 luabind::def("create", &nlls_solver_gsl_lmsder_create)
]
REGISTER_LUA_END()
// clang-format on
#endif

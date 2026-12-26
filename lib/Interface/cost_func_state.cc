#include <cost_func_state.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void CostFuncState::serialize(Archive& ar,
                              [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ProblemState) & FP_NVP(C);
}

FP_IMPLEMENT(CostFuncState);

void CostFuncState::set(const CostFuncState& s)
{
  ProblemState::set(s);
  C.reference(s.C.copy());
}

#include <model_state.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void ModelState::serialize(Archive& ar,
                           [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ProblemState) & FP_NVP(K) & FP_NVP(M);
}

FP_IMPLEMENT(ModelState);

void ModelState::set(const ModelState& s)
{
  ProblemState::set(s);
  M.reference(s.M.copy());
  K.reference(s.K.copy());
}

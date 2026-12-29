#include "problem_state.h"
#include "fp_serialize_support.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void ProblemState::serialize(Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(ProblemState);
  ar& FP_NVP(X);
}

FP_IMPLEMENT(ProblemState);

bool ProblemState::parameters_different(const Array<double, 1>& x) const
{
  assert_parameter_correct(x);

  bool different = (X.size() <= 0);

  // Written so that a NaN, before or after, counts as different: every
  // comparison with a NaN is false.
  for(int i = 0; (i < X.rows()) && !different; i++)
    different = !(X(i) == x(i));

  return different;
}

void ProblemState::parameters(const blitz::Array<double, 1>& x)
{
  if(parameters_different(x)) {
    clear();
    X.reference(x.copy());
  }
}

void ProblemState::assert_parameter_correct(
    const blitz::Array<double, 1>& x) const
{
  if(x.rows() != expected_parameter_size()) {
    Exception e;
    e << "For this problem state, x does not have the expected size:\n"
      << " Expected size " << expected_parameter_size() << " Got size "
      << x.rows();
    throw e;
  }
}

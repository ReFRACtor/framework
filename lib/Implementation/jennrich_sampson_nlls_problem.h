#ifndef JENNRICH_SAMPSON_NLLS_PROBLEM
#define JENNRICH_SAMPSON_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class JennrichSampsonNLLSProblem : virtual public NLLSProblem,
                                   virtual public NLLSProblemState {
public:
  JennrichSampsonNLLSProblem() : NLLSProblem() {}
  ~JennrichSampsonNLLSProblem() override = default;
  int residual_size() const override { return 10; }
  int expected_parameter_size() const override { return 2; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override
  {
    Os << "JennrichSampsonNLLSProblem";
  }
};
}

#endif

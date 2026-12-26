#ifndef POWELL_SINGULAR_NLLS_PROBLEM
#define POWELL_SINGULAR_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class PowellSingularNLLSProblem : virtual public NLLSProblem,
                                  virtual public NLLSProblemState {
public:
  PowellSingularNLLSProblem() : NLLSProblem() {}
  ~PowellSingularNLLSProblem() override = default;
  int residual_size() const override { return 4; }
  int expected_parameter_size() const override { return 4; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override
  {
    Os << "PowellSingularNLLSProblem";
  }
};
}

#endif

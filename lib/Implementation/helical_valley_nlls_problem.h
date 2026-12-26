#ifndef HELICAL_VALLEY_NLLS_PROBLEM
#define HELICAL_VALLEY_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class HelicalValleyNLLSProblem : virtual public NLLSProblem,
                                 virtual public NLLSProblemState {
public:
  HelicalValleyNLLSProblem() : NLLSProblem() {}
  ~HelicalValleyNLLSProblem() override = default;
  int residual_size() const override { return 3; }
  int expected_parameter_size() const override { return 3; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override
  {
    Os << "HelicalValleyNLLSProblem";
  }
};
}

#endif

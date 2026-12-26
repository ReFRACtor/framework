#ifndef POWELL_NLLS_PROBLEM
#define POWELL_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class PowellNLLSProblem : virtual public NLLSProblem,
                          virtual public NLLSProblemState {
public:
  PowellNLLSProblem() : NLLSProblem() {}
  ~PowellNLLSProblem() override = default;
  int residual_size() const override { return 2; }
  int expected_parameter_size() const override { return 2; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override { Os << "PowellNLLSProblem"; }
};
}

#endif

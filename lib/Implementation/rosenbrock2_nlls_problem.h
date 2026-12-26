#ifndef ROSENBROCK2_NLLS_PROBLEM
#define ROSENBROCK2_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class Rosenbrock2NLLSProblem : virtual public NLLSProblem,
                               virtual public NLLSProblemState {
public:
  Rosenbrock2NLLSProblem() : NLLSProblem() {}
  ~Rosenbrock2NLLSProblem() override = default;
  int residual_size() const override { return 2; }
  int expected_parameter_size() const override { return 2; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override
  {
    Os << "Rosenbrock2NLLSProblem";
  }
};
}

#endif

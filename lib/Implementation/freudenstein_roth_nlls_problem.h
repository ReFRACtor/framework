#ifndef FREUDENSTEIN_ROTH_NLLS_PROBLEM
#define FREUDENSTEIN_ROTH_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class FreudensteinRothNLLSProblem : virtual public NLLSProblem,
                                    virtual public NLLSProblemState {
public:
  FreudensteinRothNLLSProblem() : NLLSProblem() {}
  ~FreudensteinRothNLLSProblem() override = default;
  int residual_size() const override { return 2; }
  int expected_parameter_size() const override { return 2; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override
  {
    Os << "FreudensteinRothNLLSProblem";
  }
};
}

#endif

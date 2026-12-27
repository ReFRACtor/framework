#ifndef MEYER_NLLS_PROBLEM
#define MEYER_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class MeyerNLLSProblem : virtual public NLLSProblem,
                         virtual public NLLSProblemState {
public:
  MeyerNLLSProblem() : NLLSProblem() {}
  ~MeyerNLLSProblem() override = default;
  int residual_size() const override { return 16; }
  int expected_parameter_size() const override { return 3; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override { Os << "MeyerNLLSProblem"; }
private:
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(MeyerNLLSProblem);
#endif

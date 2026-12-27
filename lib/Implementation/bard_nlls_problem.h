#pragma once
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class BardNLLSProblem : virtual public NLLSProblem,
                        virtual public NLLSProblemState {
public:
  BardNLLSProblem() : NLLSProblem() {}
  int residual_size() const override { return 15; }
  int expected_parameter_size() const override { return 3; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override { Os << "BardNLLSProblem"; }
private:
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(BardNLLSProblem);

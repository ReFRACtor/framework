#ifndef BARD_NLLS_PROBLEM
#define BARD_NLLS_PROBLEM
#include "nlls_problem.h"
#include "nlls_problem_state.h"

namespace FullPhysics {

class BardNLLSProblem : virtual public NLLSProblem,
                        virtual public NLLSProblemState {
public:
  BardNLLSProblem() : NLLSProblem() {}
  ~BardNLLSProblem() override = default;
  int residual_size() const override { return 15; }
  int expected_parameter_size() const override { return 3; }
  blitz::Array<double, 1> residual() override;
  blitz::Array<double, 2> jacobian() override;
  void print(std::ostream& Os) const override { Os << "BardNLLSProblem"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(BardNLLSProblem);
#endif

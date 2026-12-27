#ifndef MEYER_ML_PROBLEM
#define MEYER_ML_PROBLEM
#include <max_likelihood.h>
#include <model_measure_meyer.h>

namespace FullPhysics {

class MeyerMLProblem : virtual public MaxLikelihood,
                       virtual public ModelMeasureMeyer {
public:
  MeyerMLProblem(const blitz::Array<double, 1>& measurement,
                 const blitz::Array<double, 1>& measurement_error_cov);
  ~MeyerMLProblem() override = default;
  void print(std::ostream& Os) const override { Os << "MeyerMLProblem"; }
private:
  MeyerMLProblem() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(MeyerMLProblem);
#endif

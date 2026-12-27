#pragma once
#include "max_likelihood.h"
#include "model_measure_bard.h"

namespace FullPhysics {

class BardMLProblem : virtual public MaxLikelihood,
                      virtual public ModelMeasureBard {
public:
  BardMLProblem(const blitz::Array<double, 1>& measurement,
                const blitz::Array<double, 1>& measurement_error_cov);
  void print(std::ostream& Os) const override { Os << "BardMLProblem"; }
private:
  BardMLProblem() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(BardMLProblem);

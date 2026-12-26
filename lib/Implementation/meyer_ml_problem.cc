#include <meyer_ml_problem.h>
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void MeyerMLProblem::serialize(Archive& ar,
                               [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ModelMeasureMeyer) &
      BOOST_SERIALIZATION_BASE_OBJECT_NVP(MaxLikelihood);
}

FP_IMPLEMENT(MeyerMLProblem);

MeyerMLProblem::MeyerMLProblem(
    const blitz::Array<double, 1>& measurement,
    const blitz::Array<double, 1>& measurement_error_cov)
  : ModelMeasure(measurement, measurement_error_cov), ModelMeasureMeyer()
{
}

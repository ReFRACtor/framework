#include "model_measure.h"
#include "fp_exception.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void ModelMeasure::serialize(Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(ModelState) &
      FP_NVP(msrmnt_does_not_change) & FP_NVP(msrmnt_is_const) &
      FP_NVP(msrmnt) & FP_NVP(msrmnt_jacobian) & FP_NVP(Se);
}

FP_IMPLEMENT(ModelMeasure);

void ModelMeasure::set_measurement(
    const blitz::Array<double, 1>& measurement,
    const blitz::Array<double, 1>& measurement_error_cov)
{
  if(measurement.rows() <= 0)
    throw Exception("The size of measurement data array is zero.");
  if(measurement_error_cov.rows() != measurement.rows())
    throw Exception("Measured data and the related diagonal error covariance "
                    "matrix need to be the same size.");

  msrmnt.resize(measurement.shape());
  msrmnt = measurement;

  msrmnt_jacobian.free();

  Se.resize(measurement_error_cov.shape());
  Se = measurement_error_cov;
}

void ModelMeasure::assert_model_correct(const blitz::Array<double, 1>& m) const
{
  if(m.rows() != msrmnt.rows()) {
    Exception e("Model data and measured data need to be the same size.\n");
    e << "  Model size:       " << m.rows() << "\n"
      << "  Measurement size: " << msrmnt.rows() << "\n";
    throw e;
  }
}

void ModelMeasure::assert_jacobian_correct(
    const blitz::Array<double, 2>& k) const
{
  if(k.rows() != msrmnt.rows())
    throw Exception("Model Jacobian and measurement error covariance matrix "
                    "must have the same number of rows.");
  if(k.cols() != expected_parameter_size())
    throw Exception("The number of model Jacobian columns must equal the "
                    "number of parameters.");
}

Array<double, 2> ModelMeasure::model_measure_diff_jacobian()
{
  Array<double, 2> jac(jacobian());
  Array<double, 2> result(measurement_size(), parameter_size());
  Array<double, 2> mjac(measurement_jacobian());
  if(!msrmnt_is_const) {
    if(jac.rows() != mjac.rows() || jac.cols() != mjac.cols())
      throw Exception(
          "Model jacobian and measurement jacobian need to be the same size");
    result = jac - mjac;
  } else {
    result = jac;
  }
  return result;
}

Array<double, 2> ModelMeasure::uncert_weighted_jacobian()
{
  firstIndex i1;
  secondIndex i2;
  Array<double, 2> result(measurement_size(), parameter_size());
  Array<double, 2> mjac(measurement_jacobian());
  Array<double, 2> jac(jacobian());
  if(!msrmnt_is_const) {
    if(jac.rows() != mjac.rows() || jac.cols() != mjac.cols())
      throw Exception(
          "Model jacobian and measurement jacobian need to be the same size");
    result = (jac(i1, i2) - mjac(i1, i2)) / sqrt(Se(i1));
  } else {
    result = jac(i1, i2) / sqrt(Se(i1));
  }
  return result;
}

Array<double, 2> ModelMeasure::uncert_weighted_jac_inner_product()
{
  // From uncert_weighted_jacobian(), so a measurement that depends on
  // the state is included (K - K_meas), as in the a posteriori covariance.
  firstIndex i1;
  secondIndex i2;
  thirdIndex i3;
  Array<double, 2> W(uncert_weighted_jacobian());
  Array<double, 2> result(W.cols(), W.cols());
  result = sum(W(i3, i1) * W(i3, i2), i3);
  return result;
}

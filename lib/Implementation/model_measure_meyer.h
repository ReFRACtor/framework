#ifndef MODEL_MEASURE_MEYER_H
#define MODEL_MEASURE_MEYER_H
#include <model_measure.h>

namespace FullPhysics {
/******************************************************************
  This class implements what is common to 
    - "maximum a posteriori" for Meyer, and
    - "maximum likelihood" for Meyer
*******************************************************************/
class ModelMeasureMeyer : virtual public ModelMeasure {

public:
  ~ModelMeasureMeyer() override = default;

  void model_eval() override;

  void jacobian_eval() override;

  void model_jacobian_eval() override;

  int expected_parameter_size() const override { return 3; }

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os) const override { Os << "ModelMeasureMeyer"; }


protected:
  //-----------------------------------------------------------------------
  /// Constructor
  //-----------------------------------------------------------------------

  ModelMeasureMeyer() = default;

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(ModelMeasureMeyer);
#endif

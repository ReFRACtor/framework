#ifndef MODEL_MEASURE_BARD_H
#define MODEL_MEASURE_BARD_H
#include <model_measure.h>

namespace FullPhysics {
/******************************************************************
  This class implements what is common to 
    - "maximum a posteriori" for Bard, and
    - "maximum likelihood" for Bard
*******************************************************************/
class ModelMeasureBard : virtual public ModelMeasure {

public:
  ~ModelMeasureBard() override = default;

  void model_eval() override;

  void jacobian_eval() override;

  void model_jacobian_eval() override;

  int expected_parameter_size() const override { return 3; }

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os) const override { Os << "ModelMeasureBard"; }


protected:
  //-----------------------------------------------------------------------
  /// Constructor
  //-----------------------------------------------------------------------

  ModelMeasureBard() = default;

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(ModelMeasureBard);
#endif

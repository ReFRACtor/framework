#ifndef MAX_A_POSTERIORI_STANDARD_H
#define MAX_A_POSTERIORI_STANDARD_H
#include "max_a_posteriori.h"
#include "model_measure_standard.h"

namespace FullPhysics {
/******************************************************************
  This class implements "maximum a posteriori" for a standard forward model
*******************************************************************/
class MaxAPosterioriStandard : virtual public MaxAPosteriori,
                               virtual public ModelMeasureStandard {

public:
  MaxAPosterioriStandard(const boost::shared_ptr<ForwardModel>& fm,
                         const boost::shared_ptr<Observation>& observation,
                         const boost::shared_ptr<StateVector>& state_vector,
                         const blitz::Array<double, 1> a_priori_params,
                         const blitz::Array<double, 2> a_priori_cov);

  MaxAPosterioriStandard(
      const std::vector<boost::shared_ptr<ForwardModel>>& fm,
      const std::vector<boost::shared_ptr<Observation>>& observation,
      const boost::shared_ptr<StateVector>& state_vector,
      const blitz::Array<double, 1> a_priori_params,
      const blitz::Array<double, 2> a_priori_cov);

  ~MaxAPosterioriStandard() override = default;

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os) const override
  {
    Os << "MaxAPosterioriStandard";
  }

private:
  MaxAPosterioriStandard() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(MaxAPosterioriStandard);
#endif

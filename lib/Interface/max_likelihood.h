#ifndef MAX_LIKELIHOOD_H
#define MAX_LIKELIHOOD_H
#include <model_measure.h>

namespace FullPhysics {

//-----------------------------------------------------------------------
/// \brief The base class for maximum likelihood estimation.
///
/// This class is the base class for all classes that use
/// maximum likelihood estimation method to implement the problem
/// of estimating the parameters of a statistical model.
//-----------------------------------------------------------------------

class MaxLikelihood : virtual public ModelMeasure {

public:
  //-----------------------------------------------------------------------
  /// \brief Default Constructor
  //-----------------------------------------------------------------------

  MaxLikelihood() = default;

  ~MaxLikelihood() override = default;

  //-----------------------------------------------------------------------
  /// \brief Prints description of object.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os) const override { Os << "MaxLikelihood"; }


protected:

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(MaxLikelihood);
#endif

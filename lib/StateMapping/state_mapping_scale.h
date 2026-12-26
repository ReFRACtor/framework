#ifndef STATE_MAPPING_SCALE_H
#define STATE_MAPPING_SCALE_H

#include <blitz/array.h>
#include <boost/shared_ptr.hpp>

#include "array_ad.h"
#include "state_mapping.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class implements a scale factor for the retrieval view
  while applying that scale factor to get the forward model view.

  For additional information see docs for StateMapping class.
*******************************************************************/
class StateMappingScale : public StateMapping {
public:
  //-----------------------------------------------------------------------
  /// Constructor.
  //-----------------------------------------------------------------------

  StateMappingScale(double Scale, blitz::Array<double, 1> Scalee)
    : map_name("scale"), initial_scale_factor_(Scale), scalee_(Scalee)
  {
  }

  ~StateMappingScale() override = default;
  double initial_scale_factor() const { return initial_scale_factor_; }
  const blitz::Array<double, 1>& scalee() const { return scalee_; }

  ArrayAd<double, 1>
  mapped_state(const ArrayAd<double, 1>& retrieval_values) const override
  {
    blitz::Array<AutoDerivative<double>, 1> res(scalee_.rows());
    for(int i = 0; i < res.rows(); ++i)
      res(i) = scalee_(i) * retrieval_values(0);
    return ArrayAd<double, 1>(res);
  }

  ArrayAd<double, 1> retrieval_state(
      [[maybe_unused]] const ArrayAd<double, 1>& initial_values) const override
  {
    blitz::Array<AutoDerivative<double>, 1> val(1);
    val(0) = initial_scale_factor_;
    return ArrayAd<double, 1>(val);
  }

  std::string name() const override { return map_name; }

private:
  std::string map_name;
  double initial_scale_factor_ = 0.0;
  blitz::Array<double, 1> scalee_; // values being scaled by scale factor
  StateMappingScale() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(StateMappingScale);

#endif

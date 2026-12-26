#ifndef STATE_MAPPING_OFFSET_H
#define STATE_MAPPING_OFFSET_H

#include <blitz/array.h>
#include <boost/shared_ptr.hpp>

#include "array_ad.h"
#include "state_mapping.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class implements a offset for the retrieval view while
  applying that offset to get the forward model view.

  For additional information see docs for StateMapping class.
*******************************************************************/

class StateMappingOffset : public StateMapping {
public:
  //-----------------------------------------------------------------------
  /// Default Constructor.
  //-----------------------------------------------------------------------

  StateMappingOffset(double Offset, blitz::Array<double, 1> Offsetee)
    : map_name("offset"), initial_offset_(Offset), offsetee_(Offsetee) {};

  ~StateMappingOffset() override = default;

  double initial_offset() const { return initial_offset_; }
  const blitz::Array<double, 1>& offsetee() const { return offsetee_; }
  ArrayAd<double, 1>
  mapped_state(const ArrayAd<double, 1>& retrieval_values) const override
  {
    blitz::Array<AutoDerivative<double>, 1> res(offsetee_.rows());
    for(int i = 0; i < res.rows(); ++i)
      res(i) = offsetee_(i) + retrieval_values(0);
    return ArrayAd<double, 1>(res);
  }

  ArrayAd<double, 1> retrieval_state(
      [[maybe_unused]] const ArrayAd<double, 1>& initial_values) const override
  {
    blitz::Array<AutoDerivative<double>, 1> val(1);
    val(0) = initial_offset_;
    return ArrayAd<double, 1>(val);
  }

  std::string name() const override { return map_name; }

private:
  std::string map_name;
  double initial_offset_ = 0.0;
  blitz::Array<double, 1> offsetee_; // values being offset
  StateMappingOffset() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(StateMappingOffset);
#endif

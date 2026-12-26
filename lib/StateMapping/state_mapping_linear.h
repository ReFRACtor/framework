#ifndef STATE_MAPPING_LINEAR_H
#define STATE_MAPPING_LINEAR_H

#include "state_mapping.h"
#include "array_ad.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class implements linear 1-to-1 mapping and just provides the
  SubStateVectorArray's coefficients as-is.

  For additional information see docs for StateMapping class.
*******************************************************************/
class StateMappingLinear : public StateMapping {
public:
  ~StateMappingLinear() override = default;

  //-----------------------------------------------------------------------
  /// Default Constructor.
  //-----------------------------------------------------------------------

  StateMappingLinear() = default;

  //-----------------------------------------------------------------------
  /// Calculation of forward model view of coeffs with mapping applied
  //-----------------------------------------------------------------------

  ArrayAd<double, 1>
  mapped_state(const ArrayAd<double, 1>& retrieval_values) const override
  {
    return retrieval_values;
  }

  //-----------------------------------------------------------------------
  /// Calculation of initial retrieval view  of coeffs with mapping applied
  //-----------------------------------------------------------------------

  ArrayAd<double, 1>
  retrieval_state(const ArrayAd<double, 1>& initial_values) const override
  {
    return initial_values;
  }

  //-----------------------------------------------------------------------
  /// Assigned mapping name
  //-----------------------------------------------------------------------

  std::string name() const override { return "linear"; }

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(StateMappingLinear);
#endif

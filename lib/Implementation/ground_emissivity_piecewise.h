#ifndef GROUND_EMISSIVITY_PIECEWISE_H
#define GROUND_EMISSIVITY_PIECEWISE_H

#include "ground_piecewise.h"

namespace FullPhysics {

/****************************************************************/ /**
  This class implements an emissivity implemented as a piecewise
  linear interpolation. This would be a single value that is different
  for each spectral point. 
*******************************************************************/
class GroundEmissivityPiecewise : virtual public GroundPiecewise {

public:
  GroundEmissivityPiecewise(const ArrayWithUnit<double, 1>& spectral_points,
                            const blitz::Array<double, 1>& point_values,
                            const boost::shared_ptr<StateMapping>& mapping =
                                boost::make_shared<StateMappingLinear>());

  SpurrBrdfType spurr_brdf_type() const override
  {
    return SpurrBrdfType::EMISSIVITY;
  }

  std::string sub_state_identifier() const override;
  std::string state_vector_name_i(int i) const override;
  void print(std::ostream& Os) const override;
private:
  GroundEmissivityPiecewise() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}
FP_EXPORT_KEY(GroundEmissivityPiecewise);
#endif

#ifndef GROUND_LAMBERTIAN_PIECEWISE_H
#define GROUND_LAMBERTIAN_PIECEWISE_H

#include "ground_piecewise.h"

namespace FullPhysics {

/****************************************************************/ /**
  This class implements an lambertian implemented as a piecewise
  linear interpolation. This would be a single value that is different
  for each spectral point. 
*******************************************************************/
class GroundLambertianPiecewise : virtual public GroundPiecewise {

public:
  GroundLambertianPiecewise(const ArrayWithUnit<double, 1>& spectral_points,
                            const blitz::Array<double, 1>& point_values,
                            const boost::shared_ptr<StateMapping>& in_map =
                                boost::make_shared<StateMappingLinear>());

  SpurrBrdfType spurr_brdf_type() const override
  {
    return SpurrBrdfType::LAMBERTIAN;
  }

  std::string sub_state_identifier() const override;
  std::string state_vector_name_i(int i) const override;
  void print(std::ostream& Os) const override;
private:
  GroundLambertianPiecewise() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(GroundLambertianPiecewise);
#endif

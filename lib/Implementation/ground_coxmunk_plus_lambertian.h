#ifndef GROUND_COXMUNK_PLUS_LAMB_H
#define GROUND_COXMUNK_PLUS_LAMB_H

#include "ground_lambertian.h"
#include "ground_coxmunk.h"
#include "auto_derivative.h"
#include "sub_state_vector_proxy.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class implements a Coxmunk plus Lambertian ground type. 
*******************************************************************/

class GroundCoxmunkPlusLambertian : virtual public Ground,
                                    virtual public SubStateVectorProxy {
public:
  GroundCoxmunkPlusLambertian(
      const boost::shared_ptr<GroundCoxmunk>& Coxmunk,
      const boost::shared_ptr<GroundLambertian>& Lambertian);

  SpurrBrdfType spurr_brdf_type() const override
  {
    return SpurrBrdfType::COXMUNK;
  }
  ArrayAd<double, 1> surface_parameter(const double wn,
                                       const int spec_index) const override;

  virtual const boost::shared_ptr<GroundCoxmunk> coxmunk() const
  {
    return coxmunk_;
  }

  virtual const boost::shared_ptr<GroundLambertian> lambertian() const
  {
    return lambertian_;
  }

  std::string sub_state_identifier() const override
  {
    return "ground/coxmunk_plus_lambertian";
  }

  void print(std::ostream& Os) const override;

private:
  boost::shared_ptr<GroundCoxmunk> coxmunk_;
  boost::shared_ptr<GroundLambertian> lambertian_;
  GroundCoxmunkPlusLambertian() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(GroundCoxmunkPlusLambertian);
#endif

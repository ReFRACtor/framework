#pragma once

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
                                       const int sensor_index) const override;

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

  void update_sub_state(const ArrayAd<double, 1>& Sv_sub,
                        const blitz::Array<double, 2>& Cov_sub) override;

  void print(std::ostream& Os) const override;

private:
  boost::shared_ptr<GroundCoxmunk> coxmunk_;
  boost::shared_ptr<GroundLambertian> lambertian_;
  GroundCoxmunkPlusLambertian() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(GroundCoxmunkPlusLambertian);

#ifndef RAYLEIGH_IMP_BASE_H
#define RAYLEIGH_IMP_BASE_H

#include "rayleigh.h"

#include <vector>

#include "double_with_unit.h"
#include "constant.h"

#include "pressure.h"
#include "altitude.h"

namespace FullPhysics {

/****************************************************************/ /**
  This class contains common behavior for Rayleigh optical depth
  implementations. Inheriting classes need only implement the method
  for computing cross section values.
 *******************************************************************/

class RayleighImpBase : public Observer<Pressure>,
                        public Observer<Altitude>,
                        public Rayleigh {
public:
  RayleighImpBase(const boost::shared_ptr<Pressure>& Pres,
                  const std::vector<boost::shared_ptr<Altitude>>& Alt,
                  const boost::shared_ptr<Constant>& C);

  void notify_update([[maybe_unused]] const Pressure& P) override
  {
    cache_is_stale = true;
  }
  void notify_update([[maybe_unused]] const Altitude& A) override
  {
    cache_is_stale = true;
  }

  ArrayAd<double, 1> optical_depth_each_layer(double wn,
                                              int spec_index) const override;

  virtual DoubleWithUnit cross_section(const DoubleWithUnit& W) const = 0;

  void print(std::ostream& Os) const override { Os << "RayleighImpBase"; }

protected:
  boost::shared_ptr<Constant> constants;
  boost::shared_ptr<Pressure> pres;
  std::vector<boost::shared_ptr<Altitude>> alt;
  RayleighImpBase() : cache_is_stale(true) {}
private:
  mutable bool cache_is_stale;

  mutable ArrayAd<double, 2> part_independent_wn;
  void fill_cache() const;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(RayleighImpBase);
#endif

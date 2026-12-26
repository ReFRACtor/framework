#ifndef HRES_WRAPPER_H
#define HRES_WRAPPER_H
#include "radiative_transfer_single_wn.h"

namespace FullPhysics {
/****************************************************************/ /**
  For timing purposes, it can be useful to separate out the high
  resolution radiative transfer vs. the low resolution. Valgrind
  lumps them all together, since it is organized by function call
  and the same function is called for both high resolution and low
  resolution.

  This class provides an easy work around. It just forwards 
  everything to an actual RadiativeTransferSingleWn class, but it
  wraps this in a separate function call. This then means valgrind
  lists this as separate.
*******************************************************************/

class HresWrapper : public RadiativeTransferSingleWn {
public:
  explicit HresWrapper(const boost::shared_ptr<RadiativeTransferSingleWn>& Rt)
    : RadiativeTransferSingleWn(Rt->stokes_coefficient(), Rt->atmosphere_ptr()),
      rt_(Rt)
  {
  }
  ~HresWrapper() override = default;
  int number_stokes() const override { return rt_->number_stokes(); }
  int number_stream() const override { return rt_->number_stream(); }
  blitz::Array<double, 1>
  stokes_single_wn(double Wn, int Spec_index,
                   const boost::shared_ptr<OpticalProperties>& Opt_prop =
                       nullptr) const override;
  ArrayAd<double, 1> stokes_and_jacobian_single_wn(
      double Wn, int Spec_index,
      const boost::shared_ptr<OpticalProperties>& Opt_prop =
          nullptr) const override;
  virtual boost::shared_ptr<RadiativeTransfer> rt() const { return rt_; }
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(rt_);
    return res;
  }
private:
  boost::shared_ptr<RadiativeTransferSingleWn> rt_;
  HresWrapper() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(HresWrapper)
#endif

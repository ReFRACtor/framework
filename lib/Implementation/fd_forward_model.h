#ifndef FD_FORWARD_MODEL_H
#define FD_FORWARD_MODEL_H
#include "forward_model.h"
#include "state_vector.h"

namespace FullPhysics {
/****************************************************************/ /**
  This a forward model class that calcualtes jacobians using the
  finite difference method. This will approach is certainly
  much slower and is meant for testing analytic jacobains and
  for models that do not include analytic jacobians.

  Additionally this way of doing finitie difference is wasteful
  because some state vector elements might not require a full
  radiative transfer call.
*******************************************************************/

class FdForwardModel : public ForwardModel {
public:
  FdForwardModel(const boost::shared_ptr<ForwardModel>& Real_Forward_model,
                 const boost::shared_ptr<StateVector>& Sv,
                 const blitz::Array<double, 1>& Perturbation);
  ~FdForwardModel() override = default;
  virtual boost::shared_ptr<StateVector> state_vector() const { return statev; }
  void print(std::ostream& Os) const override { Os << "FdForwardModel"; }
  Spectrum radiance(int Spec_index, bool Skip_jacobian = false) const override;
  int num_channels() const override { return real_fm->num_channels(); }
  SpectralDomain spectral_domain(int Spec_index) const override
  {
    return real_fm->spectral_domain(Spec_index);
  }
  void setup_grid() override { real_fm->setup_grid(); }
  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(real_fm);
    res.emplace_back(statev);
    return res;
  }
private:
  boost::shared_ptr<ForwardModel> real_fm;
  boost::shared_ptr<StateVector> statev;
  blitz::Array<double, 1> perturb;
  FdForwardModel() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(FdForwardModel);
#endif

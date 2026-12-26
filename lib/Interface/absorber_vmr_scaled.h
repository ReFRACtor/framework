#ifndef ABSORBER_VMR_SCALED_H
#define ABSORBER_VMR_SCALED_H
#include "absorber_vmr_imp_base.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class maps the state vector to the absorber VMR on each
  level.

  This interface encapsulates the usage of a vmr profile along
  along with a scale factor which is retrieved.
*******************************************************************/
class AbsorberVmrScaled : virtual public AbsorberVmrImpBase {
public:
  AbsorberVmrScaled(const boost::shared_ptr<Pressure>& Press, double Scale,
                    const std::string& Gas_name);

  ~AbsorberVmrScaled() override = default;
  void print(std::ostream& Os) const override;

  std::string sub_state_identifier() const override
  {
    return "absorber_scaled/" + gas_name();
  }

  std::string state_vector_name_i([[maybe_unused]] int i) const override
  {
    return gas_name() + " Scaling factor";
  }

  //-----------------------------------------------------------------------
  /// Scale factor.
  //-----------------------------------------------------------------------

  double scale_factor() const { return coeff(0).value(); }

  //-----------------------------------------------------------------------
  /// Uncertainty of scale factor.
  //-----------------------------------------------------------------------

  double scale_uncertainty() const
  {
    return (sv_cov_sub.rows() > 0 && sv_cov_sub(0, 0) > 0
                ? sqrt(sv_cov_sub(0, 0))
                : 0);
  }

  //-----------------------------------------------------------------------
  /// VMR profile used with the offset
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 1> vmr_profile() const = 0;

  //-----------------------------------------------------------------------
  /// Pressure levels that absorber vmr is on
  //-----------------------------------------------------------------------

  virtual blitz::Array<double, 1> pressure_profile() const = 0;

protected:
  void calc_vmr() const override;
  AbsorberVmrScaled() = default;
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(AbsorberVmrScaled);
#endif

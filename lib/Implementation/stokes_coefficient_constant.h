#ifndef STOKES_COEFFICIENT_CONSTANT_H
#define STOKES_COEFFICIENT_CONSTANT_H
#include "stokes_coefficient.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class maintains the stokes coefficient portion of the
  state. This particular implementation just uses constant values, 
  i.e. the state vector has no effect on the stokes coefficients.
*******************************************************************/
class StokesCoefficientConstant : public StokesCoefficient {
public:
  explicit StokesCoefficientConstant(
      const blitz::Array<double, 2>& Stokes_coeff);
  ~StokesCoefficientConstant() override = default;
  void print(std::ostream& Os) const override;
  ArrayAd<double, 2> stokes_coefficient() const override
  {
    return stokes_coeff;
  }
  // Update the stokes coefficients.
  void set_stokes_coefficient(const blitz::Array<double, 2> Stokes_coeff)
  {
    if(Stokes_coeff.rows() != stokes_coeff.rows() ||
       Stokes_coeff.cols() != stokes_coeff.cols())
      throw Exception("Stokes_coeff is not the expected size");
    stokes_coeff = Stokes_coeff;
  }
protected:
  ArrayAd<double, 2> stokes_coeff;
private:
  StokesCoefficientConstant() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(StokesCoefficientConstant);
#endif

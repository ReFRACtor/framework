#ifndef STOKES_COEFFICIENT_FRACTION_H
#define STOKES_COEFFICIENT_FRACTION_H

#include "stokes_coefficient_imp_base.h"
#include <boost/lexical_cast.hpp>

namespace FullPhysics {
/****************************************************************/ /**
  This class maintains the stokes coefficient portion of the
  state. This particular implementation uses constant values, combined
  with fitting for the parallel polarization fraction.
*******************************************************************/
class StokesCoefficientFraction : virtual public StokesCoefficientImpBase {
public:
  StokesCoefficientFraction(
      const blitz::Array<double, 2>& Stokes_coeff_parallel,
      const blitz::Array<double, 1>& Coeffs);
  ~StokesCoefficientFraction() override = default;
  void print(std::ostream& Os) const override;
  std::string sub_state_identifier() const override
  {
    return "parallel_polarization_fraction";
  }
  std::string state_vector_name_i(int i) const override
  {
    return "Parallel Polarization Band " +
           boost::lexical_cast<std::string>(i + 1);
  }

  //-----------------------------------------------------------------------
  /// f uncertainty. This is just sqrt(Cov(i,i)), but we
  /// wrap this for use  by StokesCoefficientFractionOutput
  //-----------------------------------------------------------------------

  double f_uncertainty(int Spec_index) const
  {
    if(sv_cov_sub.rows() < 1)
      return 0;
    double t = sv_cov_sub(Spec_index, Spec_index);
    return (t < 0 ? 0 : sqrt(t));
  }

protected:
  void calc_stokes_coeff() const override;
private:
  blitz::Array<double, 2> stokes_coeff_parallel;
  StokesCoefficientFraction() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(StokesCoefficientFraction);
#endif

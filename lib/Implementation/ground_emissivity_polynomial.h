#ifndef GROUND_EMISSIVITY_POLYNOMIAL_H
#define GROUND_EMISSIVITY_POLYNOMIAL_H

#include "ground_imp_base.h"

#include "array_with_unit.h"
#include "state_mapping_linear.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class implements a emissivity as a ground type using
  a polynomial per band to model the change in emissivity
  over the channels.
*******************************************************************/
class GroundEmissivityPolynomial : virtual public GroundImpBase {
public:
  GroundEmissivityPolynomial(const blitz::Array<double, 2>& Spec_coeffs,
                             const ArrayWithUnit<double, 1>& Ref_points,
                             const std::vector<std::string>& Desc_band_names,
                             boost::shared_ptr<StateMapping> Mapping =
                                 boost::make_shared<StateMappingLinear>());

  SpurrBrdfType spurr_brdf_type() const override
  {
    return SpurrBrdfType::EMISSIVITY;
  }
  ArrayAd<double, 1> surface_parameter(const double wn,
                                       const int spec_index) const override;

  virtual const AutoDerivative<double>
  emissivity(const DoubleWithUnit wave_point, const int spec_index) const;

  virtual int number_spectrometer() const
  {
    return static_cast<int>(desc_band_names.size());
  }
  virtual int number_params() const
  {
    return mapping->mapped_state(coeff).value().rows() / number_spectrometer();
  }

  virtual const ArrayAd<double, 1>
  emiss_coefficients(const int spec_index) const;
  virtual const blitz::Array<double, 2>
  emiss_covariance(const int spec_index) const;

  /// Center wavelength that spectrally dependent parameter is referenced to
  virtual const DoubleWithUnit reference_point(const int spec_index) const
  {
    range_check(spec_index, 0, reference_points.rows());
    return reference_points(spec_index);
  }

  std::string sub_state_identifier() const override
  {
    return "ground/emissivity_polynomial";
  }

  std::string state_vector_name_i(int i) const override;

  void print(std::ostream& Os) const override;
protected:
  GroundEmissivityPolynomial(const blitz::Array<double, 1>& Spec_coeffs,
                             const ArrayWithUnit<double, 1>& Ref_points,
                             const std::vector<std::string>& Desc_band_names,
                             boost::shared_ptr<StateMapping> Mapping);

  GroundEmissivityPolynomial() = default;
private:
  ArrayWithUnit<double, 1> reference_points;
  std::vector<std::string> desc_band_names;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(GroundEmissivityPolynomial);
#endif

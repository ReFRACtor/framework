#ifndef FLUOR_EFFECT_IMP_BASE_H
#define FLUOR_EFFECT_IMP_BASE_H

#include <boost/lexical_cast.hpp>
#include <boost/shared_ptr.hpp>

#include "spectrum_effect_imp_base.h"
#include "atmosphere_standard.h"
#include "stokes_coefficient.h"
#include "state_mapping.h"

namespace FullPhysics {
/****************************************************************/ /**
 Implements adding the effect of fluorescence to A-Band spectrum
 by using a retrievable across the band parametrization of the
 effect.
*******************************************************************/
class FluorescenceEffect : virtual public SpectrumEffectImpBase {
public:
  FluorescenceEffect(const blitz::Array<double, 1>& Coeff,
                     const boost::shared_ptr<RtAtmosphere>& Atm,
                     const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
                     const DoubleWithUnit& Lza, const int Spec_index,
                     const DoubleWithUnit& Reference,
                     const Unit& Retrieval_unit,
                     const boost::shared_ptr<StateMapping> Mapping =
                         boost::make_shared<StateMappingLinear>());

  void apply_effect(
      Spectrum& Spec,
      const ForwardModelSpectralGrid& Forward_model_grid) const override;
  virtual ArrayAd<double, 1> contribution() const { return f_contrib_ad; }

  std::string sub_state_identifier() const override { return "fluorescence"; }

  std::string state_vector_name_i(int i) const override
  {
    return "Fluorescence Surface Coefficient " +
           boost::lexical_cast<std::string>(i + 1);
  }
  void print(std::ostream& Os, bool Short_form = false) const override;

  std::string name() const override { return "fluorescence_effect"; }

  //-----------------------------------------------------------------------
  /// Fluorescence value at reference point
  //-----------------------------------------------------------------------

  double fluorescence_at_reference() const { return mapped_state().value()(0); }

  //-----------------------------------------------------------------------
  /// Assumed uncertainty of fluorescence at reference point
  //-----------------------------------------------------------------------

  double fluorescence_at_reference_uncertainty() const
  {
    if(sv_cov_sub.rows() < 1)
      return 0;
    double t = sv_cov_sub(0, 0);
    return (t < 0 ? 0 : sqrt(t));
  }

  //-----------------------------------------------------------------------
  /// Fluorescence slope across band
  //-----------------------------------------------------------------------

  double fluorescence_slope() const { return mapped_state().value()(1); }

  //-----------------------------------------------------------------------
  /// Assumed uncertainty of fluorescence slope
  //-----------------------------------------------------------------------

  double fluorescence_slope_uncertainty() const
  {
    if(sv_cov_sub.rows() < 2)
      return 0;
    double t = sv_cov_sub(1, 1);
    return (t < 0 ? 0 : sqrt(t));
  }

  std::vector<boost::shared_ptr<GenericObject>> subobject_list() const override
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    res.emplace_back(atm_oco);
    res.emplace_back(stokes_coef);
    return res;
  }
private:
  DoubleWithUnit lza;
  DoubleWithUnit reference;
  Unit retrieval_unit;
  int spec_index = 0;

  // Fluorescence contribution
  mutable ArrayAd<double, 1> f_contrib_ad;

  // We need to use AtmosphereStandard specific methods
  boost::shared_ptr<AtmosphereStandard> atm_oco;

  // The fluorescence contribution needs to be
  // scaled by the stokes value
  boost::shared_ptr<StokesCoefficient> stokes_coef;

  FluorescenceEffect() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(FluorescenceEffect);
#endif

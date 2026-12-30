#include "fluorescence_effect.h"
#include "fp_serialize_support.h"
#include "forward_model_spectral_grid.h"
#include "ostream_pad.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void FluorescenceEffect::serialize(Archive& ar,
                                   [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpectrumEffectImpBase) & FP_NVP(lza) &
      FP_NVP(reference) & FP_NVP(retrieval_unit) &
      FP_NVP2("spec_index", sensor_index) & FP_NVP(f_contrib_ad) &
      FP_NVP(atm_oco) & FP_NVP(stokes_coef);
}

FP_IMPLEMENT(FluorescenceEffect);

#ifdef HAVE_LUA
namespace {
// Lua has the atmosphere as an RtAtmosphere
boost::shared_ptr<SpectrumEffect> fluorescence_effect_create(
    const blitz::Array<double, 1>& Coeff,
    const boost::shared_ptr<RtAtmosphere>& Atm,
    const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
    const DoubleWithUnit& Lza, int Sensor_index,
    const DoubleWithUnit& Reference, const Unit& Retrieval_unit)
{
  return boost::make_shared<FluorescenceEffect>(
      Coeff, boost::dynamic_pointer_cast<AtmosphereStandard>(Atm), Stokes_coef,
      Lza, Sensor_index, Reference, Retrieval_unit);
}
}

#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(FluorescenceEffect, SpectrumEffect)
.scope
[
 luabind::def("create", &fluorescence_effect_create)
]
REGISTER_LUA_END()
// clang-format on
#endif

FluorescenceEffect::FluorescenceEffect(
    const blitz::Array<double, 1>& Coeff,
    const boost::shared_ptr<AtmosphereStandard>& Atm,
    const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
    const DoubleWithUnit& Lza, const int Sensor_index,
    const DoubleWithUnit& Reference, const Unit& Retrieval_unit,
    const boost::shared_ptr<StateMapping> Mapping)
  : SpectrumEffectImpBase(Coeff, Mapping), lza(Lza), reference(Reference),
    retrieval_unit(Retrieval_unit), sensor_index(Sensor_index), atm_oco(Atm),
    stokes_coef(Stokes_coef)
{
  if(!atm_oco)
    throw Exception("FluorescenceEffect needs an AtmosphereStandard");
  // The fluorescence at the reference point and its slope
  if(Coeff.rows() < 2) {
    Exception e;
    e << "FluorescenceEffect needs 2 coefficients, got " << Coeff.rows();
    throw e;
  }
}

void FluorescenceEffect::apply_effect(
    Spectrum& Spec, const ForwardModelSpectralGrid& Forward_model_grid) const
{
  AccumulatedTimer tm("FluorescenceEffect");
  {
    FunctionTimer ft = tm.function_timer();

    double lza_sec = 1.0 / cos(lza.convert(units::rad).value);
    double reference_wn = reference.convert_wave(units::inv_cm).value;

    Logger::info() << "Adding fluorescence to band: " +
                          std::to_string(sensor_index + 1) + "\n";

    // Radiance array of spectrum to add fluoresence to
    ArrayAd<double, 1>& rt_solar_rad = Spec.spectral_range().data_ad();

    // Access fluoresence retireved values in the correct units
    double conv_factor =
        FullPhysics::conversion(retrieval_unit, Spec.spectral_range().units());
    ArrayAd<double, 1> fcoeff = mapped_state();
    AutoDerivative<double> fs_ref = fcoeff(0) * conv_factor;
    AutoDerivative<double> slope = fcoeff(1);

    // Grid to calculate on and Spectrum class to save into for use in interpolation
    // Must use same grid as used in RT and interpolated later (if needed) so that points
    // match up correctly when doing final addition
    Array<double, 1> spec_samp_wn =
        Forward_model_grid.high_resolution_grid(sensor_index).wavenumber();
    ArrayAd<double, 1> fluor_effect_rt;

    // Calculate fluorescence contribution that matches what would have been calculated if done inside RT
    for(int wn_idx = 0; wn_idx < spec_samp_wn.rows(); wn_idx++) {
      AutoDerivative<double> o2_col_abs = atm_oco->column_optical_depth(
          spec_samp_wn(wn_idx), sensor_index, "O2");

      AutoDerivative<double> f_surf =
          fs_ref * (1.0 + slope * (spec_samp_wn(wn_idx) - reference_wn));
      if(wn_idx == 0) {
        fluor_effect_rt.resize(
            spec_samp_wn.rows(),
            std::max(f_surf.number_variable(), o2_col_abs.number_variable()));
      }
      fluor_effect_rt(wn_idx) = f_surf * exp(-1 * o2_col_abs * lza_sec);
    }

    Spectrum f_contrib_spectrum(
        Forward_model_grid.high_resolution_grid(sensor_index),
        SpectralRange(fluor_effect_rt, Spec.spectral_range().units()));

    // Interpolate to obtain contribution we should add to rt radiances which have been interpolated and solar
    // doppler shifted
    Spectrum fluor_effect_interpolated =
        Forward_model_grid.interpolate_spectrum(f_contrib_spectrum,
                                                sensor_index);

    // Save interpolated fluoresence contribution for use in output products
    f_contrib_ad.reference(
        fluor_effect_interpolated.spectral_range().data_ad());

    // Check that interpolated fluorescence and radiances agree in size
    if(rt_solar_rad.rows() != f_contrib_ad.rows()) {
      std::stringstream err_msg;
      err_msg << "Interpolated fluorescence size: " << f_contrib_ad.rows()
              << " does not match radiance size: " << rt_solar_rad.rows();
      throw Exception(err_msg.str());
    }

    // Add fluorescence contribution to radiances
    if(rt_solar_rad.number_variable() == 0 &&
       f_contrib_ad.number_variable() > 0) {
      rt_solar_rad.resize_number_variable(f_contrib_ad.number_variable());
    }

    for(int wn_idx = 0; wn_idx < rt_solar_rad.rows(); wn_idx++) {
      rt_solar_rad(wn_idx) =
          rt_solar_rad(wn_idx) +
          stokes_coef->stokes_coefficient()(sensor_index, 0) *
              f_contrib_ad(wn_idx);
    }
  }
  Logger::info() << tm << "\n";
}

void FluorescenceEffect::print(std::ostream& Os,
                               [[maybe_unused]] bool Short_form) const
{
  OstreamPad opad(Os, "  ");
  Os << "FluorescenceEffect" << '\n'
     << "  Coefficient:     " << coefficient().value() << "\n"
     << "  Zenith angle:    " << lza << "\n"
     << "  Reference point: " << reference << "\n";
  opad << *stokes_coef;
  opad.strict_sync();
}

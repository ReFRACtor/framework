#include "solar_model.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void SolarModel::serialize(Archive& ar,
                           [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpectrumEffect);
}

FP_IMPLEMENT(SolarModel);

#ifdef HAVE_LUA
#include "register_lua.h"

// clang-format off
REGISTER_LUA_DERIVED_CLASS(SolarModel, SpectrumEffect)
.def("solar_spectrum", &SolarModel::solar_spectrum)
REGISTER_LUA_END()
// clang-format on

#endif

//-----------------------------------------------------------------------
/// Apply the solar model.
///
/// \param Spec Spectrum without solar model applied. This is per
///          solid angle, e.g., sr^-1 (RT code generates "sun-normalized"
///          output), or a transmittance without units (ChapmanBoaRT, which
///          looks at the sun)
/// \return Spectrum with solar model applied.
//-----------------------------------------------------------------------

Spectrum SolarModel::apply_solar_model(const Spectrum& Spec) const
{
  const Unit& u = Spec.spectral_range().units();
  if(!u.is_commensurate(units::inv_sr) &&
     !u.is_commensurate(units::dimensionless)) {
    Exception e;
    e << "SolarModel::apply_solar_model expects the input spectrum to be in "
         "units of\n"
      << "inverse solid angle (e.g., sr^-1), or without units. Instead, it was "
         "passed a spectrum "
         "with\n"
      << "units of:\n"
      << Spec.spectral_range().units() << "\n";
    throw e;
  }
  ArrayAd<double, 1> res(Spec.spectral_range().data_ad().copy());
  Spectrum s(solar_spectrum(Spec.spectral_domain()));
  res.value() *= s.spectral_range().data();
  for(int i = 0; i < res.number_variable(); ++i)
    res.jacobian()(blitz::Range::all(), i) *= s.spectral_range().data();
  return Spectrum(Spec.spectral_domain(),
                  SpectralRange(res, s.spectral_range().units() *
                                         Spec.spectral_range().units()));
}

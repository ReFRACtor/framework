#include "spectrally_resolved_noise.h"
#include "ostream_pad.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void SpectrallyResolvedNoise::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& BOOST_SERIALIZATION_BASE_OBJECT_NVP(NoiseModel) & FP_NVP_(base_model) &
      FP_NVP_(band_noise_coeffs);
}

FP_IMPLEMENT(SpectrallyResolvedNoise);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(SpectrallyResolvedNoise, NoiseModel)
.def(luabind::constructor<boost::shared_ptr<NoiseModel> &>())
.def("set_noise_coefficients", &SpectrallyResolvedNoise::set_noise_coefficients)
REGISTER_LUA_END()
// clang-format on
#endif

    //-----------------------------------------------------------------------
    /// Add noise coefficents for a given band index. The coefficeints
    /// per band do not need to be added in any particular order
    //-----------------------------------------------------------------------

    void SpectrallyResolvedNoise::set_noise_coefficients(
        int Spec_index, const blitz::Array<double, 1> Noise_coeff)
{
  if(static_cast<int>(band_noise_coeffs_.size()) <= Spec_index)
    band_noise_coeffs_.resize(static_cast<std::size_t>(Spec_index + 1));
  band_noise_coeffs_[static_cast<std::size_t>(Spec_index)].reference(
      Noise_coeff);
}

//-----------------------------------------------------------------------
/// Applies spectrally resolved noise coefficents to base model's
/// uncertainty. If coefficents are not set for a a spec_index then
/// the base model's uncertainty is returned as is.
//-----------------------------------------------------------------------

blitz::Array<double, 1> SpectrallyResolvedNoise::uncertainty(
    int Spec_index, const blitz::Array<double, 1>& Radiance) const
{
  Array<double, 1> uncert = base_model_->uncertainty(Spec_index, Radiance);
  if(static_cast<int>(band_noise_coeffs_.size()) <= Spec_index or
     band_noise_coeffs_[static_cast<std::size_t>(Spec_index)].rows() == 0)
    return uncert;

  // A new array: the base model's result may share its stored data.
  Array<double, 1> res(
      uncert * band_noise_coeffs_[static_cast<std::size_t>(Spec_index)]);
  return res;
}

void SpectrallyResolvedNoise::print(std::ostream& Os) const
{
  Os << "Spectrally Resolved Noise Modification:" << std::endl;
  OstreamPad opad(Os, "    ");
  opad << "Coefficient sizes:" << std::endl;
  for(std::size_t spec_idx = 0; spec_idx < band_noise_coeffs_.size();
      spec_idx++)
    opad << "  [" << spec_idx << "]: " << band_noise_coeffs_[spec_idx].rows()
         << std::endl;
  opad.strict_sync();
}

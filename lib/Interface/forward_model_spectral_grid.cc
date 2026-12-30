#include "forward_model_spectral_grid.h"
#include "fp_serialize_support.h"
#include "linear_interpolate.h"

using namespace FullPhysics;
using namespace blitz;
template<class Archive>
void ForwardModelSpectralGrid::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(ForwardModelSpectralGrid);
  ar& FP_NVP(inst) & FP_NVP(spectral_window) & FP_NVP(spectrum_sampling);
}

FP_IMPLEMENT(ForwardModelSpectralGrid);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_CLASS(ForwardModelSpectralGrid)
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// The low resolution grid. For a band with no sample in the window it
/// is empty, in the unit of the instrument's pixel grid.
//-----------------------------------------------------------------------

SpectralDomain
ForwardModelSpectralGrid::low_resolution_grid(int Sensor_index) const
{
  range_check(Sensor_index, 0, number_spectrometer());

  std::vector<int> plist = pixel_list(Sensor_index);
  if(!plist.empty()) {
    return spectral_window->apply(inst->pixel_spectral_domain(Sensor_index),
                                  Sensor_index);
  } else {
    return SpectralDomain(blitz::Array<double, 1>(0),
                          inst->pixel_spectral_domain(Sensor_index).units());
  }
}

//-----------------------------------------------------------------------
/// The high resolution grid, possibly nonuniform
//-----------------------------------------------------------------------

SpectralDomain
ForwardModelSpectralGrid::high_resolution_grid(int Sensor_index) const
{
  range_check(Sensor_index, 0, number_spectrometer());

  std::vector<int> plist = pixel_list(Sensor_index);
  if(!plist.empty()) {
    return spectrum_sampling->spectral_domain(
        Sensor_index, low_resolution_grid(Sensor_index),
        inst->high_res_extension(Sensor_index));
  } else {
    return SpectralDomain(blitz::Array<double, 1>(0),
                          inst->pixel_spectral_domain(Sensor_index).units());
  }
}

//-----------------------------------------------------------------------
/// The high resolution grid, interpolated to be uniform.
//-----------------------------------------------------------------------

SpectralDomain ForwardModelSpectralGrid::high_resolution_interpolated_grid(
    int Sensor_index) const
{
  range_check(Sensor_index, 0, number_spectrometer());

  std::vector<int> plist = pixel_list(Sensor_index);
  if(!plist.empty()) {
    return spectrum_sampling->spectral_domain_interpolated(
        Sensor_index, low_resolution_grid(Sensor_index),
        inst->high_res_extension(Sensor_index));
  } else {
    return SpectralDomain(blitz::Array<double, 1>(0),
                          inst->pixel_spectral_domain(Sensor_index).units());
  }
}

//-----------------------------------------------------------------------
/// Pixel indexes to use for low resolution grid.
//-----------------------------------------------------------------------
std::vector<int> ForwardModelSpectralGrid::pixel_list(int Sensor_index) const
{
  range_check(Sensor_index, 0, number_spectrometer());
  return spectral_window->grid_indexes(
      inst->pixel_spectral_domain(Sensor_index), Sensor_index);
}

//-----------------------------------------------------------------------
/// Interpolate a spectrum to the high_resolution_interpolated_grid()
/// sampling.
//-----------------------------------------------------------------------
Spectrum ForwardModelSpectralGrid::interpolate_spectrum(const Spectrum& Spec_in,
                                                        int Sensor_index) const
{
  range_check(Sensor_index, 0, number_spectrometer());
  if(!spectrum_sampling->need_interpolation(Sensor_index))
    return Spec_in;
  Range ra(Range::all());
  SpectralDomain hgrid_inter = high_resolution_interpolated_grid(Sensor_index);
  ArrayAd<double, 1> res(hgrid_inter.data().rows(),
                         Spec_in.spectral_range().data_ad().number_variable());
  Array<double, 1> spec_in_dom = Spec_in.spectral_domain().data();
  Array<double, 1> ispec_dom =
      hgrid_inter.convert_wave(Spec_in.spectral_domain().units());
  LinearInterpolate<double, double> interp(
      spec_in_dom.begin(), spec_in_dom.end(),
      Spec_in.spectral_range().data().begin(),
      LinearInterpolate<double, double>::OUT_OF_RANGE_ERROR);
  for(int i = 0; i < ispec_dom.rows(); ++i)
    res.value()(i) = interp(ispec_dom(i));
  if(res.number_variable() > 0) {
    std::vector<Array<double, 1>> yvec;
    yvec.reserve(static_cast<std::size_t>(spec_in_dom.rows()));
    for(int i = 0; i < spec_in_dom.rows(); ++i)
      yvec.push_back(Spec_in.spectral_range().data_ad().jacobian()(i, ra));
    LinearInterpolate<double, Array<double, 1>> jacinterp(
        spec_in_dom.begin(), spec_in_dom.end(), yvec.begin(),
        LinearInterpolate<double, Array<double, 1>>::OUT_OF_RANGE_ERROR);
    for(int i = 0; i < ispec_dom.rows(); ++i)
      res.jacobian()(i, ra) = jacinterp(ispec_dom(i));
  }
  return Spectrum(hgrid_inter.clone(),
                  SpectralRange(res, Spec_in.spectral_range().units()));
}

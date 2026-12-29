#include "ils_imp_base.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;

template<class Archive>
void IlsImpBase::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(Ils) & FP_BASE_OBJECT_NVP(ObserverSampleGrid) &
      FP_NVP_(sample_grid) & FP_NVP_(high_res_extension);
  if(version < 1) {
    // Written by 1.x, always empty
    std::string desc_band_name_, hdf_band_name_;
    ar& FP_NVP_(desc_band_name) & FP_NVP_(hdf_band_name);
  }
}

template<class Archive>
void IdentityIls::serialize(Archive& ar,
                            [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(IlsImpBase);
}

FP_IMPLEMENT(IlsImpBase);
FP_IMPLEMENT(IdentityIls);

//-----------------------------------------------------------------------
/// True if the wave numbers run the other way than the pixels do. The
/// input of an Ils is ascending (see IlsInstrument), the pixel grid may be
/// descending.
//-----------------------------------------------------------------------

bool IdentityIls::is_reversed(
    const blitz::Array<double, 1>& High_resolution_wave_number,
    const std::vector<int>& Pixel_list) const
{
  if(High_resolution_wave_number.rows() < 2 || Pixel_list.size() < 2)
    return false;
  const blitz::Array<double, 1> grid(pixel_grid().data());
  range_check(Pixel_list.front(), 0, grid.rows());
  range_check(Pixel_list.back(), 0, grid.rows());
  const bool wn_ascending =
      High_resolution_wave_number(0) <
      High_resolution_wave_number(High_resolution_wave_number.rows() - 1);
  const bool pixel_ascending =
      grid(Pixel_list.front()) < grid(Pixel_list.back());
  return wn_ascending != pixel_ascending;
}

// See base class for description.
blitz::Array<double, 1> IdentityIls::apply_ils(
    const blitz::Array<double, 1>& High_resolution_wave_number,
    const blitz::Array<double, 1>& High_resolution_radiance,
    const std::vector<int>& Pixel_list) const
{
  if(!is_reversed(High_resolution_wave_number, Pixel_list))
    return High_resolution_radiance;
  // A copy, so that the result is contiguous
  return blitz::Array<double, 1>(High_resolution_radiance)
      .reverse(blitz::firstDim)
      .copy();
}

// See base class for description.
ArrayAd<double, 1> IdentityIls::apply_ils(
    const blitz::Array<double, 1>& High_resolution_wave_number,
    const ArrayAd<double, 1>& High_resolution_radiance,
    const std::vector<int>& Pixel_list) const
{
  if(!is_reversed(High_resolution_wave_number, Pixel_list))
    return High_resolution_radiance;
  return High_resolution_radiance.reverse_and_copy(blitz::firstDim);
}

#include "radiance_scaling.h"
#include "polynomial_eval.h"
#include "ostream_pad.h"
#include "fp_serialize_support.h"
#include <algorithm>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void RadianceScaling::serialize(Archive& ar,
                                [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(InstrumentCorrection) & FP_NVP(scaling_coeff) &
      FP_NVP(offset) & FP_NVP(band_ref) & FP_NVP(band_name);
}

FP_IMPLEMENT(RadianceScaling);
SUB_STATE_VECTOR_ARRAY_SERIALIZE(RadianceScaling,
                                 SubStateVectorArrayRadianceScaling);

//-----------------------------------------------------------------------
/// The given pixels of the pixel grid, with the grid's Jacobian: the
/// scaling depends on the wavelength, so on a retrieved dispersion.
///
/// A grid whose Jacobian has another number of variables than the
/// scaling and the radiance belongs to another state vector, so its
/// derivatives have no place in the result: it is taken as constant.
//-----------------------------------------------------------------------

SpectralDomain
RadianceScaling::pixel_subset(const SpectralDomain& Pixel_grid,
                              const std::vector<int>& Pixel_list,
                              const SpectralRange& Radiance) const
{
  const int nvar =
      std::max({scaling_coeff.number_variable(), offset.number_variable(),
                Radiance.data_ad().number_variable()});
  const ArrayAd<double, 1> full =
      (nvar == 0 || Pixel_grid.data_ad().number_variable() == nvar
           ? Pixel_grid.data_ad()
           : ArrayAd<double, 1>(Pixel_grid.data()));
  ArrayAd<double, 1> grid_ad(static_cast<int>(Pixel_list.size()),
                             full.number_variable());
  for(int i = 0; i < grid_ad.rows(); i++)
    grid_ad(i) = full(Pixel_list[static_cast<std::size_t>(i)]);
  return SpectralDomain(grid_ad, Pixel_grid.units());
}

//-----------------------------------------------------------------------
/// Give a constant radiance room for the derivatives by the scaling's own
/// variables. These may be retrieved when nothing before the scaling has
/// a Jacobian.
//-----------------------------------------------------------------------

void RadianceScaling::add_scaling_variables(const SpectralDomain& Grid,
                                            SpectralRange& Radiance) const
{
  if(Radiance.data_ad().is_constant())
    Radiance.data_ad().resize_number_variable(
        std::max({scaling_coeff.number_variable(), offset.number_variable(),
                  Grid.data_ad().number_variable()}));
}

void RadianceScaling::apply_scaling(const SpectralDomain& Grid,
                                    SpectralRange& Radiance) const
{
  double band_ref_conv = band_ref.convert_wave(Grid.units()).value;
  add_scaling_variables(Grid, Radiance);
  if(Radiance.data_ad().number_variable() == 0) {
    Poly1d scaling_poly(scaling_coeff.value(), false);

    for(int i = 0; i < Radiance.data().rows(); ++i) {
      double scale_factor = scaling_poly(Grid.data()(i) - band_ref_conv);
      Radiance.data()(i) = Radiance.data()(i) * scale_factor + offset.value();
    }

  } else {
    Poly1d scaling_poly(scaling_coeff, false);

    for(int i = 0; i < Radiance.data_ad().rows(); ++i) {
      AutoDerivative<double> scale_factor(
          scaling_poly(Grid.data_ad()(i) - band_ref_conv));
      Radiance.data_ad()(i) = Radiance.data_ad()(i) * scale_factor + offset;
    }
  }
}

void RadianceScaling::print(std::ostream& Os) const
{
  Poly1d scaling_poly(scaling_coeff.value(), false);
  Os << "RadianceScaling:" << '\n';
  OstreamPad opad(Os, "    ");
  opad << "Band: " << band_name << '\n'
       << "Scaling polynomial:" << '\n'
       << "    " << scaling_poly << '\n'
       << "Offset: " << offset.value() << '\n';
  opad.strict_sync();
}

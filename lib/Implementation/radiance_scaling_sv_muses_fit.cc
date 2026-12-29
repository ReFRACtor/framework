#include "radiance_scaling_sv_muses_fit.h"
#include "polynomial_eval.h"
#include "ostream_pad.h"
#include "fp_serialize_support.h"
#include <string>

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void RadianceScalingSvMusesFit::serialize(Archive& ar,
                                          const unsigned int version)
{
  // Before version 1 the class had two bases, RadianceScaling and
  // SubStateVectorArrayInstrumentCorrection.
  if(version < 1)
    throw Exception(
        "RadianceScalingSvMusesFit: an archive from before ReFRACtor 2.0 can't "
        "be read, create the object again");
  ar& FP_BASE_OBJECT_NVP(SubStateVectorArrayRadianceScaling);
}

FP_IMPLEMENT(RadianceScalingSvMusesFit);

void RadianceScalingSvMusesFit::apply_correction(
    const SpectralDomain& Pixel_grid, const std::vector<int>& Pixel_list,
    SpectralRange& Radiance) const
{
  apply_scaling(pixel_subset(Pixel_grid, Pixel_list, Radiance), Radiance);
}

void RadianceScalingSvMusesFit::apply_scaling(const SpectralDomain& Grid,
                                              SpectralRange& Radiance) const
{
  double band_ref_conv = band_ref.convert_wave(Unit("nm")).value;
  add_scaling_variables(Grid, Radiance);
  if(Radiance.data_ad().number_variable() == 0) {
    Poly1d scaling_poly(scaling_coeff.value(), false);
    Array<double, 1> gd = Grid.convert_wave(Unit("nm"));
    for(int i = 0; i < Radiance.data().rows(); ++i) {
      double scale_factor = scaling_poly(1 - gd(i) / band_ref_conv);
      Radiance.data()(i) = Radiance.data()(i) * scale_factor + offset.value();
    }

  } else {
    Poly1d scaling_poly(scaling_coeff, false);
    ArrayAd<double, 1> gd = Grid.convert_wave_ad(Unit("nm"));

    for(int i = 0; i < Radiance.data_ad().rows(); ++i) {
      AutoDerivative<double> scale_factor =
          scaling_poly(1 - gd(i) / band_ref_conv);
      Radiance.data_ad()(i) = Radiance.data_ad()(i) * scale_factor + offset;
    }
  }
}

std::string RadianceScalingSvMusesFit::state_vector_name_i(int i) const
{
  return "resscale_O" + std::to_string(i) + "_" + band_name;
}

void RadianceScalingSvMusesFit::print(std::ostream& Os) const
{
  Os << "RadianceScalingSvMusesFit:" << '\n';
  OstreamPad opad(Os, "    ");
  RadianceScaling::print(opad);
  opad.strict_sync();
}

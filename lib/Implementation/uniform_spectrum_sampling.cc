#include "uniform_spectrum_sampling.h"

#include <algorithm>
#include <cmath>
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void UniformSpectrumSampling::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpectrumSampling) & FP_NVP(spec_spacing);
}

FP_IMPLEMENT(UniformSpectrumSampling);

// See base class for description.

SpectralDomain UniformSpectrumSampling::spectral_domain(
    int sensor_index, const SpectralDomain& Lowres_grid,
    const DoubleWithUnit& Edge_extension) const
{
  range_check(sensor_index, 0, spec_spacing.rows());

  DoubleWithUnit spacing = spec_spacing(sensor_index);

  // Units we input and want to output and the units we use for computing the grid
  Unit u_out = Lowres_grid.units();
  Unit u_grid = spacing.units;

  // The extension is a width. convert_wave is for a position, it would make
  // a small width in wavelength a huge one in wavenumber. A width of 0 is
  // 0 in any unit (the default of IdentityIls is 0 nm).
  if(Edge_extension.value != 0 &&
     !Edge_extension.units.is_commensurate(u_grid)) {
    Exception err;
    err << "The edge extension " << Edge_extension
        << " is not commensurate with the units of the spectrum spacing, "
        << u_grid.name();
    throw err;
  }
  const double extension =
      (Edge_extension.value == 0 ? 0 : Edge_extension.convert(u_grid).value);

  // Convert low res grid values to same units as spacing, in sorted order
  std::vector<double> lowres_conv;
  for(double v : Lowres_grid.data()) {
    lowres_conv.push_back(
        DoubleWithUnit(v, Lowres_grid.units()).convert_wave(u_grid).value);
  }
  std::ranges::sort(lowres_conv);

  // Determine an integral amount of spacing units to add to the beginning and end of the grid
  const double offset = std::round(extension / spacing.value) * spacing.value;

  // Determine the bounds of the high resolution grid, account for fact the
  // low res grid points might be in a different order before conversion
  double highres_beg = lowres_conv[0] - offset;
  double highres_end = lowres_conv[lowres_conv.size() - 1] + offset;

  int nsamples =
      static_cast<int>(ceil((highres_end - highres_beg) / spacing.value)) + 1;
  std::vector<double> highres_points;
  for(int i = 0; i < nsamples; ++i) {
    DoubleWithUnit hr_point(highres_beg + i * spacing.value, u_grid);
    highres_points.push_back(hr_point.convert_wave(u_out).value);
  }

  // Make sure the computed grid points are
  // in sorted order
  std::ranges::sort(highres_points);

  // Create result object
  Array<double, 1> uniform_vals(static_cast<int>(highres_points.size()));
  std::ranges::copy(highres_points, uniform_vals.begin());
  SpectralDomain uniform_grid = SpectralDomain(uniform_vals, u_out);

  return uniform_grid;
}

//-----------------------------------------------------------------------
/// Print to stream.
//-----------------------------------------------------------------------

void UniformSpectrumSampling::print(std::ostream& Os) const
{
  Os << "UniformSpectrumSampling\n"
     << "  Spacing: " << spec_spacing << "\n";
}

#include "spectrum_sampling_fixed_spacing.h"
#include "fp_serialize_support.h"
#include <algorithm>
#include <fstream>
using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void SpectrumSamplingFixedSpacing::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpectrumSampling) & FP_NVP(spec_spacing);
}

FP_IMPLEMENT(SpectrumSamplingFixedSpacing);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(SpectrumSamplingFixedSpacing, SpectrumSampling)
.def(luabind::constructor<const ArrayWithUnit<double, 1>&>())
REGISTER_LUA_END()
// clang-format on
#endif

// See base class for description.
SpectralDomain SpectrumSamplingFixedSpacing::spectral_domain(
    int sensor_index, const SpectralDomain& Lowres_grid,
    const DoubleWithUnit& Edge_extension) const
{
  range_check(sensor_index, 0, spec_spacing.rows());

  // Units we input and want to output and the units we
  // use for computing the grid
  Unit u_orig = Lowres_grid.units();
  Unit u_comp = spec_spacing.units;

  // Determines how we compute the gridding, use a shorter name
  DoubleWithUnit sp = spec_spacing(sensor_index);

  // Make sure low res grid and ils half width have commensurate units. A
  // width of 0 is 0 in any unit (the default of IdentityIls is 0 nm).
  const DoubleWithUnit ext =
      (Edge_extension.value == 0 ? DoubleWithUnit(0, u_orig) : Edge_extension);
  if(!u_orig.is_commensurate(ext.units)) {
    std::stringstream err_msg;
    err_msg << "Low res grid units:" << '\n'
            << u_orig << '\n'
            << "are not commensurate with ils half width units:" << '\n'
            << ext.units;
    throw Exception(err_msg.str());
  }

  // Convert to same units as spacing for the purpose of gridding
  // Make sure data is sorted in ascending order.
  std::vector<DoubleWithUnit> lres_conv;
  for(double v : Lowres_grid.data())
    lres_conv.push_back(DoubleWithUnit(v, u_orig).convert_wave(u_comp));
  std::ranges::sort(lres_conv);

  // Fill in points so that we cover +=Edge_extension for each value listed in
  // low resolution spectral domain. By convention, we have the points
  // be an exact multiple of sp. This isn't strictly necessary, but it
  // could be used to reduce interpolation between spectral points
  // in forward model calculations.
  //
  // Because ILS half width and spectral spacing could be specified
  // using different units, we need to do this conversion back and
  // forth to make sure things are applied appropriately

  std::vector<double> hres;
  if(!lres_conv.empty()) {
    // Pick the smaller point of +/- since due to conversion
    // to the original units and units not being commensurate
    // one or the other could be the larger value
    DoubleWithUnit begval =
        min((lres_conv[0].convert_wave(u_orig) - ext).convert_wave(u_comp),
            (lres_conv[0].convert_wave(u_orig) + ext).convert_wave(u_comp));

    // Value for for first iteration of loop
    int smax = static_cast<int>(floor(begval / sp).value);

    DoubleWithUnit fpoint = smax * sp;
    hres.push_back(fpoint.convert_wave(u_orig).value);

    for(const DoubleWithUnit& v : lres_conv) {
      DoubleWithUnit minusval =
          (v.convert_wave(u_orig) - ext).convert_wave(u_comp);
      DoubleWithUnit plusval =
          (v.convert_wave(u_orig) + ext).convert_wave(u_comp);

      // Pick values appropriately accounting for ordering change
      // due to conversion of units back and forth
      DoubleWithUnit preval = min(minusval, plusval);
      DoubleWithUnit postval = max(minusval, plusval);

      int fmin = static_cast<int>(floor(preval / sp).value);
      int fmax = static_cast<int>(ceil(postval / sp).value);
      for(int f = std::max(fmin, smax + 1); f <= fmax; ++f) {
        // Convert back to original units
        DoubleWithUnit fval(f * sp.value, u_comp);
        hres.push_back(fval.convert_wave(u_orig).value);

        // For next iteration
        smax = static_cast<int>(round(fval / sp).value);
      }
    }
  }
  // Make sure the computed grid points are
  // in sorted order
  std::ranges::sort(hres);

  // Create result object
  Array<double, 1> dv(static_cast<int>(hres.size()));
  std::ranges::copy(hres, dv.begin());
  SpectralDomain fixed_grid = SpectralDomain(dv, u_orig);

  return fixed_grid;
}

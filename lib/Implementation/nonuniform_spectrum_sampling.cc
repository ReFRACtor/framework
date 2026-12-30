#include "nonuniform_spectrum_sampling.h"
#include "fp_serialize_support.h"
#include "ostream_pad.h"
#include <algorithm>
#include <map>

using namespace FullPhysics;
using namespace std;
using namespace blitz;

template<class Archive>
void NonuniformSpectrumSampling::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(SpectrumSampling) & FP_NVP(interpolated_sampling) &
      FP_NVP(spec_domain);
}

FP_IMPLEMENT(NonuniformSpectrumSampling);

#ifdef HAVE_LUA
#include "register_lua.h"
// clang-format off
REGISTER_LUA_DERIVED_CLASS(NonuniformSpectrumSampling, SpectrumSampling)
.def(luabind::constructor<const SpectralDomain&,
                          const SpectralDomain&,
                          const SpectralDomain&,
                          const boost::shared_ptr<SpectrumSampling>&>())
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Constructor. This creates a grid with no assumption made
/// on the uniformity of the spacing.
//-----------------------------------------------------------------------

NonuniformSpectrumSampling::NonuniformSpectrumSampling(
    const SpectralDomain& Grid,
    const boost::shared_ptr<SpectrumSampling>& Interpolated_sampling)
  : SpectrumSampling(1), interpolated_sampling(Interpolated_sampling)
{
  spec_domain.push_back(sort_sd(Grid));
}

//-----------------------------------------------------------------------
/// Constructor for 3 spectrum (this is a useful case, because it
/// matches GOSAT)
//-----------------------------------------------------------------------

NonuniformSpectrumSampling::NonuniformSpectrumSampling(
    const SpectralDomain& Grid1, const SpectralDomain& Grid2,
    const SpectralDomain& Grid3,
    const boost::shared_ptr<SpectrumSampling>& Interpolated_sampling)
  : SpectrumSampling(3), interpolated_sampling(Interpolated_sampling)
{
  spec_domain.push_back(sort_sd(Grid1));
  spec_domain.push_back(sort_sd(Grid2));
  spec_domain.push_back(sort_sd(Grid3));
}

SpectralDomain
NonuniformSpectrumSampling::sort_sd(const SpectralDomain& In) const
{
  // Not In.data().copy(): the copy of a reversed array is reversed too
  Array<double, 1> res(In.data().shape());
  res = In.data();
  sort(res.data(), res.data() + res.size());
  return SpectralDomain(res, In.units());
}

//-----------------------------------------------------------------------
/// Print to stream.
//-----------------------------------------------------------------------

void NonuniformSpectrumSampling::print(std::ostream& Os) const
{
  OstreamPad opad(Os, "    ");
  Os << "NonuniformSpectrumSampling\n";
  Os << "  Uniform spectrum sampling:\n";
  opad << *interpolated_sampling << "\n";
  opad.strict_sync();
  for(int i = 0; i < number_spectrometer(); ++i)
    if(spec_domain[static_cast<std::size_t>(i)].data().rows() <= 0)
      Os << "  Band " << i + 1 << ":\n"
         << "     Nonuniform RT grid not provided, using uniform grid for RT\n";
    else
      Os << "  Band " << i + 1 << ":\n"
         << "     grid_start: "
         << spec_domain[static_cast<std::size_t>(i)].data()(0) << "\n"
         << "     grid_end:   "
         << spec_domain[static_cast<std::size_t>(i)].data()(
                spec_domain[static_cast<std::size_t>(i)].data().rows() - 1)
         << "\n"
         << "     grid_points: "
         << spec_domain[static_cast<std::size_t>(i)].data().rows() << "\n";
}

// See base class for description
SpectralDomain NonuniformSpectrumSampling::spectral_domain(
    int sensor_index, const SpectralDomain& Lowres_grid,
    const DoubleWithUnit& Edge_extension) const
{
  range_check(sensor_index, 0, number_spectrometer());
  SpectralDomain ispec = interpolated_sampling->spectral_domain(
      sensor_index, Lowres_grid, Edge_extension);
  // If we aren't actually doing nonuniform sampling, just return the
  // spectral domain we want to sample to.
  if(spec_domain[static_cast<std::size_t>(sensor_index)].data().rows() == 0)
    return ispec;
  // Find all points in ispec that are closest to one of the grid points.
  std::map<double, bool> res;
  using it_type = std::map<double, bool>::iterator;
  using val_type = std::map<double, bool>::value_type;
  for(double x : ispec.data())
    res[x] = false;
  if(res.empty())
    return ispec;
  for(double x :
      spec_domain[static_cast<std::size_t>(sensor_index)].convert_wave(
          ispec.units())) {
    it_type i = res.lower_bound(x);
    if(i != res.begin()) {
      it_type i2 = i;
      --i2;
      if(i == res.end() || fabs(x - (*i2).first) < fabs(x - (*i).first))
        i = i2;
    }
    (*i).second = true;
  }
  // And use those points to make up the spectral domain.
  std::vector<double> resx;
  for(const val_type& i : res)
    if(i.second)
      resx.push_back(i.first);
  Array<double, 1> sd(&resx[0], shape(static_cast<int>(resx.size())),
                      duplicateData);
  return SpectralDomain(sd, ispec.units());
}

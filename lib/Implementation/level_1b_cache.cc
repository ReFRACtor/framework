#include "level_1b_cache.h"
#include "fp_serialize_support.h"
using namespace FullPhysics;

template<class Archive>
void Level1bCache::serialize(Archive& ar,
                             [[maybe_unused]] const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(Level1b) & FP_NVP(lat) & FP_NVP(lon) & FP_NVP(szen) &
      FP_NVP(sazm) & FP_NVP(solzen) & FP_NVP(solazm) & FP_NVP(alt) &
      FP_NVP(rvel) & FP_NVP(stk_coeff) & FP_NVP(samp_grid) & FP_NVP(tm) &
      FP_NVP(rad);
}

FP_IMPLEMENT(Level1bCache);

//-----------------------------------------------------------------------
/// Constructor.
//-----------------------------------------------------------------------

Level1bCache::Level1bCache(const Level1b& L1_in)
{
  for(int i = 0; i < L1_in.number_spectrometer(); ++i) {
    lat.push_back(L1_in.latitude(i));
    lon.push_back(L1_in.longitude(i));
    szen.push_back(L1_in.sounding_zenith(i));
    sazm.push_back(L1_in.sounding_azimuth(i));
    solzen.push_back(L1_in.solar_zenith(i));
    solazm.push_back(L1_in.solar_azimuth(i));
    alt.push_back(L1_in.altitude(i));
    rvel.push_back(L1_in.relative_velocity(i));
    stk_coeff.push_back(L1_in.stokes_coefficient(i).copy());
    samp_grid.push_back(L1_in.sample_grid(i));
    tm.push_back(L1_in.time(i));
    rad.push_back(L1_in.radiance(i).clone());
  }
}

//-----------------------------------------------------------------------
/// Constructor taking data.
///
/// Note we leave off the units, since this gets called from python
/// where passing an array without units is easier. The angles are all
/// degrees. The altitude should be meters and relative velocity m/s.
/// Certainly the degrees coming in are unlikely to be anything other
/// than deg. I suppose the altitude and relative velocity could be in
/// other units - if this becomes an issue we can add in the units to
/// the argument list. We leave the units on for the Samp_grid and
/// Rad, these tend to vary so we really do want the units here.
//-----------------------------------------------------------------------

Level1bCache::Level1bCache(
    const blitz::Array<double, 1>& Lat, const blitz::Array<double, 1>& Lon,
    const blitz::Array<double, 1>& Sounding_zenith,
    const blitz::Array<double, 1>& Sounding_azimuth,
    const blitz::Array<double, 1>& Solar_zenith,
    const blitz::Array<double, 1>& Solar_azimuth,
    const blitz::Array<double, 1>& Altitude,
    const blitz::Array<double, 1>& Relative_velocity,
    const blitz::Array<double, 2>& Stokes_coeff,
    const std::vector<boost::shared_ptr<SpectralDomain>>& Samp_grid,
    const std::vector<boost::shared_ptr<Time>>& Tm,
    const std::vector<boost::shared_ptr<SpectralRange>>& Rad)
{
  blitz::Range ra = blitz::Range::all();
  if(Lat.rows() != Lon.rows() || Lat.rows() != Sounding_zenith.rows() ||
     Lat.rows() != Sounding_azimuth.rows() ||
     Lat.rows() != Solar_zenith.rows() || Lat.rows() != Solar_azimuth.rows() ||
     Lat.rows() != Altitude.rows() || Lat.rows() != Relative_velocity.rows() ||
     Lat.rows() != Stokes_coeff.rows() ||
     Lat.rows() != static_cast<int>(Samp_grid.size()) ||
     Lat.rows() != static_cast<int>(Tm.size()) ||
     Lat.rows() != static_cast<int>(Rad.size()))
    throw Exception("All the arguments need to be the same size");

  for(int i = 0; i < Lat.rows(); ++i) {
    lat.emplace_back(Lat(i), "deg");
    lon.emplace_back(Lon(i), "deg");
    szen.emplace_back(Sounding_zenith(i), "deg");
    sazm.emplace_back(Sounding_azimuth(i), "deg");
    solzen.emplace_back(Solar_zenith(i), "deg");
    solazm.emplace_back(Solar_azimuth(i), "deg");
    alt.emplace_back(Altitude(i), "m");
    rvel.emplace_back(Relative_velocity(i), "m/s");
    blitz::Array<double, 1> stk(Stokes_coeff(i, ra));
    stk_coeff.push_back(stk.copy());
    samp_grid.push_back(Samp_grid[static_cast<std::size_t>(i)]->clone());
    tm.emplace_back(*Tm[static_cast<std::size_t>(i)]);
    rad.push_back(Rad[static_cast<std::size_t>(i)]->clone());
  }
}

//-----------------------------------------------------------------------
/// Change value, but only for a subset of pixels. This might come
/// from the ForwardModelSpectralGrid for example.
///
/// The new values are converted to the units of the radiance that is
/// there. If they come without an uncertainty, the pixels keep the one
/// they have. If only the new values have an uncertainty there is none to
/// give the other pixels, which is an error.
//-----------------------------------------------------------------------

void Level1bCache::set_radiance(int i, const SpectralRange& V,
                                const std::vector<int>& Plist)
{
  range_check(i, 0, number_spectrometer());
  if(V.data().rows() != static_cast<int>(Plist.size()))
    throw Exception("Spectral Range is not the same size as Plist");
  const SpectralRange& old = rad[static_cast<std::size_t>(i)];
  const bool new_uncertainty = (V.uncertainty().rows() > 0);
  if(new_uncertainty && old.uncertainty().rows() == 0) {
    Exception e;
    e << "Level1bCache: the new radiance has an uncertainty, but the radiance "
      << "of spectrometer " << i << " has none for the other pixels";
    throw e;
  }
  const double factor = FullPhysics::conversion(V.units(), old.units());
  blitz::Array<double, 1> rnew = old.data().copy();
  blitz::Array<double, 1> unew = old.uncertainty().copy();
  for(int j = 0; j < static_cast<int>(Plist.size()); ++j) {
    const int pixel = Plist[static_cast<std::size_t>(j)];
    range_check(pixel, 0, rnew.rows());
    rnew(pixel) = V.data()(j) * factor;
    if(new_uncertainty)
      unew(pixel) = V.uncertainty()(j) * factor;
  }
  rad[static_cast<std::size_t>(i)] = SpectralRange(rnew, old.units(), unew);
}

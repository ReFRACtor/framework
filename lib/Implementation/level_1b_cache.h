#ifndef LEVEL_1B_CACHE_H
#define LEVEL_1B_CACHE_H
#include "level_1b.h"
#include <vector>
namespace FullPhysics {
/****************************************************************/ /**
  This is a Level1b implementation that just saves the data read from
  another Level1b object, or the data can be directly passed in.
  We then allow these values to be changed if
  desired. This can be useful when setting up special run in Python, 
  among other uses.
*******************************************************************/
class Level1bCache : public Level1b {
public:
  explicit Level1bCache(const Level1b& L1_in);
  Level1bCache(const blitz::Array<double, 1>& Lat,
               const blitz::Array<double, 1>& Lon,
               const blitz::Array<double, 1>& Sounding_zenith,
               const blitz::Array<double, 1>& Sounding_azimuth,
               const blitz::Array<double, 1>& Solar_zenith,
               const blitz::Array<double, 1>& Solar_azimuth,
               const blitz::Array<double, 1>& Altitude,
               const blitz::Array<double, 1>& Relative_velocity,
               const blitz::Array<double, 2>& Stokes_coeff,
               const std::vector<boost::shared_ptr<SpectralDomain>>& Samp_grid,
               const std::vector<boost::shared_ptr<Time>>& Tm,
               const std::vector<boost::shared_ptr<SpectralRange>>& Rad);
  ~Level1bCache() override = default;
  void print(std::ostream& Os) const override { Os << "Level1bCache"; }
  int number_spectrometer() const override
  {
    return static_cast<int>(lat.size());
  }
  DoubleWithUnit latitude(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return lat[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_latitude(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    lat[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit longitude(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return lon[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_longitude(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    lon[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit sounding_zenith(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return szen[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_sounding_zenith(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    szen[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit sounding_azimuth(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return sazm[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_sounding_azimuth(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    sazm[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit solar_zenith(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return solzen[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_solar_zenith(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    solzen[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit solar_azimuth(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return solazm[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_solar_azimuth(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    solazm[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit altitude(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return alt[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_altitude(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    alt[static_cast<std::size_t>(i)] = V;
  }
  DoubleWithUnit relative_velocity(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return rvel[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_relative_velocity(int i, const DoubleWithUnit& V)
  {
    range_check(i, 0, number_spectrometer());
    rvel[static_cast<std::size_t>(i)] = V;
  }
  blitz::Array<double, 1> stokes_coefficient(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return stk_coeff[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_stokes_coefficient(int i, const blitz::Array<double, 1>& V)
  {
    range_check(i, 0, number_spectrometer());
    stk_coeff[static_cast<std::size_t>(i)].reference(V.copy());
  }

  SpectralDomain sample_grid(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return samp_grid[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_sample_grid(int i, const SpectralDomain& V)
  {
    range_check(i, 0, number_spectrometer());
    samp_grid[static_cast<std::size_t>(i)] = V;
  }

  Time time(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return tm[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_time(int i, const Time& V)
  {
    range_check(i, 0, number_spectrometer());
    tm[static_cast<std::size_t>(i)] = V;
  }
  SpectralRange radiance(int i) const override
  {
    range_check(i, 0, number_spectrometer());
    return rad[static_cast<std::size_t>(i)];
  }

  //-----------------------------------------------------------------------
  /// Change value.
  //-----------------------------------------------------------------------

  void set_radiance(int i, const SpectralRange& V)
  {
    range_check(i, 0, number_spectrometer());
    rad[static_cast<std::size_t>(i)] = V;
  }

  //-----------------------------------------------------------------------
  /// Change value, but only for a subset of pixels. This might come
  /// from the ForwardModelSpectralGrid for example.
  //-----------------------------------------------------------------------

  void set_radiance(int i, const SpectralRange& V,
                    const std::vector<int>& Plist)
  {
    range_check(i, 0, number_spectrometer());
    if(V.data().rows() != static_cast<int>(Plist.size()))
      throw Exception("Spectral Range is not the same size as Plist");
    blitz::Array<double, 1> rnew =
        rad[static_cast<std::size_t>(i)].data().copy();
    blitz::Array<double, 1> unew =
        rad[static_cast<std::size_t>(i)].uncertainty().copy();
    for(int j = 0; j < static_cast<int>(Plist.size()); ++j) {
      rnew(Plist[static_cast<std::size_t>(j)]) = V.data()(j);
      unew(Plist[static_cast<std::size_t>(j)]) = V.uncertainty()(j);
    }
    rad[static_cast<std::size_t>(i)] = SpectralRange(rnew, V.units(), unew);
  }

private:
  std::vector<DoubleWithUnit> lat, lon, szen, sazm, solzen, solazm, alt, rvel;
  std::vector<blitz::Array<double, 1>> stk_coeff;
  std::vector<SpectralDomain> samp_grid;
  std::vector<Time> tm;
  std::vector<SpectralRange> rad;
  Level1bCache() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(Level1bCache);
#endif

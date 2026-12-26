#ifndef ALTITUDE_HYDROSTATIC_H
#define ALTITUDE_HYDROSTATIC_H
#include "altitude.h"
#include "pressure.h"
#include "temperature.h"
#include "double_with_unit.h"
#include "linear_interpolate.h"
#include "calculation_cache.h"

namespace FullPhysics {
class AltitudeHydrostatic;
class AltitudeHydrostaticCache : public CalculationCache<AltitudeHydrostatic> {
public:
  AltitudeHydrostaticCache() = default;
  ~AltitudeHydrostaticCache() override = default;
  void fill_cache(const AltitudeHydrostatic& A) override;
  // The pressure or temperature changed: the altitude and gravity values are stale, and so is
  // anything that depends on them, so tell the observers of the altitude.
  void invalidate_cache() override;
  void set_owner(const AltitudeHydrostatic* Owner) { owner = Owner; }
  using lin_type =
      LinearInterpolate<AutoDerivative<double>, AutoDerivative<double>>;
  boost::shared_ptr<lin_type> alt;
  boost::shared_ptr<lin_type> grav;
private:
  // The altitude this is the cache of, not owned. Not serialized, AltitudeHydrostatic sets it
  // when it is created and loaded.
  const AltitudeHydrostatic* owner{nullptr};
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  This class handles the calculation of the altitude an gravity
  constants, automatically updating with the surface pressure or
  temperature profile is updated.

  We do this by solving the hydrostatic equations.

  \todo reference for this? (ATB?)
*******************************************************************/
class AltitudeHydrostatic : public Altitude {
public:
  AltitudeHydrostatic(const boost::shared_ptr<Pressure>& P,
                      const boost::shared_ptr<Temperature>& T,
                      const DoubleWithUnit& Latitude,
                      const DoubleWithUnit& Surface_height,
                      const int Num_sublayer = 10);
  ~AltitudeHydrostatic() override = default;
  AutoDerivativeWithUnit<double>
  altitude(const AutoDerivativeWithUnit<double>& P) const override
  {
    cache->fill_cache_if_needed(*this);
    AutoDerivativeWithUnit<double> p_pas = P.convert(units::Pa);
    return AutoDerivativeWithUnit<double>((*cache->alt)(p_pas.value),
                                          units::km);
  }

  AutoDerivativeWithUnit<double>
  gravity(const AutoDerivativeWithUnit<double>& P) const override
  {
    cache->fill_cache_if_needed(*this);
    AutoDerivativeWithUnit<double> p_pas = P.convert(units::Pa);
    return AutoDerivativeWithUnit<double>((*cache->grav)(p_pas.value), "m/s^2");
  }

  void print(std::ostream& Os) const override { Os << "AltitudeHydrostatic"; }
private:
  DoubleWithUnit latitude, surface_height;
  friend AltitudeHydrostaticCache;
  void notify_observers() const { notify_update_do(*this); }
  mutable boost::shared_ptr<AltitudeHydrostaticCache> cache;
  boost::shared_ptr<Pressure> p;
  boost::shared_ptr<Temperature> t;
  int num_sublayer = 0;
  AutoDerivative<double> gravity_calc(double gdlat,
                                      AutoDerivative<double> altit) const;
  void altitude_calc(const ArrayAdWithUnit<double, 1>& press_grid,
                     const ArrayAdWithUnit<double, 1>& temp_grid) const;
  AltitudeHydrostatic() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(AltitudeHydrostaticCache);
FP_EXPORT_KEY(AltitudeHydrostatic);
#endif

#ifndef SURFACE_TEMPERATURE_H
#define SURFACE_TEMPERATURE_H
#include "state_vector_observer.h"
#include "observer.h"
#include "auto_derivative_with_unit.h"
#include "array_with_unit.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class represents the surface of the temperature under 
  observation. This is different than the temperature of the 
  atmosphere near the surface.

  The surface temperature is normally used for black body 
  calculations in thermal infrared bands. Therefore it is 
  unnecessay when doing near infrared or ultraviolet computations.
*******************************************************************/
class SurfaceTemperature : public Printable<SurfaceTemperature>,
                           virtual public StateVectorObserver,
                           public Observable<SurfaceTemperature> {
public:
  ~SurfaceTemperature() override = default;

  void add_observer(Observer<SurfaceTemperature>& Obs) override
  {
    add_observer_do(Obs, *this);
  }

  void remove_observer(Observer<SurfaceTemperature>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Return the temperature of the surface. This is different than the
  /// temperature near the surface which would be the lowest level of
  /// the temperature grid.
  //-----------------------------------------------------------------------

  virtual AutoDerivativeWithUnit<double>
  surface_temperature(int sensor_index) const = 0;

  virtual void print(std::ostream& Os) const { Os << "SurfaceTemperature"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}
FP_EXPORT_KEY(SurfaceTemperature);
FP_EXPORT_OBSERVER_KEY(SurfaceTemperature);
#endif

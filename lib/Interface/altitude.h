#ifndef ALTITUDE_H
#define ALTITUDE_H
#include "observer.h"
#include "array_ad.h"
#include "auto_derivative_with_unit.h"
#include "array_ad_with_unit.h"
#include "pressure.h"

namespace FullPhysics {
class Temperature;
/****************************************************************/ /**
   The class handles the calculation of the altitude and gravity
   constants. 

  Other objects may depend on the altitude, and should be updated
  when the altitude is updated. To facilitate that, this class in
  an Oberverable, and objects can add themselves as Observers to be
  notified when the temperature is updated.
*******************************************************************/
class Altitude : public Observable<Altitude>, public Printable<Altitude> {
public:
  ~Altitude() override = default;
  void add_observer(Observer<Altitude>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<Altitude>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Return altitude grid for the given pressure.
  //-----------------------------------------------------------------------

  virtual AutoDerivativeWithUnit<double>
  altitude(const AutoDerivativeWithUnit<double>& P) const = 0;

  virtual ArrayAdWithUnit<double, 1> altitude_grid(
      const Pressure& P,
      Pressure::PressureGridType Gtype = Pressure::INCREASING_PRESSURE) const;

  //-----------------------------------------------------------------------
  /// Return gravity constant for the given pressure.
  //-----------------------------------------------------------------------

  virtual AutoDerivativeWithUnit<double>
  gravity(const AutoDerivativeWithUnit<double>& P) const = 0;

  virtual void print(std::ostream& Os) const { Os << "Altitude"; }

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(Altitude);
FP_EXPORT_OBSERVER_KEY(Altitude);
#endif

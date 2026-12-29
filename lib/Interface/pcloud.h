#pragma once
#include "state_vector_observer.h"
#include "observer.h"
#include "auto_derivative_with_unit.h"
#include "array_with_unit.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class represents the pressure of the cloud under observation, one
  value for each sensor. The calculation with a cloud has a reflecting
  surface at this pressure, so it is the pressure of an effective cloud
  top (see PressureWithCloudHandling).
*******************************************************************/
class Pcloud : public Printable<Pcloud>,
               virtual public StateVectorObserver,
               public Observable<Pcloud> {
public:
  void add_observer(Observer<Pcloud>& Obs) override
  {
    add_observer_do(Obs, *this);
  }

  void remove_observer(Observer<Pcloud>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Return pressure of the cloud, where the atmosphere ends when there
  /// is a cloud.
  //-----------------------------------------------------------------------

  virtual AutoDerivativeWithUnit<double>
  pressure_cloud(int sensor_index) const = 0;

  virtual void print(std::ostream& Os) const { Os << "Pcloud"; }
private:
  FP_SERIALIZABLE();
};
}
FP_EXPORT_KEY(Pcloud);
FP_EXPORT_OBSERVER_KEY(Pcloud);

#ifndef AEROSOL_EXTINCTION_H
#define AEROSOL_EXTINCTION_H
#include "state_vector_observer.h"
#include "auto_derivative.h"
#include "pressure.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class maps the state vector to the aerosol extinction on each
  level.

  Other objects may depend on the AerosolExtinction, and should be updated
  when the AerosolExtinction is updated. To facilitate that, this class in
  an Oberverable, and objects can add themselves as Observers to be
  notified when the AerosolExtinction is updated.

  When implementing a new class, you almost always will want to derive
  from AerosolExtinctionImpBase rather than from this class. See that
  class for a description.
*******************************************************************/
class AerosolExtinction : public Printable<AerosolExtinction>,
                          virtual public StateVectorObserver,
                          public Observable<AerosolExtinction> {
public:
  ~AerosolExtinction() override = default;
  void add_observer(Observer<AerosolExtinction>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<AerosolExtinction>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Extinction for given layer.
  //-----------------------------------------------------------------------

  virtual AutoDerivative<double> extinction_for_layer(int i) const = 0;

  //-----------------------------------------------------------------------
  /// Name of aerosol.
  //-----------------------------------------------------------------------
  virtual std::string aerosol_name() const = 0;

  virtual void print(std::ostream& Os) const { Os << "AerosolExtinction"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(AerosolExtinction);
FP_EXPORT_OBSERVER_KEY(AerosolExtinction);

#endif

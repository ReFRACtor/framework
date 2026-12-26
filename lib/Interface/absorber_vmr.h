#ifndef ABSORBER_VMR_H
#define ABSORBER_VMR_H
#include "state_vector_observer.h"
#include "auto_derivative.h"
#include "pressure.h"

namespace FullPhysics {
/****************************************************************/ /**
  This gives the Gas Absorber Volumn mixing ratio for a single gas. 
  This gets used by AbsorberAbsco class.

  When implementing a new class, you almost always will want to derive
  from AbsorberVmrImpBase rather than from this class. See that class for
  a description.
*******************************************************************/

class AbsorberVmr : public Printable<AbsorberVmr>,
                    virtual public StateVectorObserver,
                    public Observable<AbsorberVmr> {
public:
  ~AbsorberVmr() override = default;
  void add_observer(Observer<AbsorberVmr>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<AbsorberVmr>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// This indicates the name of this particular Absorber. The naming
  /// convention is free form but recommended to use the short form
  /// often used by HITRAN
  //-----------------------------------------------------------------------

  virtual std::string gas_name() const = 0;

  //-----------------------------------------------------------------------
  /// This returns the volume mixing ratio at the given pressure level.
  /// This is dimensionless, and the pressure is in Pascals
  //-----------------------------------------------------------------------

  virtual AutoDerivative<double>
  volume_mixing_ratio(const AutoDerivative<double>& P) const = 0;

  virtual ArrayAd<double, 1> vmr_grid(
      const Pressure& P,
      Pressure::PressureGridType Gtype = Pressure::INCREASING_PRESSURE) const;

  virtual void print(std::ostream& Os) const { Os << "AbsorberVmr"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(AbsorberVmr);
FP_EXPORT_OBSERVER_KEY(AbsorberVmr);
#endif

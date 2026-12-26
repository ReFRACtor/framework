#ifndef STOKES_COEFFICIENT_H
#define STOKES_COEFFICIENT_H
#include "state_vector_observer.h"
#include "observer.h"
#include "array_ad.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class maintains the stokes coefficient portion of the state.
*******************************************************************/

class StokesCoefficient : public Printable<StokesCoefficient>,
                          virtual public StateVectorObserver,
                          public Observable<StokesCoefficient> {
public:
  ~StokesCoefficient() override = default;
  void add_observer(Observer<StokesCoefficient>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<StokesCoefficient>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Return Stokes coefficients used to go from Stokes vector to scalar
  /// reflectance. This is number_spectrometer() x 4, and is unit less.
  ///
  /// Note that is simple a matter of convenience that we have "4"
  /// rather than just number_stokes(). This happens to be how the
  /// stokes coefficients are given the Level 1 file. We only actually
  /// use the first number_stokes() coefficients.
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 2> stokes_coefficient() const = 0;

  virtual void print(std::ostream& Os) const { Os << "StokesCoefficient"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}
FP_EXPORT_KEY(StokesCoefficient);
FP_EXPORT_OBSERVER_KEY(StokesCoefficient);
#endif

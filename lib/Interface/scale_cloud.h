#ifndef SCALE_CLOUD_H
#define SCALE_CLOUD_H
#include "state_vector_observer.h"
#include "observer.h"
#include "auto_derivative.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class represents the scale of cloud log thickness under 
  observation. 
*******************************************************************/
class ScaleCloud : public Printable<ScaleCloud>,
                   virtual public StateVectorObserver,
                   public Observable<ScaleCloud> {
public:
  ~ScaleCloud() override = default;

  void add_observer(Observer<ScaleCloud>& Obs) override
  {
    add_observer_do(Obs, *this);
  }

  void remove_observer(Observer<ScaleCloud>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Return the scale to cloud.
  //-----------------------------------------------------------------------

  virtual AutoDerivative<double> scale_cloud(int sensor_index) const = 0;

  virtual void print(std::ostream& Os) const { Os << "ScaleCloud"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}
FP_EXPORT_KEY(ScaleCloud);
FP_EXPORT_OBSERVER_KEY(ScaleCloud);
#endif

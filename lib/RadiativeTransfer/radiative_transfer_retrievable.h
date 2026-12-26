#ifndef RADIATIVE_TRANSFER_RETRIEVABLE_H
#define RADIATIVE_TRANSFER_RETRIEVABLE_H

#include "state_vector_observer.h"
#include "observer.h"
#include "radiative_transfer.h"

namespace FullPhysics {
/****************************************************************/ /**
 Interface class for radiative transfer implementations that
 happen to have retrievable parameters.								
*******************************************************************/

class RadiativeTransferRetrievable
  : public RadiativeTransfer,
    virtual public StateVectorObserver,
    public Observable<RadiativeTransferRetrievable> {
public:
  RadiativeTransferRetrievable() = default;
  ~RadiativeTransferRetrievable() override = default;

  void add_observer(Observer<RadiativeTransferRetrievable>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<RadiativeTransferRetrievable>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  //-----------------------------------------------------------------------
  /// Print to stream.
  //-----------------------------------------------------------------------

  void print(std::ostream& Os,
             [[maybe_unused]] bool Short_form = false) const override
  {
    Os << "RadiativeTransferRetrievable";
  }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(RadiativeTransferRetrievable);
FP_EXPORT_OBSERVER_KEY(RadiativeTransferRetrievable);
#endif

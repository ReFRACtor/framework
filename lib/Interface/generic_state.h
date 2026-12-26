#ifndef GENERIC_STATE_H
#define GENERIC_STATE_H
#include "state_vector_observer.h"
#include "sub_state_vector_array.h"
#include "observer.h"

namespace FullPhysics {
/****************************************************************/ /**
  Most of our state element follow the same pattern - some basic
  set of coefficients that possibly map to a StateVector, and some
  basic summary of things calculated from the coefficients (possibly
  with a StateMapping).

  For C++, we just derive from a template class. However, we can't
  do that with python. So we have introduced a "GenericState" and
  "GenericStateImpBase" that we can use in python code. Note you should
  *not* use this for a C++ class - instead just derive from
  SubStateVectorArray. But this can be useful in python for
  1) Initial testing before we create a new C++ class or
  2) Just to use indefinitely if there is never a need to pass this
  to C++ (e.g., a python only class uses the GenericState.
*******************************************************************/
class GenericState : public Printable<GenericState>,
                     virtual public StateVectorObserver,
                     public Observable<GenericState> {
public:
  // Pure, so this stays an abstract class: Boost serialization writes a
  // pointer to an abstract class differently, and archives depend on it.
  ~GenericState() override = 0;

  void add_observer(Observer<GenericState>& Obs) override
  {
    add_observer_do(Obs, *this);
  }

  void remove_observer(Observer<GenericState>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }

  virtual void print(std::ostream& Os) const { Os << "GenericState"; }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

inline GenericState::~GenericState() = default;

class GenericStateImpBase : virtual public SubStateVectorArray<GenericState> {
public:
  GenericStateImpBase() = default;
  ~GenericStateImpBase() override = default;

  std::string sub_state_identifier() const override { return "generic_state"; }
  std::string state_vector_name_i(int i) const override;
  void print(std::ostream& Os) const override { Os << "GenericStateImpBase"; }

private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
using SubStateVectorArrayGenericState = SubStateVectorArray<GenericState>;
}

FP_EXPORT_KEY(GenericState);
FP_EXPORT_OBSERVER_KEY(GenericState);
FP_EXPORT_KEY(GenericStateImpBase)
FP_EXPORT_KEY(SubStateVectorArrayGenericState);

#endif

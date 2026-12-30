#pragma once
#include "array_ad.h"
#include <string>

namespace FullPhysics {
/****************************************************************/ /**
  This class manages mapping between the State Vector and forward
  model.

  Individual components of the State Vector may have different
  representations (e.g. to add a scaling factor or log encode the
  values) when being retrieved/perturbed vs. the representations
  used in forward model calculations.

  Derived classes capture those different representations.
*******************************************************************/
class StateMapping : public Printable<StateMapping> {
public:
  StateMapping() = default;
  // Pure, so this stays an abstract class: Boost serialization writes a
  // pointer to an abstract class differently, and archives depend on it.
  ~StateMapping() override = 0;

  //-----------------------------------------------------------------------
  /// Calculation of forward model view of coeffs with mapping applied
  //-----------------------------------------------------------------------
  virtual ArrayAd<double, 1>
  mapped_state(const ArrayAd<double, 1>& retrieval_values) const
  {
    // default is do nothing.
    return retrieval_values;
  }

  //-----------------------------------------------------------------------
  /// Calculation of initial retrieval view of coeffs with mapping applied
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 1>
  retrieval_state(const ArrayAd<double, 1>& initial_values) const
  {
    // default is do nothing.
    return initial_values;
  }

  //-----------------------------------------------------------------------
  /// Number of values in the retrieval view of a state with N values.
  /// The default calls retrieval_state with N ones (not zeros, which have
  /// no logarithm). A mapping that keeps something of the state it is given
  /// needs its own version.
  //-----------------------------------------------------------------------

  virtual int retrieval_size(int N) const;

  //-----------------------------------------------------------------------
  /// A copy of a mapping that keeps something of the state retrieval_state
  /// was given (StateMappingAtIndexes keeps the values that aren't
  /// retrieved), null for one that doesn't. An object with a state takes
  /// the copy, so that one mapping can be given to several objects.
  //-----------------------------------------------------------------------

  virtual boost::shared_ptr<StateMapping> copy_if_stateful() const
  {
    return nullptr;
  }

  //-----------------------------------------------------------------------
  /// Convert a jacobian in the mapped state to the retrieval state.
  //-----------------------------------------------------------------------
  virtual blitz::Array<double, 2>
  jacobian_retrieval(const blitz::Array<double, 1>& x,
                     const blitz::Array<double, 2>& jacobian_mapped) const;

  //-----------------------------------------------------------------------
  /// Index for the state vector name. Most of the time this is the
  /// same as the retrieval_state_index, but this might be different
  /// for mapping that a subset (e.g., StateMappingAtIndexes).
  //-----------------------------------------------------------------------
  virtual int state_vector_name_index(const int retrieval_state_index) const
  {
    // For most classes, this is just retrieval_state_index. Derived
    // classes can override this, see for example
    // StateMappingAtIndexes
    return retrieval_state_index;
  }

  //-----------------------------------------------------------------------
  /// Assigned mapping name
  //-----------------------------------------------------------------------

  virtual std::string name() const { return "state mapping"; }

  void print(std::ostream& Os) const
  {
    Os << "StateMapping\n"
       << "  name: " << name() << "\n";
  }
private:
  FP_SERIALIZABLE();
};

inline StateMapping::~StateMapping() = default;
}

FP_EXPORT_KEY(StateMapping);

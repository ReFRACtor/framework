%include "fp_common.i"

%{
#include "state_vector.h"
%}

%base_import(generic_object)
%import "observer.i"
%import "array_ad.i"

%fp_shared_ptr(FullPhysics::StateVector);
%fp_shared_ptr(FullPhysics::Observable<FullPhysics::StateVector>);
%fp_shared_ptr(FullPhysics::Observer<FullPhysics::StateVector>);

%feature("director") FullPhysics::Observer<FullPhysics::StateVector>;

namespace FullPhysics {
%template(ObserverStateVector) FullPhysics::Observer<FullPhysics::StateVector>;
%template(ObservableStateVector) FullPhysics::Observable<FullPhysics::StateVector>;

class StateVector: public Observable<StateVector> {
public:
  StateVector();
    
  virtual void add_observer(Observer<StateVector>& Obs);
  virtual void remove_observer(Observer<StateVector>& Obs);
  virtual void remove_observer(Observer<StateVector>& Obs, bool Keep_state_when_removed);
  void clear_observers(bool Keep_state_when_removed=false);
  %python_attribute(keep_state_when_removed, bool);
  void attach(Observer<StateVector>& Obs, int Start);
  void check_blocks() const;

  %python_attribute(state, blitz::Array<double, 1>);
  %python_attribute(state_with_derivative, ArrayAd<double, 1>);
  %python_attribute(state_covariance, blitz::Array<double, 2>);
  

  void update_state(const blitz::Array<double, 1>& X);
  void update_state(const blitz::Array<double, 1>& X,
		    const blitz::Array<double, 2>& Cov);
  void update_state(const ArrayAd<double, 1>& X,
		    const blitz::Array<double, 2>& Cov);
    
  %python_attribute_with_set(observer_claimed_size, int);

  %python_attribute_with_set(default_state_vector_name, std::vector<std::string>);

  std::string print_to_string() const;
  std::string print_parent() const;

  %extend {
    std::vector<std::string> _state_vector_name() const 
    {
      blitz::Array<std::string, 1> sn($self->state_vector_name());
      std::vector<std::string> res;
      for(int i = 0; i < sn.extent(blitz::firstDim); ++i) {
	res.push_back(sn(i));
      }
      return res;
    }
    std::vector<std::string> _blocks_name() const
    {
      std::vector<std::string> res;
      for(const auto& b : $self->blocks())
        res.push_back(b.name);
      return res;
    }
    std::vector<int> _blocks_start() const
    {
      std::vector<int> res;
      for(const auto& b : $self->blocks())
        res.push_back(b.start);
      return res;
    }
    std::vector<int> _blocks_length() const
    {
      std::vector<int> res;
      for(const auto& b : $self->blocks())
        res.push_back(b.length);
      return res;
    }
  }

    %pythoncode {
        @property
        def blocks(self):
            '''The parts of the state vector the attached objects use, a list
            of (name, start, length) in the order of start.'''
            return list(zip(self._blocks_name(), self._blocks_start(),
                            self._blocks_length()))

        @property
        def state_vector_name(self):
            return self._state_vector_name()
    }
  %pickle_serialization();
};
}

// Extra code for handling boost serialization/python pickle of
// director classes
%fp_director_serialization(state_vector, ObserverStateVector)


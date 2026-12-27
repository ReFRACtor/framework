#pragma once
#include "sub_state_vector_observer.h"
#include "state_mapping_linear.h"
#include <blitz/array.h>
#include <boost/lexical_cast.hpp>
#include <boost/make_shared.hpp>

namespace FullPhysics {
/****************************************************************/ /**
  It is common to have a class that is an Observable with a set of
  coefficients, a subset of which are updated by changes to the
  StateVector. This class captures this common behavior.
*******************************************************************/
template<class Base>
class SubStateVectorArray : virtual public Base,
                            virtual public SubStateVectorObserver {
public:
  // Note, we use to have constructors for SubStateVectorArray that
  // turn around and call init. Turns out this was causing a problem,
  // since SubStateVectorArray is generally inherited virtual (which
  // is required by boost serialization).
  //
  // This is because of a fairly subtle language rule. In C++ with
  // virtual base classes, the most derived class calls the
  // constructor. So if we have SubStateVectorArray<Foo> -> FooImpBase
  // -> FooExample then only FooExample calls SubStateVectorArray<Foo>
  // constructor. Most of the time this would means
  // SubStateVectorArray *default* constructor will likely be called
  // (see
  // https://stackoverflow.com/questions/9907722/why-is-default-constructor-called-in-virtual-inheritance).
  // This is almost certainly not what is intended, so we instead
  // don't depend on the constructor and instead call the init
  // function.
  //
  // We've removed all the nondefault constructors to keep from
  // accidentally calling them. Instead, use "init".
  //-----------------------------------------------------------------------
  /// Default constructor, should call init if we have Coeff to set.
  //-----------------------------------------------------------------------
  SubStateVectorArray()
  {
    // Default to no Coeff.
    blitz::Array<double, 1> no_coeff;
    init(no_coeff);
  }

  void init(const blitz::Array<double, 1>& Coeff,
            boost::shared_ptr<StateMapping> in_map =
                boost::make_shared<StateMappingLinear>())
  {
    if(Coeff.rows() != 0)
      coeff.reference(in_map->retrieval_state(Coeff.copy()));

    mapping = in_map;

    state_vector_observer_initialize(coeff.rows());
  }

  //-----------------------------------------------------------------------
  /// Special case when Coeff has exactly one row.
  //-----------------------------------------------------------------------
  void init(double Coeff, boost::shared_ptr<StateMapping> in_map =
                              boost::make_shared<StateMappingLinear>())
  {
    blitz::Array<double, 1> coeff_t(1);
    blitz::Array<bool, 1> used_t(1);
    coeff_t(0) = Coeff;
    init(coeff_t, in_map);
  }

  //-----------------------------------------------------------------------
  /// Return state vector name for ith entry in coeff.
  //-----------------------------------------------------------------------

  virtual std::string state_vector_name_i(int i) const
  {
    return "Coeff" + boost::lexical_cast<std::string>(i + 1);
  }

  void
  state_vector_name_sub(blitz::Array<std::string, 1>& Sv_name) const override
  {
    for(int i = 0; i < coeff.rows(); ++i) {
      Sv_name(i) = state_vector_name_i(mapping->state_vector_name_index(i));
    }
  }

  void update_sub_state(const ArrayAd<double, 1>& Sv_sub,
                        const blitz::Array<double, 2>& Cov) override
  {
    // Kept so a hook that rejects the new values (e.g. a negative
    // windspeed) leaves the object as it was, not half updated.
    ArrayAd<double, 1> coeff_old(coeff.copy());
    blitz::Array<double, 2> cov_old(cov);
    if(Sv_sub.rows() > 0) {
      cov.reference(Cov.copy());
      coeff.resize_number_variable(Sv_sub.number_variable());

      for(int i = 0; i < coeff.rows(); ++i) {
        coeff(i) = Sv_sub(i);
      }
    } else {
      cov.resize(0, 0);
      coeff.resize_number_variable(0);
    }

    try {
      update_sub_state_hook();
    } catch(...) {
      // Restored in place, since the value array may be shared
      coeff.resize_number_variable(coeff_old.number_variable());
      coeff.value() = coeff_old.value();
      coeff.jacobian() = coeff_old.jacobian();
      cov.reference(cov_old);
      throw;
    }
    Observable<Base>::notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// Hook for anything a derived class needs to do after coefficient is
  /// updated and before notify_update. Default is nothing.
  //-----------------------------------------------------------------------
  virtual void update_sub_state_hook() {}

  //-----------------------------------------------------------------------
  /// The retrieval view of the coefficients.
  //-----------------------------------------------------------------------

  const ArrayAd<double, 1>& coefficient() const { return coeff; }

  //-----------------------------------------------------------------------
  /// The forward model view of the coefficients with the mapping applied.
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> mapped_state() const
  {
    return state_mapping()->mapped_state(coefficient());
  }

  //-----------------------------------------------------------------------
  /// The covariance of mapped_state(), J C J^T with the covariance C of
  /// the retrieved coefficients and the derivative J of the mapping by
  /// them. 0 for an element that isn't retrieved. Empty if there is no
  /// covariance.
  //-----------------------------------------------------------------------

  blitz::Array<double, 2> mapped_state_covariance() const
  {
    const blitz::Array<double, 2>& c = statevector_covariance();
    if(c.rows() == 0 || c.cols() == 0)
      return blitz::Array<double, 2>(0, 0);
    ArrayAd<double, 1> x(coefficient().rows(), c.rows());
    x.value() = coefficient().value();
    x.jacobian() = 0;
    for(int i = 0; i < x.rows(); ++i)
      x.jacobian()(i, i) = 1;
    ArrayAd<double, 1> m = state_mapping()->mapped_state(x);
    blitz::Array<double, 2> res(m.rows(), m.rows());
    res = 0;
    if(m.is_constant())
      return res;
    const blitz::Array<double, 2> jac(m.jacobian());
    for(int i = 0; i < res.rows(); ++i)
      for(int j = 0; j < res.cols(); ++j)
        for(int k = 0; k < c.rows(); ++k)
          for(int l = 0; l < c.cols(); ++l)
            res(i, j) += jac(i, k) * c(k, l) * jac(j, l);
    return res;
  }

  ArrayAd<double, 1> sub_state_vector_values() const override { return coeff; }

  const boost::shared_ptr<StateMapping> state_mapping() const
  {
    return mapping;
  }

  const blitz::Array<double, 2>& statevector_covariance() const { return cov; }

protected:
  //-----------------------------------------------------------------------
  /// Coefficients.
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> coeff;

  //-----------------------------------------------------------------------
  /// Last covariance matrix updated from the StateVector. If we haven't
  /// updated yet, this will be a 0x0 array.
  //-----------------------------------------------------------------------
  blitz::Array<double, 2> cov;

  //-----------------------------------------------------------------------
  /// StateMapping from internal coefficients to coefficients exposed to retrieval
  //-----------------------------------------------------------------------
  boost::shared_ptr<StateMapping> mapping;

  FP_SERIALIZABLE();
};

template<class Base, class ObservableBase>
class SubStateVectorArray2 : virtual public Base,
                             virtual public SubStateVectorObserver {
public:
  // Note, we use to have constructors for SubStateVectorArray that
  // turn around and call init. Turns out this was causing a problem,
  // since SubStateVectorArray is generally inherited virtual (which
  // is required by boost serialization).
  //
  // This is because of a fairly subtle language rule. In C++ with
  // virtual base classes, the most derived class calls the
  // constructor. So if we have SubStateVectorArray<Foo> -> FooImpBase
  // -> FooExample then only FooExample calls SubStateVectorArray<Foo>
  // constructor. Most of the time this would means
  // SubStateVectorArray *default* constructor will likely be called
  // (see
  // https://stackoverflow.com/questions/9907722/why-is-default-constructor-called-in-virtual-inheritance).
  // This is almost certainly not what is intended, so we instead
  // don't depend on the constructor and instead call the init
  // function.
  //
  // We've removed all the nondefault constructors to keep from
  // accidentally calling them. Instead, use "init".
  //-----------------------------------------------------------------------
  /// Default constructor, should call init if we have Coeff to set.
  //-----------------------------------------------------------------------
  SubStateVectorArray2()
  {
    // Default to no Coeff.
    blitz::Array<double, 1> no_coeff;
    init(no_coeff);
  }

  void init(const blitz::Array<double, 1>& Coeff,
            boost::shared_ptr<StateMapping> in_map =
                boost::make_shared<StateMappingLinear>())
  {
    if(Coeff.rows() != 0)
      coeff.reference(in_map->retrieval_state(Coeff.copy()));

    mapping = in_map;

    state_vector_observer_initialize(coeff.rows());
  }

  //-----------------------------------------------------------------------
  /// Special case when Coeff has exactly one row.
  //-----------------------------------------------------------------------
  void init(double Coeff, boost::shared_ptr<StateMapping> in_map =
                              boost::make_shared<StateMappingLinear>())
  {
    blitz::Array<double, 1> coeff_t(1);
    blitz::Array<bool, 1> used_t(1);
    coeff_t(0) = Coeff;
    init(coeff_t, in_map);
  }

  //-----------------------------------------------------------------------
  /// Return state vector name for ith entry in coeff.
  //-----------------------------------------------------------------------

  virtual std::string state_vector_name_i(int i) const
  {
    return "Coeff" + boost::lexical_cast<std::string>(i + 1);
  }

  void
  state_vector_name_sub(blitz::Array<std::string, 1>& Sv_name) const override
  {
    for(int i = 0; i < coeff.rows(); ++i) {
      Sv_name(i) = state_vector_name_i(mapping->state_vector_name_index(i));
    }
  }

  void update_sub_state(const ArrayAd<double, 1>& Sv_sub,
                        const blitz::Array<double, 2>& Cov) override
  {
    // Kept so a hook that rejects the new values (e.g. a negative
    // windspeed) leaves the object as it was, not half updated.
    ArrayAd<double, 1> coeff_old(coeff.copy());
    blitz::Array<double, 2> cov_old(cov);
    if(Sv_sub.rows() > 0) {
      cov.reference(Cov.copy());
      coeff.resize_number_variable(Sv_sub.number_variable());

      for(int i = 0; i < coeff.rows(); ++i) {
        coeff(i) = Sv_sub(i);
      }
    } else {
      cov.resize(0, 0);
      coeff.resize_number_variable(0);
    }

    try {
      update_sub_state_hook();
    } catch(...) {
      // Restored in place, since the value array may be shared
      coeff.resize_number_variable(coeff_old.number_variable());
      coeff.value() = coeff_old.value();
      coeff.jacobian() = coeff_old.jacobian();
      cov.reference(cov_old);
      throw;
    }
    Observable<ObservableBase>::notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// Hook for anything a derived class needs to do after coefficient is
  /// updated and before notify_update. Default is nothing.
  //-----------------------------------------------------------------------
  virtual void update_sub_state_hook() {}

  //-----------------------------------------------------------------------
  /// The retrieval view of the coefficients.
  //-----------------------------------------------------------------------

  const ArrayAd<double, 1>& coefficient() const { return coeff; }

  //-----------------------------------------------------------------------
  /// The forward model view of the coefficients with the mapping applied.
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> mapped_state() const
  {
    return state_mapping()->mapped_state(coefficient());
  }

  //-----------------------------------------------------------------------
  /// The covariance of mapped_state(), J C J^T with the covariance C of
  /// the retrieved coefficients and the derivative J of the mapping by
  /// them. 0 for an element that isn't retrieved. Empty if there is no
  /// covariance.
  //-----------------------------------------------------------------------

  blitz::Array<double, 2> mapped_state_covariance() const
  {
    const blitz::Array<double, 2>& c = statevector_covariance();
    if(c.rows() == 0 || c.cols() == 0)
      return blitz::Array<double, 2>(0, 0);
    ArrayAd<double, 1> x(coefficient().rows(), c.rows());
    x.value() = coefficient().value();
    x.jacobian() = 0;
    for(int i = 0; i < x.rows(); ++i)
      x.jacobian()(i, i) = 1;
    ArrayAd<double, 1> m = state_mapping()->mapped_state(x);
    blitz::Array<double, 2> res(m.rows(), m.rows());
    res = 0;
    if(m.is_constant())
      return res;
    const blitz::Array<double, 2> jac(m.jacobian());
    for(int i = 0; i < res.rows(); ++i)
      for(int j = 0; j < res.cols(); ++j)
        for(int k = 0; k < c.rows(); ++k)
          for(int l = 0; l < c.cols(); ++l)
            res(i, j) += jac(i, k) * c(k, l) * jac(j, l);
    return res;
  }

  ArrayAd<double, 1> sub_state_vector_values() const override { return coeff; }

  const boost::shared_ptr<StateMapping> state_mapping() const
  {
    return mapping;
  }

  const blitz::Array<double, 2>& statevector_covariance() const { return cov; }

protected:
  //-----------------------------------------------------------------------
  /// Coefficients.
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> coeff;

  //-----------------------------------------------------------------------
  /// Last covariance matrix updated from the StateVector. If we haven't
  /// updated yet, this will be a 0x0 array.
  //-----------------------------------------------------------------------
  blitz::Array<double, 2> cov;

  //-----------------------------------------------------------------------
  /// StateMapping from internal coefficients to coefficients exposed to retrieval
  //-----------------------------------------------------------------------
  boost::shared_ptr<StateMapping> mapping;

  FP_SERIALIZABLE();
};
}

#define SUB_STATE_VECTOR_ARRAY_SERIALIZE(Base, Type)                           \
  template<>                                                                   \
  template<class Archive>                                                      \
  void SubStateVectorArray<Base>::serialize(                                   \
      Archive& ar, [[maybe_unused]] const unsigned int version)                \
  {                                                                            \
    ar& FP_BASE_OBJECT_NVP(SubStateVectorObserver) &                           \
        FP_BASE_OBJECT_NVP(Base) & FP_NVP(coeff) & FP_NVP(cov) &               \
        FP_NVP(mapping);                                                       \
  }                                                                            \
                                                                               \
  FP_IMPLEMENT(Type);

#define SUB_STATE_VECTOR_ARRAY2_SERIALIZE(Base, ObservableBase, Type)          \
  template<>                                                                   \
  template<class Archive>                                                      \
  void SubStateVectorArray2<Base, ObservableBase>::serialize(                  \
      Archive& ar, [[maybe_unused]] const unsigned int version)                \
  {                                                                            \
    ar& FP_BASE_OBJECT_NVP(SubStateVectorObserver) &                           \
        FP_BASE_OBJECT_NVP(Base) & FP_NVP(coeff) & FP_NVP(cov) &               \
        FP_NVP(mapping);                                                       \
  }                                                                            \
                                                                               \
  FP_IMPLEMENT(Type);

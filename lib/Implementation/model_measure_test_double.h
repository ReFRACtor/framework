#ifndef MODEL_MEASURE_TEST_DOUBLE_H
#define MODEL_MEASURE_TEST_DOUBLE_H
// Small ForwardModel and Observation used by the tests of
// ModelMeasureStandard, MaxAPosterioriStandard and
// MaxAPosterioriSqrtConstraint. They are simple enough that what those
// classes calculate can be checked by hand (linear model, diagonal
// covariance), with an optional quadratic term so a finite difference
// check means something.

#include "forward_model.h"
#include "observation.h"
#include "sub_state_vector_observer.h"
#include "state_vector.h"
#include "spectrum.h"
#include <boost/make_shared.hpp>

namespace FullPhysics {

//-----------------------------------------------------------------------
/// The state vector part of the test problem: holds the full state x
/// (with its Jacobian with respect to the state vector).
//-----------------------------------------------------------------------

class TestModelState : public SubStateVectorObserver {
public:
  TestModelState(int N) : SubStateVectorObserver(N) {}
  virtual ~TestModelState() {}
  virtual void update_sub_state(const ArrayAd<double, 1>& Sv_sub,
                                const blitz::Array<double, 2>& UNUSED(Cov))
  { x.reference(Sv_sub.copy()); ++nupdate; }
  virtual ArrayAd<double, 1> sub_state_vector_values() const { return x; }
  virtual void print(std::ostream& Os) const { Os << "TestModelState"; }
  ArrayAd<double, 1> x;
  int nupdate = 0;
};

//-----------------------------------------------------------------------
/// y(i) = sum_j A(i, j) x(j) + B(i) + Q(i) * x(0)^2, in Units, on the
/// wavenumbers Wn. With Constant_radiance the result has no Jacobian.
//-----------------------------------------------------------------------

class TestLinearForwardModel : public ForwardModel {
public:
  TestLinearForwardModel(const boost::shared_ptr<TestModelState>& State,
                         const blitz::Array<double, 2>& A,
                         const blitz::Array<double, 1>& B,
                         const blitz::Array<double, 1>& Q,
                         const blitz::Array<double, 1>& Wn,
                         const Unit& Units = Unit("W / cm^2 / sr / cm^-1"),
                         bool Constant_radiance = false)
    : state(State), a(A.copy()), b(B.copy()), q(Q.copy()), wn(Wn.copy()),
      units(Units), constant_radiance(Constant_radiance)
  {}
  virtual ~TestLinearForwardModel() {}
  virtual void setup_grid() {}
  virtual int num_channels() const { return 1; }
  virtual SpectralDomain spectral_domain(int UNUSED(Sensor_index)) const
  { return SpectralDomain(wn, Unit("cm^-1")); }
  virtual SpectralDomain::TypePreference spectral_domain_type_preference()
    const { return SpectralDomain::PREFER_WAVENUMBER; }
  virtual Spectrum radiance(int UNUSED(Sensor_index),
                            bool Skip_jacobian = false) const
  {
    ++ncall;
    const ArrayAd<double, 1>& x = state->x;
    int nvar = (Skip_jacobian || constant_radiance) ? 0 : x.number_variable();
    ArrayAd<double, 1> y(a.rows(), nvar);
    for(int i = 0; i < a.rows(); ++i) {
      AutoDerivative<double> v = b(i) + q(i) * x(0) * x(0);
      for(int j = 0; j < a.cols(); ++j)
        v += a(i, j) * x(j);
      if(nvar == 0)
        y.value()(i) = v.value();
      else
        y(i) = v;
    }
    return Spectrum(spectral_domain(0), SpectralRange(y, units));
  }
  virtual void print(std::ostream& Os) const
  { Os << "TestLinearForwardModel"; }
  boost::shared_ptr<TestModelState> state;
  blitz::Array<double, 2> a;
  blitz::Array<double, 1> b, q, wn;
  Unit units;
  bool constant_radiance;
  mutable int ncall = 0;
};

//-----------------------------------------------------------------------
/// Measurement Y with uncertainty Unc on the wavenumbers Wn. With a
/// State and a C, the measurement depends on the state as Y + C x (the
/// way refractor-muses applies calibration corrections to the
/// measurement rather than to the model).
//-----------------------------------------------------------------------

class TestObservation : public Observation {
public:
  TestObservation(const blitz::Array<double, 1>& Y,
                  const blitz::Array<double, 1>& Unc,
                  const blitz::Array<double, 1>& Wn,
                  const Unit& Units = Unit("W / cm^2 / sr / cm^-1"),
                  const boost::shared_ptr<TestModelState>& State =
                  boost::shared_ptr<TestModelState>(),
                  const blitz::Array<double, 2>& C = blitz::Array<double, 2>())
    : y(Y.copy()), unc(Unc.copy()), wn(Wn.copy()), units(Units),
      state(State), c(C.copy())
  {}
  virtual ~TestObservation() {}
  virtual int num_channels() const { return 1; }
  virtual SpectralDomain spectral_domain(int UNUSED(Sensor_index)) const
  { return SpectralDomain(wn, Unit("cm^-1")); }
  virtual Spectrum radiance(int UNUSED(Sensor_index),
                            bool Skip_jacobian = false) const
  {
    if(!state)
      return Spectrum(spectral_domain(0), SpectralRange(y, units, unc));
    const ArrayAd<double, 1>& x = state->x;
    int nvar = Skip_jacobian ? 0 : x.number_variable();
    ArrayAd<double, 1> r(y.rows(), nvar);
    for(int i = 0; i < y.rows(); ++i) {
      AutoDerivative<double> v = y(i);
      for(int j = 0; j < c.cols(); ++j)
        v += c(i, j) * x(j);
      if(nvar == 0)
        r.value()(i) = v.value();
      else
        r(i) = v;
    }
    return Spectrum(spectral_domain(0), SpectralRange(r, units, unc));
  }
  virtual void print(std::ostream& Os) const { Os << "TestObservation"; }
  blitz::Array<double, 1> y, unc, wn;
  Unit units;
  boost::shared_ptr<TestModelState> state;
  blitz::Array<double, 2> c;
};

}
#endif

// Probe: the residual of a MaxAPosterioriSqrtConstraint after set_state,
// the way refractor-muses' CostFunction.set_state uses it (parameters
// set, then the saved model, Jacobians and measurement given back).
// set_state doesn't restore the measurement error covariance Se, and
// measurement_eval returns early once the measurement is set, so the
// residual (uncert_weighted_model_measure_diff, res /= sqrt(Se)) divides
// an array of 4 by an empty one.
//
// Origin: plan FT4, triage A1, bug 113. The non-crashing half
// (Se is empty after set_state) is the expected failure
// max_a_posteriori_sqrt_constraint/set_state_measurement_error_cov.
//
// Build and run from the top of the source tree, in the framework pixi
// environment of the build, against the build directory's library (it
// uses the test doubles of lib/Implementation/model_measure_test_double.h):
//   B=../framework-build/build-debug; R=lib
//   $CXX -std=gnu++17 -g -pthread -DBZ_DEBUG -I$B -I$R -I$R/Support \
//     -I$R/Interface -I$R/Implementation -I$R/StateMapping \
//     -I$R/RadiativeTransfer -I$CONDA_PREFIX/include \
//     script/bug_hunt/sqrt_constraint_set_state_probe.cc \
//     -L$B/lib -lrefractor -lblitz -Wl,-rpath,$B/lib \
//     -Wl,-rpath,$CONDA_PREFIX/lib -Wl,-rpath-link,$CONDA_PREFIX/lib \
//     -o probe && ./probe
// Result of 2026-12-07 (Debug build, -DBZ_DEBUG): the original's residual
// prints, then "Se after set_state has 0 elements (the original 4)", then
// Blitz's "Incompatible shapes detected: (4) (0)" for
// BZ_MATHFN_SCOPE(sqrt)(A) and an abort in blitz/globeval.cc.
#include "max_a_posteriori_sqrt_constraint.h"
#include "nlls_max_a_posteriori.h"
#include "state_mapping_linear.h"
#include "model_measure_test_double.h"
#include <iostream>

using namespace FullPhysics;
using namespace blitz;

int main()
{
  auto sv = boost::make_shared<StateVector>();
  auto state = boost::make_shared<TestModelState>(2);
  sv->add_observer(*state);
  Array<double, 2> a(4, 2);
  a = 1, 2,
      0, 1,
      3, -1,
      1, 1;
  Array<double, 1> b(4), q(4), wn(4), y(4), unc(4), z(2), za(2);
  b = 0;
  q = 0;
  wn = 1, 2, 3, 4;
  y = 5, 1.5, 2, 3;
  unc = 0.5, 1, 2, 1;
  z = 1, 0.5;
  za = 0.5, 0.25;
  Array<double, 2> s(2, 2);
  s = 2, 1,
      0, 3;
  auto fm = boost::make_shared<TestLinearForwardModel>(state, a, b, q, wn);
  auto obs = boost::make_shared<TestObservation>(y, unc, wn);
  auto m = boost::make_shared<MaxAPosterioriSqrtConstraint>(fm, obs, sv, za,
                                                            s);
  NLLSMaxAPosteriori p(m);
  p.parameters(z);
  std::cout << "residual of the original: " << p.residual() << "\n";
  bool is_const;
  Array<double, 1> mv, msv;
  Array<double, 2> kv, mjv, kxv, mjxv;
  m->get_state(is_const, mv, kv, msv, mjv, kxv, mjxv);

  auto m2 = boost::make_shared<MaxAPosterioriSqrtConstraint>(fm, obs, sv, za,
                                                             s);
  NLLSMaxAPosteriori p2(m2);
  p2.parameters(z);
  m2->set_state(is_const, mv, kv, msv, mjv, kxv, mjxv);
  std::cout << "Se after set_state has " << m2->measurement_error_cov().rows()
            << " elements (the original " << m->measurement_error_cov().rows()
            << ")\n";
  std::cout << "residual after set_state: " << std::flush;
  std::cout << p2.residual() << "\n";
  return 0;
}

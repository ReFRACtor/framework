#ifndef FUNCTION_PROBLEM_TEST_DOUBLE_H
#define FUNCTION_PROBLEM_TEST_DOUBLE_H
#include "fp_exception.h"
#include "nlls_problem.h"
#include "nlls_problem_state.h"
#include <boost/make_shared.hpp>
#include <cmath>
#include <functional>
#include <limits>

namespace FullPhysics {
// A small problem from two functions, which counts its residual evaluations
// and stops a solver that never ends
class FunctionProblem : virtual public NLLSProblem,
                        virtual public NLLSProblemState {
public:
  std::function<blitz::Array<double, 1>(const blitz::Array<double, 1>&)> f;
  std::function<blitz::Array<double, 2>(const blitz::Array<double, 1>&)> df;
  int nres = 0, npar = 0;
  int residual_size() const override { return nres; }
  int expected_parameter_size() const override { return npar; }
  blitz::Array<double, 1> residual() override
  {
    if(R.size() <= 0) {
      assert_parameter_set_correctly();
      increment_num_cost_evaluations();
      if(num_cost_evaluations() > 1000)
        throw Exception("the solver does not end");
      R.reference(f(X));
    }
    return R.copy();
  }
  blitz::Array<double, 2> jacobian() override
  {
    if(J.size() <= 0) {
      assert_parameter_set_correctly();
      increment_num_der1_evaluations();
      J.reference(df(X));
    }
    return J.copy();
  }
  void print(std::ostream& Os) const override { Os << "FunctionProblem"; }
};

// log(x0) + 3 and x1 - 2. From (1, 0) the first full step goes to x0 = -2,
// where the residual is a NaN. The solution is (exp(-3), 2).
inline boost::shared_ptr<FunctionProblem> nan_at_trial()
{
  auto p = boost::make_shared<FunctionProblem>();
  p->nres = p->npar = 2;
  p->f = [](const blitz::Array<double, 1>& x) {
    blitz::Array<double, 1> r(2);
    r = (x(0) > 0 ? std::log(x(0)) + 3 :
                    std::numeric_limits<double>::quiet_NaN()),
    x(1) - 2;
    return r;
  };
  p->df = [](const blitz::Array<double, 1>& x) {
    blitz::Array<double, 2> j(2, 2);
    j = 1 / x(0), 0, 0, 1;
    return j;
  };
  blitz::Array<double, 1> x0(2);
  x0 = 1, 0;
  p->parameters(x0);
  return p;
}

// x - 1 with a Jacobian of the wrong sign: every step makes it worse
inline boost::shared_ptr<FunctionProblem> wrong_jacobian()
{
  auto p = boost::make_shared<FunctionProblem>();
  p->nres = p->npar = 1;
  p->f = [](const blitz::Array<double, 1>& x) {
    blitz::Array<double, 1> r(1);
    r = x(0) - 1;
    return r;
  };
  p->df = [](const blitz::Array<double, 1>&) {
    blitz::Array<double, 2> j(1, 1);
    j = -1;
    return j;
  };
  blitz::Array<double, 1> x0(1);
  x0 = 0;
  p->parameters(x0);
  return p;
}
}
#endif

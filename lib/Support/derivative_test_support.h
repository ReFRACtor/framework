#pragma once
// Helpers for unit tests of functions that calculate derivatives using
// AutoDerivative or ArrayAd (geocal's derivative_test_support.h, adapted
// to C++14 and framework's StateVector). These compare the derivative a
// function calculates with a central finite difference of its value.
// This is independent of how the derivative was calculated, so it
// survives changes to the implementation.
//
// Tolerances are relative to the largest derivative in each column (so a
// derivative that is exactly zero is not a problem), plus an absolute
// floor for a column that is zero or nearly so.

#include "unit_test_support.h"
#include "auto_derivative.h"
#include "array_ad.h"
#include "state_vector.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

namespace FullPhysics {

/// Function of several scalar variables, returning a scalar.
using ScalarAdFunction = std::function<AutoDerivative<double>(
    const std::vector<AutoDerivative<double>>&)>;

/// Function of an array of variables, returning an array.
using ArrayAdFunction =
    std::function<ArrayAd<double, 1>(const ArrayAd<double, 1>&)>;

//-----------------------------------------------------------------------
/// Compare a Jacobian Calc (from AutoDerivative, or a formula) with a
/// finite difference Fd of the same shape. Element (i, j) passes if
///
///   |Calc(i, j) - Fd(i, j)| <= Rel_tol * (largest |Fd| in column j)
///                              + Abs_tol
///
/// Each column is scaled by itself, so a column of large derivatives
/// doesn't hide errors in a column of small ones. Abs_tol is the floor
/// for a column that is zero or nearly so: it should be about the
/// rounding error of the finite difference (values / step), not the size
/// of the derivative. With Rel_tol well below 0.5, a derivative of the
/// wrong sign, or off by a factor of 2, fails. Returns the largest error
/// relative to its column's scale.
//-----------------------------------------------------------------------

inline double check_jacobian(
    const blitz::Array<double, 2>& Calc, const blitz::Array<double, 2>& Fd,
    double Rel_tol, double Abs_tol, const std::string& Msg = "",
    const std::vector<std::string>& Col_name = std::vector<std::string>())
{
  BOOST_REQUIRE_MESSAGE(
      Calc.rows() == Fd.rows() && Calc.cols() == Fd.cols() && Calc.size() > 0,
      Msg << ": Jacobian is " << Calc.rows() << " x " << Calc.cols()
          << ", finite difference " << Fd.rows() << " x " << Fd.cols());
  double worst = 0;
  int nbad = 0;
  for(int j = 0; j < Fd.cols(); ++j) {
    double scale = 0;
    for(int i = 0; i < Fd.rows(); ++i)
      scale = std::max(scale, std::abs(Fd(i, j)));
    for(int i = 0; i < Fd.rows(); ++i) {
      double err = std::abs(Calc(i, j) - Fd(i, j));
      bool ok = std::isfinite(Calc(i, j)) && err <= Rel_tol * scale + Abs_tol;
      // Report the first few failures in full, then only count them, so
      // a wrong column doesn't print thousands of lines.
      if(!ok && ++nbad <= 10)
        BOOST_ERROR(
            Msg << ": d f(" << i << ") / d x(" << j << ") is " << Calc(i, j)
                << ", finite difference gives " << Fd(i, j) << " (column scale "
                << scale << ")"
                << (j < static_cast<int>(Col_name.size())
                        ? ", x(j) is " + Col_name[static_cast<std::size_t>(j)]
                        : std::string()));
      if(scale > 0)
        worst = std::max(worst, err / scale);
    }
  }
  if(nbad > 10)
    BOOST_ERROR(Msg << ": " << nbad
                    << " elements of the Jacobian differ "
                       "from the finite difference (the first 10 shown)");
  BOOST_TEST_MESSAGE(Msg << ": largest error relative to its column " << worst);
  return worst;
}

//-----------------------------------------------------------------------
/// Check the derivative that F calculates, at the point X, against a
/// central finite difference. Each of the variables in X is given a
/// gradient with respect to all the variables, so the gradient F
/// returns should be the derivatives with respect to X in order. Also
/// checks that the value from the AutoDerivative evaluation agrees with
/// an evaluation with plain constants (no gradient). Returns the largest
/// absolute derivative found, which a test can use to make sure that it
/// is not testing a function that is accidentally flat.
//-----------------------------------------------------------------------

inline double check_derivative(const ScalarAdFunction& F,
                               const std::vector<double>& X,
                               double Rel_tol = 1e-6, double Step = 1e-6,
                               const std::string& Msg = "")
{
  int n = static_cast<int>(X.size());
  std::vector<AutoDerivative<double>> xad;
  xad.reserve(static_cast<std::size_t>(n));
  for(int i = 0; i < n; ++i)
    xad.emplace_back(X[static_cast<std::size_t>(i)], i, n);
  AutoDerivative<double> f = F(xad);
  BOOST_REQUIRE_MESSAGE(f.number_variable() == n || f.number_variable() == 0,
                        Msg << ": gradient has wrong number of variables "
                            << f.number_variable() << " expected " << n);
  std::vector<AutoDerivative<double>> xconst;
  xconst.reserve(static_cast<std::size_t>(n));
  for(int i = 0; i < n; ++i)
    xconst.emplace_back(X[static_cast<std::size_t>(i)]);
  double fv = F(xconst).value();
  BOOST_CHECK_MESSAGE(std::abs(f.value() - fv) <= 1e-12 * (1 + std::abs(fv)),
                      Msg << ": value with derivative " << f.value()
                          << " differs from value without " << fv);
  blitz::Array<double, 2> calc(1, n), fd(1, n);
  double scale = 0;
  for(int j = 0; j < n; ++j) {
    double h = Step * std::max(1.0, std::abs(X[static_cast<std::size_t>(j)]));
    std::vector<AutoDerivative<double>> xp = xconst, xm = xconst;
    xp[static_cast<std::size_t>(j)] =
        AutoDerivative<double>(X[static_cast<std::size_t>(j)] + h);
    xm[static_cast<std::size_t>(j)] =
        AutoDerivative<double>(X[static_cast<std::size_t>(j)] - h);
    fd(0, j) = (F(xp).value() - F(xm).value()) / (2 * h);
    calc(0, j) = (f.number_variable() == 0 ? 0.0 : f.gradient()(j));
    scale = std::max(scale, std::abs(fd(0, j)));
  }
  // One scale for all the variables (geocal's check_derivative).
  for(int j = 0; j < n; ++j)
    BOOST_CHECK_MESSAGE(
        std::abs(calc(0, j) - fd(0, j)) <= Rel_tol * scale + 1e-10,
        Msg << ": derivative wrt variable " << j << " is " << calc(0, j)
            << ", finite difference gives " << fd(0, j));
  return scale;
}

//-----------------------------------------------------------------------
/// Check the Jacobian that F calculates, at the point X, against a
/// central finite difference. F is passed an ArrayAd with n variables
/// and an identity Jacobian, and should return an ArrayAd with
/// derivatives with respect to those variables. Returns the largest
/// absolute derivative found.
//-----------------------------------------------------------------------

inline double check_derivative_array(const ArrayAdFunction& F,
                                     const blitz::Array<double, 1>& X,
                                     double Rel_tol = 1e-6, double Step = 1e-6,
                                     const std::string& Msg = "")
{
  int n = X.rows();
  ArrayAd<double, 1> xad(n, n);
  xad.value() = X;
  xad.jacobian() = 0;
  for(int i = 0; i < n; ++i)
    xad.jacobian()(i, i) = 1.0;
  ArrayAd<double, 1> f = F(xad);
  BOOST_REQUIRE_MESSAGE(f.number_variable() == n || f.is_constant(),
                        Msg << ": Jacobian has " << f.number_variable()
                            << " variables, expected " << n);
  int m = f.rows();
  blitz::Array<double, 2> calc(m, n), fd(m, n);
  double scale = 0;
  for(int j = 0; j < n; ++j) {
    double h = Step * std::max(1.0, std::abs(X(j)));
    blitz::Array<double, 1> xp(X.copy()), xm(X.copy());
    xp(j) += h;
    xm(j) -= h;
    blitz::Array<double, 1> fp = F(ArrayAd<double, 1>(xp, 0)).value();
    blitz::Array<double, 1> fm = F(ArrayAd<double, 1>(xm, 0)).value();
    BOOST_REQUIRE_EQUAL(fp.rows(), m);
    for(int i = 0; i < m; ++i) {
      fd(i, j) = (fp(i) - fm(i)) / (2 * h);
      calc(i, j) = f.is_constant() ? 0.0 : f.jacobian()(i, j);
      scale = std::max(scale, std::abs(fd(i, j)));
    }
  }
  check_jacobian(calc, fd, Rel_tol, 1e-10, Msg);
  return scale;
}

//-----------------------------------------------------------------------
/// One function checked by check_state_vector_jacobian: F returns the
/// value with its Jacobian with respect to the state vector; Value, if
/// given, the value alone (cheaper, e.g. an RT's stokes in place of
/// stokes_and_jacobian), used for the finite difference.
///
/// Nonzero lists the columns (state vector elements) the value is known
/// to depend on: the entry fails if the largest finite difference of one
/// isn't above abs_tol. Without it a column where nothing happens (CO2 in
/// a band it doesn't absorb in) passes as 0 against 0. An entry in which
/// every column stepped is zero compares nothing and fails, unless
/// zero_because says why that is right (and fails if that isn't so).
//-----------------------------------------------------------------------

struct StateVectorJacobianCheck {
  std::string name;
  std::function<ArrayAd<double, 1>()> f;
  double rel_tol;
  double abs_tol;
  std::function<blitz::Array<double, 1>()> value = {};
  std::vector<int> nonzero = {};
  std::string zero_because = {};
};

//-----------------------------------------------------------------------
/// The columns with something to compare: what
/// StateVectorJacobianCheck::nonzero and zero_because say, checked with
/// the finite difference Fd (n columns, those with Step 0 left out).
//-----------------------------------------------------------------------

inline void check_nonzero_columns(const StateVectorJacobianCheck& Check,
                                  const blitz::Array<double, 2>& Calc,
                                  const blitz::Array<double, 2>& Fd,
                                  const blitz::Array<double, 1>& Step)
{
  bool any = false;
  std::ostringstream os;
  for(int j = 0; j < Fd.cols(); ++j)
    if(Step(j) != 0) {
      double scale = max(abs(Fd(blitz::Range::all(), j)));
      any = any || scale > 0 || max(abs(Calc(blitz::Range::all(), j))) > 0;
      os << " " << j << ": " << scale;
    }
  BOOST_TEST_MESSAGE(Check.name << ": largest finite difference by column"
                                << os.str());
  for(int j : Check.nonzero) {
    BOOST_REQUIRE_MESSAGE(j >= 0 && j < Fd.cols() && Step(j) != 0,
                          Check.name << ": column " << j
                                     << " should not be zero, but isn't "
                                        "stepped");
    BOOST_CHECK_MESSAGE(
        max(abs(Fd(blitz::Range::all(), j))) > Check.abs_tol,
        Check.name << ": the finite difference with respect to x(" << j
                   << ") is not above the absolute tolerance " << Check.abs_tol
                   << ", so the column isn't checked");
  }
  if(Check.zero_because.empty())
    BOOST_CHECK_MESSAGE(any, Check.name << ": every column is zero, so nothing "
                                           "is compared");
  else
    BOOST_CHECK_MESSAGE(!any, Check.name
                                  << ": the Jacobian isn't zero, though it "
                                     "should be because "
                                  << Check.zero_because);
}

//-----------------------------------------------------------------------
/// The framework form: the derivative with respect to a StateVector.
/// Sv is updated to X (all its observers are notified), and each F,
/// which reads objects attached to Sv, returns a value with a Jacobian
/// with respect to the state vector. Then each element j of the state
/// is moved by +- Step(j) and every function evaluated again, giving a
/// central finite difference, which check_jacobian compares with the
/// Jacobian. Sv is left at X.
///
/// Step has one element per state vector element (the configuration
/// fixtures' epsilon is such an array). A step of 0 leaves that column
/// out of the comparison (to keep a test with an expensive F short).
///
/// All the functions are evaluated after each update, so what they share
/// (e.g., the optical depth an atmosphere caches for a wavenumber) is
/// computed once per step. The finite difference only needs values: with
/// Fd_without_jacobian (the default) the perturbed states are given to
/// Sv with no Jacobian, so the objects don't carry derivatives there,
/// which in a Debug build is many times faster.
//-----------------------------------------------------------------------

inline void
check_state_vector_jacobian(StateVector& Sv, const blitz::Array<double, 1>& X,
                            const blitz::Array<double, 1>& Step,
                            const std::vector<StateVectorJacobianCheck>& Checks,
                            bool Fd_without_jacobian = true)
{
  using blitz::Range;
  int n = X.rows();
  BOOST_REQUIRE_EQUAL(Step.rows(), n);
  int nchk = static_cast<int>(Checks.size());
  Sv.update_state(X);
  blitz::Array<double, 2> cov(Sv.state_covariance().copy());
  std::vector<blitz::Array<double, 2>> calc(static_cast<std::size_t>(nchk)),
      fd(static_cast<std::size_t>(nchk));
  std::vector<bool> ok(static_cast<std::size_t>(nchk), true);
  for(int c = 0; c < nchk; ++c) {
    const auto& e = Checks[static_cast<std::size_t>(c)];
    try {
      ArrayAd<double, 1> f(e.f().copy());
      int m = f.rows();
      if(m == 0 || !(f.number_variable() == n || f.is_constant())) {
        BOOST_ERROR(e.name << ": " << m << " values with a Jacobian of "
                           << f.number_variable()
                           << " variables, the state "
                              "vector has "
                           << n);
        ok[static_cast<std::size_t>(c)] = false;
        continue;
      }
      // The value function must give the same value as F, or the
      // finite difference would be of another function.
      if(e.value) {
        blitz::Array<double, 1> v(e.value().copy());
        BOOST_CHECK_MESSAGE(
            v.rows() == m &&
                max(abs(v - f.value())) <= 1e-10 * (1 + max(abs(f.value()))),
            e.name << ": the value function differs from the value with "
                      "the Jacobian");
      }
      calc[static_cast<std::size_t>(c)].resize(m, n);
      fd[static_cast<std::size_t>(c)].resize(m, n);
      calc[static_cast<std::size_t>(c)] = 0;
      fd[static_cast<std::size_t>(c)] = 0;
      if(!f.is_constant())
        calc[static_cast<std::size_t>(c)] = f.jacobian();
    } catch(const std::exception& ex) {
      BOOST_ERROR(e.name << " threw: " << ex.what());
      ok[static_cast<std::size_t>(c)] = false;
    }
  }
  auto values_at = [&](const blitz::Array<double, 1>& Xv) {
    if(Fd_without_jacobian)
      Sv.update_state(ArrayAd<double, 1>(Xv), cov);
    else
      Sv.update_state(Xv);
    std::vector<blitz::Array<double, 1>> res(static_cast<std::size_t>(nchk));
    for(int c = 0; c < nchk; ++c)
      if(ok[static_cast<std::size_t>(c)]) {
        const auto& e = Checks[static_cast<std::size_t>(c)];
        try {
          if(e.value)
            res[static_cast<std::size_t>(c)].reference(
                blitz::Array<double, 1>(e.value().copy()));
          else
            res[static_cast<std::size_t>(c)].reference(
                blitz::Array<double, 1>(e.f().value().copy()));
        } catch(const std::exception& ex) {
          BOOST_ERROR(e.name << " threw in the finite difference: "
                             << ex.what());
          ok[static_cast<std::size_t>(c)] = false;
        }
      }
    return res;
  };
  for(int j = 0; j < n; ++j) {
    if(Step(j) == 0)
      continue;
    blitz::Array<double, 1> xp(X.copy()), xm(X.copy());
    xp(j) += Step(j);
    xm(j) -= Step(j);
    std::vector<blitz::Array<double, 1>> fp = values_at(xp);
    std::vector<blitz::Array<double, 1>> fm = values_at(xm);
    for(int c = 0; c < nchk; ++c)
      if(ok[static_cast<std::size_t>(c)]) {
        if(fp[static_cast<std::size_t>(c)].rows() !=
               calc[static_cast<std::size_t>(c)].rows() ||
           fm[static_cast<std::size_t>(c)].rows() !=
               calc[static_cast<std::size_t>(c)].rows()) {
          BOOST_ERROR(Checks[static_cast<std::size_t>(c)].name
                      << ": the number of values changed");
          ok[static_cast<std::size_t>(c)] = false;
          continue;
        }
        fd[static_cast<std::size_t>(c)](Range::all(), j) =
            (fp[static_cast<std::size_t>(c)] -
             fm[static_cast<std::size_t>(c)]) /
            (2 * Step(j));
      }
  }
  Sv.update_state(X);
  std::vector<std::string> names;
  blitz::Array<std::string, 1> nm = Sv.state_vector_name();
  names.reserve(static_cast<std::size_t>(nm.rows()));
  for(int j = 0; j < nm.rows(); ++j)
    names.push_back(nm(j));
  for(int c = 0; c < nchk; ++c)
    if(ok[static_cast<std::size_t>(c)]) {
      // The columns left out are compared as 0 against 0.
      for(int j = 0; j < n; ++j)
        if(Step(j) == 0)
          calc[static_cast<std::size_t>(c)](Range::all(), j) = 0;
      check_nonzero_columns(Checks[static_cast<std::size_t>(c)],
                            calc[static_cast<std::size_t>(c)],
                            fd[static_cast<std::size_t>(c)], Step);
      check_jacobian(calc[static_cast<std::size_t>(c)],
                     fd[static_cast<std::size_t>(c)],
                     Checks[static_cast<std::size_t>(c)].rel_tol,
                     Checks[static_cast<std::size_t>(c)].abs_tol,
                     Checks[static_cast<std::size_t>(c)].name, names);
    }
}

/// One function.
inline void
check_state_vector_jacobian(StateVector& Sv, const blitz::Array<double, 1>& X,
                            const blitz::Array<double, 1>& Step,
                            const std::function<ArrayAd<double, 1>()>& F,
                            double Rel_tol, double Abs_tol,
                            const std::string& Msg = "")
{
  check_state_vector_jacobian(
      Sv, X, Step,
      std::vector<StateVectorJacobianCheck>{
          {.name = Msg,
           .f = F,
           .rel_tol = Rel_tol,
           .abs_tol = Abs_tol,
           .value = std::function<blitz::Array<double, 1>()>()}});
}

//-----------------------------------------------------------------------
/// An ArrayAd of any rank as a rank 1 ArrayAd, in row-major order (for
/// check_state_vector_jacobian).
//-----------------------------------------------------------------------

template<int D> inline ArrayAd<double, 1> flatten(const ArrayAd<double, D>& A)
{
  ArrayAd<double, 1> res(static_cast<int>(A.value().size()),
                         A.number_variable());
  int i = 0;
  // Copy so the storage order is row-major whatever A's is.
  blitz::Array<double, D> v(A.value().shape());
  v = A.value();
  for(auto it = v.begin(); it != v.end(); ++it, ++i)
    res.value()(i) = *it;
  if(A.number_variable() > 0) {
    blitz::TinyVector<int, D + 1> shp;
    for(int k = 0; k < D; ++k)
      shp(static_cast<unsigned int>(k)) = A.value().extent(k);
    shp(D) = A.number_variable();
    blitz::Array<double, D + 1> jac(shp);
    jac = A.jacobian();
    double* p = jac.dataFirst();
    for(int r = 0; r < res.rows(); ++r)
      for(int c = 0; c < A.number_variable(); ++c)
        res.jacobian()(r, c) = *p++;
  }
  return res;
}

inline ArrayAd<double, 1> flatten(const ArrayAd<double, 1>& A)
{
  return A;
}

} // namespace FullPhysics

#pragma once
#include "array_ad.h"
#include "auto_derivative.h"
#include <boost/test/unit_test.hpp>
#include <blitz/array.h>
#include <sys/stat.h>
#include <cerrno>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <format>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

//-----------------------------------------------------------------------
/// Snapshot ("did this change") checks: a value computed today is
/// written once to a committed file and every later run compares with
/// it. They don't say the value is right, only that it hasn't changed,
/// which is what a refactoring needs to know (plan FT9).
///
///   BOOST_AUTO_TEST_CASE(radiance)
///   {
///     ...
///     REFRACTOR_CHECK_SNAPSHOT("radiance", rad.value());
///     REFRACTOR_CHECK_SNAPSHOT_TOL("jacobian", rad.jacobian(), 1e-8);
///   }
///
/// The file is test/unit/data/expected/snapshot/<suite>/<case>/<name>.txt
/// (plain text, so a change shows as a diff). With the environment
/// variable REFRACTOR_UPDATE_SNAPSHOTS set the check writes the file
/// instead of comparing (and says so in the log); commit the files and
/// review the diff. A missing file fails with that hint.
///
/// Numbers compare with a relative tolerance, |a - e| <= Tol * scale
/// (default 1e-10): builds differ in the last digits (Debug, Release, -O0,
/// sanitizers, compilers). The scale is the largest expected magnitude:
///
///  - of the whole array for a scalar or a rank 1 array;
///  - of each column of the last axis for rank 2 and more. The last axis
///    of a Jacobian is the state vector, whose columns differ by ten and
///    more orders of magnitude: one scale for the array would leave all
///    but the largest unchecked. A column that is zero must stay zero.
///
/// A rank 1 array with one element per state vector element has the same
/// problem and no column to take a scale from. Give the scale of every
/// element (an array of the value's shape) with
///
///     REFRACTOR_CHECK_SNAPSHOT_SCALE("state", x, 1e-6, sigma);
///
/// the a priori sigma for a state, 1 / sigma for a gradient, the variance
/// itself for a variance, sqrt(C_ii C_jj) for a covariance
/// (covariance_scale). Not each element's own size where some elements
/// are only rounding noise.
///
/// A Jacobian that went through an RT keeps fewer digits than the 1e-10:
/// a change of the state in the last place moves some columns by 2e-10 of
/// their largest element. Use rt_jacobian_tol (1e-8) for those:
///
///     check_snapshot_ad("stokes", stk, 1e-10, rt_jacobian_tol);
///
/// Shapes and the number of values in the file must match exactly; NaN
/// matches only NaN. Strings compare exactly.
///
/// Make snapshot values with the reduced ABSCO tables in
/// test/unit/data/in/absco (the default configuration), so the test
/// passes on every machine. A value that is wrong today because of a
/// known bug gets a comment naming the bug-list row: fixing the bug is
/// expected to change it.
//-----------------------------------------------------------------------

namespace FullPhysics {
namespace SnapshotDetail {

inline bool update_mode()
{
  return std::getenv("REFRACTOR_UPDATE_SNAPSHOTS") != nullptr;
}

inline std::string snapshot_dir()
{
  const char* srcdir = std::getenv("abs_top_srcdir");
  if(!srcdir)
    BOOST_FAIL("abs_top_srcdir is not set (the global fixture sets it)");
  return std::string(srcdir) + "/test/unit/data/expected/snapshot";
}

inline void make_dirs(const std::string& Path)
{
  std::string p;
  std::istringstream is(Path);
  std::string part;
  while(std::getline(is, part, '/')) {
    p += part + "/";
    if(part.empty())
      continue;
    if(mkdir(p.c_str(), 0755) != 0 && errno != EEXIST)
      BOOST_FAIL("Can't create directory " + p);
  }
}

// <suite>/<case> of the running test case.
inline std::string test_case_path()
{
  const boost::unit_test::test_case& tc =
      boost::unit_test::framework::current_test_case();
  const boost::unit_test::test_suite& ts =
      boost::unit_test::framework::get<boost::unit_test::test_suite>(
          tc.p_parent_id);
  return std::string(ts.p_name.get()) + "/" + std::string(tc.p_name.get());
}

// A Name with a '/' is a full "<suite>/<case>/<name>" (to compare with
// another test case's snapshot); otherwise it belongs to the running case.
inline std::string file_name(const std::string& Name)
{
  if(Name.contains('/'))
    return snapshot_dir() + "/" + Name + ".txt";
  return snapshot_dir() + "/" + test_case_path() + "/" + Name + ".txt";
}

// A snapshot is a shape and a list of numbers, or a string.
struct Snapshot {
  bool is_string = false;
  std::string text;
  std::vector<int> shape;
  std::vector<double> data;
};

inline void write(const std::string& Name, const Snapshot& S)
{
  std::string fname = file_name(Name);
  make_dirs(fname.substr(0, fname.rfind('/')));
  std::ofstream out(fname);
  if(!out)
    BOOST_FAIL("Can't write snapshot " + fname);
  if(S.is_string) {
    out << "string\n" << S.text;
  } else {
    out << "shape";
    for(int e : S.shape)
      out << " " << e;
    out << "\n" << std::setprecision(17);
    for(double v : S.data)
      out << v << "\n";
  }
  BOOST_TEST_MESSAGE("Wrote snapshot " << fname);
}

// The contents of a snapshot file. False, with the reason in Err, unless it
// is complete: a file cut short would otherwise compare only what is left.
inline bool parse(std::istream& In, const std::string& Fname, Snapshot& S,
                  std::string& Err)
{
  std::string kind;
  std::getline(In, kind);
  if(kind == "string") {
    S.is_string = true;
    std::ostringstream os;
    os << In.rdbuf();
    S.text = os.str();
    return true;
  }
  std::istringstream hs(kind);
  std::string word;
  hs >> word;
  if(word != "shape") {
    Err = "snapshot file " + Fname + " doesn't start with 'shape' or 'string'";
    return false;
  }
  std::size_t size = 1;
  while(hs >> word) {
    char* end = nullptr;
    long e = std::strtol(word.c_str(), &end, 10);
    if(*end != '\0' || e < 0 || e > std::numeric_limits<int>::max()) {
      Err = std::format("snapshot file {} has a bad shape: {}", Fname, kind);
      return false;
    }
    S.shape.push_back(static_cast<int>(e));
    size *= static_cast<std::size_t>(e);
  }
  std::string line;
  while(std::getline(In, line)) {
    if(line.find_first_not_of(" \t\r") == std::string::npos)
      continue;
    // istream can't read "nan" or "inf", and strtod takes the decimal point
    // of the C locale
    const char* b = line.data() + line.find_first_not_of(" \t\r+");
    const char* e = line.data() + line.size();
    double v = 0;
    const std::from_chars_result r = std::from_chars(b, e, v);
    S.data.push_back(v);
    if(r.ec != std::errc() ||
       std::string_view(r.ptr, e).find_first_not_of(" \t\r") !=
           std::string_view::npos) {
      Err = std::format("snapshot file {} has a line that isn't a number: {}",
                        Fname, line);
      return false;
    }
  }
  if(S.data.size() != size) {
    std::ostringstream os;
    os << "snapshot file " << Fname << " has " << S.data.size()
       << " values, its shape needs " << size;
    Err = os.str();
    return false;
  }
  return true;
}

inline bool read(const std::string& Name, Snapshot& S, std::string& Err)
{
  std::string fname = file_name(Name);
  std::ifstream in(fname);
  if(!in) {
    Err = "no snapshot file " + fname +
          " (run with REFRACTOR_UPDATE_SNAPSHOTS=1 "
          "to write it, then review and commit it)";
    return false;
  }
  return parse(in, fname, S, Err);
}

// What the tolerance of each element is relative to: the largest expected
// magnitude of its column of the last axis (rank 2 and more) or of the array.
inline std::vector<double> default_scale(const Snapshot& Expected)
{
  std::size_t ncol = Expected.shape.size() >= 2
                         ? static_cast<std::size_t>(Expected.shape.back())
                         : 1;
  std::vector<double> col(ncol, 0.0), res(Expected.data.size());
  for(std::size_t i = 0; i < Expected.data.size(); ++i)
    if(std::isfinite(Expected.data[i]))
      col[i % ncol] = std::max(col[i % ncol], std::abs(Expected.data[i]));
  for(std::size_t i = 0; i < res.size(); ++i)
    res[i] = col[i % ncol];
  return res;
}

// Scale, when given, has the shape of the value.
inline boost::test_tools::assertion_result
compare(const std::string& Name, const Snapshot& Got, double Tol,
        const Snapshot* Scale = nullptr)
{
  if(Scale) {
    bool ok = !Got.is_string && !Scale->is_string && Scale->shape == Got.shape;
    for(double v : Scale->data)
      ok = ok && std::isfinite(v) && v >= 0;
    if(!ok) {
      boost::test_tools::assertion_result res(false);
      res.message() << "snapshot " << Name
                    << ": the scale isn't finite, not negative and of the "
                       "value's shape";
      return res;
    }
  }
  if(update_mode()) {
    write(Name, Got);
    return true;
  }
  Snapshot exp;
  boost::test_tools::assertion_result res(false);
  std::string err;
  if(!read(Name, exp, err)) {
    res.message() << err;
    return res;
  }
  if(exp.is_string != Got.is_string) {
    res.message() << "snapshot " << Name << " is a "
                  << (exp.is_string ? "string" : "number array")
                  << ", the value isn't";
    return res;
  }
  if(exp.is_string) {
    if(exp.text == Got.text)
      return true;
    res.message() << "snapshot " << Name << " changed:\nexpected:\n"
                  << exp.text << "\ngot:\n"
                  << Got.text;
    return res;
  }
  if(exp.shape != Got.shape) {
    res.message() << "snapshot " << Name << " changed shape: expected (";
    for(int e : exp.shape)
      res.message() << " " << e;
    res.message() << " ), got (";
    for(int e : Got.shape)
      res.message() << " " << e;
    res.message() << " )";
    return res;
  }
  std::vector<double> scale = Scale ? Scale->data : default_scale(exp);
  for(std::size_t i = 0; i < exp.data.size(); ++i) {
    double e = exp.data[i], g = Got.data[i];
    double allowed = Tol * scale[i] + std::numeric_limits<double>::min();
    bool ok =
        (std::isnan(e) && std::isnan(g)) || (std::isinf(e) && e == g) ||
        (std::isfinite(e) && std::isfinite(g) && std::abs(g - e) <= allowed);
    if(!ok) {
      res.message() << "snapshot " << Name << " changed at flat index " << i
                    << ": expected " << std::setprecision(17) << e << ", got "
                    << g << " (allowed difference " << allowed << ")";
      return res;
    }
  }
  return true;
}

inline Snapshot make(double V)
{
  Snapshot s;
  s.data.push_back(V);
  return s;
}

inline Snapshot make(const std::string& V)
{
  Snapshot s;
  s.is_string = true;
  s.text = V;
  return s;
}

template<class T, int N> inline Snapshot make(const blitz::Array<T, N>& A)
{
  Snapshot s;
  for(int i = 0; i < N; ++i)
    s.shape.push_back(A.extent(i));
  // Row-major order whatever the storage order of A
  blitz::Array<T, N> c(A.shape());
  c = A;
  for(auto i = c.begin(); i != c.end(); ++i)
    s.data.push_back(static_cast<double>(*i));
  return s;
}

template<class E> inline Snapshot make(const blitz::_bz_ArrayExpr<E>& A)
{
  return make(blitz::Array<typename blitz::_bz_ArrayExpr<E>::T_numtype,
                           blitz::_bz_ArrayExpr<E>::rank_>(A));
}

} // namespace SnapshotDetail

/// The tolerance for a Jacobian that went through an RT, see above.
inline constexpr double rt_jacobian_tol = 1e-8;

/// sqrt(C_ii C_jj), the scale of the element (i, j) of a covariance.
inline blitz::Array<double, 2>
covariance_scale(const blitz::Array<double, 2>& Cov)
{
  blitz::Array<double, 2> res(Cov.shape());
  for(int i = 0; i < Cov.rows(); ++i)
    for(int j = 0; j < Cov.cols(); ++j)
      res(i, j) = std::sqrt(Cov(i, i)) * std::sqrt(Cov(j, j));
  return res;
}

//-----------------------------------------------------------------------
/// Check Value (a double, a string, a blitz array or expression) against
/// the snapshot Name of this test case. ArrayAd and AutoDerivative have
/// their own forms below.
//-----------------------------------------------------------------------

template<class T>
inline boost::test_tools::assertion_result
check_snapshot(const std::string& Name, const T& Value, double Tol = 1e-10)
{
  return SnapshotDetail::compare(Name, SnapshotDetail::make(Value), Tol);
}

/// The same with the scale of each element, an array of the value's shape.
template<class T, class S>
inline boost::test_tools::assertion_result
check_snapshot(const std::string& Name, const T& Value, double Tol,
               const S& Scale)
{
  SnapshotDetail::Snapshot s = SnapshotDetail::make(Scale);
  return SnapshotDetail::compare(Name, SnapshotDetail::make(Value), Tol, &s);
}

/// Tol is for the value, Jac_tol for the Jacobian.
template<int N>
inline void check_snapshot_ad(const std::string& Name,
                              const ArrayAd<double, N>& Value, double Tol,
                              double Jac_tol)
{
  BOOST_CHECK(check_snapshot(Name + "_value", Value.value(), Tol));
  BOOST_CHECK(check_snapshot(Name + "_jacobian", Value.jacobian(), Jac_tol));
}

template<int N>
inline void check_snapshot_ad(const std::string& Name,
                              const ArrayAd<double, N>& Value,
                              double Tol = 1e-10)
{
  check_snapshot_ad(Name, Value, Tol, Tol);
}

inline void check_snapshot_ad(const std::string& Name,
                              const AutoDerivative<double>& Value,
                              double Tol = 1e-10)
{
  BOOST_CHECK(check_snapshot(Name + "_value", Value.value(), Tol));
  // Every element is a column of its own, as in the Jacobian of an ArrayAd
  BOOST_CHECK(check_snapshot(Name + "_gradient", Value.gradient(), Tol,
                             blitz::abs(Value.gradient())));
}

} // namespace FullPhysics

#define REFRACTOR_CHECK_SNAPSHOT(Name, Value)                                  \
  BOOST_CHECK(FullPhysics::check_snapshot(Name, Value))
#define REFRACTOR_CHECK_SNAPSHOT_TOL(Name, Value, Tol)                         \
  BOOST_CHECK(FullPhysics::check_snapshot(Name, Value, Tol))
#define REFRACTOR_CHECK_SNAPSHOT_SCALE(Name, Value, Tol, Scale)                \
  BOOST_CHECK(FullPhysics::check_snapshot(Name, Value, Tol, Scale))

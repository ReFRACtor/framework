#ifndef SNAPSHOT_TEST_SUPPORT_H
#define SNAPSHOT_TEST_SUPPORT_H
#include "array_ad.h"
#include "auto_derivative.h"
#include <boost/test/unit_test.hpp>
#include <blitz/array.h>
#include <sys/stat.h>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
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
/// Numbers compare with a relative tolerance scaled by the largest
/// expected magnitude, |a - e| <= Tol * max(|e|) (default 1e-10), plus an
/// absolute floor for an all-zero array: builds differ in the last
/// digits (Debug, Release, -O0, sanitizers, compilers). Shapes must
/// match exactly; NaN matches only NaN. Strings compare exactly.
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
  if(Name.find('/') != std::string::npos)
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
  std::string kind;
  std::getline(in, kind);
  if(kind == "string") {
    S.is_string = true;
    std::ostringstream os;
    os << in.rdbuf();
    S.text = os.str();
    return true;
  }
  std::istringstream hs(kind);
  std::string word;
  hs >> word;
  if(word != "shape") {
    Err = "snapshot file " + fname + " doesn't start with 'shape' or 'string'";
    return false;
  }
  int e;
  while(hs >> e)
    S.shape.push_back(e);
  std::string line;
  while(std::getline(in, line)) {
    if(line.empty())
      continue;
    // istream can't read "nan" or "inf"; strtod can
    S.data.push_back(std::strtod(line.c_str(), nullptr));
  }
  return true;
}

inline boost::test_tools::assertion_result
compare(const std::string& Name, const Snapshot& Got, double Tol)
{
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
  double scale = 0;
  for(double v : exp.data)
    if(std::isfinite(v))
      scale = std::max(scale, std::abs(v));
  double allowed = Tol * scale + std::numeric_limits<double>::min();
  for(std::size_t i = 0; i < exp.data.size(); ++i) {
    double e = exp.data[i], g = Got.data[i];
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

template<int N>
inline void check_snapshot_ad(const std::string& Name,
                              const ArrayAd<double, N>& Value,
                              double Tol = 1e-10)
{
  BOOST_CHECK(check_snapshot(Name + "_value", Value.value(), Tol));
  BOOST_CHECK(check_snapshot(Name + "_jacobian", Value.jacobian(), Tol));
}

inline void check_snapshot_ad(const std::string& Name,
                              const AutoDerivative<double>& Value,
                              double Tol = 1e-10)
{
  BOOST_CHECK(check_snapshot(Name + "_value", Value.value(), Tol));
  BOOST_CHECK(check_snapshot(Name + "_gradient", Value.gradient(), Tol));
}

} // namespace FullPhysics

#define REFRACTOR_CHECK_SNAPSHOT(Name, Value)                                  \
  BOOST_CHECK(FullPhysics::check_snapshot(Name, Value))
#define REFRACTOR_CHECK_SNAPSHOT_TOL(Name, Value, Tol)                         \
  BOOST_CHECK(FullPhysics::check_snapshot(Name, Value, Tol))

#endif

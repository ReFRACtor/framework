// Origin: plan FT4, FT4's general list (serialization support: Blitz
// arrays of every order, boost::rational, optional, std::array). The
// classes' own round trips are in serialize_all_test.cc (FT3); these
// are the free functions they rely on, through the polymorphic archive
// the library writes with (blitz_array_serialize_support.cc instantiates
// them for polymorphic_oarchive and polymorphic_iarchive only).
#include "unit_test_support.h"
#include "blitz_array_serialize_support.h"
#include "auto_derivative.h"
#include "boost_rational_serialize_support.h"
// Origin: F0 step 9, bug 178: a second inclusion checks the include
// guard (it tested one macro and defined another, so this redefined the
// header's templates)
#include "boost_rational_serialize_support.h"
#include <boost/archive/polymorphic_text_iarchive.hpp>
#include <boost/archive/polymorphic_text_oarchive.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/optional.hpp>
#include <array>
#include <optional>
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(blitz_array_serialize_support, GlobalFixture)

namespace {
template<class T> T round_trip(const T& V)
{
  std::ostringstream os;
  {
    boost::archive::polymorphic_text_oarchive oa(os);
    boost::archive::polymorphic_oarchive& poa = oa;
    poa << boost::serialization::make_nvp("v", V);
  }
  T res{};
  std::istringstream is(os.str());
  boost::archive::polymorphic_text_iarchive ia(is);
  boost::archive::polymorphic_iarchive& pia = ia;
  pia >> boost::serialization::make_nvp("v", res);
  return res;
}

// An array with every element different, in C order
template<class T, int N> Array<T, N> filled(const TinyVector<int, N>& Shape)
{
  Array<T, N> a(Shape);
  int k = 0;
  for(auto i = a.begin(); i != a.end(); ++i, ++k)
    *i = static_cast<T>((k % 7) + (k / 7) % 3 + 1);
  return a;
}

template<class T, int N> void check_type_rank(const TinyVector<int, N>& Shape)
{
  Array<T, N> a = filled<T, N>(Shape);
  Array<T, N> r = round_trip(a);
  BOOST_CHECK(all(r.shape() == a.shape()));
  BOOST_CHECK_MESSAGE(all(r == a),
                      "rank " << N << " type " << typeid(T).name());
  // Empty array
  Array<T, N> e;
  Array<T, N> er = round_trip(e);
  BOOST_CHECK_EQUAL(er.size(), 0);
}

template<class T> void check_type()
{
  check_type_rank<T, 1>(TinyVector<int, 1>(5));
  check_type_rank<T, 2>(TinyVector<int, 2>(2, 3));
  check_type_rank<T, 3>(TinyVector<int, 3>(2, 3, 4));
  check_type_rank<T, 4>(TinyVector<int, 4>(2, 1, 3, 2));
  check_type_rank<T, 5>(TinyVector<int, 5>(1, 2, 3, 2, 2));
}
}

// Every element type and rank blitz_array_serialize_support.h declares
// serializable (the others are in more_element_types).
BOOST_AUTO_TEST_CASE(every_type_and_rank)
{
  check_type<double>();
  check_type<int>();
  check_type<char>();
  check_type<bool>();
  Array<std::string, 1> s1(3);
  s1 = "a", "", "with space";
  Array<std::string, 1> r1 = round_trip(s1);
  BOOST_REQUIRE_EQUAL(r1.rows(), 3);
  BOOST_CHECK(all(r1 == s1));
  Array<std::string, 2> s2(2, 2);
  s2 = "a", "b", "c", "d";
  Array<std::string, 2> r2 = round_trip(s2);
  BOOST_CHECK(all(r2 == s2));
  Array<AutoDerivative<double>, 2> ad(2, 2);
  for(int i = 0; i < 2; ++i)
    for(int j = 0; j < 2; ++j)
      ad(i, j) = AutoDerivative<double>(i + 2 * j, i, 2);
  Array<AutoDerivative<double>, 2> adr = round_trip(ad);
  BOOST_REQUIRE_EQUAL(adr.rows(), 2);
  BOOST_CHECK_EQUAL(adr(1, 1).value(), 3);
  BOOST_CHECK_EQUAL(adr(1, 1).gradient()(1), 1);
  BOOST_CHECK_EQUAL(adr(0, 1).gradient()(0), 1);
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(auto_derivative_1d)
{
  Array<AutoDerivative<double>, 1> ad(2);
  ad(0) = AutoDerivative<double>(1.5, 0, 2);
  ad(1) = AutoDerivative<double>(2.5, 1, 2);
  Array<AutoDerivative<double>, 1> r = round_trip(ad);
  BOOST_REQUIRE_EQUAL(r.rows(), 2);
  BOOST_CHECK_EQUAL(r(1).value(), 2.5);
  BOOST_CHECK_EQUAL(r(1).gradient()(1), 1.0);
}

// What is written is the values in C order, so a column-major or
// strided array reads back as an ordinary C-order array with the same
// values. (An array with a nonzero base is refused: nonzero_base.)
BOOST_AUTO_TEST_CASE(layouts)
{
  Array<double, 2> cm(2, 3, ColumnMajorArray<2>());
  cm = 1, 2, 3, 4, 5, 6;
  Array<double, 2> r = round_trip(cm);
  BOOST_CHECK_MATRIX_CLOSE(r, cm);
  BOOST_CHECK(r.isStorageContiguous());

  Array<double, 2> big(4, 6);
  big = 0;
  for(int i = 0; i < 4; ++i)
    for(int j = 0; j < 6; ++j)
      big(i, j) = 10 * i + j;
  Array<double, 2> strided(big(Range(0, 2, 2), Range(1, 5, 2)));
  Array<double, 2> rs = round_trip(strided);
  BOOST_CHECK_MATRIX_CLOSE(rs, strided);

  Array<double, 1> transposed_row(big(2, Range::all()));
  Array<double, 1> rt = round_trip(transposed_row);
  BOOST_CHECK_MATRIX_CLOSE(rt, transposed_row);
}

// Origin: F0 step 9a, bug 187's follow-up (ruling 6, 2026-12-10): the
// archive doesn't record the base, so an array with a nonzero base was
// written as its values and read back with base 0. Saving one now
// throws, and the message names the rank and the base. (The golden entry
// member/blitz_double_1d_base_3 recorded the old behaviour.)
BOOST_AUTO_TEST_CASE(nonzero_base)
{
  auto check_refused = [](const auto& A, const std::string& Msg) {
    try {
      round_trip(A);
      BOOST_ERROR("No exception saving an array with base " << A.base());
    } catch(const Exception& e) {
      BOOST_CHECK_MESSAGE(std::string(e.what()).contains(Msg),
                          "\"" << Msg << "\" not in: " << e.what());
    }
  };
  Array<double, 1> a(Range(3, 5));
  a = 7, 8, 9;
  check_refused(a, "lbound(0) = 3");
  // The base of the second rank only
  Array<int, 2> b(Range(0, 1), Range(-2, 0));
  b = 1;
  check_refused(b, "lbound(1) = -2");
  // A Fortran-ordered array has base 1
  Array<double, 2> f(2, 3, fortranArray);
  f = 1;
  check_refused(f, "lbound(0) = 1");
  Array<AutoDerivative<double>, 1> ad(Range(1, 2));
  ad = AutoDerivative<double>(1.0);
  check_refused(ad, "lbound(0) = 1");
  // A view of an array with base 0 keeps base 0, and is fine
  Array<double, 1> v(5);
  v = 1, 2, 3, 4, 5;
  Array<double, 1> rv = round_trip(Array<double, 1>(v(Range(2, 4))));
  BOOST_CHECK_EQUAL(rv.lbound(0), 0);
  BOOST_CHECK_EQUAL(rv(0), 3);
}

BOOST_AUTO_TEST_CASE(rational_optional_array)
{
  boost::rational<int> q(-3, 7);
  BOOST_CHECK(round_trip(q) == q);
  BOOST_CHECK(round_trip(boost::rational<int>(0)) == boost::rational<int>(0));

  std::optional<double> o(2.5), none;
  BOOST_CHECK(round_trip(o) == o);
  BOOST_CHECK(!round_trip(none));

  std::array<double, 7> a = {{1, 2, 3, 4, 5, 6, 7}};
  BOOST_CHECK(round_trip(a) == a);
}

namespace {
// Write A and read it into Res, which keeps whatever storage and shape it
// had before the read.
template<class T, int N> void save_load(const Array<T, N>& A, Array<T, N>& Res)
{
  std::ostringstream os;
  {
    boost::archive::polymorphic_text_oarchive oa(os);
    boost::archive::polymorphic_oarchive& poa = oa;
    poa << boost::serialization::make_nvp("v", A);
  }
  std::istringstream is(os.str());
  boost::archive::polymorphic_text_iarchive ia(is);
  boost::archive::polymorphic_iarchive& pia = ia;
  pia >> boost::serialization::make_nvp("v", Res);
}
}

// Origin: F0 step 9, bug 187: loading into a column-major (or reversed)
// array kept its storage order and read the values in memory order, so
// they came back scrambled. A loaded array is now always a new row-major
// array with base 0.
BOOST_AUTO_TEST_CASE(load_into_existing_storage)
{
  Array<double, 2> a(2, 3);
  a = 0, 1, 2, 10, 11, 12;
  Array<double, 2> cm(1, 1, ColumnMajorArray<2>());
  save_load(a, cm);
  BOOST_CHECK_MATRIX_CLOSE(cm, a);
  Array<int, 3> a3(2, 3, 4);
  for(int i = 0; i < 2; ++i)
    for(int j = 0; j < 3; ++j)
      for(int k = 0; k < 4; ++k)
        a3(i, j, k) = 100 * i + 10 * j + k;
  Array<int, 3> cm3(2, 3, 4, ColumnMajorArray<3>());
  save_load(a3, cm3);
  BOOST_CHECK(all(cm3 == a3));
  Array<double, 1> v(3);
  v = 1, 2, 3;
  Array<double, 1> rev_target(3);
  rev_target = 0;
  rev_target.reverseSelf(0);
  save_load(v, rev_target);
  BOOST_CHECK_MATRIX_CLOSE(rev_target, v);
  // A reversed array is written in its logical order
  Array<double, 1> r;
  save_load(Array<double, 1>(v.reverse(0)), r);
  BOOST_CHECK_EQUAL(r(0), 3);
  BOOST_CHECK_EQUAL(r(2), 1);
}

// Origin: F0 step 9, bug 187: float, unsigned int, short and unsigned
// short arrays had instantiations but no serialize() (no
// BOOST_SERIALIZATION_SPLIT_FREE line), so they didn't compile as members
BOOST_AUTO_TEST_CASE(more_element_types)
{
  check_type<float>();
  check_type<unsigned int>();
  check_type<short int>();
  check_type<unsigned short int>();
}

// Origin: F0 step 9, bug 177: the typedef for rank 5 AutoDerivative arrays
// said rank 15, so a rank 5 one had no serialize()
BOOST_AUTO_TEST_CASE(auto_derivative_every_rank)
{
  auto ad = [](int k) { return AutoDerivative<double>(k + 0.5, k % 2, 2); };
  auto check = [](const auto& a, const auto& r) {
    BOOST_REQUIRE(all(r.shape() == a.shape()));
    auto i = a.begin();
    auto j = r.begin();
    for(; i != a.end(); ++i, ++j) {
      BOOST_CHECK_EQUAL(j->value(), i->value());
      BOOST_CHECK_MATRIX_CLOSE(j->gradient(), i->gradient());
    }
  };
  Array<AutoDerivative<double>, 3> a3(2, 1, 2);
  Array<AutoDerivative<double>, 4> a4(2, 1, 2, 1);
  Array<AutoDerivative<double>, 5> a5(1, 2, 1, 2, 2);
  int k = 0;
  for(auto& x : a3)
    x = ad(k++);
  for(auto& x : a4)
    x = ad(k++);
  for(auto& x : a5)
    x = ad(k++);
  check(a3, round_trip(a3));
  check(a4, round_trip(a4));
  check(a5, round_trip(a5));
}

BOOST_AUTO_TEST_SUITE_END()

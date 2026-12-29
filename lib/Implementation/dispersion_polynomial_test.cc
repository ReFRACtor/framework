#include "dispersion_polynomial.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include "state_mapping_at_indexes.h"
#include <sstream>
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(dispersion_polynomial, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> coeff(3);
  coeff = 1, 2, 3;
  Array<double, 1> var(10);
  firstIndex i1;
  var = i1 + 1;
  DispersionPolynomial d(coeff, units::inv_cm, var, "Test band");
  ArrayAd<double, 1> res(d.pixel_grid().data_ad());
  // 1 + 2 x + 3 x^2
  Array<double, 1> expect(10);
  expect = 1 + 2 * var + 3 * var * var;
  BOOST_CHECK_MATRIX_CLOSE(res.value(), expect);
}

BOOST_AUTO_TEST_CASE(gosat)
{
  // This captures results expected from an old GOSAT run.

  Array<double, 1> coeff(2);
  coeff = 1.28695614e+04, 1.99492886e-01;
  Array<double, 1> var(1805);
  firstIndex i1;
  var = i1 + 1;
  DispersionPolynomial d(coeff, units::inv_cm, var, "Test band");
  StateVector sv;
  sv.add_observer(d);
  Array<double, 1> x(2);
  x = coeff;
  sv.update_state(x);
  ArrayAd<double, 1> res(d.pixel_grid().data_ad());
  IfstreamCs expected(test_data_dir() + "expected/dispersion_polynomial/gosat");
  Array<double, 1> pwn_expect;
  expected >> pwn_expect;
  BOOST_CHECK_MATRIX_CLOSE_TOL(res.value(), pwn_expect, 1e-6);
  Array<double, 1> sv0(sv.state().copy());
  Array<double, 2> jac = res.jacobian().copy();
  Array<double, 1> epsilon(2);
  epsilon = 0.01, 1e-4;
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) -= epsilon(i) / 2;
    sv.update_state(svn);
    Array<double, 1> pwn_mn(d.pixel_grid().data());
    Array<double, 1> svn2(sv0.copy());
    svn2(i) += epsilon(i) / 2;
    sv.update_state(svn2);
    Array<double, 1> pwn_pl(d.pixel_grid().data());
    Array<double, 1> jacfd(pwn_mn.shape());
    jacfd = (pwn_pl - pwn_mn) / epsilon(i);
    BOOST_CHECK_MATRIX_CLOSE_TOL(jacfd, jac(Range::all(), i), 1e-6);
  }
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(constructors_and_identifier)
{
  Array<double, 1> coeff(3);
  coeff = 1, 2, 3;
  Array<double, 1> var(10);
  firstIndex i1;
  var = i1 + 1;
  DispersionPolynomial d(coeff, units::inv_cm, var, "Test band");
  // The constructor with the unit as a string, and the one with
  // ArrayWithUnit, give the same grid
  DispersionPolynomial ds(coeff, "cm^-1", var, "Test band");
  DispersionPolynomial dw(ArrayWithUnit<double, 1>(coeff, units::inv_cm), var,
                          "Test band");
  BOOST_CHECK_MATRIX_CLOSE(ds.pixel_grid().data(), d.pixel_grid().data());
  BOOST_CHECK_MATRIX_CLOSE(dw.pixel_grid().data(), d.pixel_grid().data());
  REFRACTOR_CHECK_SNAPSHOT("pixel_grid", d.pixel_grid().data());
  BOOST_CHECK(check_snapshot("sub_state_identifier", d.sub_state_identifier()));
}

// Origin: F0 step 9a, bug 191. Each constructor honours the mapping it
// is given: the constructor with a Unit dropped it (Mapping) and
// retrieved every coefficient. With StateMappingAtIndexes only the
// flagged coefficients are retrieved, the pixel grid is that of all
// three, and print shows all three.
BOOST_AUTO_TEST_CASE(constructor_mapping)
{
  Array<double, 1> coeff(3);
  coeff = 1, 2, 3;
  Array<double, 1> var(10);
  firstIndex i1;
  var = i1 + 1;
  Array<bool, 1> flag(3);
  flag = true, false, true;
  DispersionPolynomial dref(coeff, units::inv_cm, var, "Test band");
  std::vector<boost::shared_ptr<DispersionPolynomial>> dl = {
      boost::make_shared<DispersionPolynomial>(
          coeff, units::inv_cm, var, "Test band",
          boost::make_shared<StateMappingAtIndexes>(flag)),
      boost::make_shared<DispersionPolynomial>(
          coeff, "cm^-1", var, "Test band",
          boost::make_shared<StateMappingAtIndexes>(flag)),
      boost::make_shared<DispersionPolynomial>(
          ArrayWithUnit<double, 1>(coeff, units::inv_cm), var, "Test band",
          boost::make_shared<StateMappingAtIndexes>(flag))};
  for(auto& d : dl) {
    BOOST_CHECK_EQUAL(d->state_mapping()->name(), "at_indexes");
    BOOST_CHECK_EQUAL(d->coefficient().rows(), 2);
    BOOST_CHECK_CLOSE(d->coefficient().value()(1), 3.0, 1e-12);
    BOOST_CHECK_MATRIX_CLOSE(d->pixel_grid().data(), dref.pixel_grid().data());
    std::ostringstream os;
    os << *d;
    BOOST_CHECK(os.str().contains("(1, 2, 3)"));
  }
}

BOOST_AUTO_TEST_SUITE_END()

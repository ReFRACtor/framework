#include "pressure_sigma.h"
#include "serialized_configuration_fixture.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "fp_serialize_support.h"
#include "generic_object_map.h"
#include "state_vector.h"

using namespace FullPhysics;
using namespace blitz;

// Test class to make sure that Observer are properly serialized.
namespace FullPhysics {
class TestObserver : public Observer<Pressure> {
public:
  TestObserver() = default;
  void notify_update(const Pressure& P) override
  {
    data = static_cast<int>(P.surface_pressure_value());
  };
  int data{0};
  template<class Archive> void serialize(Archive& ar, const unsigned int)
  {
    ar& FP_BASE_OBJECT_NVP(ObserverPressure) & FP_NVP(data);
  }
};
}

FP_EXPORT_KEY(TestObserver);

FP_IMPLEMENT(TestObserver);

BOOST_FIXTURE_TEST_SUITE(pressure_sigma, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  StateVector sv;
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  double psurf = 10;
  PressureSigma p(a, b, psurf);
  PressureSigma p2(a.reverse(blitz::firstDim), b.reverse(blitz::firstDim),
                   psurf, Pressure::PREFER_DECREASING_PRESSURE);
  Array<double, 1> press_grid_expect(3);
  press_grid_expect = 3, 6, 10;
  Array<double, 1> press_grid_expect2(3);
  press_grid_expect2 = 10, 6, 3;
  BOOST_CHECK_CLOSE(p.surface_pressure().value.value(), psurf, 1e-4);
  BOOST_CHECK_CLOSE(p2.surface_pressure().value.value(), psurf, 1e-4);
  BOOST_CHECK_MATRIX_CLOSE(p.pressure_grid().value.value(), press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(p2.pressure_grid().value.value(), press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(
      p.pressure_grid(Pressure::INCREASING_PRESSURE).value.value(),
      press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(
      p.pressure_grid(Pressure::DECREASING_PRESSURE).value.value(),
      press_grid_expect2);
  BOOST_CHECK_MATRIX_CLOSE(
      p.pressure_grid(Pressure::NATIVE_ORDER).value.value(), press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(
      p2.pressure_grid(Pressure::INCREASING_PRESSURE).value.value(),
      press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(
      p2.pressure_grid(Pressure::DECREASING_PRESSURE).value.value(),
      press_grid_expect2);
  BOOST_CHECK_MATRIX_CLOSE(
      p2.pressure_grid(Pressure::NATIVE_ORDER).value.value(),
      press_grid_expect2);
  sv.add_observer(p);
  Array<double, 1> x(1);
  x = 20;
  sv.update_state(x);
  BOOST_CHECK_CLOSE(p.surface_pressure().value.value(), 20, 1e-4);
  press_grid_expect = 6, 12, 20;
  BOOST_CHECK_MATRIX_CLOSE(p.pressure_grid().value.value(), press_grid_expect);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<PressureSigma> p =
      boost::make_shared<PressureSigma>(a, b, psurf);
  boost::shared_ptr<TestObserver> pobs = boost::make_shared<TestObserver>();
  p->add_observer(*pobs);
  std::string d = serialize_write_string(p);
  if(false)
    std::cerr << d;
  boost::shared_ptr<PressureSigma> pr = serialize_read_string<PressureSigma>(d);
  Array<double, 1> press_grid_expect(3);
  press_grid_expect = 3, 6, 10;
  BOOST_CHECK_CLOSE(pr->surface_pressure().value.value(), psurf, 1e-4);
  BOOST_CHECK_MATRIX_CLOSE(pr->pressure_grid().value.value(),
                           press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(
      pr->pressure_grid(Pressure::NATIVE_ORDER).value.value(),
      press_grid_expect);
  // Since TestObserver wasn't serialized, shouldn't have a connection
  // with pr.
  pr->set_surface_pressure(100);
  BOOST_CHECK(fabs(pobs->data - pr->surface_pressure_value()) > 1e-4);
}

BOOST_AUTO_TEST_CASE(serialization2)
{
  // Second serialization, where we have an observer that is serialized.
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  double psurf = 10;
  boost::shared_ptr<GenericObjectMap> m =
      boost::make_shared<GenericObjectMap>();
  (*m)["p"] = boost::make_shared<PressureSigma>(a, b, psurf);
  (*m)["pobs"] = boost::make_shared<TestObserver>();
  m->get<PressureSigma>("p")->add_observer(*m->get<TestObserver>("pobs"));
  std::string d = serialize_write_string(m);
  if(false)
    std::cerr << d;
  boost::shared_ptr<GenericObjectMap> mr =
      serialize_read_string<GenericObjectMap>(d);
  Array<double, 1> press_grid_expect(3);
  press_grid_expect = 3, 6, 10;
  BOOST_CHECK_CLOSE(
      mr->get<PressureSigma>("p")->surface_pressure().value.value(), psurf,
      1e-4);
  BOOST_CHECK_MATRIX_CLOSE(
      mr->get<PressureSigma>("p")->pressure_grid().value.value(),
      press_grid_expect);
  // Since TestObserver was serialized, we should have a connection
  // with tsr->p.
  mr->get<PressureSigma>("p")->set_surface_pressure(100);
  BOOST_CHECK(fabs(mr->get<TestObserver>("pobs")->data -
                   mr->get<PressureSigma>("p")->surface_pressure_value()) <
              1e-4);
}

BOOST_AUTO_TEST_CASE(serialization3)
{
  // third serialization, where we have the opposite order
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 1.0, 0.6, 0.3;
  double psurf = 10;
  boost::shared_ptr<PressureSigma> p = boost::make_shared<PressureSigma>(
      a, b, psurf, Pressure::PREFER_DECREASING_PRESSURE);
  boost::shared_ptr<TestObserver> pobs = boost::make_shared<TestObserver>();
  p->add_observer(*pobs);
  std::string d = serialize_write_string(p);
  if(false)
    std::cerr << d;
  boost::shared_ptr<PressureSigma> pr = serialize_read_string<PressureSigma>(d);
  Array<double, 1> press_grid_expect(3);
  press_grid_expect = 3, 6, 10;
  Array<double, 1> press_grid_expect2(3);
  press_grid_expect2 = 10, 6, 3;
  BOOST_CHECK_CLOSE(pr->surface_pressure().value.value(), psurf, 1e-4);
  BOOST_CHECK_MATRIX_CLOSE(pr->pressure_grid().value.value(),
                           press_grid_expect);
  BOOST_CHECK_MATRIX_CLOSE(
      pr->pressure_grid(Pressure::NATIVE_ORDER).value.value(),
      press_grid_expect2);
  // Since TestObserver wasn't serialized, shouldn't have a connection
  // with pr.
  pr->set_surface_pressure(100);
  BOOST_CHECK(fabs(pobs->data - pr->surface_pressure_value()) > 1e-4);
}

// BOOST_AUTO_TEST_CASE(jacobian)
// {
//   Pressure& p = *config_pressure;
//   StateVector& sv = *config_state_vector;
//   ArrayAd<double, 1> pgrid = p.pressure_grid();
//   Array<double, 1> pgrid0(pgrid.value().copy());
//   Array<double, 2> jac = pgrid.jacobian();
//   Array<double, 1> sv0(sv.state().copy());
//   for(int i = 0; i < sv.state().rows(); ++i) {
//     Array<double, 1> svn(sv0.copy());
//     svn(i) += epsilon(i);
//     sv.update_state(svn);
//     Array<double, 1> jacfd(pgrid0.shape());
//     jacfd = (p.pressure_grid().value() - pgrid0) / epsilon(i);
//     if(false) {			// Can turn this off to dump values,
// 				// if needed for debugging
//       double diff = max(abs(jac(Range::all(), i) - jacfd));
//       if(diff > 0)
// 	std::cerr << i << ": " << jac(Range::all(), i) << "\n"
// 		  << jacfd << "\n"
// 		  << diff << "\n";
//     }
//     BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), i), jacfd, 1e-3);
//   }
// }

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(accessors)
{
  Array<double, 1> a(3), b(3);
  a = 0;
  b = 0.3, 0.6, 1.0;
  PressureSigma p(a, b, 10.0);
  BOOST_CHECK_EQUAL(p.sub_state_identifier(), "surface_pressure");
  BOOST_CHECK(check_snapshot("sub_state_identifier", p.sub_state_identifier()));
  // The covariance is 1, so the uncertainty is its square root
  BOOST_CHECK_CLOSE(p.surface_pressure_uncertainty(), 1.0, 1e-10);
  ArrayAd<double, 1> x(1, 0);
  x.value() = 12.0;
  Array<double, 2> covm(1, 1);
  covm = 9.0;
  p.update_sub_state(x, covm);
  BOOST_CHECK_CLOSE(p.surface_pressure_uncertainty(), 3.0, 1e-10);
  covm = -4.0;
  p.update_sub_state(x, covm);
  // A negative covariance (a failed retrieval) gives no uncertainty
  BOOST_CHECK_EQUAL(p.surface_pressure_uncertainty(), 0.0);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(grid_checks)
{
  Array<double, 1> a(3), b(3), a2(2);
  a = 0;
  b = 0.3, 0.6, 1.0;
  a2 = 0, 0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      PressureSigma(a2, b, 10.0),
      "A and B need to be the same size in PressureSigma constructor");
  // The preferred order is checked when the grid is calculated
  Array<double, 1> a3(3), b3(3);
  a3 = 0, 100, 0;
  b3 = 0.3, 0.6, 1.0;
  PressureSigma p_inc(a3, b3, 10.0);
  CHECK_THROW_EXCEPTION_CONTAINS(
      p_inc.pressure_grid(),
      "At level 2 pressure is smaller: (1 * 10 + 0) = 10 than the value at the "
      "previous level: (0.6 * 10 + 100) = 106");
  PressureSigma p_dec(a3.reverse(blitz::firstDim), b3.reverse(blitz::firstDim),
                      10.0, Pressure::PREFER_DECREASING_PRESSURE);
  CHECK_THROW_EXCEPTION_CONTAINS(
      p_dec.pressure_grid(),
      "At level 1 pressure is larger: (0.6 * 10 + 100) = 106 than the value at "
      "the previous level: (1 * 10 + 0) = 10");
}

// Origin: review pass 1, A14
BOOST_AUTO_TEST_CASE(set_levels_after_use)
{
  Array<double, 1> p(3), p2(4);
  p = 10000, 50000, 100000;
  p2 = 1000, 20000, 80000, 100000;
  PressureSigma pres(p, 100000);
  BOOST_CHECK_EQUAL(pres.number_level(), 3);
  // The grid calculated above stayed
  pres.set_levels_from_grid(p2);
  BOOST_CHECK_EQUAL(pres.number_level(), 4);
  BOOST_CHECK_MATRIX_CLOSE(pres.pressure_grid().value.value(), p2);
  CHECK_THROW_EXCEPTION_CONTAINS(pres.set_levels_from_grid(Array<double, 1>(0)),
                                 "the pressure grid is empty");
}

// Origin: review pass 1, A14
BOOST_AUTO_TEST_CASE(uncertainty_not_retrieved)
{
  Array<double, 1> p(3);
  p = 10000, 50000, 100000;
  PressureSigma pres(p, 100000);
  StateVector sv;
  sv.add_observer(pres);
  Array<double, 1> x(1);
  x = 90000;
  Array<double, 2> cov(1, 1);
  cov = 4;
  sv.update_state(x, cov);
  BOOST_CHECK_CLOSE(pres.surface_pressure_uncertainty(), 2.0, 1e-10);
  // Out of the state vector the covariance is empty
  sv.remove_observer(pres);
  BOOST_CHECK_EQUAL(pres.surface_pressure_uncertainty(), 0.0);
}

BOOST_AUTO_TEST_SUITE_END()

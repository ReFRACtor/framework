#include "aerosol_shape_gaussian.h"
#include "pressure_sigma.h"
#include "state_vector.h"
#include "generic_object_map.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(aerosol_shape_gaussian, MetDataFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  // Arrays defining coeffs
  blitz::Array<double, 1> coeffs(3);

  // Loaded expected results
  IfstreamCs gaussian_expt(test_data_dir() + "expected/aerosol_shape/gaussian");

  // Kahn
  Array<double, 1> kahn_expt;
  gaussian_expt >> kahn_expt;

  coeffs = -3.28341, 1.0, 0.2;
  AerosolShapeGaussian aer_kahn_log =
      AerosolShapeGaussian(pressure, coeffs, "Kahn", false);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      kahn_expt, aer_kahn_log.aerosol_extinction().value(), 1e-14);

  coeffs(0) = exp(coeffs(0));
  AerosolShapeGaussian aer_kahn_lin =
      AerosolShapeGaussian(pressure, coeffs, "Kahn", true);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      kahn_expt, aer_kahn_lin.aerosol_extinction().value(), 1e-14);

  // Water
  Array<double, 1> water_expt;
  gaussian_expt >> water_expt;

  coeffs = -3.28341, 0.75, 0.1;
  AerosolShapeGaussian aer_water_log =
      AerosolShapeGaussian(pressure, coeffs, "Water", false);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      water_expt, aer_water_log.aerosol_extinction().value(), 1e-14);

  coeffs(0) = exp(coeffs(0));
  AerosolShapeGaussian aer_water_lin =
      AerosolShapeGaussian(pressure, coeffs, "Water", true);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      water_expt, aer_water_lin.aerosol_extinction().value(), 1e-14);

  // Ice
  Array<double, 1> ice_expt;
  gaussian_expt >> ice_expt;

  coeffs = -3.28341, 0.3, 0.04;
  AerosolShapeGaussian aer_ice_log =
      AerosolShapeGaussian(pressure, coeffs, "Ice", false);
  BOOST_CHECK_MATRIX_CLOSE_TOL(ice_expt,
                               aer_ice_log.aerosol_extinction().value(), 1e-14);

  coeffs(0) = exp(coeffs(0));
  AerosolShapeGaussian aer_ice_lin =
      AerosolShapeGaussian(pressure, coeffs, "Ice", true);
  BOOST_CHECK_MATRIX_CLOSE_TOL(ice_expt,
                               aer_ice_lin.aerosol_extinction().value(), 1e-14);
}

// Origin: FD3 (bug 30, DC1). Only the pressure changes: the extinction was
// still the one for the old levels.
BOOST_AUTO_TEST_CASE(pressure_changed_alone)
{
  Array<double, 1> a(4), b(4), c(3);
  a = 100, 200, 0, 0;
  b = 0, 0.3, 0.6, 1.0;
  c = -1.0, 0.7, 0.2;
  auto p = boost::make_shared<PressureSigma>(a, b, 1000);
  auto aer = boost::make_shared<AerosolShapeGaussian>(p, c, "Kahn", false);
  const Array<double, 1> before = aer->aerosol_extinction().value().copy();
  p->set_surface_pressure(2000);
  const Array<double, 1> after = aer->aerosol_extinction().value().copy();
  AerosolShapeGaussian fresh(p, c, "Kahn", false);
  BOOST_CHECK_MATRIX_CLOSE(after, fresh.aerosol_extinction().value());
  BOOST_CHECK(max(abs(after - before)) > 1e-3 * max(abs(before)));
  // Also after a round trip through an archive
  auto m = boost::make_shared<GenericObjectMap>();
  (*m)["p"] = p;
  (*m)["a"] = aer;
  auto l = serialize_read_string<GenericObjectMap>(serialize_write_string(m));
  auto p2 = boost::dynamic_pointer_cast<PressureSigma>((*l)["p"]);
  auto a2 = boost::dynamic_pointer_cast<AerosolShapeGaussian>((*l)["a"]);
  BOOST_CHECK_MATRIX_CLOSE(a2->aerosol_extinction().value(), after);
  p2->set_surface_pressure(1000);
  BOOST_CHECK_MATRIX_CLOSE(a2->aerosol_extinction().value(), before);
}

// Origin: FD1 (JPL #63), bug 320. With the pressure in the state vector and
// the aerosol not, the extinction still has the surface pressure's
// derivative; it was an exception.
BOOST_AUTO_TEST_CASE(only_the_pressure_retrieved)
{
  Array<double, 1> a(4), b(4), c(3), x(1);
  a = 100, 200, 0, 0;
  b = 0, 0.3, 0.6, 1.0;
  c = -1.0, 0.7, 0.2;
  x = 1000;
  auto p = boost::make_shared<PressureSigma>(a, b, 1000);
  AerosolShapeGaussian aer(p, c, "Kahn", false);
  StateVector sv;
  sv.add_observer(*p);
  sv.update_state(x);
  const ArrayAd<double, 1> e = aer.aerosol_extinction().copy();
  BOOST_REQUIRE_EQUAL(e.number_variable(), 1);
  x = 1000.01;
  sv.update_state(x);
  const Array<double, 1> up = aer.aerosol_extinction().value().copy();
  x = 999.99;
  sv.update_state(x);
  const Array<double, 1> down = aer.aerosol_extinction().value().copy();
  const Array<double, 1> fd((up - down) / 0.02);
  BOOST_CHECK(max(abs(fd)) > 0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(e.jacobian()(Range::all(), 0), fd,
                               1e-6 * max(abs(fd)));
}

BOOST_AUTO_TEST_SUITE_END()

#include "serialized_configuration_fixture.h"
#include "snapshot_test_support.h"
#include "ground_fixture.h"
// Origin: F0 step 9, bug 183 (a sibling): a second inclusion checks the
// include guard
#include "ground_fixture.h"
#include "state_mapping_at_indexes.h"
#include "state_mapping_log.h"
#include "unit_test_support.h"
#include "array_layout_test_support.h"
#include "state_vector.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(ground_lambertian, GroundFixture)

BOOST_AUTO_TEST_CASE(albedo)
{
  StateVector sv;
  sv.add_observer(*lambertian);
  sv.update_state(lambertian->coefficient().value());

  BOOST_CHECK_CLOSE(
      lambertian->albedo(DoubleWithUnit(13000, units::inv_cm), 0).value(),
      0.51298701298701421, 1e-8);
  BOOST_CHECK_CLOSE(
      lambertian->albedo(DoubleWithUnit(6500, units::inv_cm), 1).value(),
      0.8080495356037154, 1e-8);
  BOOST_CHECK_CLOSE(
      lambertian->albedo(DoubleWithUnit(5000, units::inv_cm), 2).value(),
      0.64563106796116521, 1e-8);

  BOOST_CHECK_CLOSE(lambertian->surface_parameter(13000, 0)(0).value(),
                    0.51298701298701421, 1e-8);
  BOOST_CHECK_CLOSE(lambertian->surface_parameter(6500, 1)(0).value(),
                    0.8080495356037154, 1e-8);
  BOOST_CHECK_CLOSE(lambertian->surface_parameter(5000, 2)(0).value(),
                    0.64563106796116521, 1e-8);
}

// Origin: plan FT9 step 4f, bug list row 137
BOOST_AUTO_TEST_CASE(bad_sensor_index)
{
  // The index is checked before the reference point is read
  CHECK_THROW_EXCEPTION_CONTAINS(
      lambertian->albedo(DoubleWithUnit(13000, units::inv_cm), 3),
      "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(lambertian->reference_point(3),
                                 "Value:           3");
  CHECK_THROW_EXCEPTION_CONTAINS(lambertian->reference_point(-1),
                                 "Value:           -1");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(accessors_and_unit_constructor)
{
  BOOST_CHECK(lambertian->polynomial_unit() == units::inv_cm);
  BOOST_CHECK(lambertian->reference_point(1).units == units::micron);
  REFRACTOR_CHECK_SNAPSHOT("reference_point_1",
                           lambertian->reference_point(1).value);
  BOOST_CHECK(check_snapshot("sub_state_identifier",
                             lambertian->sub_state_identifier()));
  // The constructor that takes the unit of the polynomial
  Array<double, 2> coeffs(3, 2);
  coeffs = 0.5, 1e-5, 0.6, 2e-5, 0.7, 3e-5;
  Array<double, 1> ref(3);
  ref = 0.77, 1.6, 2.06;
  std::vector<std::string> names = {"A", "B", "C"};
  GroundLambertian g(coeffs, ArrayWithUnit<double, 1>(ref, units::micron),
                     Unit("nm^-1"), names);
  BOOST_CHECK(g.polynomial_unit() == Unit("nm^-1"));
  BOOST_CHECK_EQUAL(g.number_spectrometer(), 3);
  BOOST_CHECK_EQUAL(g.number_params(), 2);
  BOOST_CHECK_EQUAL(g.albedo_coefficients(1).rows(), 2);
  BOOST_CHECK_CLOSE(g.albedo_coefficients(1).value()(0), 0.6, 1e-10);
  REFRACTOR_CHECK_SNAPSHOT(
      "albedo_with_unit",
      g.albedo(DoubleWithUnit(6500, units::inv_cm), 1).value());
  // Covariance
  BOOST_CHECK_EQUAL(g.albedo_covariance(0).rows(), 0);
  ArrayAd<double, 1> x(g.coefficient().copy());
  Array<double, 2> cov(x.rows(), x.rows());
  cov = 0;
  for(int i = 0; i < x.rows(); ++i)
    cov(i, i) = i + 1.0;
  g.update_sub_state(x, cov);
  Array<double, 2> c2(g.albedo_covariance(2));
  BOOST_CHECK_EQUAL(c2.rows(), 2);
  BOOST_CHECK_CLOSE(c2(0, 0), 5.0, 1e-10);
  BOOST_CHECK_CLOSE(c2(1, 1), 6.0, 1e-10);
}

// The covariance is the one of the coefficients the class works with, not of
// what is retrieved: J C J^T
// Origin: bug 191, triage T11 and handoff question 29
BOOST_AUTO_TEST_CASE(covariance_with_a_mapping)
{
  Array<double, 2> coeffs(2, 2);
  coeffs = 0.5, 0.01, 0.6, 0.02;
  Array<double, 1> ref(2);
  ref = 0.77, 1.6;
  std::vector<std::string> names = {"A", "B"};
  auto make = [&](const boost::shared_ptr<StateMapping>& m) {
    return boost::make_shared<GroundLambertian>(
        coeffs, ArrayWithUnit<double, 1>(ref, units::micron), names, m);
  };
  // The logarithm is retrieved: d c = c d(log c)
  boost::shared_ptr<GroundLambertian> g =
      make(boost::make_shared<StateMappingLog>());
  ArrayAd<double, 1> x(g->coefficient().copy());
  Array<double, 2> cov(x.rows(), x.rows());
  for(int i = 0; i < x.rows(); ++i)
    for(int j = 0; j < x.rows(); ++j)
      cov(i, j) = (i == j ? 0.1 * (i + 1) : 0.01);
  g->update_sub_state(x, cov);
  Array<double, 2> c1(g->albedo_covariance(1));
  Array<double, 2> e1(2, 2);
  e1 = 0.6 * 0.3 * 0.6, 0.6 * 0.01 * 0.02, 0.02 * 0.01 * 0.6, 0.02 * 0.4 * 0.02;
  BOOST_CHECK_MATRIX_CLOSE_TOL(c1, e1, 1e-12);

  // Only the second coefficient of the first band and the first of the second
  Array<int, 1> index(2);
  index = 1, 2;
  g = make(boost::make_shared<StateMappingAtIndexes>(index));
  ArrayAd<double, 1> x2(g->coefficient().copy());
  BOOST_REQUIRE_EQUAL(x2.rows(), 2);
  Array<double, 2> cov2(2, 2);
  cov2 = 4, 1, 1, 9;
  g->update_sub_state(x2, cov2);
  Array<double, 2> e2(2, 2);
  e2 = 0, 0, 0, 4;
  BOOST_CHECK_MATRIX_CLOSE_TOL(g->albedo_covariance(0), e2, 1e-12);
  e2 = 9, 0, 0, 0;
  BOOST_CHECK_MATRIX_CLOSE_TOL(g->albedo_covariance(1), e2, 1e-12);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(constructor_checks)
{
  Array<double, 2> coeffs(3, 2);
  coeffs = 0.5;
  Array<double, 1> two(2);
  two = 0.77, 1.6;
  Array<double, 1> three(3);
  three = 0.77, 1.6, 2.06;
  std::vector<std::string> names2 = {"A", "B"};
  std::vector<std::string> names3 = {"A", "B", "C"};
  // Both constructors check the sizes of the arguments against each other
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundLambertian(coeffs, ArrayWithUnit<double, 1>(two, units::micron),
                       names3),
      "Number of spectrometers in Spec_coeffs: 3 does not match the number in "
      "Ref_points: 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundLambertian(coeffs, ArrayWithUnit<double, 1>(three, units::micron),
                       names2),
      "Number of spectrometers in Spec_coeffs: 3 does not match the number in "
      "Desc_band_names: 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundLambertian(coeffs, ArrayWithUnit<double, 1>(two, units::micron),
                       units::inv_cm, names3),
      "Number of spectrometers in Spec_coeffs: 3 does not match the number in "
      "Ref_points: 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundLambertian(coeffs, ArrayWithUnit<double, 1>(three, units::micron),
                       units::inv_cm, names2),
      "Number of spectrometers in Spec_coeffs: 3 does not match the number in "
      "Desc_band_names: 2");
}

// The coefficients are the same however the array is stored
// Origin: F1 step 5, bug 234
BOOST_AUTO_TEST_CASE(coefficient_layout)
{
  Array<double, 2> c(2, 3);
  c = 10 * tensor::i + tensor::j + 1;
  Array<double, 1> expect(2 * 3);
  expect = 10 * (tensor::i / 3) + tensor::i % 3 + 1;
  Array<double, 1> ref(2);
  ref = 0.77, 1.6;
  ArrayWithUnit<double, 1> ref_points(ref, units::micron);
  std::vector<std::string> names = {"A", "B"};
  for(const Array<double, 2>& a : array_layouts(c)) {
    BOOST_CHECK_MATRIX_CLOSE(
        GroundLambertian(a, ref_points, names).coefficient().value(), expect);
  }
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_index)
{
  // Python can call these with any index
  const int n = lambertian->coefficient().rows();
  for(int i : {-1, n})
    CHECK_THROW_EXCEPTION_CONTAINS(lambertian->state_vector_name_i(i),
                                   "Value:           " + std::to_string(i));
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ground_lambertian_config,
                         LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(jacobian)
{
  ArrayAd<double, 1> surface = config_ground->surface_parameter(13000, 0);

  BOOST_CHECK_EQUAL(surface.value().rows(), 1);

  // coefficients in file are 0.581982157, 0, so value is just that w/ no wn varying part
  BOOST_CHECK_CLOSE(surface.value()(0), 0.11368391022855645, 1e-6);

  // Slope jacobian should just be 13000-1e4/0.77
  BOOST_CHECK_CLOSE(surface.jacobian()(0, 35), 1, 1e-8);
  BOOST_CHECK_CLOSE(surface.jacobian()(0, 36), 12.987012987014168, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

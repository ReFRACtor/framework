#include "serialized_configuration_fixture.h"
#include "ground_fixture.h"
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

    BOOST_CHECK_CLOSE(lambertian->albedo(DoubleWithUnit(13000, units::inv_cm), 0).value(), 0.51298701298701421, 1e-8);
    BOOST_CHECK_CLOSE(lambertian->albedo(DoubleWithUnit(6500, units::inv_cm), 1).value(), 0.8080495356037154, 1e-8);
    BOOST_CHECK_CLOSE(lambertian->albedo(DoubleWithUnit(5000, units::inv_cm), 2).value(), 0.64563106796116521, 1e-8);

    BOOST_CHECK_CLOSE(lambertian->surface_parameter(13000, 0)(0).value(), 0.51298701298701421, 1e-8);
    BOOST_CHECK_CLOSE(lambertian->surface_parameter(6500, 1)(0).value(), 0.8080495356037154, 1e-8);
    BOOST_CHECK_CLOSE(lambertian->surface_parameter(5000, 2)(0).value(), 0.64563106796116521, 1e-8);
}

// Origin: plan FT9 step 4f, bug list row 137
BOOST_AUTO_TEST_CASE(bad_spec_index)
{
    // The index is checked before the reference point is read
    BOOST_CHECK_EXCEPTION(lambertian->albedo(DoubleWithUnit(13000, units::inv_cm), 3), Exception,
                          MessageContains("Value:           3"));
    BOOST_CHECK_EXCEPTION(lambertian->reference_point(3), Exception,
                          MessageContains("Value:           3"));
    BOOST_CHECK_EXCEPTION(lambertian->reference_point(-1), Exception,
                          MessageContains("Value:           -1"));
}

// The coefficients are the same however the array is stored
// Origin: develop_2_0 bug 234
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

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ground_lambertian_config, LambertianConfigurationFixture)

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




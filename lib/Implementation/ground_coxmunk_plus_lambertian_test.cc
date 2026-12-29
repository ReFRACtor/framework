#include "ground_coxmunk_plus_lambertian.h"
#include "ground_fixture.h"
#include "serialized_configuration_fixture.h"
#include "unit_test_support.h"
#include "state_vector.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(ground_coxmunk_plus_lamb, GroundFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  GroundCoxmunkPlusLambertian ground =
      GroundCoxmunkPlusLambertian(coxmunk, lambertian);

  //Everything here should just be a repeat of the inputs
  for(int idx = 0; idx < 3; idx++) {
    // Windspeed
    BOOST_CHECK_CLOSE(ground.surface_parameter(13000, idx)(0).value(), 7.1,
                      1e-8);
    // Shadowing
    BOOST_CHECK_CLOSE(ground.surface_parameter(13000, idx)(3).value(), 0.0,
                      1e-8);
  }

  // Refractive index
  BOOST_CHECK_CLOSE(ground.surface_parameter(13000, 0)(1).value(), 1.331, 1e-8);
  BOOST_CHECK_CLOSE(ground.surface_parameter(6500, 1)(1).value(), 1.332, 1e-8);
  BOOST_CHECK_CLOSE(ground.surface_parameter(5000, 2)(1).value(), 1.334, 1e-8);

  // Lambertian part
  BOOST_CHECK_CLOSE(ground.surface_parameter(13000, 0)(2).value(),
                    0.51298701298701421, 1e-8);
  BOOST_CHECK_CLOSE(ground.surface_parameter(6500, 1)(2).value(),
                    0.8080495356037154, 1e-8);
  BOOST_CHECK_CLOSE(ground.surface_parameter(5000, 2)(2).value(),
                    0.64563106796116521, 1e-8);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(parts_and_identifier)
{
  GroundCoxmunkPlusLambertian ground(coxmunk, lambertian);
  BOOST_CHECK(ground.coxmunk() == coxmunk);
  BOOST_CHECK(ground.lambertian() == lambertian);
  BOOST_CHECK_EQUAL(ground.sub_state_identifier(),
                    "ground/coxmunk_plus_lambertian");
}

namespace {
class CountGround : public Observer<Ground> {
public:
  void notify_update(const Ground&) override { ++n; }
  int n = 0;
};
}

// Origin: review pass 1, A13
BOOST_AUTO_TEST_CASE(state_update_and_removal)
{
  GroundCoxmunkPlusLambertian ground(coxmunk, lambertian);
  CountGround cnt;
  ground.add_observer(cnt);
  StateVector sv;
  sv.add_observer(ground);
  Array<double, 1> x(sv.observer_claimed_size());
  for(int i = 0; i < x.rows(); ++i)
    x(i) = 1 + i;
  cnt.n = 0;
  sv.update_state(x);
  // The observers of the parts were told, those of the whole not
  BOOST_CHECK(cnt.n > 0);
  BOOST_CHECK_CLOSE(ground.surface_parameter(13000, 0)(0).value(), 1.0, 1e-10);
  // This aborted, slicing an empty state
  sv.remove_observer(ground);
  BOOST_CHECK(ground.surface_parameter(13000, 0).is_constant());
  ground.remove_observer(cnt);
}

// Origin: review pass 1, A13
BOOST_AUTO_TEST_CASE(windspeed_not_retrieved)
{
  // Only the Lambertian part is in the state vector
  GroundCoxmunkPlusLambertian ground(coxmunk, lambertian);
  StateVector sv;
  sv.add_observer(*lambertian);
  Array<double, 1> x(sv.observer_claimed_size());
  x = 0.1;
  sv.update_state(x);
  ArrayAd<double, 1> s = ground.surface_parameter(13000, 0);
  BOOST_REQUIRE_EQUAL(s.number_variable(), x.rows());
  ArrayAd<double, 1> l = lambertian->surface_parameter(13000, 0);
  BOOST_CHECK_CLOSE(s.value()(2), l.value()(0), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE(s.jacobian()(2, Range::all()),
                           l.jacobian()(0, Range::all()));
  BOOST_CHECK_EQUAL(sum(abs(s.jacobian()(0, Range::all()))), 0.0);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ground_coxmunk_plus_lamb_config,
                         CoxmunkPlusLambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(jacobian)
{
  ArrayAd<double, 1> surface = config_ground->surface_parameter(13000, 0);
  BOOST_CHECK_EQUAL(surface.value().rows(), 4);

  BOOST_CHECK_CLOSE(surface.value()(0), 3.1582712862935693, 1e-8);
  BOOST_CHECK_CLOSE(surface.value()(1), 1.331, 1e-8);
  BOOST_CHECK_CLOSE(surface.value()(2), 0.02, 1e-6);
  BOOST_CHECK_CLOSE(surface.value()(3), 0.0, 1e-8);

  // For windspeed
  BOOST_CHECK_CLOSE(surface.jacobian()(0, 35), 1, 1e-8);

  // Lambertian part
  BOOST_CHECK_CLOSE(surface.jacobian()(2, 36), 1, 1e-8);
  BOOST_CHECK_CLOSE(surface.jacobian()(2, 37), 12.987012987014168, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

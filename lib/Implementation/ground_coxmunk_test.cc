#include "ground_fixture.h"
#include "serialized_configuration_fixture.h"
#include "unit_test_support.h"
#include "state_vector.h"
#include "state_mapping_log.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(ground_coxmunk, GroundFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  BOOST_CHECK_CLOSE(coxmunk->windspeed().value(), 7.1, 1e-8);
  BOOST_CHECK_CLOSE(coxmunk->refractive_index(0), 1.331, 1e-8);
  BOOST_CHECK_CLOSE(coxmunk->refractive_index(1), 1.332, 1e-8);
  BOOST_CHECK_CLOSE(coxmunk->refractive_index(2), 1.334, 1e-8);

  //Everything here should just be a repeat of the inputs
  for(int idx = 0; idx < 3; idx++) {
    // windspeed
    BOOST_CHECK_CLOSE(coxmunk->surface_parameter(13000, idx)(0).value(), 7.1,
                      1e-8);
    // lambertian
    BOOST_CHECK_CLOSE(coxmunk->surface_parameter(13000, idx)(2).value(), 0.0,
                      1e-8);
    // shadowing
    BOOST_CHECK_CLOSE(coxmunk->surface_parameter(13000, idx)(3).value(), 0.0,
                      1e-8);
  }

  BOOST_CHECK_CLOSE(coxmunk->surface_parameter(13000, 0)(1).value(), 1.331,
                    1e-8);
  BOOST_CHECK_CLOSE(coxmunk->surface_parameter(6500, 1)(1).value(), 1.332,
                    1e-8);
  BOOST_CHECK_CLOSE(coxmunk->surface_parameter(5000, 2)(1).value(), 1.334,
                    1e-8);
}

// Origin: plan FT9 step 4f, bug list row 138
BOOST_AUTO_TEST_CASE(negative_windspeed)
{
  // A state update to a negative windspeed is refused, and the ground
  // keeps the windspeed it had.
  StateVector sv;
  sv.add_observer(*coxmunk);
  Array<double, 1> x(1);
  x = 5.0;
  sv.update_state(x);
  BOOST_CHECK_CLOSE(coxmunk->windspeed().value(), 5.0, 1e-8);
  x = -1.0;
  CHECK_THROW_EXCEPTION_CONTAINS(sv.update_state(x),
                                 "Windspeed has gone negative: -1");
  BOOST_CHECK_CLOSE(coxmunk->windspeed().value(), 5.0, 1e-8);
  BOOST_CHECK_CLOSE(coxmunk->surface_parameter(13000, 0)(0).value(), 5.0, 1e-8);
}

// Origin: F0 step 9, bug 122 (a sibling of bugs 117 and 122): windspeed(),
// and so the surface parameter the RT gets, was the retrieval view: with
// StateMappingLog log(windspeed), and a Jacobian with respect to the log.
BOOST_AUTO_TEST_CASE(log_mapping)
{
  Array<double, 1> refr_index(3);
  refr_index = 1.331, 1.332, 1.334;
  GroundCoxmunk g(7.1, refr_index, boost::make_shared<StateMappingLog>());
  BOOST_CHECK_CLOSE(g.windspeed().value(), 7.1, 1e-8);
  BOOST_CHECK_CLOSE(g.surface_parameter(13000, 0)(0).value(), 7.1, 1e-8);
  StateVector sv;
  sv.add_observer(g);
  Array<double, 1> x(1);
  x = log(5.0);
  sv.update_state(x);
  BOOST_CHECK_CLOSE(g.windspeed().value(), 5.0, 1e-8);
  // d windspeed / d log(windspeed) = windspeed
  BOOST_CHECK_CLOSE(g.surface_parameter(13000, 0)(0).gradient()(0), 5.0, 1e-8);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(identifier)
{
  BOOST_CHECK_EQUAL(coxmunk->sub_state_identifier(), "ground/coxmunk");
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_sensor_index)
{
  for(int i : {-1, 3}) {
    const std::string msg = "Value:           " + std::to_string(i);
    CHECK_THROW_EXCEPTION_CONTAINS(coxmunk->refractive_index(i), msg);
    CHECK_THROW_EXCEPTION_CONTAINS(coxmunk->surface_parameter(13000, i), msg);
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ground_coxmunk_config, CoxmunkConfigurationFixture)

BOOST_AUTO_TEST_CASE(jacobian)
{
  ArrayAd<double, 1> surface = config_ground->surface_parameter(13000, 0);

  BOOST_CHECK_EQUAL(surface.value().rows(), 4);

  BOOST_CHECK_CLOSE(surface.value()(0), 3.1582712862935693, 1e-8);
  BOOST_CHECK_CLOSE(surface.value()(1), 1.331, 1e-8);
  BOOST_CHECK_CLOSE(surface.value()(2), 0.0, 1e-8);
  BOOST_CHECK_CLOSE(surface.value()(3), 0.0, 1e-8);

  BOOST_CHECK_CLOSE(surface.jacobian()(0, 35), 1, 1e-8);
}

BOOST_AUTO_TEST_SUITE_END()

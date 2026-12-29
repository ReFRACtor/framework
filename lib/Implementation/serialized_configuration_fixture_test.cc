#include "unit_test_support.h"

#ifdef HAVE_LUA
#include "lua_configuration_fixture.h"
#endif

#include "serialized_configuration_fixture.h"

using namespace blitz;
using namespace FullPhysics;

namespace {
const bool DEBUG = false;
}

void check_valid_objects(const ConfigurationFixture& fixture)
{
  // Check that objects are not empty
  BOOST_CHECK(fixture.config_absorber);
  BOOST_CHECK(fixture.config_pressure);
  BOOST_CHECK(fixture.config_aerosol);
  BOOST_CHECK(fixture.config_atmosphere);
  BOOST_CHECK(fixture.config_state_vector);
  BOOST_CHECK(fixture.config_spectral_window);
  int n = fixture.config_state_vector->observer_claimed_size();
  BOOST_CHECK_EQUAL(fixture.config_initial_guess.rows(), n);
  BOOST_CHECK_EQUAL(fixture.config_a_priori.rows(), n);
  BOOST_CHECK_EQUAL(fixture.config_covariance.rows(), n);
  BOOST_CHECK_EQUAL(fixture.config_covariance.cols(), n);
  BOOST_CHECK(fixture.config_instrument);
  BOOST_CHECK(fixture.config_temperature);
  BOOST_CHECK(fixture.config_spectrum_sampling);
  BOOST_CHECK(fixture.config_level_1b);
  BOOST_CHECK(fixture.config_ground);
  BOOST_CHECK(fixture.config_forward_model);
  BOOST_CHECK(fixture.config_observation);
  BOOST_CHECK(fixture.config_rt);
}

void check_epsilon(const ConfigurationFixture& fixture)
{
  blitz::Array<double, 1> epsilon_expected(
      fixture.config_state_vector->observer_claimed_size());

  // Legacy way of configuring epsilon with hard coded indexes
  epsilon_expected = 1e-6;                // Default
  epsilon_expected(Range(0, 19)) = 1e-7;  // CO2 VMR
  epsilon_expected(21) = 1e-3;            // Surface Pressure
  epsilon_expected(22) = 1e-4;            // Temperature
  epsilon_expected(Range(23, 34)) = 1e-8; // Ground + Dispersion

  // For debugging epsilon values
  if(DEBUG) {
    for(int sv_idx = 0; sv_idx < epsilon_expected.rows(); sv_idx++) {
      std::string sv_name =
          fixture.config_state_vector->state_vector_name()(sv_idx);

      std::cerr << sv_idx << ": " << sv_name
                << ", epsilon = " << fixture.epsilon(sv_idx)
                << ", epsilon_expected = " << epsilon_expected(sv_idx) << '\n';
    }
  }

  BOOST_CHECK_MATRIX_CLOSE(epsilon_expected, fixture.epsilon);
}

// Vs_lua is for the comparison with the Lua configurations. They name the CO2
// elements and the aerosols differently, and they calculate the CO2 a priori,
// while the archives have the one of when they were written, before the change
// of FpTime's frac_year (1e-5 relative).
void compare_state_vector(const Array<double, 1>& sv_expt,
                          const Array<double, 1>& sv_test,
                          const Array<std::string, 1>& names_expt,
                          const Array<std::string, 1>& names_test, bool Vs_lua)
{
  BOOST_REQUIRE_EQUAL(sv_expt.rows(), sv_test.rows());
  BOOST_REQUIRE_EQUAL(names_expt.rows(), names_test.rows());

  for(int sv_idx = 0; sv_idx < sv_test.rows(); sv_idx++) {
    if(DEBUG) {
      std::cerr << sv_idx << " Lua:    " << names_expt(sv_idx) << " = "
                << sv_expt(sv_idx) << '\n'
                << sv_idx << " Serial: " << names_test(sv_idx) << " = "
                << sv_test(sv_idx) << '\n';
    }
    if(!Vs_lua)
      BOOST_CHECK_EQUAL(names_expt(sv_idx), names_test(sv_idx));
    bool is_co2 = sv_idx < 20;
    BOOST_CHECK_CLOSE(sv_expt(sv_idx), sv_test(sv_idx),
                      Vs_lua && is_co2 ? 2e-3 : 1e-8);
  }
}

#ifdef HAVE_LUA
void check_state_vs_lua(const SerializedConfigurationFixture& ser_fixture,
                        const LuaConfigurationFixture& lua_fixture)
{
  compare_state_vector(lua_fixture.config_state_vector->state(),
                       ser_fixture.config_state_vector->state(),
                       lua_fixture.config_state_vector->state_vector_name(),
                       ser_fixture.config_state_vector->state_vector_name(),
                       true);
}
#endif

// Origin: review pass 1, T9 (the names were read and not compared)
void check_state_vs_expected(const SerializedConfigurationFixture& ser_fixture,
                             const std::string& expected_name,
                             const std::string& test_data_dir)
{
  // Set to true to update the expected results
  if(false) {
    std::ofstream out(
        test_data_dir +
        "expected/serialized_configuration_fixture/state_vector_" +
        expected_name);
    const StateVector& sv = *ser_fixture.config_state_vector;
    out << std::setprecision(20) << std::scientific;
    out << "# " << expected_name << " state_vector state\n"
        << sv.state() << "\n"
        << "# " << expected_name << " state_vector names\n";
    for(int sv_idx = 0; sv_idx < sv.state().rows(); sv_idx++)
      out << sv.state_vector_name()(sv_idx) << "\n";
  }

  IfstreamCs expt_data(
      test_data_dir +
      "expected/serialized_configuration_fixture/state_vector_" +
      expected_name);

  Array<double, 1> state_expt;
  expt_data >> state_expt;

  // Required to transistion from stream operators to getline
  // Causes stream to ignore up until the next newline
  expt_data.ignore(std::numeric_limits<std::streamsize>::max(), '\n');

  // Delete next empty line then comment line
  std::string discard;
  std::getline(expt_data, discard);
  std::getline(expt_data, discard);

  Array<std::string, 1> names_expt(state_expt.rows());
  for(int sv_idx = 0; sv_idx < state_expt.rows(); sv_idx++) {
    std::string line;
    std::getline(expt_data, line);
    names_expt(sv_idx) = line;
  }

  compare_state_vector(
      state_expt, ser_fixture.config_state_vector->state(), names_expt,
      ser_fixture.config_state_vector->state_vector_name(), false);
}

/****************************************************************/ /**
 Lambertian Fixture
*******************************************************************/

BOOST_FIXTURE_TEST_SUITE(lambertian_configuration_fixture,
                         LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(valid_objects)
{
  check_valid_objects(*this);
}

BOOST_AUTO_TEST_CASE(retrieval_arrays)
{
  IfstreamCs in(test_data_dir() +
                "expected/composite_initial_guess/full_initial_guess");
  Array<double, 1> initial_guess_expt, a_priori_expt;
  Array<double, 2> covariance_expt;
  in >> initial_guess_expt >> a_priori_expt >> covariance_expt;
  BOOST_CHECK_MATRIX_CLOSE(config_initial_guess, initial_guess_expt);
  BOOST_CHECK_MATRIX_CLOSE(config_a_priori, a_priori_expt);
  BOOST_CHECK_MATRIX_CLOSE(config_covariance, covariance_expt);
}

BOOST_AUTO_TEST_CASE(epsilon_check)
{
  check_epsilon(*this);
}

BOOST_AUTO_TEST_CASE(state_check)
{
#ifdef HAVE_LUA
  LuaConfigurationFixture lua_fixture = LuaConfigurationFixture();
  check_state_vs_lua(*this, lua_fixture);
#endif
  check_state_vs_expected(*this, "lambertian", test_data_dir());
}

BOOST_AUTO_TEST_SUITE_END()

/****************************************************************/ /**
 Coxmunk Fixture
*******************************************************************/

BOOST_FIXTURE_TEST_SUITE(coxmunk_configuration_fixture,
                         CoxmunkConfigurationFixture)

BOOST_AUTO_TEST_CASE(valid_objects)
{
  check_valid_objects(*this);
}

BOOST_AUTO_TEST_CASE(epsilon_check)
{
  check_epsilon(*this);
}

BOOST_AUTO_TEST_CASE(state_check)
{
#ifdef HAVE_LUA
  LuaCoxmunkConfigurationFixture lua_fixture = LuaCoxmunkConfigurationFixture();
  check_state_vs_lua(*this, lua_fixture);
#endif
  check_state_vs_expected(*this, "coxmunk", test_data_dir());
}

BOOST_AUTO_TEST_SUITE_END()

/****************************************************************/ /**
 Coxmunk Plus Lambertian Fixture
*******************************************************************/

BOOST_FIXTURE_TEST_SUITE(coxmunk_lambertian_configuration_fixture,
                         CoxmunkPlusLambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(valid_objects)
{
  check_valid_objects(*this);
}

BOOST_AUTO_TEST_CASE(epsilon_check)
{
  check_epsilon(*this);
}

BOOST_AUTO_TEST_CASE(state_check)
{
#ifdef HAVE_LUA
  LuaCoxmunkPlusLambertianConfigurationFixture lua_fixture =
      LuaCoxmunkPlusLambertianConfigurationFixture();
  check_state_vs_lua(*this, lua_fixture);
#endif
  check_state_vs_expected(*this, "coxmunk_lambertian", test_data_dir());
}

BOOST_AUTO_TEST_SUITE_END()

/****************************************************************/ /**
 BRDF Vegetation Fixture
*******************************************************************/

BOOST_FIXTURE_TEST_SUITE(brdf_veg_configuration_fixture,
                         BrdfVegConfigurationFixture)

BOOST_AUTO_TEST_CASE(valid_objects)
{
  check_valid_objects(*this);
}

BOOST_AUTO_TEST_CASE(epsilon_check)
{
  check_epsilon(*this);
}

BOOST_AUTO_TEST_CASE(state_check)
{
#ifdef HAVE_LUA
  LuaBrdfVegConfigurationFixture lua_fixture = LuaBrdfVegConfigurationFixture();
  check_state_vs_lua(*this, lua_fixture);
#endif
  check_state_vs_expected(*this, "brdf_veg", test_data_dir());
}

BOOST_AUTO_TEST_SUITE_END()

/****************************************************************/ /**
 BRDF Soil Fixture
*******************************************************************/

BOOST_FIXTURE_TEST_SUITE(brdf_soil_configuration_fixture,
                         BrdfSoilConfigurationFixture)

BOOST_AUTO_TEST_CASE(valid_objects)
{
  check_valid_objects(*this);
}

BOOST_AUTO_TEST_CASE(epsilon_check)
{
  check_epsilon(*this);
}

BOOST_AUTO_TEST_CASE(state_check)
{
#ifdef HAVE_LUA
  LuaBrdfSoilConfigurationFixture lua_fixture =
      LuaBrdfSoilConfigurationFixture();
  check_state_vs_lua(*this, lua_fixture);
#endif
  check_state_vs_expected(*this, "brdf_soil", test_data_dir());
}

BOOST_AUTO_TEST_SUITE_END()

/****************************************************************/ /**
 Two Broadener Fixture
*******************************************************************/

BOOST_FIXTURE_TEST_SUITE(two_broadener_configuration_fixture,
                         TwoBroadenerConfigurationFixture)

BOOST_AUTO_TEST_CASE(valid_objects)
{
  check_valid_objects(*this);
}

BOOST_AUTO_TEST_CASE(epsilon_check)
{
  check_epsilon(*this);
}

BOOST_AUTO_TEST_CASE(state_check)
{
#ifdef HAVE_LUA
  LuaTwoBroadenerConfigurationFixture lua_fixture =
      LuaTwoBroadenerConfigurationFixture();
  check_state_vs_lua(*this, lua_fixture);
#endif
  check_state_vs_expected(*this, "two_broadener", test_data_dir());
}

BOOST_AUTO_TEST_SUITE_END()

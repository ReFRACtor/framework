#include <iostream>

#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"

#include "connor_cost_function.h"
#include "connor_solver.h"
#include "connor_convergence.h"
#include "model_measure_test_double.h"
#include "observer_count_test_support.h"
#include "observation_level_1b.h"
#include "spectral_window_range.h"
#include "standard_forward_model.h"
#include "snapshot_test_support.h"
#include "spectrum_sampling_fixed_spacing.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(connor_cost_function, LambertianConfigurationFixture)

void check_cost_func(const boost::shared_ptr<ConnorCostFunction>& cost_func, const boost::shared_ptr<StateVector>& state_vector, const string& test_data_dir)
{
    Array<double, 1> state_vec(state_vector->state().copy());

    Array<double, 1> residual;
    Array<double, 1> se;
    Array<double, 2> jacobian;

    cost_func->cost_function(state_vec, residual, se, jacobian);

    Array<double, 1> residual_expt;
    Array<double, 1> se_expt;
    Array<double, 2> jacobian_expt;

    // Writes out expected values when updates are needed
    if (false) {
        std::ofstream out(test_data_dir + "expected/connor_cost_function/all_pixels");
        out << std::setprecision(20) << std::scientific;
        out << "# residual" << std::endl << residual << std::endl;
        out << "# se" << std::endl << se << std::endl;
        out << "# jacobian" << std::endl << jacobian << std::endl;
    }

    IfstreamCs fm_cost_expected(test_data_dir + "expected/connor_cost_function/all_pixels");
    fm_cost_expected >> residual_expt >> se_expt >> jacobian_expt;

    // These have really big numbers in them, so adjust the tolerances
    // here to be more in line with the size (e.g., we don't want to
    // compare 1e23 to be with 1e-8 of the expected value).

    // Numbers like 1e18
    BOOST_CHECK_MATRIX_CLOSE_TOL(residual_expt, residual, 1e18*1e-6);
    // Numbers like 1e34
    BOOST_CHECK_MATRIX_CLOSE_TOL(se_expt, se, 1e34*1e-6);
    // Number like 1e26
    BOOST_CHECK_MATRIX_CLOSE_TOL(jacobian_expt, jacobian, 1e26*1e-6);
}

BOOST_AUTO_TEST_CASE(all_pixels)
{
    REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
    turn_on_logger();             // Have log output show up.

    boost::shared_ptr<ConnorCostFunction> fm_cost_func(new ConnorCostFunction(config_state_vector, config_forward_model, config_observation));

    check_cost_func(fm_cost_func, config_state_vector, test_data_dir());
}

BOOST_AUTO_TEST_CASE(serialization)
{
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  turn_on_logger();             // Have log output show up.

  if(!have_serialize_supported())
    return;
    
  boost::shared_ptr<ConnorCostFunction> fm_cost_func_orig(new ConnorCostFunction(config_state_vector, config_forward_model, config_observation));

  std::string serial_str = serialize_write_string(fm_cost_func_orig);
  boost::shared_ptr<ConnorCostFunction> fm_cost_func_read = serialize_read_string<ConnorCostFunction>(serial_str);

  check_cost_func(fm_cost_func_read, config_state_vector, test_data_dir());
}


// Quick versions of all_pixels and serialization (plan FT9 step 3): the
// configuration's state vector, RT (LsiRt), instrument, spectrum
// sampling, spectrum effects and Level 1b, on the A band's pixels from
// 13144 to 13145.2 cm^-1 instead of all three bands, a high resolution
// spacing of 0.1 cm^-1 instead of 0.01, with the ILS half
// width cut to 6e-5 um (about 1 cm^-1, as
// python/test/executor_retrieval_test.py) so that the high resolution grid
// stays inside the wavenumbers of the reduced ABSCO tables
// (test/unit/data/in/absco, 13139.14 to 13149.13 cm^-1 in the A band) and
// the reduced and the full tables give the same values. Snapshots of
// today's code (bug 11, the long cases' expected file predating
// 48356a2d, didn't change them).
namespace {
// The configuration's SpectrumSamplingFixedSpacing with 0.1 cm^-1
// instead of 0.01: a tenth of the RT calculations (the configuration's
// RT takes 0.1 s a wavenumber in Debug).
boost::shared_ptr<SpectrumSampling> quick_spectrum_sampling()
{
  ArrayWithUnit<double, 1> spacing;
  spacing.value.resize(3);
  spacing.value = 0.1;
  spacing.units = units::inv_cm;
  return boost::make_shared<SpectrumSamplingFixedSpacing>(spacing);
}

boost::shared_ptr<ConnorCostFunction>
quick_cost_function(ConfigurationFixture& F)
{
  ArrayWithUnit<double, 3> swind;
  swind.units = units::inv_cm;
  swind.value.resize(3, 1, 2);
  swind.value = 13144.0, 13145.2,
                0, 0,
                0, 0;
  auto swin = boost::make_shared<SpectralWindowRange>(swind);
  DoubleWithUnit ext(6e-5, units::micron);
  F.config_instrument = F.instrument_with_extension(0, ext);
  auto cfm = boost::dynamic_pointer_cast<StandardForwardModel>
    (F.config_forward_model);
  BOOST_REQUIRE(cfm);
  auto fm = boost::make_shared<StandardForwardModel>
    (F.config_instrument, swin, F.config_rt, quick_spectrum_sampling(),
     cfm->spectrum_effect());
  fm->setup_grid();
  Array<double, 1> hres = fm->spectral_grid()->high_resolution_grid(0).wavenumber();
  BOOST_CHECK(min(hres) > 13139.2);
  BOOST_CHECK(max(hres) < 13149.1);
  auto obs = boost::make_shared<ObservationLevel1b>
    (F.config_level_1b, F.config_instrument, fm->spectral_grid());
  return boost::make_shared<ConnorCostFunction>(F.config_state_vector, fm, obs);
}

// The cost function at the configuration's state against the snapshots
// of Case. The residual is the difference of the model and the measured
// radiance, so it keeps fewer digits than either: relative tolerance 1e-8
// for it and the Jacobian.
void check_quick_cost_func(const ConnorCostFunction& Cost_func,
                           const StateVector& Sv, const std::string& Case)
{
  Array<double, 1> state_vec(Sv.state().copy());
  Array<double, 1> residual;
  Array<double, 1> se;
  Array<double, 2> jacobian;
  Cost_func.cost_function(state_vec, residual, se, jacobian);
  BOOST_CHECK(residual.rows() >= 4);
  REFRACTOR_CHECK_SNAPSHOT_TOL(Case + "/residual", residual, 1e-8);
  REFRACTOR_CHECK_SNAPSHOT_TOL(Case + "/se", se, 1e-10);
  REFRACTOR_CHECK_SNAPSHOT_TOL(Case + "/jacobian", jacobian, 1e-8);
}
}

BOOST_AUTO_TEST_CASE(all_pixels_quick)
{
  // Origin: plan FT9 step 3, quick version of all_pixels
  boost::shared_ptr<ConnorCostFunction> cf = quick_cost_function(*this);
  check_quick_cost_func(*cf, *config_state_vector,
                        "connor_cost_function/all_pixels_quick");
}

BOOST_AUTO_TEST_CASE(serialization_quick)
{
  // Origin: plan FT9 step 3, quick version of serialization
  if(!have_serialize_supported())
    return;
  boost::shared_ptr<ConnorCostFunction> cf_orig = quick_cost_function(*this);
  // Binary rather than the long case's XML: 4 s less in Debug, and the
  // same serialize functions.
  std::string serial_str = serialize_write_binary(cf_orig);
  boost::shared_ptr<ConnorCostFunction> cf_read =
    boost::dynamic_pointer_cast<ConnorCostFunction>(serialize_read_binary(serial_str));
  BOOST_REQUIRE(cf_read);
  // The read cost function updates its own copy of the state vector,
  // to the values of the configuration's.
  check_quick_cost_func(*cf_read, *config_state_vector,
                        "connor_cost_function/all_pixels_quick");
}

// Origin: plan FT4, triage A10. ConnorCostFunction on a small linear
// problem (the test doubles of model_measure_test_double.h), fast, so
// it runs without the long switch the configuration cases need:
//   y = A x + b, A = [1 2; 0 1; 3 -1], b = [0.5 -1 2],
//   measured [5 1.5 2] with uncertainty [0.5 1 2].
namespace {
class ConnorSmallProblem {
public:
  ConnorSmallProblem()
    : sv(boost::make_shared<StateVector>()),
      state(boost::make_shared<TestModelState>(2)),
      a(3, 2), b(3), q(3), wn(3), y(3), unc(3)
  {
    sv->add_observer(*state);
    a = 1, 2,
        0, 1,
        3, -1;
    b = 0.5, -1, 2;
    q = 0;
    wn = 1000, 1001, 1002;
    y = 5, 1.5, 2;
    unc = 0.5, 1, 2;
    // The model in W/m^2/sr/cm^-1, the measurement in W/cm^2/sr/cm^-1:
    // the cost function converts.
    Array<double, 2> am(a * 1e4);
    Array<double, 1> bm(b * 1e4);
    fm = boost::make_shared<TestLinearForwardModel>
      (state, am, bm, q, wn, Unit("W / m^2 / sr / cm^-1"));
    obs = boost::make_shared<TestObservation>(y, unc, wn);
  }
  boost::shared_ptr<StateVector> sv;
  boost::shared_ptr<TestModelState> state;
  Array<double, 2> a;
  Array<double, 1> b, q, wn, y, unc;
  boost::shared_ptr<TestLinearForwardModel> fm;
  boost::shared_ptr<TestObservation> obs;
};
}

BOOST_FIXTURE_TEST_CASE(small_linear_problem, GlobalFixture)
{
  ConnorSmallProblem p;
  ConnorCostFunction cf(p.sv, p.fm, p.obs);
  BOOST_CHECK(cf.observation() == p.obs);
  BOOST_CHECK_EQUAL(cf.print_to_string(), "ConnorCostFunction");
  BOOST_CHECK_EQUAL(base_print<CostFunction>(cf), "CostFunction");
  Array<double, 1> x(2), r, se;
  Array<double, 2> k;
  x = 1, 2;
  cf.cost_function(x, r, se, k);
  // The state vector was updated.
  BOOST_CHECK_MATRIX_CLOSE(p.sv->state(), x);
  Array<double, 1> rexpect(3), seexpect(3);
  rexpect = 0.5, -0.5, 1;
  seexpect = 0.25, 1, 4;
  BOOST_CHECK_MATRIX_CLOSE(r, rexpect);
  BOOST_CHECK_MATRIX_CLOSE(se, seexpect);
  BOOST_CHECK_MATRIX_CLOSE(k, p.a);
}

BOOST_FIXTURE_TEST_CASE(small_linear_problem_solved, GlobalFixture)
{
  // ConnorSolver with ConnorCostFunction gives the maximum a posteriori
  // solution (closed form, numpy; see connor_solver_test.cc).
  ConnorSmallProblem p;
  auto cf = boost::make_shared<ConnorCostFunction>(p.sv, p.fm, p.obs);
  ConnorSolver cs(cf, boost::make_shared<ConnorConvergence>(p.fm, 1e-6, 10,
                                                            4, 1.0));
  Array<double, 1> xa(2);
  Array<double, 2> sa(2, 2);
  xa = 0.5, 1.5;
  sa = 4, 2,
       2, 5;
  BOOST_CHECK(cs.solve(xa, xa, sa));
  Array<double, 1> xexpect(2);
  xexpect = 0.5916849548890516, 1.976956839795172;
  BOOST_CHECK_MATRIX_CLOSE_TOL(cs.x_solution(), xexpect, 1e-10);
  BOOST_CHECK_EQUAL(cs.outcome_flag(), static_cast<int>(FitStatistic::CONVERGE_ALL_BAND_OK));
}

BOOST_FIXTURE_TEST_CASE(no_uncertainty, GlobalFixture)
{
  ConnorSmallProblem p;
  auto obs = boost::make_shared<TestObservation>(p.y, Array<double, 1>(),
                                                 p.wn);
  ConnorCostFunction cf(p.sv, p.fm, obs);
  Array<double, 1> x(2), r, se;
  Array<double, 2> k;
  x = 1, 2;
  BOOST_CHECK_THROW(cf.cost_function(x, r, se, k), Exception);
}

BOOST_AUTO_TEST_SUITE_END()

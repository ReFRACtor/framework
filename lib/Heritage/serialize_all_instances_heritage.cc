// Table entries for the classes kept in Heritage: the Connor solver, the
// initial guess classes and the Level 1b info.
#include "serialize_all_instances.h"
#include "array_with_unit.h"
#include "composite_initial_guess.h"
#include "connor_convergence.h"
#include "connor_cost_function.h"
#include "connor_solver.h"
#include "example_level_1b_info.h"
#include "ifstream_cs.h"
#include "initial_guess_value.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

// The state vector, forward model and observation are left out (null):
// they have entries of their own, and with them each of these archives
// would be the whole 5 MB object graph.
boost::shared_ptr<ConnorCostFunction> connor_cost()
{
  return boost::make_shared<ConnorCostFunction>(
      boost::shared_ptr<StateVector>(), boost::shared_ptr<ForwardModel>(),
      boost::shared_ptr<Observation>());
}

// A solver holding the result of a retrieval
boost::shared_ptr<ConnorSolver> connor_solver()
{
  auto r = boost::make_shared<ConnorSolver>(
      connor_cost(),
      boost::make_shared<ConnorConvergence>(boost::shared_ptr<ForwardModel>(),
                                            2.0, 7, 2, 1.4),
      10.0);
  IfstreamCs in(serialize_test_data_dir() + "in/solver/connor_converged");
  in >> *r;
  return r;
}
}

void FullPhysics::add_serialize_instances_heritage(SerializeInstanceTable& T)
{
  const std::string a = "heritage";
  add_object<InitialGuessValue>(
      T, a, "InitialGuessValue",
      [] {
        auto r = boost::make_shared<InitialGuessValue>();
        Array<double, 1> v(2);
        v = 1, 2;
        Array<double, 2> c(2, 2);
        c = 1, 0, 0, 2;
        r->apriori(v);
        r->apriori_covariance(c);
        return r;
      },
      [](const InitialGuessValue& A, const InitialGuessValue& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.apriori(), B.apriori());
        BOOST_CHECK_MATRIX_CLOSE(A.apriori_covariance(),
                                 B.apriori_covariance());
      });
  add_object<CompositeInitialGuess>(
      T, a, "CompositeInitialGuess",
      [] {
        auto v = boost::make_shared<InitialGuessValue>();
        v->apriori(
            fixture_object<ArrayWithUnit<double, 1>>(lamb, "a_priori")->value);
        v->apriori_covariance(
            fixture_object<ArrayWithUnit<double, 2>>(lamb, "covariance")
                ->value);
        auto r = boost::make_shared<CompositeInitialGuess>();
        r->add_builder(v);
        return r;
      },
      [](const CompositeInitialGuess& A, const CompositeInitialGuess& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.initial_guess(), B.initial_guess());
        BOOST_CHECK_MATRIX_CLOSE(A.apriori_covariance(),
                                 B.apriori_covariance());
      })
      .print_name = "Composite Initial Guess";
  add_object<ExampleLevel1bInfo>(T, a, "ExampleLevel1bInfo", [] {
    return boost::make_shared<ExampleLevel1bInfo>(
        serialize_test_data_dir() + "in/common/l1b_example_data.h5");
  });
  add_object<ConnorSolverState>(
      T, a, "ConnorSolverState",
      [] {
        Array<double, 1> v(2);
        v = 1, 2;
        Array<double, 2> m(2, 2);
        m = 1, 0.5, 0.5, 2;
        return boost::make_shared<ConnorSolverState>(
            v, v, m, m, v, 10, 5, 2, v, v, m, m, v, FitStatistic());
      },
      [](const ConnorSolverState& A, const ConnorSolverState& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.x_i(), B.x_i());
      });
  add_object<ConnorCostFunction>(T, a, "ConnorCostFunction", [] {
    return connor_cost();
  }).round_trip_in = "ConnorSolver";
  add_object<ConnorSolver>(
      T, a, "ConnorSolver", [] { return connor_solver(); },
      [](const ConnorSolver& A, const ConnorSolver& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.x_solution(), B.x_solution());
        BOOST_CHECK_MATRIX_CLOSE(A.aposteriori_covariance(),
                                 B.aposteriori_covariance());
      });
}

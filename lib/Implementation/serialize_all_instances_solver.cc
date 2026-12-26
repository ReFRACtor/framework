// Table entries for the solvers and the problems they solve. The test
// problems (Bard, Meyer) are built by hand, the retrieval ones on the
// lambertian fixture's forward model, observation and state vector.
#include "serialize_all_instances.h"
#include "array_with_unit.h"
#include "bard_ml_problem.h"
#include "bard_nlls_problem.h"
#include "chisq_convergence.h"
#include "connor_convergence.h"
#include "connor_solver_map.h"
#include "cost_minimizer_gsl.h"
#include "fm_nlls_problem.h"
#include "max_a_posteriori_sqrt_constraint.h"
#include "max_a_posteriori_standard.h"
#include "meyer_ml_problem.h"
#include "meyer_nlls_problem.h"
#include "nlls_max_a_posteriori.h"
#include "nlls_max_likelihood.h"
#include "nlls_problem_scaled.h"
#include "nlls_solver_gsl.h"
#include "nlls_solver_gsl_lmder.h"
#include "nlls_solver_gsl_lmsder.h"
#include "nlls_solver_gsl_sm.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

Array<double, 1> x0()
{
  Array<double, 1> x(3);
  x = 1.0, 1.5, 2.0;
  return x;
}

boost::shared_ptr<BardNLLSProblem> bard()
{
  auto r = boost::make_shared<BardNLLSProblem>();
  r->parameters(x0());
  return r;
}

Array<double, 1> bard_meas()
{
  Array<double, 1> m(15);
  m = 0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58, 0.73, 0.96,
  1.34, 2.10, 4.39;
  return m;
}

Array<double, 1> meyer_meas()
{
  Array<double, 1> m(16);
  m = 34780, 28610, 23650, 19630, 16370, 13720, 11540, 9744, 8261, 7030, 6005,
  5147, 4427, 3820, 3307, 2872;
  return m;
}

Array<double, 1> ones(int N)
{
  Array<double, 1> r(N);
  r = 1;
  return r;
}

void check_parameters(const ProblemState& A, const ProblemState& B)
{
  BOOST_CHECK_MATRIX_CLOSE(A.parameters(), B.parameters());
}

// The cost at the stored parameters, from original and copy. cost() isn't
// const (it counts evaluations), and these are throw away instances.
void check_cost(const NLLSProblem& A, const NLLSProblem& B)
{
  BOOST_CHECK_CLOSE(const_cast<NLLSProblem&>(A).cost(),
                    const_cast<NLLSProblem&>(B).cost(), 1e-10);
}

boost::shared_ptr<ForwardModel> fm()
{
  return fixture_object<ForwardModel>(lamb, "forward_model");
}
boost::shared_ptr<Observation> obs()
{
  return fixture_object<Observation>(lamb, "observation");
}
boost::shared_ptr<StateVector> sv()
{
  return fixture_object<StateVector>(lamb, "state_vector");
}
Array<double, 1> apriori()
{
  return fixture_object<ArrayWithUnit<double, 1>>(lamb, "a_priori")
      ->value.copy();
}
Array<double, 2> apriori_cov()
{
  return fixture_object<ArrayWithUnit<double, 2>>(lamb, "covariance")
      ->value.copy();
}
boost::shared_ptr<ConnorConvergence> connor_convergence()
{
  return boost::make_shared<ConnorConvergence>(fm(), 2.0, 7, 2, 1.4);
}

boost::shared_ptr<MaxAPosterioriStandard> map_standard()
{
  return boost::make_shared<MaxAPosterioriStandard>(fm(), obs(), sv(),
                                                    apriori(), apriori_cov());
}

boost::shared_ptr<MaxAPosterioriSqrtConstraint> map_sqrt()
{
  Array<double, 2> cov = apriori_cov();
  Array<double, 2> c(cov.shape());
  c = 0;
  for(int i = 0; i < c.rows(); ++i)
    c(i, i) = 1 / sqrt(cov(i, i));
  return boost::make_shared<MaxAPosterioriSqrtConstraint>(fm(), obs(), sv(),
                                                          apriori(), c);
}

boost::shared_ptr<ConnorSolverMAP> connor_map()
{
  return boost::make_shared<ConnorSolverMAP>(
      boost::make_shared<NLLSMaxAPosteriori>(map_standard()),
      connor_convergence(), 10);
}

boost::shared_ptr<FmNLLSProblem> fm_nlls()
{
  Spectrum r = obs()->radiance_all(true);
  return boost::make_shared<FmNLLSProblem>(
      fm(), sv(), r.spectral_range().data(), r.spectral_range().uncertainty(),
      apriori(), apriori_cov());
}
}

void FullPhysics::add_serialize_instances_solver(SerializeInstanceTable& T)
{
  const std::string a = "solver";
  add_object<BardNLLSProblem>(
      T, a, "BardNLLSProblem", [] { return bard(); },
      [](const BardNLLSProblem& A, const BardNLLSProblem& B) {
        check_parameters(A, B);
        check_cost(A, B);
      });
  add_object<MeyerNLLSProblem>(
      T, a, "MeyerNLLSProblem",
      [] {
        auto r = boost::make_shared<MeyerNLLSProblem>();
        Array<double, 1> x(3);
        x = 0.02, 4000, 250;
        r->parameters(x);
        return r;
      },
      [](const MeyerNLLSProblem& A, const MeyerNLLSProblem& B) {
        check_parameters(A, B);
        check_cost(A, B);
      });
  add_object<BardMLProblem>(
      T, a, "BardMLProblem",
      [] {
        auto r = boost::make_shared<BardMLProblem>(bard_meas(), ones(15));
        r->parameters(x0());
        return r;
      },
      check_parameters);
  add_object<MeyerMLProblem>(
      T, a, "MeyerMLProblem",
      [] {
        auto r = boost::make_shared<MeyerMLProblem>(meyer_meas(), ones(16));
        Array<double, 1> x(3);
        x = 0.02, 4000, 250;
        r->parameters(x);
        return r;
      },
      check_parameters);
  add_object<NLLSMaxLikelihood>(
      T, a, "NLLSMaxLikelihood",
      [] {
        auto r = boost::make_shared<NLLSMaxLikelihood>(
            boost::make_shared<BardMLProblem>(bard_meas(), ones(15)));
        r->parameters(x0());
        return r;
      },
      [](const NLLSMaxLikelihood& A, const NLLSMaxLikelihood& B) {
        check_parameters(A, B);
        check_cost(A, B);
      });
  add_object<NLLSProblemScaled>(
      T, a, "NLLSProblemScaled",
      [] {
        Array<double, 1> s(3);
        s = 1, 2, 4;
        auto r = boost::make_shared<NLLSProblemScaled>(s, bard());
        r->parameters(x0());
        return r;
      },
      [](const NLLSProblemScaled& A, const NLLSProblemScaled& B) {
        check_parameters(A, B);
        check_cost(A, B);
      });
  add_object<NLLSSolverGSL>(T, a, "NLLSSolverGSL", [] {
    return boost::make_shared<NLLSSolverGSL>(bard(), 100);
  });
  add_object<NLLSSolverGSLLMDER>(T, a, "NLLSSolverGSLLMDER", [] {
    return boost::make_shared<NLLSSolverGSLLMDER>(bard(), 100);
  });
  add_object<NLLSSolverGSLLMSDER>(T, a, "NLLSSolverGSLLMSDER", [] {
    return boost::make_shared<NLLSSolverGSLLMSDER>(bard(), 100);
  });
  add_object<NLLSSolverGSLSM>(T, a, "NLLSSolverGSLSM", [] {
    return boost::make_shared<NLLSSolverGSLSM>(bard(), 100);
  });
  add_object<CostMinimizerGSL>(T, a, "CostMinimizerGSL", [] {
    return boost::make_shared<CostMinimizerGSL>(bard(), 100);
  });
  add_object<FitStatistic>(
      T, a, "FitStatistic",
      [] {
        return boost::make_shared<FitStatistic>(
            true, FitStatistic::CONVERGE_ALL_BAND_OK, 3, 1, 0.5, 0.25, 1.5, 2.5,
            3.5, 4.5);
      },
      [](const FitStatistic& A, const FitStatistic& B) {
        BOOST_CHECK_EQUAL(A.number_iteration, B.number_iteration);
        BOOST_CHECK_CLOSE(A.chisq_measured, B.chisq_measured, 1e-12);
      });
  // Origin: F0 step 9a, bug 184 (ruling 7): a ConvergenceCheck that a
  // ConnorSolver or ConnorSolverMAP can hold, with no serialization
  add_object<ChisqConvergence>(
      T, a, "ChisqConvergence",
      [] {
        return boost::make_shared<ChisqConvergence>(0.002, 0.2, 5, 0.02, 30);
      },
      [](ChisqConvergence& A, ChisqConvergence& B) {
        // A diverged step (gamma boosted), then a better one (dropped)
        for(double chisq : {3.0, 1.0}) {
          FitStatistic last, cur;
          last.chisq_measured = 2.0;
          cur.chisq_measured = chisq;
          cur.number_iteration = 2;
          bool conv_a, fail_a, div_a, conv_b, fail_b, div_b;
          double gamma_a = 1.0, gamma_b = 1.0;
          A.convergence_check(last, cur, conv_a, fail_a, gamma_a, div_a);
          B.convergence_check(last, cur, conv_b, fail_b, gamma_b, div_b);
          BOOST_CHECK_CLOSE(gamma_a, gamma_b, 1e-12);
          BOOST_CHECK_EQUAL(div_a, div_b);
          BOOST_CHECK_EQUAL(conv_a, conv_b);
        }
      });
  // The retrieval problems on the fixture's forward model. Each holds
  // the whole forward model, so they are round tripped together in one
  // map (one archive of the graph, not five).
  const std::string grp = "GenericObjectMap_retrieval";
  add_object<GenericObjectMap>(
      T, a, grp,
      [] {
        auto m = boost::make_shared<GenericObjectMap>();
        (*m)["map"] = map_standard();
        (*m)["map_sqrt"] = map_sqrt();
        (*m)["nlls_map"] =
            boost::make_shared<NLLSMaxAPosteriori>(map_standard());
        (*m)["connor_map"] = connor_map();
        (*m)["fm_nlls"] = fm_nlls();
        return m;
      },
      [](const GenericObjectMap& A, const GenericObjectMap& B) {
        BOOST_CHECK(A.keys() == B.keys());
        auto ma =
            boost::dynamic_pointer_cast<MaxAPosteriori>(A.get_generic("map"));
        auto mb =
            boost::dynamic_pointer_cast<MaxAPosteriori>(B.get_generic("map"));
        BOOST_REQUIRE(ma && mb);
        BOOST_CHECK_MATRIX_CLOSE(ma->a_priori_params(), mb->a_priori_params());
      })
      .print_name = "GenericObjectMap";
  // MaxAPosteriori keeps the Cholesky factor of the a priori covariance
  // and its inverse, FmNLLSProblem the generalized inverse of the factor
  // (LAPACK results, which depend on the BLAS and its thread count).
  T.back().fresh_write_machine_dependent = "LAPACK factorizations";
  add_object<MaxAPosterioriStandard>(T, a, "MaxAPosterioriStandard", [] {
    return map_standard();
  }).round_trip_in = grp;
  add_object<MaxAPosterioriSqrtConstraint>(T, a, "MaxAPosterioriSqrtConstraint",
                                           [] { return map_sqrt(); })
      .round_trip_in = grp;
  add_object<NLLSMaxAPosteriori>(T, a, "NLLSMaxAPosteriori", [] {
    return boost::make_shared<NLLSMaxAPosteriori>(map_standard());
  }).round_trip_in = grp;
  add_object<ConnorSolverMAP>(T, a, "ConnorSolverMAP", [] {
    return connor_map();
  }).round_trip_in = grp;
  add_object<ConnorConvergence>(T, a, "ConnorConvergence", [] {
    return connor_convergence();
  }).round_trip_in = grp;
  add_object<FmNLLSProblem>(T, a, "FmNLLSProblem", [] {
    return fm_nlls();
  }).round_trip_in = grp;
}

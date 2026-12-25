#include "model_measure_standard.h"
#include "model_measure_test_double.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage A1. ModelMeasureStandard had no test (0%
// covered); refractor-muses builds on it through
// MaxAPosterioriSqrtConstraint.

namespace {
// ModelMeasureStandard's constructors are protected.
class ModelMeasureStandardForTest : public ModelMeasureStandard {
public:
  ModelMeasureStandardForTest
  (const boost::shared_ptr<ForwardModel>& Fm,
   const boost::shared_ptr<Observation>& Obs,
   const boost::shared_ptr<StateVector>& Sv)
    : ModelMeasureStandard(Fm, Obs, Sv) {}
  ModelMeasureStandardForTest
  (const std::vector<boost::shared_ptr<ForwardModel> >& Fm,
   const std::vector<boost::shared_ptr<Observation> >& Obs,
   const boost::shared_ptr<StateVector>& Sv)
    : ModelMeasureStandard(Fm, Obs, Sv) {}
};

// Two forward models and observations on a state of 2 elements:
//   fm1: 3 values, y = A1 x + b1 (in W/cm^2/sr/cm^-1)
//   fm2: 2 values, y = A2 x + b2 (in W/m^2/sr/cm^-1, the observation in
//        W/cm^2/sr/cm^-1, so ModelMeasureStandard converts, 1e-4)
class ModelMeasureStandardFixture : public GlobalFixture {
public:
  ModelMeasureStandardFixture()
    : sv(boost::make_shared<StateVector>()),
      state(boost::make_shared<TestModelState>(2)),
      a1(3, 2), a2(2, 2), b1(3), b2(2), q1(3), q2(2), wn1(3), wn2(2),
      y1(3), y2(2), unc1(3), unc2(2), c1(3, 2), c2(2, 2), x(2)
  {
    sv->add_observer(*state);
    a1 = 1, 2,
         0, 1,
         3, -1;
    b1 = 0.5, -1, 2;
    a2 = 10000, -20000,
         5000, 0;
    b2 = 30000, 0;
    q1 = 0;
    q2 = 0;
    wn1 = 1000, 1001, 1002;
    wn2 = 2000, 2001;
    y1 = 5, 1.5, 2;
    y2 = 0.5, 0.25;
    unc1 = 0.5, 1, 2;
    unc2 = 0.1, 0.2;
    c1 = 0.1, 0,
         0, 0.2,
         0.3, 0.4;
    c2 = 0, 0.5,
         0.25, 0;
    x = 1, 2;
  }
  boost::shared_ptr<TestLinearForwardModel>
  fm1(bool Constant = false)
  {
    return boost::make_shared<TestLinearForwardModel>
      (state, a1, b1, q1, wn1, Unit("W / cm^2 / sr / cm^-1"), Constant);
  }
  boost::shared_ptr<TestLinearForwardModel>
  fm2(bool Constant = false)
  {
    return boost::make_shared<TestLinearForwardModel>
      (state, a2, b2, q2, wn2, Unit("W / m^2 / sr / cm^-1"), Constant);
  }
  boost::shared_ptr<TestObservation> obs1(bool Depends_on_state = false)
  {
    if(Depends_on_state)
      return boost::make_shared<TestObservation>
        (y1, unc1, wn1, Unit("W / cm^2 / sr / cm^-1"), state, c1);
    return boost::make_shared<TestObservation>(y1, unc1, wn1);
  }
  boost::shared_ptr<TestObservation> obs2(bool Depends_on_state = false)
  {
    if(Depends_on_state)
      return boost::make_shared<TestObservation>
        (y2, unc2, wn2, Unit("W / cm^2 / sr / cm^-1"), state, c2);
    return boost::make_shared<TestObservation>(y2, unc2, wn2);
  }
  // A1 x + b1 followed by (A2 x + b2) * 1e-4.
  Array<double, 1> model_expect(const Array<double, 1>& X)
  {
    firstIndex i1; secondIndex i2;
    Array<double, 1> res(5);
    res(Range(0, 2)) = sum(a1(i1, i2) * X(i2), i2) + b1;
    res(Range(3, 4)) = (sum(a2(i1, i2) * X(i2), i2) + b2) * 1e-4;
    return res;
  }
  boost::shared_ptr<StateVector> sv;
  boost::shared_ptr<TestModelState> state;
  Array<double, 2> a1, a2;
  Array<double, 1> b1, b2, q1, q2, wn1, wn2, y1, y2, unc1, unc2;
  Array<double, 2> c1, c2;
  Array<double, 1> x;
};
}

BOOST_FIXTURE_TEST_SUITE(model_measure_standard, ModelMeasureStandardFixture)

BOOST_AUTO_TEST_CASE(one_forward_model)
{
  ModelMeasureStandardForTest mm(fm1(), obs1(), sv);
  BOOST_CHECK_EQUAL(mm.expected_parameter_size(), 2);
  BOOST_CHECK(mm.state_vector() == sv);
  BOOST_CHECK_EQUAL((int) mm.forward_model().size(), 1);
  BOOST_CHECK_EQUAL((int) mm.observation().size(), 1);
  BOOST_CHECK(!mm.model_computed());
  mm.parameters(x);
  // The parameters go to the state vector.
  BOOST_CHECK_MATRIX_CLOSE(sv->state(), x);
  BOOST_CHECK_MATRIX_CLOSE(mm.parameters(), x);
  Array<double, 1> mexpect(3);
  mexpect = 5.5, 1, 3;
  BOOST_CHECK_MATRIX_CLOSE(mm.model(), mexpect);
  BOOST_CHECK(mm.model_computed());
  BOOST_CHECK(mm.jacobean_computed());
  BOOST_CHECK_MATRIX_CLOSE(mm.jacobian(), a1);
  BOOST_CHECK_MATRIX_CLOSE(mm.measurement(), y1);
  Array<double, 1> se_expect(3);
  se_expect = 0.25, 1, 4;
  BOOST_CHECK_MATRIX_CLOSE(mm.measurement_error_cov(), se_expect);
  BOOST_CHECK_EQUAL(mm.measurement_size(), 3);
  BOOST_CHECK(mm.measurement_computed());
  // A measurement that doesn't depend on the state has no Jacobian.
  BOOST_CHECK(!mm.measurement_jacobian_computed());
  BOOST_CHECK_EQUAL(mm.measurement_jacobian().size(), 0);
  Array<double, 1> dexpect(3);
  dexpect = 0.5, -0.5, 1;
  BOOST_CHECK_MATRIX_CLOSE(mm.model_measure_diff(), dexpect);
  // (M - S) / sqrt(Se)
  dexpect = 1, -0.5, 0.5;
  BOOST_CHECK_MATRIX_CLOSE(mm.uncert_weighted_model_measure_diff(), dexpect);
  BOOST_CHECK_MATRIX_CLOSE(mm.model_measure_diff_jacobian(), a1);
  Array<double, 2> kw(3, 2);
  kw = 2, 4,
       0, 1,
       1.5, -0.5;
  BOOST_CHECK_MATRIX_CLOSE(mm.uncert_weighted_jacobian(), kw);
  Array<double, 2> kk(2, 2);
  kk = 6.25, 7.25,
       7.25, 17.25;
  BOOST_CHECK_MATRIX_CLOSE(mm.uncert_weighted_jac_inner_product(), kk);
  Array<double, 1> m2;
  Array<double, 2> k2;
  mm.model_jacobian(m2, k2);
  BOOST_CHECK_MATRIX_CLOSE(m2, mexpect);
  BOOST_CHECK_MATRIX_CLOSE(k2, a1);
}

BOOST_AUTO_TEST_CASE(forward_model_called_once_per_state)
{
  auto f = fm1();
  ModelMeasureStandardForTest mm(f, obs1(), sv);
  mm.parameters(x);
  mm.model();
  mm.jacobian();
  mm.model_jacobian_eval();
  mm.model_measure_diff_jacobian();
  BOOST_CHECK_EQUAL(f->ncall, 1);
  // The same parameters again change nothing.
  mm.parameters(x);
  mm.model();
  BOOST_CHECK_EQUAL(f->ncall, 1);
  Array<double, 1> x2(2);
  x2 = -1, 0.5;
  Array<double, 1> mexpect = model_expect(x2)(Range(0, 2));
  BOOST_CHECK_MATRIX_CLOSE(mm.model_x(x2), mexpect);
  BOOST_CHECK_EQUAL(f->ncall, 2);
  BOOST_CHECK_MATRIX_CLOSE(mm.jacobian_x(x2), a1);
  BOOST_CHECK_EQUAL(f->ncall, 2);
  Array<double, 1> m;
  Array<double, 2> k;
  mm.model_jacobian_x(x, m, k);
  BOOST_CHECK_MATRIX_CLOSE(m, model_expect(x)(Range(0, 2)));
  BOOST_CHECK_MATRIX_CLOSE(k, a1);
  BOOST_CHECK_EQUAL(f->ncall, 3);
}

BOOST_AUTO_TEST_CASE(two_forward_models)
{
  std::vector<boost::shared_ptr<ForwardModel> > fm = {fm1(), fm2()};
  std::vector<boost::shared_ptr<Observation> > obs = {obs1(), obs2()};
  ModelMeasureStandardForTest mm(fm, obs, sv);
  mm.parameters(x);
  // The second model is converted to the units of its observation.
  BOOST_CHECK_MATRIX_CLOSE(mm.model(), model_expect(x));
  Array<double, 2> kexpect(5, 2);
  kexpect(Range(0, 2), Range::all()) = a1;
  kexpect(Range(3, 4), Range::all()) = a2 * 1e-4;
  BOOST_CHECK_MATRIX_CLOSE(mm.jacobian(), kexpect);
  Array<double, 1> sexpect(5), seexpect(5);
  sexpect = 5, 1.5, 2, 0.5, 0.25;
  seexpect = 0.25, 1, 4, 0.01, 0.04;
  BOOST_CHECK_MATRIX_CLOSE(mm.measurement(), sexpect);
  BOOST_CHECK_MATRIX_CLOSE(mm.measurement_error_cov(), seexpect);
  BOOST_CHECK_MATRIX_CLOSE(mm.model_measure_diff(),
                           (Array<double, 1>(model_expect(x) - sexpect)));
}

BOOST_AUTO_TEST_CASE(forward_model_without_jacobian)
{
  // A model with no Jacobian is zero rows in K, whichever comes first.
  Array<double, 2> kexpect(5, 2);
  kexpect = 0;
  kexpect(Range(3, 4), Range::all()) = a2 * 1e-4;
  {
    std::vector<boost::shared_ptr<ForwardModel> > fm = {fm1(true), fm2()};
    std::vector<boost::shared_ptr<Observation> > obs = {obs1(), obs2()};
    ModelMeasureStandardForTest mm(fm, obs, sv);
    mm.parameters(x);
    BOOST_CHECK_MATRIX_CLOSE(mm.model(), model_expect(x));
    BOOST_CHECK_MATRIX_CLOSE(mm.jacobian(), kexpect);
  }
  kexpect = 0;
  kexpect(Range(0, 2), Range::all()) = a1;
  {
    std::vector<boost::shared_ptr<ForwardModel> > fm = {fm1(), fm2(true)};
    std::vector<boost::shared_ptr<Observation> > obs = {obs1(), obs2()};
    ModelMeasureStandardForTest mm(fm, obs, sv);
    mm.parameters(x);
    BOOST_CHECK_MATRIX_CLOSE(mm.model(), model_expect(x));
    BOOST_CHECK_MATRIX_CLOSE(mm.jacobian(), kexpect);
  }
  {
    // No Jacobian at all can't be a model of the parameters.
    ModelMeasureStandardForTest mm(fm1(true), obs1(), sv);
    mm.parameters(x);
    BOOST_CHECK_THROW(mm.jacobian(), Exception);
  }
}

BOOST_AUTO_TEST_CASE(measurement_depends_on_state)
{
  // Each combination of observations with and without a Jacobian.
  firstIndex i1; secondIndex i2;
  Array<double, 1> s1(3), s2(2);
  s1 = y1 + sum(c1(i1, i2) * x(i2), i2);
  s2 = y2 + sum(c2(i1, i2) * x(i2), i2);
  for(int cs = 0; cs < 3; ++cs) {
    bool d1 = (cs != 1);
    bool d2 = (cs != 2);
    BOOST_TEST_MESSAGE("observation 1 depends on state " << d1
                       << ", observation 2 " << d2);
    std::vector<boost::shared_ptr<ForwardModel> > fm = {fm1(), fm2()};
    std::vector<boost::shared_ptr<Observation> > obs = {obs1(d1), obs2(d2)};
    ModelMeasureStandardForTest mm(fm, obs, sv);
    mm.parameters(x);
    Array<double, 1> sexpect(5);
    sexpect(Range(0, 2)) = (d1 ? s1 : y1);
    sexpect(Range(3, 4)) = (d2 ? s2 : y2);
    Array<double, 2> mjexpect(5, 2);
    mjexpect = 0;
    if(d1)
      mjexpect(Range(0, 2), Range::all()) = c1;
    if(d2)
      mjexpect(Range(3, 4), Range::all()) = c2;
    BOOST_CHECK_MATRIX_CLOSE(mm.measurement(), sexpect);
    BOOST_CHECK_MATRIX_CLOSE(mm.measurement_jacobian(), mjexpect);
    Array<double, 2> kexpect(mm.jacobian());
    BOOST_CHECK_MATRIX_CLOSE(mm.model_measure_diff_jacobian(),
                             (Array<double, 2>(kexpect - mjexpect)));
    Array<double, 1> se(mm.measurement_error_cov());
    Array<double, 2> kw(5, 2);
    kw = (kexpect(i1, i2) - mjexpect(i1, i2)) / sqrt(se(i1));
    BOOST_CHECK_MATRIX_CLOSE(mm.uncert_weighted_jacobian(), kw);
  }
}

BOOST_AUTO_TEST_CASE(measurement_recomputed_when_state_changes)
{
  ModelMeasureStandardForTest mm(fm1(), obs1(true), sv);
  firstIndex i1; secondIndex i2;
  mm.parameters(x);
  BOOST_CHECK_MATRIX_CLOSE(mm.measurement(),
             (Array<double, 1>(y1 + sum(c1(i1, i2) * x(i2), i2))));
  Array<double, 1> x2(2);
  x2 = 3, -4;
  mm.parameters(x2);
  BOOST_CHECK_MATRIX_CLOSE(mm.measurement(),
             (Array<double, 1>(y1 + sum(c1(i1, i2) * x2(i2), i2))));
}

// Origin: the review of maintain_1.12 (V9), bug 226: with observations that
// have no uncertainty the first measurement() worked and every later one
// threw "The observations' uncertainty has size 0, the measurement 3".
BOOST_AUTO_TEST_CASE(observation_without_uncertainty)
{
  Array<double, 1> none;
  ModelMeasureStandardForTest mm
    (fm1(), boost::make_shared<TestObservation>(y1, none, wn1), sv);
  mm.parameters(x);
  for(int i = 0; i < 2; ++i) {
    BOOST_CHECK_MATRIX_CLOSE(mm.measurement(), y1);
    BOOST_CHECK_EQUAL(mm.measurement_size(), 3);
    BOOST_CHECK_EQUAL(mm.measurement_error_cov().rows(), 0);
  }
}

BOOST_AUTO_TEST_CASE(errors)
{
  std::vector<boost::shared_ptr<ForwardModel> > none;
  std::vector<boost::shared_ptr<Observation> > obs = {obs1()};
  BOOST_CHECK_THROW(ModelMeasureStandardForTest(none, obs, sv), Exception);
  std::vector<boost::shared_ptr<ForwardModel> > fm = {fm1(), fm2()};
  BOOST_CHECK_THROW(ModelMeasureStandardForTest(fm, obs, sv), Exception);
  // Wrong number of parameters.
  ModelMeasureStandardForTest mm(fm1(), obs1(), sv);
  Array<double, 1> xbad(3);
  xbad = 1;
  BOOST_CHECK_THROW(mm.parameters(xbad), Exception);
  // Model and measurement of different sizes.
  ModelMeasureStandardForTest mm2(fm1(), obs2(), sv);
  mm2.parameters(x);
  BOOST_CHECK_THROW(mm2.model(), Exception);
}

BOOST_AUTO_TEST_CASE(print)
{
  ModelMeasureStandardForTest mm(fm1(), obs1(), sv);
  BOOST_CHECK_EQUAL(mm.print_to_string(), "ModelMeasureStandard");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(test_double_accessors)
{
  // The test doubles' own functions, which the other cases don't reach
  sv->update_state(x);
  BOOST_CHECK_MATRIX_CLOSE(state->sub_state_vector_values().value(), x);
  std::ostringstream os;
  state->print(os);
  BOOST_CHECK_EQUAL(os.str(), "TestModelState");
  boost::shared_ptr<TestLinearForwardModel> f = fm1();
  f->setup_grid();
  BOOST_CHECK(f->spectral_domain_type_preference() ==
              SpectralDomain::PREFER_WAVENUMBER);
  BOOST_CHECK_EQUAL(f->print_to_string(), "TestLinearForwardModel");
  std::ostringstream os2;
  obs1()->print(os2);
  BOOST_CHECK_EQUAL(os2.str(), "TestObservation");
}

BOOST_AUTO_TEST_SUITE_END()

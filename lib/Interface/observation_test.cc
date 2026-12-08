#include "observation_sv.h"
#include "observation_sv_imp_base.h"
#include "noise_model.h"
#include "state_vector.h"
#include "state_mapping_offset.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Smallest concrete ObservationSvImpBase, made with the default
// constructor and then init, or with the constructor with coefficients.
class TestObs : public ObservationSvImpBase {
public:
  TestObs() {}
  TestObs(const Array<double, 1>& C) : ObservationSvImpBase(C) {}
  TestObs(const Array<double, 1>& C, boost::shared_ptr<StateMapping> M)
    : ObservationSvImpBase(C, M) {}
  void do_init(const Array<double, 1>& C) { init(C); }
  virtual ~TestObs() {}
  virtual boost::shared_ptr<ObservationSv> clone() const
  { return boost::make_shared<TestObs>(coeff.value()); }
  virtual int num_channels() const { return 1; }
  virtual SpectralDomain spectral_domain(int) const
  { return SpectralDomain(Array<double, 1>(), units::micron); }
  virtual Spectrum radiance(int, bool = false) const
  { return Spectrum(); }
  virtual std::string sub_state_identifier() const { return "test_obs"; }
};

class TestNoise : public NoiseModel {
public:
  virtual Array<double, 1> uncertainty(int, const Array<double, 1>& R) const
  { return R.copy(); }
};
}

BOOST_FIXTURE_TEST_SUITE(observation, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(observation_sv_imp_base)
{
  Array<double, 1> c(2);
  c = 1.5, 2.5;
  TestObs a(c);
  BOOST_CHECK_EQUAL(base_print<ObservationSv>(a), "ObservationSv");
  BOOST_CHECK_EQUAL(base_print<ObservationSvImpBase>(a), "ObservationSvImpBase");
  check_add_remove_observer<Observation>(a);
  TestObs b;
  b.do_init(c);
  TestObs d(c, boost::make_shared<StateMappingLinear>());
  BOOST_CHECK_MATRIX_CLOSE_TOL(b.coefficient().value(), c, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(d.coefficient().value(), c, 1e-12);
  // The hook does nothing and doesn't throw
  a.ObservationSvImpBase::update_sub_state_hook();
  StateVector sv;
  sv.add_observer(b);
  sv.add_observer(a);
  Array<double, 1> x(4);
  x = 1.0, 2.0, 3.0, 4.0;
  sv.update_state(x);
  Array<bool, 1> ua = a.state_used();
  Array<bool, 1> ub = b.state_used();
  BOOST_CHECK_EQUAL(ua.rows(), 4);
  BOOST_CHECK_EQUAL(sum(where(ua, 1, 0)), 2);
  BOOST_CHECK_EQUAL(sum(where(ub, 1, 0)), 2);
  BOOST_CHECK_EQUAL(sum(where(ua && ub, 1, 0)), 0);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(noise_model)
{
  TestNoise n;
  BOOST_CHECK_EQUAL(base_print<NoiseModel>(n), "NoiseModel");
}

BOOST_AUTO_TEST_SUITE_END()

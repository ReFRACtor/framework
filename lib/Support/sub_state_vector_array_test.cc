#include "sub_state_vector_array.h"
#include "observation_sv_imp_base.h"
#include "temperature.h"
#include "state_vector.h"
#include "state_mapping_offset.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Smallest concrete Temperature on SubStateVectorArray.
class TestTemperature : public SubStateVectorArray<Temperature> {
public:
  TestTemperature(const Array<double, 1>& Coeff) { init(Coeff); }
  virtual ~TestTemperature() {}
  virtual AutoDerivativeWithUnit<double>
  temperature(const AutoDerivativeWithUnit<double>& Press) const
  { return AutoDerivativeWithUnit<double>(Press.value, units::K); }
  virtual boost::shared_ptr<Temperature> clone() const
  { return boost::make_shared<TestTemperature>(coeff.value()); }
};

// Smallest concrete ObservationSv: two channels of three and two points.
class TestObservationSv : public ObservationSvImpBase {
public:
  TestObservationSv(const Array<double, 1>& Coeff,
                    boost::shared_ptr<StateMapping> M =
                    boost::make_shared<StateMappingLinear>())
  { init(Coeff, M); }
  virtual ~TestObservationSv() {}
  virtual boost::shared_ptr<ObservationSv> clone() const
  { return boost::make_shared<TestObservationSv>(coeff.value()); }
  virtual int num_channels() const { return 2; }
  virtual SpectralDomain spectral_domain(int i) const
  {
    Array<double, 1> w(i == 0 ? 3 : 2);
    if(i == 0)
      w = 1.0, 2.0, 3.0;
    else
      w = 4.0, 5.0;
    return SpectralDomain(w, units::micron);
  }
  virtual Spectrum radiance(int i, bool UNUSED(skip_jacobian) = false) const
  {
    int n = spectral_domain(i).rows();
    ArrayAd<double, 1> r(n, 1);
    for(int k = 0; k < n; ++k)
      r(k) = AutoDerivative<double>(10.0 * (i + 1) + k, 0, 1);
    return Spectrum(spectral_domain(i), SpectralRange(r, units::dimensionless));
  }
};
}

BOOST_FIXTURE_TEST_SUITE(sub_state_vector_array, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(array_of_temperature)
{
  Array<double, 1> c(2);
  c = 250.0, 260.0;
  TestTemperature t(c);
  BOOST_CHECK_EQUAL(t.state_vector_name_i(1), "Coeff2");
  BOOST_CHECK_EQUAL(t.statevector_covariance().rows(), 0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.coefficient().value(), c, 1e-12);
  StateVector sv;
  sv.add_observer(t);
  Array<double, 1> x(2);
  x = 251.0, 261.0;
  Array<double, 2> cov(2, 2);
  cov = 4, 1, 1, 5;
  sv.update_state(x, cov);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.statevector_covariance(), cov, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.coefficient().value(), x, 1e-12);
  REFRACTOR_CHECK_SNAPSHOT("covariance", t.statevector_covariance());
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(array2_of_observation)
{
  Array<double, 1> c(2);
  c = 1.0, 2.0;
  boost::shared_ptr<StateMapping> m =
    boost::make_shared<StateMappingOffset>(0.5, c);
  TestObservationSv o(c, m);
  BOOST_CHECK_EQUAL(o.state_vector_name_i(0), "Coeff1");
  BOOST_CHECK(o.state_mapping() == m);
  BOOST_CHECK_EQUAL(o.coefficient().rows(), 1);
  BOOST_CHECK_EQUAL(o.coefficient().value()(0), 0.5);
  BOOST_CHECK_EQUAL(o.sub_state_vector_values().value()(0), 0.5);
  Array<double, 1> mapped(2);
  mapped = 1.5, 2.5;
  BOOST_CHECK_MATRIX_CLOSE_TOL(o.mapped_state().value(), mapped, 1e-12);
  BOOST_CHECK_EQUAL(o.statevector_covariance().rows(), 0);
  o.update_sub_state_hook();
  StateVector sv;
  sv.add_observer(o);
  Array<std::string, 1> names(sv.state_vector_name());
  BOOST_CHECK_EQUAL(names(0), "Coeff1");
  Array<double, 1> x(1);
  x = 3.0;
  Array<double, 2> cov(1, 1);
  cov = 2.0;
  sv.update_state(x, cov);
  BOOST_CHECK_EQUAL(o.coefficient().value()(0), 3.0);
  BOOST_CHECK_EQUAL(o.statevector_covariance()(0, 0), 2.0);
  BOOST_CHECK_EQUAL(o.mapped_state().value()(1), 5.0);
  sv.remove_observer(o);
  // The default is to keep the state when detached
  BOOST_CHECK_EQUAL(o.coefficient().rows(), 1);
  // The constructor without coefficients
  TestObservationSv o2(Array<double, 1>(0));
  BOOST_CHECK_EQUAL(o2.coefficient().rows(), 0);
}

BOOST_AUTO_TEST_SUITE_END()

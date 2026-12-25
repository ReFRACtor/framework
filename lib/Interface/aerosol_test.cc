#include "aerosol.h"
#include "aerosol_extinction.h"
#include "aerosol_extinction_imp_base.h"
#include "aerosol_property.h"
#include "aerosol_property_imp_base.h"
#include "state_vector.h"
#include "pressure_sigma.h"
#include "unit_test_support.h"
using namespace FullPhysics;
using namespace blitz;

namespace {
// Leaves used memory of the size of an array of N on the heap, so an array
// that isn't initialized shows.
void dirty_heap(int N)
{
  Array<double, 1> a(N);
  a = -1e30;
}

// Smallest concrete AerosolExtinctionImpBase: the coefficients are the
// extinction on the levels.
class TestAext : public AerosolExtinctionImpBase {
public:
  TestAext(const Array<double, 1>& C, const boost::shared_ptr<Pressure>& P)
    : AerosolExtinctionImpBase("Test", C, P) {}
  virtual ~TestAext() {}
  virtual boost::shared_ptr<AerosolExtinction> clone() const
  { return boost::make_shared<TestAext>(coeff.value(), press); }
  virtual std::string model_short_name() const { return "test"; }
  virtual std::string sub_state_identifier() const { return "test_aext"; }
protected:
  virtual void calc_aerosol_extinction() const { aext = coefficient(); }
};

// Smallest concrete AerosolPropertyImpBase.
class TestAprop : public AerosolPropertyImpBase {
public:
  TestAprop(const Array<double, 1>& C) : AerosolPropertyImpBase(C) {}
  // The default constructor, then init
  TestAprop() { }
  void do_init(const Array<double, 1>& C) { init(C); }
  virtual ~TestAprop() {}
  virtual boost::shared_ptr<AerosolProperty> clone() const
  { return boost::make_shared<TestAprop>(coeff.value()); }
  virtual ArrayAd<double, 1> extinction_coefficient_each_layer(double) const
  { return ArrayAd<double, 1>(); }
  virtual ArrayAd<double, 1> scattering_coefficient_each_layer(double) const
  { return ArrayAd<double, 1>(); }
  virtual ArrayAd<double, 3>
  phase_function_moment_each_layer(double, int = -1, int = -1) const
  { return ArrayAd<double, 3>(); }
};
}

BOOST_FIXTURE_TEST_SUITE(aerosol, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(aerosol_property_imp_base)
{
  Array<double, 1> c(2);
  c = 0.5, 1.5;
  TestAprop a(c);
  BOOST_CHECK_EQUAL(a.sub_state_identifier(), "aerosol/property");
  BOOST_CHECK_EQUAL(a.state_vector_name_i(1), "Aerosol Property Coeff 2");
  BOOST_CHECK_MATRIX_CLOSE_TOL(a.aerosol_parameter(), c, 1e-12);
  // Origin: plan FT9 step 4f, bug list row 159: without a covariance
  // the uncertainty is 0, not uninitialized memory
  dirty_heap(2);
  BOOST_CHECK_EQUAL(a.aerosol_parameter_uncertainty().rows(), 2);
  dirty_heap(2);
  BOOST_CHECK_EQUAL(max(abs(a.aerosol_parameter_uncertainty())), 0.0);
  StateVector sv;
  sv.add_observer(a);
  Array<double, 1> x(2);
  x = 0.6, 1.4;
  Array<double, 2> cov(2, 2);
  cov = 0.04, 0.0,
        0.0, 0.09;
  sv.update_state(x, cov);
  Array<double, 1> u = a.aerosol_parameter_uncertainty();
  BOOST_CHECK_CLOSE(u(0), 0.2, 1e-8);
  BOOST_CHECK_CLOSE(u(1), 0.3, 1e-8);
  TestAprop b;
  b.do_init(c);
  BOOST_CHECK_MATRIX_CLOSE_TOL(b.aerosol_parameter(), c, 1e-12);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(aerosol_extinction_imp_base)
{
  Array<double, 1> zero(4), sigma(4);
  zero = 0;
  sigma = 0.25, 0.5, 0.75, 1.0;
  boost::shared_ptr<Pressure> p(new PressureSigma(zero, sigma, 1e5));
  Array<double, 1> c(4);
  for(int i = 0; i < c.rows(); ++i)
    c(i) = 1e-5 * (i + 1);
  TestAext a(c, p);
  BOOST_CHECK_MATRIX_CLOSE_TOL(a.aerosol_parameter(), c, 1e-12);
  BOOST_CHECK_EQUAL(a.aerosol_parameter_uncertainty().rows(), c.rows());
  dirty_heap(4);
  // Origin: plan FT9 step 4f, bug list row 159
  BOOST_CHECK_EQUAL(max(abs(a.aerosol_parameter_uncertainty())), 0.0);
  StateVector sv;
  sv.add_observer(a);
  Array<double, 1> x(c.rows());
  x = c;
  Array<double, 2> cov(c.rows(), c.rows());
  cov = 0.0;
  for(int i = 0; i < c.rows(); ++i)
    cov(i, i) = 1e-10 * (i + 1);
  sv.update_state(x, cov);
  for(int i = 0; i < c.rows(); ++i)
    BOOST_CHECK_CLOSE(a.aerosol_parameter_uncertainty()(i), 1e-5 * sqrt(i + 1.0), 1e-8);
}

BOOST_AUTO_TEST_SUITE_END()

// Origin: plan FT4, triage B6 (the class had no test)
#include "fd_forward_model.h"
#include "fp_exception.h"
#include "serialized_configuration_fixture.h"
#include "small_window_forward_model_fixture.h"
#include "unit_test_support.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(fd_forward_model, LambertianConfigurationFixture)

namespace {
// Index of the first state vector element whose name contains N
int sv_index(const StateVector& Sv, const std::string& N)
{
  Array<std::string, 1> nm = Sv.state_vector_name();
  for(int i = 0; i < nm.rows(); ++i)
    if(nm(i).contains(N))
      return i;
  BOOST_FAIL("no state vector element named " << N);
  return -1;
}
}

// The fixture's StandardForwardModel on a small A band window
// (small_window_forward_model_fixture.h) wrapped. One element perturbed
// per FdForwardModel (see bug 121 below for why), the state put
// back by hand after each: the finite difference column is the analytic
// one for the albedo (the stand-in RT is linear in it), zero for a CO2
// element (the stand-in RT doesn't see the atmosphere), and every
// column with no perturbation is zero.
BOOST_AUTO_TEST_CASE(jacobian_against_analytic)
{
  SmallWindowFm s(*this);
  int ia1 =
      sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 1");
  int ia2 =
      sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 2");
  int ico2 = sv_index(*config_state_vector, "CO2");
  int n = config_state_vector->state().rows();
  Array<double, 1> x0 = config_state_vector->state().copy();
  Spectrum analytic = s.fm->radiance(0);
  Array<double, 1> va(analytic.spectral_range().data().copy());
  Array<double, 2> ja(analytic.spectral_range().data_ad().jacobian().copy());
  BOOST_REQUIRE_EQUAL(ja.cols(), n);
  for(int i : {ia1, ia2, ico2}) {
    Array<double, 1> perturb(n);
    perturb = 0;
    perturb(i) = epsilon(i);
    FdForwardModel fd(s.fm, config_state_vector, perturb);
    Spectrum fdr = fd.radiance(0);
    config_state_vector->update_state(x0);
    BOOST_CHECK(fdr.spectral_range().units() ==
                analytic.spectral_range().units());
    BOOST_CHECK_MATRIX_CLOSE_TOL(fdr.spectral_domain().data(),
                                 analytic.spectral_domain().data(), 1e-12);
    // The value is the unperturbed radiance
    BOOST_CHECK_MATRIX_CLOSE_TOL(fdr.spectral_range().data(), va,
                                 1e-12 * max(abs(va)));
    const Array<double, 2>& jf = fdr.spectral_range().data_ad().jacobian();
    BOOST_REQUIRE_EQUAL(jf.rows(), ja.rows());
    BOOST_REQUIRE_EQUAL(jf.cols(), n);
    Array<double, 1> ca(ja(Range::all(), i)), cf(jf(Range::all(), i));
    if(i == ico2) {
      BOOST_CHECK_EQUAL(max(abs(ca)), 0);
      BOOST_CHECK_EQUAL(max(abs(cf)), 0);
    } else {
      BOOST_CHECK(max(abs(ca)) > 0);
      BOOST_CHECK_MATRIX_CLOSE_TOL(cf, ca, 1e-6 * max(abs(ca)));
    }
    for(int j = 0; j < n; ++j)
      if(j != i)
        BOOST_CHECK_MESSAGE(max(abs(jf(Range::all(), j))) == 0,
                            "finite difference column " << j << " not zero");
  }

  Array<double, 1> perturb(n);
  perturb = 0;
  FdForwardModel fd(s.fm, config_state_vector, perturb);
  BOOST_CHECK_EQUAL(fd.num_channels(), s.fm->num_channels());
  BOOST_CHECK_MATRIX_CLOSE(fd.spectral_domain(0).data(),
                           s.fm->spectral_domain(0).data());
  BOOST_CHECK(fd.state_vector() == config_state_vector);
  BOOST_CHECK_EQUAL(fd.subobject_list().size(), 2u);
  // Origin: plan FT9 step 4c
  BOOST_CHECK_NO_THROW(fd.setup_grid());
  // Skip_jacobian goes straight to the wrapped model
  Spectrum noj = fd.radiance(0, true);
  Spectrum noj_real = s.fm->radiance(0, true);
  BOOST_CHECK_EQUAL(noj.spectral_range().data_ad().number_variable(),
                    noj_real.spectral_range().data_ad().number_variable());
  BOOST_CHECK_MATRIX_CLOSE_TOL(noj.spectral_range().data(), va,
                               1e-12 * max(abs(va)));
  std::ostringstream os;
  os << fd;
  BOOST_CHECK_EQUAL(os.str(), "FdForwardModel");
}

// Origin: FT4 part 2; F0 step 9, bug 121. radiance() saved the state in an
// array that shared the StateVector's storage, which update_state
// overwrites: the perturbations accumulated (column k was
// (R(x + e_1 + ... + e_k) - R(x)) / e_k, the second albedo column 7.7%
// off the analytic Jacobian) and the state put back was the last
// perturbed one.
BOOST_AUTO_TEST_CASE(two_elements_perturbed)
{
  SmallWindowFm s(*this);
  int ia1 =
      sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 1");
  int ia2 =
      sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 2");
  BOOST_REQUIRE(ia1 < ia2);
  int n = config_state_vector->state().rows();
  Array<double, 1> x0 = config_state_vector->state().copy();
  Array<double, 2> ja(
      s.fm->radiance(0).spectral_range().data_ad().jacobian().copy());
  Array<double, 1> perturb(n);
  perturb = 0;
  perturb(ia1) = epsilon(ia1);
  perturb(ia2) = epsilon(ia2);
  FdForwardModel fd(s.fm, config_state_vector, perturb);
  Spectrum fdr = fd.radiance(0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(config_state_vector->state(), x0, 1e-20);
  const Array<double, 2>& jf = fdr.spectral_range().data_ad().jacobian();
  Array<double, 1> ca2(ja(Range::all(), ia2)), cf2(jf(Range::all(), ia2));
  BOOST_CHECK_MATRIX_CLOSE_TOL(cf2, ca2, 1e-6 * max(abs(ca2)));
  config_state_vector->update_state(x0);
}

// A perturbation array that isn't the state vector's size is refused,
// and the state is left as it was.
BOOST_AUTO_TEST_CASE(wrong_size)
{
  SmallWindowFm s(*this);
  Array<double, 1> x0 = config_state_vector->state().copy();
  Array<double, 1> perturb(3);
  perturb = 1e-3;
  FdForwardModel fd(s.fm, config_state_vector, perturb);
  BOOST_CHECK_THROW(fd.radiance(0), Exception);
  BOOST_CHECK_MATRIX_CLOSE_TOL(config_state_vector->state(), x0, 1e-20);
}

namespace {
// radiance(x) = x0^2, x1. Throws for x1 above its limit.
class SquareForwardModel : public ForwardModel {
public:
  boost::shared_ptr<StateVector> sv;
  double limit = 1e20;
  mutable int number_call = 0;
  int num_channels() const override { return 1; }
  SpectralDomain spectral_domain(int) const override
  {
    Array<double, 1> wn(2);
    wn = 1, 2;
    return SpectralDomain(wn, units::inv_cm);
  }
  void setup_grid() override {}
  Spectrum radiance(int, bool) const override
  {
    ++number_call;
    Array<double, 1> r(2);
    const double x1 = sv->state()(1);
    if(x1 > limit)
      throw Exception("the state is out of range");
    r = sv->state()(0) * sv->state()(0), x1;
    return Spectrum(spectral_domain(0), SpectralRange(r, units::dimensionless));
  }
  void print(std::ostream& Os) const override { Os << "SquareForwardModel"; }
};

boost::shared_ptr<SquareForwardModel> square_model()
{
  auto fm = boost::make_shared<SquareForwardModel>();
  fm->sv = boost::make_shared<StateVector>();
  Array<double, 1> x(2);
  x = 3, 5;
  fm->sv->update_state(x);
  return fm;
}
}

// The state vector was left at the perturbed state if the forward model
// threw for it
// Origin: review pass 1, I22
BOOST_AUTO_TEST_CASE(state_restored_after_exception)
{
  boost::shared_ptr<SquareForwardModel> fm = square_model();
  fm->limit = 5;
  Array<double, 1> perturb(2);
  perturb = 0.1, 0.1;
  FdForwardModel fd(fm, fm->sv, perturb);
  CHECK_THROW_EXCEPTION_CONTAINS(fd.radiance(0), "the state is out of range");
  BOOST_CHECK_EQUAL(fm->sv->state()(0), 3.0);
  BOOST_CHECK_EQUAL(fm->sv->state()(1), 5.0);
}

// A negative perturbation gave a column of zeros without a word. It is a
// backward difference.
// Origin: review pass 1, I22
BOOST_AUTO_TEST_CASE(negative_perturbation)
{
  boost::shared_ptr<SquareForwardModel> fm = square_model();
  Array<double, 1> perturb(2);
  perturb = -1e-6, 0;
  FdForwardModel fd(fm, fm->sv, perturb);
  // The caller's array is copied
  perturb = 0;
  Array<double, 2> jac(
      fd.radiance(0).spectral_range().data_ad().jacobian().copy());
  BOOST_CHECK_CLOSE(jac(0, 0), 6.0, 1e-4);
  BOOST_CHECK_EQUAL(jac(1, 0), 0.0);
  BOOST_CHECK_EQUAL(jac(1, 1), 0.0);
}

// The size is checked before the forward model runs
// Origin: review pass 1, I22
BOOST_AUTO_TEST_CASE(wrong_size_before_radiance)
{
  boost::shared_ptr<SquareForwardModel> fm = square_model();
  Array<double, 1> perturb(3);
  perturb = 1;
  FdForwardModel fd(fm, fm->sv, perturb);
  BOOST_CHECK_THROW(fd.radiance(0), Exception);
  BOOST_CHECK_EQUAL(fm->number_call, 0);
}

BOOST_AUTO_TEST_SUITE_END()

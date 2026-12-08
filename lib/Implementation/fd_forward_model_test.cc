// Origin: plan FT4, triage B6 (the class had no test)
#include "fd_forward_model.h"
#include "expected_failure_support.h"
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
    if(nm(i).find(N) != std::string::npos)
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
  int ia1 = sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 1");
  int ia2 = sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 2");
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
    BOOST_CHECK(fdr.spectral_range().units() == analytic.spectral_range().units());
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
  BOOST_CHECK_EQUAL((int) fd.spectral_domain_type_preference(),
                    (int) s.fm->spectral_domain_type_preference());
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

// bug 121: FdForwardModel::radiance (fd_forward_model.cc) saves the
// state as "Array<double, 1> initial_sv(statev->state())", a blitz copy
// that shares the StateVector's storage; update_state writes each
// perturbed state into that storage (same size, no reallocation). So
// (a) the perturbations accumulate: column k is
// (R(x + e_1 + ... + e_k) - R(x)) / e_k, not (R(x + e_k) - R(x)) / e_k,
// and (b) the state "put back" at the end is the last perturbed one.
// With two albedo elements perturbed the second column is off by
// J_1 e_1 / e_2 (7.7% here) and the state is left off by e_2.
BOOST_AUTO_TEST_CASE(two_elements_perturbed,
                     *boost::unit_test::expected_failures(2))
{
  SmallWindowFm s(*this);
  int ia1 = sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 1");
  int ia2 = sv_index(*config_state_vector, "Ground Lambertian A-Band Albedo Parm 2");
  BOOST_REQUIRE(ia1 < ia2);
  int n = config_state_vector->state().rows();
  Array<double, 1> x0 = config_state_vector->state().copy();
  Array<double, 2> ja(s.fm->radiance(0).spectral_range().data_ad().jacobian().copy());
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
  check_expected_failures(2);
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

BOOST_AUTO_TEST_SUITE_END()

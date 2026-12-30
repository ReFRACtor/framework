#include "unit_test_support.h"
#include "atmosphere_fixture.h"
#include "optical_properties.h"

#include <blitz/array.h>

using namespace FullPhysics;
using namespace blitz;

namespace {
// initialize_with_jacobians is protected
class ExposedWrtRt : public OpticalProperties {
public:
  using OpticalProperties::initialize_with_jacobians;
  void mark_initialized() { initialized = true; }
};
}
BOOST_FIXTURE_TEST_SUITE(optical_properties, AtmosphereFixture)

// The derivatives with respect to the state calculated directly, and through
// the RT variables and the chain rule (AtmosphereStandard, whose values are
// stored in its own test), are two calculations of the same thing.
BOOST_AUTO_TEST_CASE(sv_basis_jacobian)
{
  const double wn = 13179.0;
  OpticalProperties direct(OpticalProperties::WRT_INPUT);
  direct.initialize(DoubleWithUnit(wn, units::inv_cm), 0, atm->absorber_ptr(),
                    atm->rayleigh_ptr(), atm->aerosol_ptr());
  auto check = [](const auto& A, const auto& B) {
    BOOST_CHECK(A.number_variable() > 0);
    BOOST_CHECK_MATRIX_CLOSE_TOL(A.value(), B.value(), 1e-10);
    BOOST_CHECK_MATRIX_CLOSE_TOL(A.jacobian(), B.jacobian(), 1e-10);
  };
  check(atm->optical_depth_wrt_state_vector(wn, 0),
        direct.total_optical_depth());
  check(atm->single_scattering_albedo_wrt_state_vector(wn, 0),
        direct.total_single_scattering_albedo());
  check(atm->phase_function_moments_wrt_state_vector(wn, 0),
        direct.total_phase_function_moments());
  // With another number of moments and scattering matrix elements
  check(atm->phase_function_moments_wrt_state_vector(wn, 0, 200, 1),
        direct.total_phase_function_moments(200, 1));
}

namespace {
// The aerosols' part of the moments: each one's, weighted by its fraction of
// the scattering
void check_aerosol_moments(const OpticalProperties& P, const Aerosol& Aer,
                           double Wn)
{
  ArrayAd<double, 2> frac(P.aerosol_fraction());
  ArrayAd<double, 3> total = P.aerosol_phase_function_moments_portion();
  Array<double, 3> val(total.value().shape());
  Array<double, 4> jac(total.jacobian().shape());
  val = 0;
  jac = 0;
  for(int j = 0; j < frac.cols(); ++j) {
    ArrayAd<double, 3> pf = Aer.pf_mom(Wn, j);
    BOOST_REQUIRE(pf.is_constant());
    for(int m = 0; m < pf.rows(); ++m)
      for(int l = 0; l < pf.cols(); ++l)
        for(int k = 0; k < pf.depth(); ++k) {
          val(m, l, k) += frac.value()(l, j) * pf.value()(m, l, k);
          for(int v = 0; v < jac.extent(fourthDim); ++v)
            jac(m, l, k, v) += frac.jacobian()(l, j, v) * pf.value()(m, l, k);
        }
  }
  BOOST_CHECK(max(abs(jac)) > 0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(val, total.value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(jac, total.jacobian(), 1e-10);
}
}

BOOST_AUTO_TEST_CASE(aerosol_moments)
{
  const double wn = 13179.0;
  for(auto basis : {OpticalProperties::WRT_RT, OpticalProperties::WRT_INPUT}) {
    OpticalProperties p(basis);
    p.initialize(DoubleWithUnit(wn, units::inv_cm), 0, atm->absorber_ptr(),
                 atm->rayleigh_ptr(), atm->aerosol_ptr());
    check_aerosol_moments(p, *atm->aerosol_ptr(), wn);
  }
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(rt_basis_checks)
{
  const int nlay = 3;
  ArrayAd<double, 1> ray(nlay, 0);
  ray.value() = 0.1;
  ArrayAd<double, 2> gas(nlay, 1, 0), aer_ext(nlay, 1, 0), aer_sca(nlay, 1, 0);
  gas.value() = 0.2;
  aer_ext.value() = 0.3;
  aer_sca.value() = 0.25;
  std::vector<ArrayAd<double, 3>> pf;
  pf.emplace_back(3, nlay, 1, 0);
  pf[0].value() = 1.0;
  boost::shared_ptr<AerosolPhaseFunctionHelper> helper =
      boost::make_shared<AerosolPhaseFunctionPassThruHelper>(pf);
  // Rayleigh with a jacobian of 2 variables and gas with 4: they all
  // have to have the same number
  ArrayAd<double, 1> ray2(nlay, 2);
  ray2.value() = 0.1;
  ray2.jacobian() = 1.0;
  ArrayAd<double, 2> gas4(nlay, 1, 4);
  gas4.value() = 0.2;
  gas4.jacobian() = 1.0;
  ExposedWrtRt bad;
  CHECK_THROW_EXCEPTION_CONTAINS(
      bad.initialize_with_jacobians(ray2, gas4, aer_ext, aer_sca, helper),
      "rayleigh_od (2), gas_od(4), aerosol_ext_od (0) and aerosol_sca_od (0)  "
      "all need to have the same size jacobian (4) if they are not constant");
  // Phase function moments that depend on the state are not handled
  std::vector<ArrayAd<double, 3>> pf_jac;
  pf_jac.emplace_back(3, nlay, 1, 2);
  pf_jac[0].value() = 1.0;
  pf_jac[0].jacobian() = 1.0;
  boost::shared_ptr<AerosolPhaseFunctionHelper> helper_jac =
      boost::make_shared<AerosolPhaseFunctionPassThruHelper>(pf_jac);
  ExposedWrtRt op;
  op.initialize_with_jacobians(ray, gas, aer_ext, aer_sca, helper_jac);
  op.mark_initialized();
  CHECK_THROW_EXCEPTION_CONTAINS(
      op.aerosol_phase_function_moments_per_particle(),
      "Phase function moments with a jacobian component are not handled at "
      "this time");
}

// Origin: review pass 1, A12
BOOST_AUTO_TEST_CASE(no_gases)
{
  // The gas row of the intermediate Jacobian held what was in memory. Leave
  // something there that isn't zero.
  ArrayAd<double, 1> ray(3, 2);
  ray.value() = 0.1;
  ray.jacobian() = 0.01;
  ArrayAd<double, 2> gas;
  for(int i = 0; i < 20; ++i) {
    {
      std::vector<Array<double, 3>> junk;
      for(int j = 0; j < 20; ++j) {
        junk.emplace_back(3, 2, 2);
        junk.back() = std::numeric_limits<double>::quiet_NaN();
      }
    }
    OpticalProperties o;
    o.initialize(ray, gas);
    Array<double, 3> j(o.intermediate_jacobian());
    BOOST_REQUIRE_EQUAL(j.depth(), 2);
    BOOST_CHECK(all(j(Range::all(), 0, Range::all()) == 0));
  }
}

BOOST_AUTO_TEST_SUITE_END()

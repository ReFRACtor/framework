#include "lidort_brdf_driver.h"
#include "spurr_brdf_types.h"
#include "twostream_driver.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(spurr_brdf_driver, GlobalFixture)

// Origin: review pass 1, R15 (bug 250)
BOOST_AUTO_TEST_CASE(surface_parameters_of_the_caller)
{
  LidortBrdfDriver d(4, 16);
  d.initialize_brdf_inputs(SpurrBrdfType::COXMUNK);
  d.setup_geometry(40, 30, 20);
  Array<double, 1> v(4);
  v = 7, 1.334, 0.02, 0;
  const Array<double, 1> expect(v.copy());
  ArrayAd<double, 1> p(v);
  d.setup_brdf_inputs(SpurrBrdfType::COXMUNK, p);
  BOOST_CHECK_MATRIX_CLOSE(p.value(), expect);
}

// Origin: review pass 1, R4 (bug 243)
BOOST_AUTO_TEST_CASE(kernels_start_over)
{
  LidortBrdfDriver d(4, 16);
  for(int i = 0; i < 3; ++i) {
    d.initialize_brdf_inputs(SpurrBrdfType::COXMUNK);
    BOOST_CHECK_EQUAL(d.n_brdf_kernels(), 2);
    BOOST_CHECK_EQUAL(d.n_surface_wfs(), 3);
    d.initialize_brdf_inputs(SpurrBrdfType::LAMBERTIAN);
    BOOST_CHECK_EQUAL(d.n_brdf_kernels(), 1);
    BOOST_CHECK_EQUAL(d.n_surface_wfs(), 1);
  }
}

// Origin: review pass 1 (bug 258): the emissivity's derivative by a kernel
// factor of 0 was 0/0
BOOST_AUTO_TEST_CASE(zero_kernel_factor)
{
  TwostreamBrdfDriver twostream(SpurrBrdfType::COXMUNK);
  auto derivative = [](SpurrBrdfDriver& D, double Albedo) {
    D.initialize_brdf_inputs(SpurrBrdfType::COXMUNK);
    D.setup_geometry(40, 30, 20);
    Array<double, 1> v(4);
    v = 7, 1.334, Albedo, 0;
    D.setup_brdf_inputs(SpurrBrdfType::COXMUNK, ArrayAd<double, 1>(v));
  };
  twostream.brdf_interface()->do_surface_emission(true);
  twostream.brdf_interface()->stream_value(0.5);
  derivative(twostream, 0.1);
  const Array<double, 1> expect(
      twostream.brdf_interface()->ls_emissivity().copy());
  BOOST_CHECK_CLOSE(expect(2), -1.0, 1e-8);
  derivative(twostream, 0);
  BOOST_CHECK_MATRIX_CLOSE(twostream.brdf_interface()->ls_emissivity(), expect);
}

BOOST_AUTO_TEST_SUITE_END()

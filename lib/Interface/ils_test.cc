#include "ils.h"
#include "ils_function.h"
#include "ils_imp_base.h"
#include "sample_grid_spectral_domain.h"
#include "serialize_all_instances.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";
}

BOOST_FIXTURE_TEST_SUITE(ils, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(ils_defaults)
{
  boost::shared_ptr<Ils> i = fixture_find<Ils>(lamb, "IlsGrating");
  BOOST_CHECK_EQUAL(base_print<Ils>(*i), "Ils");
  check_add_remove_observer<Ils>(*i);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(ils_function_defaults)
{
  boost::shared_ptr<IlsFunction> f =
      fixture_find<IlsFunction>(lamb, "IlsTableLinear");
  BOOST_CHECK_EQUAL(base_print<IlsFunction>(*f), "IlsFunction");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(ils_imp_base)
{
  Array<double, 1> w(5);
  w = 0.76, 0.761, 0.762, 0.763, 0.764;
  boost::shared_ptr<SampleGridSpectralDomain> sg =
      boost::make_shared<SampleGridSpectralDomain>(
          SpectralDomain(w, units::micron), "ABO2");
  IdentityIls ils(sg);
  BOOST_CHECK_CLOSE(ils.high_res_extension().value, 0.0, 1e-12);
  BOOST_CHECK_EQUAL(ils.high_res_extension().units.name(), units::nm.name());
  IdentityIls ils_wn(sg, units::inv_cm);
  BOOST_CHECK_CLOSE(ils_wn.high_res_extension().value, 0.0, 1e-12);
  BOOST_CHECK_EQUAL(ils_wn.high_res_extension().units.name(),
                    units::inv_cm.name());
  Array<double, 1> wn(3);
  wn = 13000.0, 13001.0, 13002.0;
  Array<double, 1> rad(3);
  rad = 1.0, 2.0, 3.0;
  std::vector<int> pix;
  Array<double, 1> r = ils.apply_ils(wn, rad, pix);
  BOOST_CHECK_MATRIX_CLOSE_TOL(r, rad, 1e-12);
  ArrayAd<double, 1> rad_ad(rad.copy(), Array<double, 2>(3, 1));
  rad_ad.jacobian() = 1.0, 2.0, 3.0;
  ArrayAd<double, 1> r_ad = ils.apply_ils(wn, rad_ad, pix);
  BOOST_CHECK_MATRIX_CLOSE_TOL(r_ad.value(), rad, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(r_ad.jacobian(), rad_ad.jacobian(), 1e-12);
}

// With a pixel grid that descends IdentityIls gave the radiance in the
// ascending order of its input, not in the order of the pixels.
// Origin: review pass 1, I9
BOOST_AUTO_TEST_CASE(identity_ils_descending_pixels)
{
  Array<double, 1> up(4), down(4), wn(3), rad(3), reversed(3);
  up = 1, 2, 3, 4;
  down = 4, 3, 2, 1;
  wn = 1, 2, 3;
  rad = 10, 20, 30;
  reversed = 30, 20, 10;
  ArrayAd<double, 1> rad_ad(rad, 2);
  rad_ad.value() = rad;
  rad_ad.jacobian() = 1, 2, 3, 4, 5, 6;
  Array<double, 2> jac_reversed(3, 2);
  jac_reversed = 5, 6, 3, 4, 1, 2;
  IdentityIls ascending(boost::make_shared<SampleGridSpectralDomain>(
      SpectralDomain(up, units::micron), "a"));
  IdentityIls descending(boost::make_shared<SampleGridSpectralDomain>(
      SpectralDomain(down, units::micron), "d"));
  BOOST_CHECK_MATRIX_CLOSE(ascending.apply_ils(wn, rad, {0, 1, 2}), rad);
  BOOST_CHECK_MATRIX_CLOSE(ascending.apply_ils(wn, rad_ad, {0, 1, 2}).value(),
                           rad);
  Array<double, 1> r(descending.apply_ils(wn, rad, {1, 2, 3}));
  BOOST_CHECK_MATRIX_CLOSE(r, reversed);
  BOOST_CHECK(r.isStorageContiguous());
  ArrayAd<double, 1> r_ad(descending.apply_ils(wn, rad_ad, {1, 2, 3}));
  BOOST_CHECK_MATRIX_CLOSE(r_ad.value(), reversed);
  BOOST_CHECK_MATRIX_CLOSE(r_ad.jacobian(), jac_reversed);
  // Without a Jacobian
  BOOST_CHECK_MATRIX_CLOSE(
      descending.apply_ils(wn, ArrayAd<double, 1>(rad), {1, 2, 3}).value(),
      reversed);
}

BOOST_AUTO_TEST_SUITE_END()

#include "ils_grating.h"
#include "hdf_file.h"
#include "dispersion_polynomial.h"
#include "ils_table.h"
#include "unit_test_support.h"
#include "ifstream_cs.h"
#include "fp_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ils_grating, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  Array<double, 1> coeff(2);
  coeff = 1.28695614e+04, 1.99492886e-01;
  Array<double, 1> var(1805);
  firstIndex i1;
  var = i1 + 1;
  boost::shared_ptr<DispersionPolynomial> d(
      new DispersionPolynomial(coeff, units::inv_cm, var, "Test band"));
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils_func(
      new IlsTableLinear(hf, 0, "A-Band"));
  IlsGrating ils(d, ils_func);

  StateVector sv;
  sv.add_observer(ils);
  Array<double, 1> x(2);
  x(0) = coeff(0);
  x(1) = 0;
  sv.update_state(x);

  std::vector<int> plist;
  // Arbitrary list of pixels.
  plist.push_back(403);
  plist.push_back(405);
  for(int i = 407; i <= 414; ++i)
    plist.push_back(i);

  IfstreamCs expected(test_data_dir() + "expected/ils_grating/basic");
  Array<double, 1> wn_in, rad_hres_in, rad_out_expect;
  expected >> wn_in >> rad_hres_in >> rad_out_expect;

  BOOST_CHECK_MATRIX_CLOSE(ils.apply_ils(wn_in, rad_hres_in, plist),
                           rad_out_expect);

  Array<double, 2> jac_rad_fake(rad_hres_in.rows(), 2);
  jac_rad_fake = 0;
  jac_rad_fake(Range::all(), 1) = rad_hres_in;
  ArrayAd<double, 1> rad_hres_in2(rad_hres_in, jac_rad_fake);
  BOOST_CHECK_MATRIX_CLOSE(ils.apply_ils(wn_in, rad_hres_in2, plist).value(),
                           rad_out_expect);
  Array<double, 2> jac = ils.apply_ils(wn_in, rad_hres_in2, plist).jacobian();
  Array<double, 1> v0 = ils.apply_ils(wn_in, rad_hres_in2, plist).value();
  double epsilon = 1e-3;
  x(0) += epsilon;
  sv.update_state(x);
  Array<double, 1> v1 = ils.apply_ils(wn_in, rad_hres_in2, plist).value();
  Array<double, 2> jacd(jac.shape());
  jacd(Range::all(), 0) = (v1 - v0) / epsilon;
  x(0) -= epsilon;
  sv.update_state(x);
  rad_hres_in2.value() *= 1 + epsilon;
  Array<double, 1> v2 = ils.apply_ils(wn_in, rad_hres_in2, plist).value();
  jacd(Range::all(), 1) = (v2 - v0) / epsilon;
  BOOST_CHECK_MATRIX_CLOSE(jac, jacd);
}

// Origin: plan FT9 step 4f, bug list row 129
BOOST_AUTO_TEST_CASE(two_point_window)
{
  // The trapezoid integration needs two high resolution points in the
  // ILS window; two are enough, one is not, and the message counts the
  // points.
  Array<double, 1> coeff(2);
  coeff = 1.28695614e+04, 1.99492886e-01;
  Array<double, 1> var(1805);
  firstIndex i1;
  var = i1 + 1;
  boost::shared_ptr<DispersionPolynomial> d(
      new DispersionPolynomial(coeff, units::inv_cm, var, "Test band"));
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils_func(
      new IlsTableLinear(hf, 0, "A-Band"));
  double ext = 0.1;
  IlsGrating ils(d, ils_func, DoubleWithUnit(ext, units::inv_cm));
  std::vector<int> plist;
  plist.push_back(403);
  double c = d->pixel_grid().data()(403);
  Array<double, 1> wn(2), rad(2);
  wn = c - ext, c + ext;
  rad = 2.0, 2.0;
  // With a Jacobian: with no variables at all, integrate() aborts in
  // Debug on slicing the empty Jacobian, a separate problem
  Array<double, 2> rad_jac(2, 1);
  rad_jac = 0;
  ArrayAd<double, 1> rad_ad(rad, rad_jac);
  Array<double, 1> r;
  BOOST_CHECK_NO_THROW(r.reference(ils.apply_ils(wn, rad, plist)));
  BOOST_CHECK_CLOSE(r(0), 2.0, 1e-8);
  BOOST_CHECK_NO_THROW(r.reference(ils.apply_ils(wn, rad_ad, plist).value()));
  BOOST_CHECK_CLOSE(r(0), 2.0, 1e-8);
  // Both points left of the window: one point (the last) in it
  Array<double, 1> wn1(2);
  wn1 = c - 3 * ext, c - 2 * ext;
  CHECK_THROW_EXCEPTION_CONTAINS(
      ils.apply_ils(wn1, rad, plist),
      "Only 1 high resolution grid points available");
  CHECK_THROW_EXCEPTION_CONTAINS(
      ils.apply_ils(wn1, rad_ad, plist),
      "Only 1 high resolution grid points available");
}

// Origin: plan FT9 step 4f, bug list row 140
BOOST_AUTO_TEST_CASE(size_mismatch_message)
{
  Array<double, 1> coeff(2);
  coeff = 1.28695614e+04, 1.99492886e-01;
  Array<double, 1> var(1805);
  firstIndex i1;
  var = i1 + 1;
  boost::shared_ptr<DispersionPolynomial> d(
      new DispersionPolynomial(coeff, units::inv_cm, var, "Test band"));
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils_func(
      new IlsTableLinear(hf, 0, "A-Band"));
  IlsGrating ils(d, ils_func);
  std::vector<int> plist(1, 403);
  Array<double, 1> wn(3), rad(2);
  wn = 1, 2, 3;
  rad = 1, 1;
  CHECK_THROW_EXCEPTION_CONTAINS(ils.apply_ils(wn, rad, plist),
                                 "sizes 3 and 2");
  CHECK_THROW_EXCEPTION_CONTAINS(
      ils.apply_ils(wn, ArrayAd<double, 1>(rad), plist), "sizes 3 and 2");
}

// Origin: F0 step 9, bug 161
BOOST_AUTO_TEST_CASE(no_variables)
{
  // With no state vector the dispersion has no variables, and a
  // radiance without a Jacobian gives a result without one, equal to
  // the plain array form.
  Array<double, 1> coeff(2);
  coeff = 1.28695614e+04, 1.99492886e-01;
  Array<double, 1> var(1805);
  firstIndex i1;
  var = i1 + 1;
  boost::shared_ptr<DispersionPolynomial> d(
      new DispersionPolynomial(coeff, units::inv_cm, var, "Test band"));
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils_func(
      new IlsTableLinear(hf, 0, "A-Band"));
  IlsGrating ils(d, ils_func);
  std::vector<int> plist;
  for(int i = 403; i <= 414; ++i)
    plist.push_back(i);
  IfstreamCs expected(test_data_dir() + "expected/ils_grating/basic");
  Array<double, 1> wn_in, rad_hres_in;
  expected >> wn_in >> rad_hres_in;
  BOOST_CHECK(d->pixel_grid().data_ad().is_constant());
  ArrayAd<double, 1> res =
      ils.apply_ils(wn_in, ArrayAd<double, 1>(rad_hres_in), plist);
  BOOST_CHECK(res.is_constant());
  BOOST_CHECK_MATRIX_CLOSE(res.value(),
                           ils.apply_ils(wn_in, rad_hres_in, plist));
}

// A half width in cm^-1 with a pixel grid in micron was converted like a
// position: 20 cm^-1 became 500 micron, the whole grid.
// Origin: review pass 1, I8
BOOST_AUTO_TEST_CASE(half_width_units)
{
  Array<double, 1> coeff(2), var(20), center(2), wn(2000), rad(2000);
  coeff = 0.76, 1e-5;
  firstIndex i1;
  var = i1;
  auto d = boost::make_shared<DispersionPolynomial>(coeff, units::micron, var,
                                                    "Test band");
  center = 0.7, 0.8;
  Array<double, 2> dl(2, 3), resp(2, 3);
  dl = -1e-4, 0, 1e-4, -1e-4, 0, 1e-4;
  resp = 0, 1, 0, 0, 1, 0;
  auto func = boost::make_shared<IlsTableLinear>(center, dl, resp, "Test band");
  wn = 0.7595 + 1e-6 * i1;
  rad = 1;
  std::vector<int> plist{5, 10};
  ArrayAd<double, 1> rad_ad(rad, Array<double, 2>(rad.rows(), 1));
  rad_ad.jacobian() = 0;
  IlsGrating wrong(d, func, DoubleWithUnit(20, units::inv_cm));
  CHECK_THROW_EXCEPTION_CONTAINS(wrong.apply_ils(wn, rad, plist),
                                 "is not commensurate with the units");
  CHECK_THROW_EXCEPTION_CONTAINS(wrong.apply_ils(wn, rad_ad, plist),
                                 "is not commensurate with the units");
  // Another unit of the same kind is fine
  IlsGrating ils(d, func, DoubleWithUnit(0.1, units::nm));
  Array<double, 1> expect(2);
  expect = 1;
  BOOST_CHECK_MATRIX_CLOSE_TOL(ils.apply_ils(wn, rad, plist), expect, 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(ils.apply_ils(wn, rad_ad, plist).value(), expect,
                               1e-10);
}

// A table so narrow that no point of the grid lies in it, which gives a
// response of 0 everywhere
// Origin: review pass 1, I17
BOOST_AUTO_TEST_CASE(no_response)
{
  Array<double, 1> coeff(2), var(20), center(2), wn(60), rad(60);
  coeff = 1000, 1;
  firstIndex i1;
  var = i1;
  auto d = boost::make_shared<DispersionPolynomial>(coeff, units::inv_cm, var,
                                                    "Test band");
  center = 900, 1100;
  Array<double, 2> dl(2, 3), resp(2, 3);
  dl = -0.01, 0, 0.01, -0.01, 0, 0.01;
  resp = 1;
  auto func = boost::make_shared<IlsTableLinear>(center, dl, resp, "Test band");
  wn = 995.25 + 0.5 * i1;
  rad = 1;
  IlsGrating ils(d, func, DoubleWithUnit(2, units::inv_cm));
  CHECK_THROW_EXCEPTION_CONTAINS(ils.apply_ils(wn, rad, {5}),
                                 "The ILS response is 0 at all");
}

BOOST_AUTO_TEST_SUITE_END()

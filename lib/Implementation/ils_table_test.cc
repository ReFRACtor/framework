#include "ils_fast_apply.h"
#include "ils_gaussian.h"
#include "ils_imp_base.h"
#include "ils_table.h"
#include "unit_test_support.h"
#include "derivative_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ils_table, GlobalFixture)

BOOST_AUTO_TEST_CASE(table)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  IlsTableLinear ils(hf, 0, "A-Band");
  BOOST_CHECK_EQUAL(ils.band_name(), "A-Band");
  IfstreamCs expected(test_data_dir() + "expected/ils_table/table");
  double wn_center_val;
  Array<double, 1> wn, response_expected;
  expected >> wn_center_val >> wn >> response_expected;
  Array<double, 1> grad(2);
  grad = 1, 0.1;
  AutoDerivative<double> wn_center(wn_center_val, grad);
  ArrayAd<double, 1> response;
  ils.ils(wn_center, wn, response);
  BOOST_CHECK_MATRIX_CLOSE(response.value(), response_expected);
  double epsilon = 0.001;
  ArrayAd<double, 1> response2;
  ils.ils(wn_center_val + epsilon, wn, response2);
  BOOST_CHECK_MATRIX_CLOSE(response.jacobian()(Range::all(), 0),
                           (response2.value() - response.value()) / epsilon);
  BOOST_CHECK_MATRIX_CLOSE(response.jacobian()(Range::all(), 1),
                           (response2.value() - response.value()) / epsilon *
                               0.1);
}

// Repeat tests from above, but with the function_type set to interpol
BOOST_AUTO_TEST_CASE(interpol)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_interpol.h5");
  IlsTableLinear ils(hf, 0, "A-Band");
  BOOST_CHECK_EQUAL(ils.band_name(), "A-Band");
  IfstreamCs expected(test_data_dir() + "expected/ils_table/interpol");
  double wn_center_val;
  Array<double, 1> wn, response_expected;
  expected >> wn_center_val >> wn >> response_expected;
  Array<double, 1> grad(2);
  grad = 1, 0.1;
  AutoDerivative<double> wn_center(wn_center_val, grad);
  ArrayAd<double, 1> response;
  ils.ils(wn_center, wn, response);
  BOOST_CHECK_MATRIX_CLOSE(response.value(), response_expected);
  double epsilon = 0.001;
  ArrayAd<double, 1> response2;
  ils.ils(wn_center_val + epsilon, wn, response2);
  // Typical value of jacobian is 0.001, so 1e-6 is about 0.1% difference
  // with finite difference which is perfectly reasonable.
  BOOST_CHECK_MATRIX_CLOSE_TOL(response.jacobian()(Range::all(), 0),
                               (response2.value() - response.value()) / epsilon,
                               1e-6);
  BOOST_CHECK_MATRIX_CLOSE_TOL(
      response.jacobian()(Range::all(), 1),
      (response2.value() - response.value()) / epsilon * 0.1, 1e-6);
}

// Make sure can use a table where values are interpreted in log space
BOOST_AUTO_TEST_CASE(log_table)
{
  // Use OCO ILS values
  HdfFile hf(test_data_dir() + "in/ils/ils_log_table.h5");
  IlsTableLog ils(hf, 0, "A-Band");
  BOOST_CHECK_EQUAL(ils.band_name(), "A-Band");
  IfstreamCs expected(test_data_dir() + "expected/ils_table/log_table");
  double center_val;
  Array<double, 1> wl, response_expected;
  expected >> center_val >> wl >> response_expected;
  Array<double, 1> grad(2);
  grad = 1, 0.1;
  AutoDerivative<double> wl_center(center_val, grad);
  ArrayAd<double, 1> response;
  ils.ils(wl_center, wl, response);
  BOOST_CHECK_MATRIX_CLOSE_TOL(response.value(), response_expected, 1e-4);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils =
      boost::make_shared<IlsTableLinear>(hf, 0, "A-Band");
  std::string d = serialize_write_string(ils);
  if(false)
    std::cerr << d;
  boost::shared_ptr<IlsTableLinear> ils_r =
      serialize_read_string<IlsTableLinear>(d);
  BOOST_CHECK_EQUAL(ils_r->band_name(), "A-Band");
  IfstreamCs expected(test_data_dir() + "expected/ils_table/table");
  double wn_center_val;
  Array<double, 1> wn, response_expected;
  expected >> wn_center_val >> wn >> response_expected;
  Array<double, 1> grad(2);
  grad = 1, 0.1;
  AutoDerivative<double> wn_center(wn_center_val, grad);
  ArrayAd<double, 1> response;
  ils_r->ils(wn_center, wn, response);
  BOOST_CHECK_MATRIX_CLOSE(response.value(), response_expected);
  double epsilon = 0.001;
  ArrayAd<double, 1> response2;
  ils_r->ils(wn_center_val + epsilon, wn, response2);
  BOOST_CHECK_MATRIX_CLOSE(response.jacobian()(Range::all(), 0),
                           (response2.value() - response.value()) / epsilon);
  BOOST_CHECK_MATRIX_CLOSE(response.jacobian()(Range::all(), 1),
                           (response2.value() - response.value()) / epsilon *
                               0.1);
}
// Origin: plan FT4, triage D5 (refractor-muses constructs IlsTable).
// The table given as arrays, with and without interpolation in
// wavenumber, against values worked out from the table, and the
// derivative with respect to the center against finite differences.
namespace {
// Two table wavenumbers, 1000 and 1010. At each, a triangle of
// half width 1 (1000) or 2 (1010) in delta lambda, peak 1.
template<class T> T triangle_table(bool Interp)
{
  Array<double, 1> wn(2);
  Array<double, 2> dl(2, 5), resp(2, 5);
  wn = 1000, 1010;
  dl = -1, -0.5, 0, 0.5, 1, -2, -1, 0, 1, 2;
  resp = 0, 0.5, 1, 0.5, 0, 0, 0.5, 1, 0.5, 0;
  return T(wn, dl, resp, "Band 1", Interp);
}

double tri(double X, double Half)
{
  return std::max(0.0, 1 - std::abs(X) / Half);
}
}

BOOST_AUTO_TEST_CASE(arrays)
{
  IlsTableLinear ils = triangle_table<IlsTableLinear>(false);
  BOOST_CHECK_EQUAL(ils.band_name(), "Band 1");
  BOOST_CHECK_EQUAL(ils.wavenumber().rows(), 2);
  BOOST_CHECK_EQUAL(ils.delta_lambda().cols(), 5);
  BOOST_CHECK_CLOSE(ils.response()(1, 3), 0.5, 1e-12);
  BOOST_CHECK(ils.print_to_string().contains("Interpolate wavenumber: false"));
  BOOST_CHECK(!ils.print_to_string().contains("Hdf file"));
  // A center uses the nearest table, and the lower one halfway.
  Array<double, 1> off(5);
  off = -0.8, -0.4, 0.0, 0.3, 0.9;
  for(double c : {1005.0, 1004.9, 1005.1, 999.0, 1012.0}) {
    ArrayAd<double, 1> r;
    Array<double, 1> wn(off + c);
    ils.ils(AutoDerivative<double>(c), wn, r);
    // Below the first table wavenumber the first table is used too.
    double half = (c > 1005 ? 2 : 1);
    for(int i = 0; i < wn.rows(); ++i)
      BOOST_CHECK_CLOSE(r.value()(i) + 1, tri(wn(i) - c, half) + 1, 1e-10);
  }
}

BOOST_AUTO_TEST_CASE(interpolate_wavenumber)
{
  IlsTableLinear ils = triangle_table<IlsTableLinear>(true);
  BOOST_CHECK(ils.print_to_string().contains("Interpolate wavenumber: true"));
  Array<double, 1> wn(4);
  wn = 1006.7, 1007.2, 1007.5, 1008.3;
  // At 1007.5, 75% of the way from 1000 to 1010.
  double c = 1007.5;
  ArrayAd<double, 1> r;
  ils.ils(AutoDerivative<double>(c), wn, r);
  for(int i = 0; i < wn.rows(); ++i)
    BOOST_CHECK_CLOSE(r.value()(i) + 1,
                      0.25 * tri(wn(i) - c, 1) + 0.75 * tri(wn(i) - c, 2) + 1,
                      1e-10);
  // Past the last table wavenumber there is nothing to interpolate to.
  Array<double, 1> wn2(wn + 3.5);
  ils.ils(AutoDerivative<double>(1011.0), wn2, r);
  for(int i = 0; i < wn2.rows(); ++i)
    BOOST_CHECK_CLOSE(r.value()(i) + 1, tri(wn2(i) - 1011.0, 2) + 1, 1e-10);
  // The derivative with respect to the center, through both the shift
  // and the interpolation weight, at points away from the corners.
  for(int i = 0; i < wn.rows(); ++i)
    check_derivative(
        [&](const std::vector<AutoDerivative<double>>& X) {
          ArrayAd<double, 1> rr;
          ils.ils(X[0], wn, rr);
          // A copy: rr(i) refers into rr, gone when the lambda returns.
          return AutoDerivative<double>(rr(i));
        },
        {1007.45}, 1e-6, 1e-6, "IlsTable, interpolated");
}

BOOST_AUTO_TEST_CASE(arrays_serialization)
{
  auto ils =
      boost::make_shared<IlsTableLinear>(triangle_table<IlsTableLinear>(true));
  auto r = serialize_read_string<IlsTableLinear>(serialize_write_string(ils));
  BOOST_CHECK_MATRIX_CLOSE(r->response(), ils->response());
  BOOST_CHECK_MATRIX_CLOSE(r->delta_lambda(), ils->delta_lambda());
  Array<double, 1> wn(2);
  wn = 1006.6, 1007.8;
  ArrayAd<double, 1> a, b;
  ils->ils(AutoDerivative<double>(1007.5), wn, a);
  r->ils(AutoDerivative<double>(1007.5), wn, b);
  BOOST_CHECK_MATRIX_CLOSE(a.value(), b.value());
  BOOST_CHECK(r->print_to_string().contains("Interpolate wavenumber: true"));
}

BOOST_AUTO_TEST_CASE(hdf_print)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  IlsTableLinear ils(hf, 0, "A-Band");
  BOOST_CHECK(ils.print_to_string().contains("ils_linear_table.h5"));
  BOOST_CHECK(ils.print_to_string().contains("Instrument/ILS"));
}

// Archives written before hdf_band_name was deleted (class version 0)
// still read, with the members after it in place.
// Origin: plan F1 step 2b
BOOST_AUTO_TEST_CASE(read_version_0)
{
  std::string d = test_data_dir() + "in/ils/version_0/";
  Array<double, 1> wn(5);
  wn = 12999.9, 12999.95, 13000, 13000.05, 13000.1;
  AutoDerivative<double> center(13000.0);
  ArrayAd<double, 1> r(5, 0), expected(5, 0);

  auto g = serialize_read_binary<IlsGaussian>(d + "IlsGaussian.bin.gz");
  BOOST_CHECK_EQUAL(g->band_name(), "ABO2");
  g->ils(center, wn, r);
  IlsGaussian(0.5, "ABO2").ils(center, wn, expected);
  BOOST_CHECK_MATRIX_CLOSE(r.value(), expected.value());

  auto t = serialize_read_binary<IlsTableLog>(d + "IlsTableLog.bin.gz");
  BOOST_CHECK_EQUAL(t->band_name(), "ABO2");
  BOOST_CHECK_EQUAL(t->wavenumber().rows(), 2);
  BOOST_CHECK_CLOSE(t->wavenumber()(1), 13100.0, 1e-10);
  BOOST_CHECK_CLOSE(t->response()(1, 1), 1.0, 1e-10);

  auto f = serialize_read_binary<IlsFastApply>(d + "IlsFastApply.bin.gz");
  BOOST_CHECK_EQUAL(f->band_name(), "ABO2");
  std::vector<int> pixel_list = {0, 1};
  Array<double, 1> hres(6), rad(6);
  hres = 12950, 12950.1, 12950.2, 12950.3, 12950.4, 12950.5;
  rad = 1.0, 1.2, 1.4, 1.6, 1.8, 2.0;
  BOOST_CHECK_EQUAL(f->apply_ils(hres, rad, pixel_list).rows(), 2);

  auto id = serialize_read_binary<IdentityIls>(d + "IdentityIls.bin.gz");
  BOOST_CHECK(id->sample_grid());
  BOOST_CHECK(id->pixel_grid().data().rows() > 0);
}

namespace {
// Two rows with responses that differ by a factor of 2
template<class T> void check_outside_of_table(bool Interpolate)
{
  Array<double, 1> center(2);
  center = 100, 200;
  Array<double, 2> dl(2, 3), resp(2, 3);
  dl = -1, 0, 1, -1, 0, 1;
  resp = 0.5, 1, 0.25, 1, 2, 0.5;
  T ils(center, dl, resp, "band", Interpolate);
  Array<double, 1> grad(1);
  grad = 1;
  ArrayAd<double, 1> res;
  // Beyond the first and the last delta_lambda the response is 0, with a
  // gradient of 0. On the last points it is the table's.
  Array<double, 1> wn(5), expect(5);
  for(double c : {100.0, 200.5}) {
    wn = c - 3, c - 1, c, c + 1, c + 3;
    expect = 0, 0.5, 1, 0.25, 0;
    if(c > 150)
      expect *= 2;
    ils.ils(AutoDerivative<double>(c, grad), wn, res);
    BOOST_CHECK_MATRIX_CLOSE_TOL(res.value(), expect, 1e-12);
    BOOST_CHECK_EQUAL(res.jacobian()(0, 0), 0);
    BOOST_CHECK_EQUAL(res.jacobian()(4, 0), 0);
  }
  // A center below the first wavenumber uses the first row, one above
  // the last one the last row
  wn.resize(1);
  wn = 50;
  ils.ils(AutoDerivative<double>(50, grad), wn, res);
  BOOST_CHECK_CLOSE(res.value()(0), 1.0, 1e-10);
  wn = 300;
  ils.ils(AutoDerivative<double>(300, grad), wn, res);
  BOOST_CHECK_CLOSE(res.value()(0), 2.0, 1e-10);
}
}

namespace {
template<class T> void check_row_at_center()
{
  Array<double, 1> center(4);
  center = 100, 101, 102, 103;
  Array<double, 2> dl(4, 3), resp(4, 3);
  for(int i = 0; i < 4; ++i) {
    dl(i, Range::all()) = -1, 0, 1;
    resp(i, Range::all()) = 0.5 * (i + 1), i + 1, 0.5 * (i + 1);
  }
  T ils(center, dl, resp, "band");
  Array<double, 1> wn(1);
  ArrayAd<double, 1> res;
  for(int i = 0; i < 4; ++i)
    for(double c : {center(i), std::nextafter(center(i), 0.0),
                    std::nextafter(center(i), 1000.0)}) {
      wn = c;
      ils.ils(AutoDerivative<double>(c), wn, res);
      BOOST_CHECK_CLOSE(res.value()(0), i + 1.0, 1e-10);
    }
}
}

// The table has a row at the center of each pixel, as the creator makes it.
// The last row below the center was used, so a pixel had the row of the pixel
// before, or its own after a move of the center by one unit in the last place.
// Origin: review pass 1, bug 319
BOOST_AUTO_TEST_CASE(row_at_center)
{
  check_row_at_center<IlsTableLinear>();
  check_row_at_center<IlsTableLog>();
}

// The response was extrapolated: 0.5, 1, 0.25 at -1, 0, 1 gave -1.25 at 3.
// Origin: review pass 1, I17
BOOST_AUTO_TEST_CASE(outside_of_table)
{
  for(bool interpolate : {false, true}) {
    check_outside_of_table<IlsTableLinear>(interpolate);
    check_outside_of_table<IlsTableLog>(interpolate);
  }
}

// Origin: review pass 1, I17
BOOST_AUTO_TEST_CASE(table_sizes)
{
  Array<double, 1> center(2);
  center = 100, 200;
  Array<double, 2> dl(2, 3), resp(2, 2);
  dl = -1, 0, 1, -1, 0, 1;
  resp = 1;
  CHECK_THROW_EXCEPTION_CONTAINS(
      IlsTableLinear(center, dl, resp, "band"),
      "It has 2 wavenumbers, delta_lambda is 2 x 3 and response 2 x 2");
  CHECK_THROW_EXCEPTION_CONTAINS(IlsTableLinear(Array<double, 1>(),
                                                Array<double, 2>(),
                                                Array<double, 2>(), "band"),
                                 "It has 0 wavenumbers");
}

BOOST_AUTO_TEST_SUITE_END()

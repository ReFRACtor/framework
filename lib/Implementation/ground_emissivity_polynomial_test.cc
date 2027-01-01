#include "ground_emissivity_polynomial.h"
#include "snapshot_test_support.h"
#include "state_mapping_at_indexes.h"
#include "state_mapping_log.h"
#include "unit_test_support.h"
#include "array_layout_test_support.h"
#include "fp_exception.h"
#include <sstream>
#include "state_vector.h"

using namespace FullPhysics;
using namespace blitz;
BOOST_FIXTURE_TEST_SUITE(ground_emissivity_polynomial, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  int num_channels = 1;
  Array<double, 2> spec_coeffs(num_channels, 2);
  spec_coeffs = 0.95, 1e-4;

  Array<double, 1> ref_point_values(num_channels);
  ref_point_values = 900;
  ArrayWithUnit<double, 1> ref_points(ref_point_values, Unit("cm^-1"));

  std::vector<std::string> band_names = {"Channel_1"};

  auto emiss = GroundEmissivityPolynomial(spec_coeffs, ref_points, band_names);

  BOOST_CHECK_CLOSE(
      emiss.emissivity(DoubleWithUnit(655, units::inv_cm), 0).value(), 0.9255,
      1e-8);
  BOOST_CHECK_CLOSE(
      emiss.emissivity(DoubleWithUnit(900, units::inv_cm), 0).value(), 0.95,
      1e-8);
  BOOST_CHECK_CLOSE(
      emiss.emissivity(DoubleWithUnit(1090, units::inv_cm), 0).value(), 0.969,
      1e-8);

  // Check jacobians, need to attach to a StateVector
  StateVector sv;
  sv.add_observer(emiss);
  sv.update_state(spec_coeffs(0, Range::all()));

  ArrayAd<double, 1> surf_param = emiss.surface_parameter(1090, 0);

  BOOST_CHECK_EQUAL(surf_param.value().rows(), 1);

  BOOST_CHECK_CLOSE(surf_param.value()(0), 0.969, 1e-6);

  // Slope jacobian should just be input_wn - ref_wn
  BOOST_CHECK_CLOSE(surf_param.jacobian()(0, 0), 1, 1e-8);
  BOOST_CHECK_CLOSE(surf_param.jacobian()(0, 1), 1090 - 900, 1e-6);
}

// Origin: plan FT4, triage A13. Two channels: the accessors, the BRDF
// type, the state vector names, the identifier, and a size mismatch.
BOOST_AUTO_TEST_CASE(accessors_and_names)
{
  Array<double, 2> spec_coeffs(2, 3);
  spec_coeffs = 0.95, 1e-4, 0, 0.90, 2e-4, 1e-7;
  Array<double, 1> ref_point_values(2);
  ref_point_values = 900, 1000;
  ArrayWithUnit<double, 1> ref_points(ref_point_values, Unit("cm^-1"));
  std::vector<std::string> band_names = {"Channel_1", "Channel_2"};
  GroundEmissivityPolynomial emiss(spec_coeffs, ref_points, band_names);
  BOOST_CHECK_EQUAL(emiss.number_spectrometer(), 2);
  BOOST_CHECK_EQUAL(emiss.number_params(), 3);
  BOOST_CHECK_EQUAL(emiss.reference_point(1).value, 1000);
  BOOST_CHECK(emiss.reference_point(1).units == units::inv_cm);
  BOOST_CHECK(emiss.spurr_brdf_type() == SpurrBrdfType::EMISSIVITY);
  BOOST_CHECK_EQUAL(emiss.sub_state_identifier(),
                    "ground/emissivity_polynomial");
  // Second channel: 0.90 + 2e-4 dx + 1e-7 dx^2 at dx = 100
  BOOST_CHECK_CLOSE(
      emiss.emissivity(DoubleWithUnit(1100, units::inv_cm), 1).value(),
      0.90 + 2e-2 + 1e-3, 1e-8);
  StateVector sv;
  sv.add_observer(emiss);
  Array<double, 1> x(6);
  x = 0.95, 1e-4, 0, 0.90, 2e-4, 1e-7;
  sv.update_state(x);
  Array<std::string, 1> nm = sv.state_vector_name();
  BOOST_CHECK(nm(0).contains("Channel_1"));
  BOOST_CHECK(nm(3).contains("Channel_2"));
  BOOST_CHECK(nm(0) != nm(1));
  std::ostringstream os;
  os << emiss;
  BOOST_CHECK(!os.str().empty());

  Array<double, 1> one_ref(1);
  one_ref = 900;
  BOOST_CHECK_THROW(GroundEmissivityPolynomial(
                        spec_coeffs,
                        ArrayWithUnit<double, 1>(one_ref, Unit("cm^-1")),
                        band_names),
                    Exception);
}

// Origin: plan FT9 step 4f, bug list row 137
BOOST_AUTO_TEST_CASE(bad_sensor_index)
{
  Array<double, 2> spec_coeffs(1, 2);
  spec_coeffs = 0.95, 1e-4;
  Array<double, 1> ref_point_values(1);
  ref_point_values = 900;
  ArrayWithUnit<double, 1> ref_points(ref_point_values, Unit("cm^-1"));
  std::vector<std::string> band_names = {"Channel_1"};
  GroundEmissivityPolynomial emiss(spec_coeffs, ref_points, band_names);
  // The index is checked before the reference point is read
  CHECK_THROW_EXCEPTION_CONTAINS(
      emiss.emissivity(DoubleWithUnit(900, units::inv_cm), 1),
      "Value:           1");
  CHECK_THROW_EXCEPTION_CONTAINS(emiss.reference_point(1),
                                 "Value:           1");
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(covariance)
{
  Array<double, 2> spec_coeffs(2, 3);
  spec_coeffs = 0.95, 1e-4, 0, 0.90, 2e-4, 1e-7;
  Array<double, 1> ref_point_values(2);
  ref_point_values = 900, 1000;
  ArrayWithUnit<double, 1> ref_points(ref_point_values, Unit("cm^-1"));
  std::vector<std::string> band_names = {"Channel_1", "Channel_2"};
  GroundEmissivityPolynomial emiss(spec_coeffs, ref_points, band_names);
  // Nothing until a covariance is set
  BOOST_CHECK_EQUAL(emiss.emiss_covariance(0).rows(), 0);
  ArrayAd<double, 1> x(emiss.coefficient().copy());
  Array<double, 2> cov(x.rows(), x.rows());
  cov = 0;
  for(int i = 0; i < x.rows(); ++i)
    for(int j = 0; j < x.rows(); ++j)
      cov(i, j) = (i == j ? 10.0 + i : 0.1 * (i + j));
  emiss.update_sub_state(x, cov);
  Array<double, 2> c1(emiss.emiss_covariance(1));
  BOOST_CHECK_EQUAL(c1.rows(), 3);
  BOOST_CHECK_CLOSE(c1(0, 0), cov(3, 3), 1e-10);
  BOOST_CHECK_CLOSE(c1(1, 2), cov(4, 5), 1e-10);
  REFRACTOR_CHECK_SNAPSHOT("emiss_covariance_1", c1);
}

// The covariance is the one of the coefficients the class works with, not of
// what is retrieved: J C J^T
// Origin: bug 191, triage T11 and handoff question 29
BOOST_AUTO_TEST_CASE(covariance_with_a_mapping)
{
  Array<double, 2> coeffs(2, 2);
  coeffs = 0.5, 0.01, 0.6, 0.02;
  Array<double, 1> ref(2);
  ref = 900, 1000;
  std::vector<std::string> names = {"A", "B"};
  auto make = [&](const boost::shared_ptr<StateMapping>& m) {
    return boost::make_shared<GroundEmissivityPolynomial>(
        coeffs, ArrayWithUnit<double, 1>(ref, units::inv_cm), names, m);
  };
  // The logarithm is retrieved: d c = c d(log c)
  boost::shared_ptr<GroundEmissivityPolynomial> g =
      make(boost::make_shared<StateMappingLog>());
  ArrayAd<double, 1> x(g->coefficient().copy());
  Array<double, 2> cov(x.rows(), x.rows());
  for(int i = 0; i < x.rows(); ++i)
    for(int j = 0; j < x.rows(); ++j)
      cov(i, j) = (i == j ? 0.1 * (i + 1) : 0.01);
  g->update_sub_state(x, cov);
  Array<double, 2> c1(g->emiss_covariance(1));
  Array<double, 2> e1(2, 2);
  e1 = 0.6 * 0.3 * 0.6, 0.6 * 0.01 * 0.02, 0.02 * 0.01 * 0.6, 0.02 * 0.4 * 0.02;
  BOOST_CHECK_MATRIX_CLOSE_TOL(c1, e1, 1e-12);

  // Only the second coefficient of the first band and the first of the second
  Array<int, 1> index(2);
  index = 1, 2;
  g = make(boost::make_shared<StateMappingAtIndexes>(index));
  ArrayAd<double, 1> x2(g->coefficient().copy());
  BOOST_REQUIRE_EQUAL(x2.rows(), 2);
  Array<double, 2> cov2(2, 2);
  cov2 = 4, 1, 1, 9;
  g->update_sub_state(x2, cov2);
  Array<double, 2> e2(2, 2);
  e2 = 0, 0, 0, 4;
  BOOST_CHECK_MATRIX_CLOSE_TOL(g->emiss_covariance(0), e2, 1e-12);
  e2 = 9, 0, 0, 0;
  BOOST_CHECK_MATRIX_CLOSE_TOL(g->emiss_covariance(1), e2, 1e-12);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(constructor_checks)
{
  Array<double, 2> spec_coeffs(2, 3);
  spec_coeffs = 0.95;
  Array<double, 1> one(1);
  one = 900;
  std::vector<std::string> names = {"Channel_1", "Channel_2"};
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundEmissivityPolynomial(
          spec_coeffs, ArrayWithUnit<double, 1>(one, Unit("cm^-1")), names),
      "Number of spectrometers in Spec_coeffs: 2 does not match the number in "
      "Ref_points: 1");
  Array<double, 1> two(2);
  two = 900, 1000;
  std::vector<std::string> names3 = {"A", "B", "C"};
  CHECK_THROW_EXCEPTION_CONTAINS(
      GroundEmissivityPolynomial(
          spec_coeffs, ArrayWithUnit<double, 1>(two, Unit("cm^-1")), names3),
      "Number of spectrometers in Spec_coeffs: 2 does not match the number in "
      "Desc_band_names: 3");
}

// The coefficients are the same however the array is stored
// Origin: F1 step 5, bug 234
BOOST_AUTO_TEST_CASE(coefficient_layout)
{
  Array<double, 2> c(2, 3);
  c = 10 * tensor::i + tensor::j + 1;
  Array<double, 1> expect(2 * 3);
  expect = 10 * (tensor::i / 3) + tensor::i % 3 + 1;
  Array<double, 1> ref(2);
  ref = 0.77, 1.6;
  ArrayWithUnit<double, 1> ref_points(ref, units::micron);
  std::vector<std::string> names = {"A", "B"};
  for(const Array<double, 2>& a : array_layouts(c)) {
    BOOST_CHECK_MATRIX_CLOSE(
        GroundEmissivityPolynomial(a, ref_points, names).coefficient().value(),
        expect);
  }
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_index)
{
  // Python can call these with any index
  Array<double, 2> coeffs(1, 2);
  coeffs = 0.95, 1e-4;
  Array<double, 1> ref(1);
  ref = 900;
  auto g = boost::make_shared<GroundEmissivityPolynomial>(
      coeffs, ArrayWithUnit<double, 1>(ref, units::inv_cm),
      std::vector<std::string>{"Channel_1"});
  for(int i : {-1, 2})
    CHECK_THROW_EXCEPTION_CONTAINS(g->state_vector_name_i(i),
                                   "Value:           " + std::to_string(i));
}

BOOST_AUTO_TEST_SUITE_END()

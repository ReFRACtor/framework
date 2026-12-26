#include "ground_ross_li.h"
#include "global_fixture.h"
#include "unit_test_support.h"
#include "array_layout_test_support.h"
#include "state_vector.h"
#include "spurr_brdf_types.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ground_ross_li, GlobalFixture)

// Two bands, weights in the order Kiso, Kvol, Kgeo
static boost::shared_ptr<GroundRossLi> make_ground()
{
  Array<double, 2> coeffs(2, 3);
  coeffs = 0.04, 0.02, 0.01,
           0.30, 0.15, 0.05;
  Array<double, 1> ref(2);
  ref = 0.46, 0.86;
  std::vector<std::string> names;
  names.push_back("B1");
  names.push_back("B2");
  return boost::make_shared<GroundRossLi>(coeffs, ArrayWithUnit<double, 1>(ref, units::micron), names);
}

BOOST_AUTO_TEST_CASE(type_and_parameters)
{
  boost::shared_ptr<GroundRossLi> g = make_ground();
  StateVector sv;
  sv.add_observer(*g);
  sv.update_state(g->coefficient().value());

  BOOST_CHECK_EQUAL((int) g->spurr_brdf_type(), (int) SpurrBrdfType::ROSSLI);
  BOOST_CHECK_EQUAL(g->number_spectrometer(), 2);

  // surface_parameter is Kiso, Kvol, Kgeo of the band, at any wavenumber
  ArrayAd<double, 1> s0 = g->surface_parameter(21000, 0);
  BOOST_CHECK_EQUAL(s0.rows(), 3);
  BOOST_CHECK_CLOSE(s0.value()(0), 0.04, 1e-10);
  BOOST_CHECK_CLOSE(s0.value()(1), 0.02, 1e-10);
  BOOST_CHECK_CLOSE(s0.value()(2), 0.01, 1e-10);
  ArrayAd<double, 1> s1 = g->surface_parameter(11500, 1);
  BOOST_CHECK_CLOSE(s1.value()(0), 0.30, 1e-10);
  BOOST_CHECK_CLOSE(s1.value()(1), 0.15, 1e-10);
  BOOST_CHECK_CLOSE(s1.value()(2), 0.05, 1e-10);
  BOOST_CHECK_CLOSE(g->surface_parameter(15000, 0).value()(1), 0.02, 1e-10);

  BOOST_CHECK_CLOSE(g->kiso(1).value(), 0.30, 1e-10);
  BOOST_CHECK_CLOSE(g->kvol(1).value(), 0.15, 1e-10);
  BOOST_CHECK_CLOSE(g->kgeo(1).value(), 0.05, 1e-10);
}

BOOST_AUTO_TEST_CASE(jacobian_is_identity_in_the_state_vector)
{
  boost::shared_ptr<GroundRossLi> g = make_ground();
  StateVector sv;
  sv.add_observer(*g);
  sv.update_state(g->coefficient().value());

  // Band 1 parameters are state vector elements 3, 4, 5
  ArrayAd<double, 1> s = g->surface_parameter(11500, 1);
  BOOST_CHECK_EQUAL(s.number_variable(), 6);
  for(int p = 0; p < 3; ++p)
    for(int v = 0; v < 6; ++v)
      BOOST_CHECK_SMALL(s.jacobian()(p, v) - (v == 3 + p ? 1.0 : 0.0), 1e-12);
}

BOOST_AUTO_TEST_CASE(names_and_clone)
{
  boost::shared_ptr<GroundRossLi> g = make_ground();
  BOOST_CHECK_EQUAL(g->state_vector_name_i(0), "Ground Ross-Li B1 Kiso");
  BOOST_CHECK_EQUAL(g->state_vector_name_i(4), "Ground Ross-Li B2 Kvol");
  BOOST_CHECK_EQUAL(g->state_vector_name_i(5), "Ground Ross-Li B2 Kgeo");

  boost::shared_ptr<Ground> c = g->clone();
  BOOST_CHECK_EQUAL((int) c->spurr_brdf_type(), (int) SpurrBrdfType::ROSSLI);
  BOOST_CHECK_CLOSE(c->surface_parameter(11500, 1).value()(2), 0.05, 1e-10);
}

BOOST_AUTO_TEST_CASE(wrong_shape_is_refused)
{
  Array<double, 2> coeffs(2, 2);
  coeffs = 0.04, 0.02, 0.30, 0.15;
  Array<double, 1> ref(2);
  ref = 0.46, 0.86;
  std::vector<std::string> names;
  names.push_back("B1");
  names.push_back("B2");
  BOOST_CHECK_THROW(GroundRossLi(coeffs, ArrayWithUnit<double, 1>(ref, units::micron), names), Exception);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  if(!have_serialize_supported())
    return;
  boost::shared_ptr<GroundRossLi> g = make_ground();
  std::string d = serialize_write_string(g);
  boost::shared_ptr<GroundRossLi> gr = serialize_read_string<GroundRossLi>(d);
  BOOST_CHECK_CLOSE(gr->kgeo(1).value(), 0.05, 1e-10);
}

// Origin: plan FT9 step 4f, bug list row 137
BOOST_AUTO_TEST_CASE(bad_spec_index)
{
  boost::shared_ptr<GroundRossLi> g = make_ground();
  BOOST_CHECK_EXCEPTION(g->reference_point(2), Exception,
                          MessageContains("Value:           2"));
}

// The coefficients are the same however the array is stored
// Origin: develop_2_0 bug 234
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
        GroundRossLi(a, ref_points, names).coefficient().value(), expect);
  }
}

BOOST_AUTO_TEST_SUITE_END()

#include "aerosol_optical.h"
#include "pressure.h"
#include "unit_test_support.h"
#include "atmosphere_fixture.h"
#include "serialized_configuration_fixture.h"
#include "aerosol_property_hdf.h"
#include "aerosol_extinction_imp_base.h"
#include "relative_humidity.h"
#include "snapshot_test_support.h"
#include "deep_copy.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(aerosol_optical, AtmosphereFixture)

BOOST_AUTO_TEST_CASE(config_file)
{
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  Array<double, 1> od_expect(4);
  od_expect = 0.0124999579334943, 0.0124999579334943, 0.012499957933494298,
  0.0124999579334943;
  for(int aer_idx = 0; aer_idx < od_expect.rows(); aer_idx++)
    BOOST_CHECK_CLOSE(a->aerosol_optical_depth(aer_idx), od_expect(aer_idx),
                      1e-4);
  double total_expect = sum(od_expect);
  BOOST_CHECK_CLOSE(a->aerosol_optical_depth_total(), total_expect, 1e-4);
}

BOOST_AUTO_TEST_CASE(layer_parameters)
{
  firstIndex i1;
  secondIndex i2;
  // Expected values were gotten by running the old Fortran code and
  // extracting out the answer from that.
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);

  IfstreamCs expt_input(test_data_dir() +
                        "expected/aerosol_optical/layer_parameters");

  Array<double, 1> ext_od_expect;
  Array<double, 1> sca_od_expect;

  expt_input >> ext_od_expect >> sca_od_expect;

  Array<double, 1> ext_od_calc(
      sum(a->extinction_optical_depth_each_layer(12930.30).value(), i2));
  Array<double, 1> sca_od_calc(
      sum(a->scattering_optical_depth_each_layer(12930.30).value(), i2));

  BOOST_CHECK_MATRIX_CLOSE(ext_od_calc, ext_od_expect);
  BOOST_CHECK_MATRIX_CLOSE(sca_od_calc, sca_od_expect);
}

namespace {
// A new AerosolOptical made from the parts of A, so its cache is unfilled.
boost::shared_ptr<AerosolOptical> fresh_copy(const AerosolOptical& A)
{
  std::vector<boost::shared_ptr<AerosolExtinction>> aext;
  std::vector<boost::shared_ptr<AerosolProperty>> aprop;
  aext.reserve(static_cast<std::size_t>(A.number_particle()));
  for(int i = 0; i < A.number_particle(); ++i) {
    aext.push_back(A.aerosol_extinction(i));
    aprop.push_back(A.aerosol_property(i));
  }
  boost::shared_ptr<RelativeHumidity> rh =
      boost::dynamic_pointer_cast<RelativeHumidity>(A.subobject_list().back());
  return boost::make_shared<AerosolOptical>(aext, aprop, A.pressure(), rh);
}
}

// Origin: plan FT9 step 4f, bug list row 130
BOOST_AUTO_TEST_CASE(pf_mom_fresh_object)
{
  // pf_mom with the fractions compares against the number of layers,
  // which a new object hasn't computed yet.
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  double wn = 12930.30;
  Array<double, 2> frac(a->pressure()->number_layer(), a->number_particle());
  frac = 0.25;
  // With a Jacobian: a constant frac_aer aborts in Debug on slicing its
  // empty Jacobian, a separate problem
  Array<double, 3> frac_jac(frac.rows(), frac.cols(), 2);
  frac_jac = 0;
  ArrayAd<double, 2> frac_ad(frac, frac_jac);
  boost::shared_ptr<AerosolOptical> b = fresh_copy(*a);
  Array<double, 3> pf;
  BOOST_CHECK_NO_THROW(pf.reference(b->pf_mom(wn, frac)));
  BOOST_CHECK_MATRIX_CLOSE(pf, a->pf_mom(wn, frac));
  boost::shared_ptr<AerosolOptical> c = fresh_copy(*a);
  ArrayAd<double, 3> pf_ad;
  BOOST_CHECK_NO_THROW(pf_ad.reference(c->pf_mom(wn, frac_ad)));
  BOOST_CHECK_MATRIX_CLOSE(pf_ad.value(), a->pf_mom(wn, frac_ad).value());
}

// Origin: F0 step 9, bug 161
BOOST_AUTO_TEST_CASE(pf_mom_constant_fractions)
{
  // Fractions without a Jacobian give the moments of the plain array
  // form, with the Jacobian of the moments alone.
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  double wn = 12930.30;
  Array<double, 2> frac(a->pressure()->number_layer(), a->number_particle());
  frac = 0.25;
  ArrayAd<double, 2> frac_ad(frac);
  BOOST_CHECK(frac_ad.is_constant());
  ArrayAd<double, 3> pf = a->pf_mom(wn, frac_ad);
  BOOST_CHECK_MATRIX_CLOSE(pf.value(), a->pf_mom(wn, frac));
}

// Origin: plan FT9 step 4f, bug list row 140
BOOST_AUTO_TEST_CASE(constructor_size_message)
{
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  std::vector<boost::shared_ptr<AerosolExtinction>> aext;
  std::vector<boost::shared_ptr<AerosolProperty>> aprop;
  aext.reserve(static_cast<std::size_t>(a->number_particle()));
  for(int i = 0; i < a->number_particle(); ++i)
    aext.push_back(a->aerosol_extinction(i));
  aprop.push_back(a->aerosol_property(0));
  boost::shared_ptr<RelativeHumidity> rh =
      boost::dynamic_pointer_cast<RelativeHumidity>(a->subobject_list().back());
  CHECK_THROW_EXCEPTION_CONTAINS(
      AerosolOptical b(aext, aprop, a->pressure(), rh),
      "Aerosol_prop has 1 entries, but there are 4 particles");
}

// Origin: plan FT9 step 4f, bug list row 136
BOOST_AUTO_TEST_CASE(setter_observes_new_part)
{
  // A part put in with a setter has to invalidate the cache when it
  // changes, as the parts given to the constructor do.
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  double wn = 12930.30;
  boost::shared_ptr<AerosolOptical> b = fresh_copy(*a);
  boost::shared_ptr<AerosolExtinction> ext =
      deep_copy(b->aerosol_extinction(0));
  b->aerosol_extinction(0, ext);
  Array<double, 2> od0 =
      b->extinction_optical_depth_each_layer(wn).value().copy();
  boost::shared_ptr<AerosolExtinctionImpBase> ext_imp =
      boost::dynamic_pointer_cast<AerosolExtinctionImpBase>(ext);
  BOOST_REQUIRE(ext_imp);
  // A state update of the new part alone, keeping its number of
  // variables
  ArrayAd<double, 1> x(ext_imp->coefficient().copy());
  x.value()(0) += 0.5;
  Array<double, 2> cov(x.rows(), x.rows());
  cov = 0;
  ext_imp->update_sub_state(x, cov);
  Array<double, 2> od1 =
      b->extinction_optical_depth_each_layer(wn).value().copy();
  BOOST_CHECK(max(abs(od1(Range::all(), 0) - od0(Range::all(), 0))) > 0);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(names_and_parts)
{
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  Array<std::string, 1> names = a->aerosol_name_arr();
  BOOST_REQUIRE_EQUAL(names.rows(), a->number_particle());
  std::vector<std::string> nv = a->aerosol_name();
  std::string all;
  for(int i = 0; i < names.rows(); ++i) {
    BOOST_CHECK_EQUAL(names(i), nv[static_cast<std::size_t>(i)]);
    all += names(i) + ",";
  }
  BOOST_CHECK(check_snapshot("aerosol_names", all));
  // The setters keep the part given, and the cache follows
  boost::shared_ptr<AerosolOptical> b = fresh_copy(*a);
  double wn = 12930.30;
  Array<double, 2> od0 =
      b->extinction_optical_depth_each_layer(wn).value().copy();
  b->aerosol_property(0, a->aerosol_property(1));
  BOOST_CHECK(b->aerosol_property(0) == a->aerosol_property(1));
  Array<double, 2> od1 =
      b->extinction_optical_depth_each_layer(wn).value().copy();
  BOOST_CHECK_EQUAL(od1.rows(), od0.rows());
  BOOST_CHECK(b->pressure() == a->pressure());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(frac_aer_size)
{
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  double wn = 12930.30;
  int nlay = a->pressure()->number_layer();
  // Fractions are number of layers x number of particles
  Array<double, 2> frac(nlay + 1, a->number_particle());
  frac = 0.25;
  CHECK_THROW_EXCEPTION_CONTAINS(a->pf_mom(wn, frac),
                                 "frac_aer needs to be number_active_layer");
  Array<double, 2> frac2(nlay, a->number_particle() + 1);
  frac2 = 0.25;
  CHECK_THROW_EXCEPTION_CONTAINS(a->pf_mom(wn, frac2), "but is currently");
  Array<double, 3> jac(frac.rows(), frac.cols(), 2);
  jac = 0;
  ArrayAd<double, 2> frac_ad(frac, jac);
  CHECK_THROW_EXCEPTION_CONTAINS(a->pf_mom(wn, frac_ad),
                                 "frac_aer needs to be number_active_layer");
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(aerosol_jac, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(optical_depth_jac)
{
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  double wn = 4820.0;
  ArrayAd<double, 2> od = a->extinction_optical_depth_each_layer(wn);
  Array<double, 2> od0(od.shape());
  od0 = od.value();
  Array<double, 3> jac = od.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(od0.shape());
    jacfd =
        (a->extinction_optical_depth_each_layer(wn).value() - od0) / epsilon(i);
    if(false) { // Can turn this off to dump values,
                // if needed for debugging
      double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
      if(diff > 0)
        std::cerr << i << ": " << jac(Range::all(), Range::all(), i) << "\n"
                  << jacfd << "\n"
                  << diff << "\n";
    }
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), Range::all(), i), jacfd,
                                 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(sca_od_jac)
{
  boost::shared_ptr<AerosolOptical> a =
      boost::dynamic_pointer_cast<AerosolOptical>(config_aerosol);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(sv.state().copy());
  double wn = 4820.0;
  ArrayAd<double, 2> sca_od = a->scattering_optical_depth_each_layer(wn);
  Array<double, 2> sca_od0(sca_od.shape());
  sca_od0 = sca_od.value();
  Array<double, 3> jac = sca_od.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(sca_od0.shape());
    jacfd = (a->scattering_optical_depth_each_layer(wn).value() - sca_od0) /
            epsilon(i);
    if(false) { // Can turn this off to dump values,
                // if needed for debugging
      double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
      if(diff > 0)
        std::cerr << i << ": " << jac(Range::all(), Range::all(), i) << "\n"
                  << jacfd << "\n"
                  << diff << "\n";
    }
    BOOST_CHECK_MATRIX_CLOSE_TOL(jac(Range::all(), Range::all(), i), jacfd,
                                 1e-6);
  }
}

BOOST_AUTO_TEST_SUITE_END()

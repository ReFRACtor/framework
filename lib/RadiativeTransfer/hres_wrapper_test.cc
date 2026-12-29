#include "hres_wrapper.h"
#include "lidort_fixture.h"
#include "unit_test_support.h"
#include "fp_serialize_support.h"
#include "fe_disable_exception.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(hres_wrapper, LidortLambertianFixture)

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(forwards_to_the_wrapped_rt)
{
  FeDisableException disable_fp;
  HresWrapper w(lidort_rt);
  BOOST_CHECK_EQUAL(w.number_stokes(), lidort_rt->number_stokes());
  BOOST_CHECK_EQUAL(w.number_stream(), lidort_rt->number_stream());
  BOOST_CHECK(w.rt() == lidort_rt);
  BOOST_CHECK_EQUAL(w.subobject_list().size(), 1u);
  BOOST_CHECK(w.subobject_list()[0] == lidort_rt);
  // The A band, inside the reduced and the full ABSCO tables
  double wn = 13145.0;
  Array<double, 1> st(w.stokes_single_wn(wn, 0));
  BOOST_CHECK(all(st == lidort_rt->stokes_single_wn(wn, 0)));
  REFRACTOR_CHECK_SNAPSHOT("stokes", st);
  ArrayAd<double, 1> stj(w.stokes_and_jacobian_single_wn(wn, 0));
  ArrayAd<double, 1> stj2(lidort_rt->stokes_and_jacobian_single_wn(wn, 0));
  BOOST_CHECK(all(stj.value() == stj2.value()));
  BOOST_CHECK(all(stj.jacobian() == stj2.jacobian()));
  check_snapshot_ad("stokes_and_jacobian", stj, 1e-10, rt_jacobian_tol);
  // The class built by the serialization has no wrapped RT until it is read
  if(have_serialize_supported()) {
    boost::shared_ptr<HresWrapper> wp =
        boost::make_shared<HresWrapper>(lidort_rt);
    boost::shared_ptr<HresWrapper> wr =
        serialize_read_string<HresWrapper>(serialize_write_string(wp));
    BOOST_CHECK_EQUAL(wr->number_stream(), lidort_rt->number_stream());
  }
}

BOOST_AUTO_TEST_SUITE_END()

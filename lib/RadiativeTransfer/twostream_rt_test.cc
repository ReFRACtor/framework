#include <algorithm>

#include "twostream_rt.h"
#include "lidort_fixture.h"
#include "unit_test_support.h"
#include "fe_disable_exception.h"
#include "snapshot_test_support.h"
#include "stokes_coefficient_constant.h"
#include "atmosphere_standard.h"
#include "atmosphere_fixture.h"
#include "pressure_imp_base.h"

using namespace FullPhysics;
using namespace blitz;

void compare_lidort_2stream(
    boost::shared_ptr<RtAtmosphere>& atmosphere,
    const boost::shared_ptr<StokesCoefficient>& stokes_coefs,
    boost::shared_ptr<StateVector>& state_vector, blitz::Array<double, 1>& sza,
    blitz::Array<double, 1>& zen, blitz::Array<double, 1>& azm,
    blitz::Array<double, 1>& wn_arr, bool do_deltam, bool debug_output)
{
  int nstreams = 1;
  int nmoms = 3;
  bool do_multiple_scattering_only = true;
  bool pure_nadir = false;

  // Set up LIDORT
  boost::shared_ptr<LidortRt> lidort_rt;
  lidort_rt.reset(new LidortRt(atmosphere, stokes_coefs, sza, zen, azm,
                               pure_nadir, nstreams, nmoms,
                               do_multiple_scattering_only));

  lidort_rt->rt_driver()->set_plane_parallel();

  lidort_rt->rt_driver()
      ->lidort_interface()
      ->lidort_modin()
      .mbool()
      .ts_do_deltam_scaling(do_deltam);

  // Set up 2stream
  boost::shared_ptr<TwostreamRt> twostream_rt;
  twostream_rt.reset(
      new TwostreamRt(atmosphere, stokes_coefs, sza, zen, azm, false));

  twostream_rt->rt_driver()->twostream_interface()->do_plane_parallel(true);

  twostream_rt->rt_driver()->twostream_interface()->do_d2s_scaling(do_deltam);

  // Make RT calls
  ArrayAd<double, 2> lid_rad_jac = lidort_rt->stokes_and_jacobian(wn_arr, 0);

  ArrayAd<double, 2> ts_rad_jac = twostream_rt->stokes_and_jacobian(wn_arr, 0);

  Range all = Range::all();
  if(debug_output) {
    std::cerr << std::scientific << std::setprecision(10);
    std::cerr << "lid_rad = " << lid_rad_jac.value()(all, 0) << '\n'
              << "ts_rad = " << ts_rad_jac.value()(all, 0) << '\n';
  }

  BOOST_CHECK_MATRIX_CLOSE_TOL(lid_rad_jac.value()(all, 0),
                               ts_rad_jac.value()(all, 0), 1e-8);

  for(int jac_idx = 0; jac_idx < ts_rad_jac.jacobian().depth(); jac_idx++) {
    if(debug_output) {
      std::cerr << jac_idx << ": " << state_vector->state_vector_name()(jac_idx)
                << '\n';
      std::cerr << jac_idx << " -- l: ";
      for(int wn_idx = 0; wn_idx < lid_rad_jac.jacobian().rows(); wn_idx++)
        std::cerr << lid_rad_jac.jacobian()(wn_idx, 0, jac_idx) << " ";
      std::cerr << '\n' << jac_idx << " -- t: ";
      for(int wn_idx = 0; wn_idx < ts_rad_jac.jacobian().rows(); wn_idx++)
        std::cerr << ts_rad_jac.jacobian()(wn_idx, 0, jac_idx) << " ";
      std::cerr << '\n';
    }
    BOOST_CHECK_MATRIX_CLOSE_TOL(lid_rad_jac.jacobian()(all, 0, jac_idx),
                                 ts_rad_jac.jacobian()(all, 0, jac_idx), 1e-8);
  }
}

BOOST_FIXTURE_TEST_SUITE(twostream_rt_lambertian, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(comparison)
{
  // Delta-m on
  compare_lidort_2stream(config_atmosphere, stokes_coefs, config_state_vector,
                         sza, zen, azm, wn_arr, false, false);

  // Delta-m off
  compare_lidort_2stream(config_atmosphere, stokes_coefs, config_state_vector,
                         sza, zen, azm, wn_arr, true, false);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(twostream_rt_coxmunk, LidortCoxmunkFixture)

BOOST_AUTO_TEST_CASE(comparison)
{
  // Delta-m on
  compare_lidort_2stream(config_atmosphere, stokes_coefs, config_state_vector,
                         sza, zen, azm, wn_arr, true, false);

  // Delta-m off
  compare_lidort_2stream(config_atmosphere, stokes_coefs, config_state_vector,
                         sza, zen, azm, wn_arr, false, false);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(twostream_rt_coxmunk_plus_lambertian,
                         LidortCoxmunkPlusLambertianFixture)

BOOST_AUTO_TEST_CASE(comparison)
{
  // Delta-m on
  compare_lidort_2stream(config_atmosphere, stokes_coefs, config_state_vector,
                         sza, zen, azm, wn_arr, true, false);

  // Delta-m off
  compare_lidort_2stream(config_atmosphere, stokes_coefs, config_state_vector,
                         sza, zen, azm, wn_arr, false, false);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// TwostreamRt with several viewing geometries in one call (observation
// geometry mode), against one TwostreamRt per geometry, on the configured
// test atmosphere: radiance values and Jacobians with respect to the state
// vector. As many views as 2stream was built for are used, up to 5.
//=======================================================================

namespace {

boost::shared_ptr<TwostreamRt>
twostream_multi_view_rt(LidortLambertianFixture& f, bool plane_parallel,
                        double sza, double zen, double azm)
{
  int n = f.config_atmosphere->number_spectrometer();
  Array<double, 1> s(n), z(n), a(n);
  s = sza;
  z = zen;
  a = azm;
  boost::shared_ptr<TwostreamRt> rt(
      new TwostreamRt(f.config_atmosphere, f.stokes_coefs, s, z, a, false));
  rt->rt_driver()->twostream_interface()->do_plane_parallel(plane_parallel);
  return rt;
}

void check_twostream_multi_view_rt(LidortLambertianFixture& f,
                                   bool plane_parallel)
{
  Lidort_Pars p = Lidort_Pars::instance();
  int nmax = std::min({p.maxbeams(), p.max_user_streams(), p.max_user_relazms(),
                       p.max_user_obsgeoms()});
  int nview = std::min(5, nmax);
  FeDisableException disable_fp;
  Array<double, 1> sza(1), zen_all(5), azm_all(5);
  sza = 45.0;
  zen_all = 2.0, 19.0, 36.0, 53.0, 70.0;
  azm_all = 10.0, 82.5, 155.0, 227.5, 300.0;
  Array<double, 1> zen(zen_all(Range(0, nview - 1)).copy());
  Array<double, 1> azm(azm_all(Range(0, nview - 1)).copy());
  double wn = f.wn_arr(0);
  int spec = 0;
  boost::shared_ptr<TwostreamRt> rt =
      twostream_multi_view_rt(f, plane_parallel, sza(0), zen(0), azm(0));
  Array<double, 2> v_mv(
      rt->stokes_multi_view_single_wn(wn, spec, sza, zen, azm));
  ArrayAd<double, 2> j_mv(
      rt->stokes_and_jacobian_multi_view_single_wn(wn, spec, sza, zen, azm));
  BOOST_CHECK_EQUAL(v_mv.rows(), zen.rows());
  BOOST_CHECK_EQUAL(v_mv.cols(), rt->number_stokes());

  Range ra = Range::all();
  const double tol = 1e-12;
  for(int v = 0; v < zen.rows(); ++v) {
    boost::shared_ptr<TwostreamRt> rt1 =
        twostream_multi_view_rt(f, plane_parallel, sza(0), zen(v), azm(v));
    Array<double, 1> v1(rt1->stokes_single_wn(wn, spec));
    ArrayAd<double, 1> j1(rt1->stokes_and_jacobian_single_wn(wn, spec));
    double scale = max(abs(v1));
    BOOST_CHECK_MATRIX_CLOSE_TOL(v1, v_mv(v, ra), tol * scale);
    BOOST_CHECK_MATRIX_CLOSE_TOL(j1.value(), j_mv.value()(v, ra), tol * scale);
    Array<double, 2> jac_mv(j_mv.jacobian()(v, ra, ra));
    BOOST_CHECK_MATRIX_CLOSE_TOL(j1.jacobian(), jac_mv,
                                 tol * max(abs(j1.jacobian())));
    // H2O scaling (20), temperature offset (22), aerosol (23) and surface
    // albedo (35) Jacobians are present at this wavenumber
    BOOST_CHECK(fabs(j1.jacobian()(0, 20)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 22)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 23)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 35)) > 0);
  }

  // The single geometry methods still use the constructor geometry
  boost::shared_ptr<TwostreamRt> rt0 =
      twostream_multi_view_rt(f, plane_parallel, sza(0), zen(0), azm(0));
  BOOST_CHECK(
      all(rt->stokes_single_wn(wn, spec) == rt0->stokes_single_wn(wn, spec)));
}

}

BOOST_FIXTURE_TEST_SUITE(twostream_rt_multi_view, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  check_twostream_multi_view_rt(*this, true);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  check_twostream_multi_view_rt(*this, false);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// The geometry given in the call. The result equals that of an object
// built with those angles, with and without Jacobians, does not depend on
// the order of the targets, and leaves the geometry of the constructor
// alone.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(twostream_rt_call_geometry, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(call_geometry)
{
  FeDisableException disable_fp;
  double wn = wn_arr(0);
  int spec = 0;
  boost::shared_ptr<TwostreamRt> rt =
      twostream_multi_view_rt(*this, false, 45.0, 19.0, 82.5);
  // Reference: one object per geometry
  boost::shared_ptr<TwostreamRt> rt_a =
      twostream_multi_view_rt(*this, false, 45.0, 19.0, 82.5);
  boost::shared_ptr<TwostreamRt> rt_b =
      twostream_multi_view_rt(*this, false, 30.0, 40.0, 150.0);
  Array<double, 1> v_a(rt_a->stokes_single_wn(wn, spec));
  ArrayAd<double, 1> j_a(rt_a->stokes_and_jacobian_single_wn(wn, spec));
  Array<double, 1> v_b(rt_b->stokes_single_wn(wn, spec));
  ArrayAd<double, 1> j_b(rt_b->stokes_and_jacobian_single_wn(wn, spec));
  BOOST_CHECK(max(abs(v_a - v_b)) > 1e-3 * max(abs(v_a)));

  // Targets A, B, A, B, B with the geometry in the call
  for(int k = 0; k < 5; ++k) {
    bool is_a = (k == 0 || k == 2);
    Array<double, 1>& v = is_a ? v_a : v_b;
    ArrayAd<double, 1>& j = is_a ? j_a : j_b;
    double sza_k = is_a ? 45.0 : 30.0, zen_k = is_a ? 19.0 : 40.0,
           azm_k = is_a ? 82.5 : 150.0;
    BOOST_CHECK(all(rt->stokes_single_wn_with_geometry(wn, spec, sza_k, zen_k,
                                                       azm_k) == v));
    ArrayAd<double, 1> jc(rt->stokes_and_jacobian_single_wn_with_geometry(
        wn, spec, sza_k, zen_k, azm_k));
    BOOST_CHECK(all(jc.value() == j.value()));
    BOOST_CHECK(all(jc.jacobian() == j.jacobian()));
  }

  // The geometry of the constructor is still used by the other methods,
  // also straight after a call with another geometry
  BOOST_CHECK(all(rt->stokes_single_wn(wn, spec) == v_a));
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));
  ArrayAd<double, 1> j_c(rt->stokes_and_jacobian_single_wn(wn, spec));
  BOOST_CHECK(all(j_c.value() == j_a.value()));
  BOOST_CHECK(all(j_c.jacobian() == j_a.jacobian()));

  // An object built without a geometry gives the same with the geometry in
  // the call, and refuses the calls that have no geometry
  boost::shared_ptr<TwostreamRt> rt0(
      new TwostreamRt(config_atmosphere, stokes_coefs, false));
  BOOST_CHECK(all(
      rt0->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  BOOST_CHECK(all(
      rt0->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));
  BOOST_CHECK_THROW(rt0->stokes_single_wn(wn, spec), Exception);
  BOOST_CHECK_THROW(rt0->stokes_and_jacobian_single_wn(wn, spec), Exception);

  // A multi-view call in between leaves other geometry in the drivers; the
  // next call with the geometry of the previous one has to set it again.
  // It works on an object without a default geometry as well.
  Array<double, 1> mv_sza(1), mv_zen(1), mv_azm(1);
  mv_sza = 30.0;
  mv_zen = 40.0;
  mv_azm = 150.0;
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  Array<double, 2> mv(
      rt->stokes_multi_view_single_wn(wn, spec, mv_sza, mv_zen, mv_azm));
  BOOST_CHECK(all(rt0->stokes_multi_view_single_wn(wn, spec, mv_sza, mv_zen,
                                                   mv_azm) == mv));
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));

  // A spectrometer index out of range is refused by the calls without angles
  BOOST_CHECK_THROW(rt->stokes_single_wn(wn, 5), Exception);
  BOOST_CHECK_THROW(rt->stokes_and_jacobian_single_wn(wn, -1), Exception);

  // Bad angles are refused, and the next call is not affected
  BOOST_CHECK_THROW(
      rt->stokes_single_wn_with_geometry(wn, spec, 95.0, 19.0, 82.5),
      Exception);
  BOOST_CHECK_THROW(rt->stokes_and_jacobian_single_wn_with_geometry(
                        wn, spec, 45.0, 19.0, 400.0),
                    Exception);
  BOOST_CHECK_THROW(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, -1.0, 82.5),
      Exception);
  BOOST_CHECK(all(
      rt->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(number_stream_and_snapshot)
{
  FeDisableException disable_fp;
  boost::shared_ptr<TwostreamRt> rt =
      twostream_multi_view_rt(*this, false, 45.0, 19.0, 82.5);
  BOOST_CHECK_EQUAL(rt->number_stream(), 1);
  // The A band, inside the reduced and the full ABSCO tables
  ArrayAd<double, 1> st(rt->stokes_and_jacobian_single_wn(13145.0, 0));
  check_snapshot_ad("stokes_and_jacobian", st, 1e-10, rt_jacobian_tol);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  // The angles of the constructor have a value for each spectrometer
  Array<double, 1> one(1), three(3);
  one = 30.0;
  three = 30.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      TwostreamRt(config_atmosphere, stokes_coefs, one, three, three, false),
      "Sza, Zen, and Atm all need to be size number_spectrometer()");
  CHECK_THROW_EXCEPTION_CONTAINS(
      TwostreamRt(config_atmosphere, stokes_coefs, three, three, one, false),
      "Sza, Zen, and Atm all need to be size number_spectrometer()");
  // A multi-view call has as many azimuths as zeniths
  boost::shared_ptr<TwostreamRt> rt =
      twostream_multi_view_rt(*this, false, 45.0, 19.0, 82.5);
  Array<double, 1> two(2);
  two = 10.0, 20.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      rt->stokes_multi_view_single_wn(13145.0, 0, one, two, one),
      "Zen and Azm need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(
      rt->stokes_and_jacobian_multi_view_single_wn(13145.0, 0, one, two, one),
      "Zen and Azm need to be the same size");
  // And none include thermal emission
  TwostreamRt rt_thermal(config_atmosphere, stokes_coefs, false, true, true);
  Array<double, 1> az1(1), ze1(1);
  az1 = 10.0;
  ze1 = 20.0;
  CHECK_THROW_EXCEPTION_CONTAINS(
      rt_thermal.stokes_multi_view_single_wn(13145.0, 0, one, ze1, az1),
      "Multi-view calls do not include thermal emission");
  CHECK_THROW_EXCEPTION_CONTAINS(
      rt_thermal.stokes_and_jacobian_multi_view_single_wn(13145.0, 0, one, ze1,
                                                          az1),
      "Multi-view calls do not include thermal emission");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(no_ground)
{
  boost::shared_ptr<AtmosphereStandard> atm =
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  BOOST_REQUIRE(atm);
  boost::shared_ptr<AtmosphereStandard> atm_no_ground(new AtmosphereStandard(
      atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
      atm->rayleigh_ptr(), atm->aerosol_ptr(), atm->relative_humidity_ptr(),
      nullptr, nullptr, atm->altitude_ptr(), atm->constant_ptr()));
  // The RT object asks for the surface type as it is built
  CHECK_THROW_EXCEPTION_CONTAINS(
      TwostreamRt(atm_no_ground, stokes_coefs, false),
      "Need to have a ground to determine surface_type");
}

BOOST_AUTO_TEST_SUITE_END()

/* ------------------------------------------------------------ */

// Origin: FD1 (JPL #63, bug 165). A retrieval step with fewer elements than
// the step before it, with the same atmosphere.
BOOST_FIXTURE_TEST_SUITE(twostream_rt_smaller_state, AtmosphereFixture)

namespace {
boost::shared_ptr<TwostreamRt>
small_rt(const boost::shared_ptr<AtmosphereStandard>& Atm)
{
  Array<double, 2> stokes(3, 3);
  stokes = 1, 0, 0, 1, 0, 0, 1, 0, 0;
  Array<double, 1> sza(3), zen(3), azm(3);
  sza = 45.0;
  zen = 19.0;
  azm = 82.5;
  return boost::make_shared<TwostreamRt>(
      Atm, boost::make_shared<StokesCoefficientConstant>(stokes), sza, zen,
      azm);
}
const double wn = 13145.0;

// The Jacobian has a column for each element of Sv, and agrees with a finite
// difference in the elements from Start on.
void check_step(const TwostreamRt& Rt, StateVector& Sv, int Start)
{
  const Array<double, 1> x0 = Sv.state().copy();
  const ArrayAd<double, 1> r = Rt.stokes_and_jacobian_single_wn(wn, 0);
  BOOST_REQUIRE_EQUAL(r.number_variable(), x0.rows());
  const Array<double, 2> jac = r.jacobian().copy();
  BOOST_CHECK(any(jac != 0));
  for(int i = Start; i < x0.rows(); ++i) {
    Array<double, 1> x = x0.copy();
    const double eps = 1e-4 * std::max(std::abs(x0(i)), 1e-3);
    x(i) = x0(i) + eps;
    Sv.update_state(x);
    const double up = Rt.stokes_single_wn(wn, 0)(0);
    x(i) = x0(i) - eps;
    Sv.update_state(x);
    const double down = Rt.stokes_single_wn(wn, 0)(0);
    BOOST_TEST_CONTEXT("element " << i)
    {
      BOOST_CHECK_SMALL((up - down) / (2 * eps) - jac(0, i),
                        1e-4 * std::abs(jac(0, i)) + 1e-9);
    }
  }
  Sv.update_state(x0);
}

// Attach what the smaller step retrieves, from the start of the state: the
// surface pressure, then the ground.
void attach_small(StateVector& Sv, AtmosphereStandard& Atm)
{
  auto p =
      boost::dynamic_pointer_cast<SubStateVectorObserver>(Atm.pressure_ptr());
  auto g = boost::dynamic_pointer_cast<SubStateVectorObserver>(Atm.ground());
  BOOST_REQUIRE(p && g);
  Sv.add_observer(Atm);
  Sv.attach(*p, 0);
  Sv.attach(*g, p->sub_vector_size());
}

Array<double, 1> small_state(const AtmosphereStandard& Atm)
{
  auto p = boost::dynamic_pointer_cast<PressureImpBase>(Atm.pressure_ptr());
  auto g =
      boost::dynamic_pointer_cast<SubStateVectorArray<Ground>>(Atm.ground());
  BOOST_REQUIRE(p && g);
  const Array<double, 1> cp = p->coefficient().value(),
                         cg = g->coefficient().value();
  Array<double, 1> res(cp.rows() + cg.rows());
  res(Range(0, cp.rows() - 1)) = cp;
  res(Range(cp.rows(), toEnd)) = cg;
  return res;
}
}

BOOST_AUTO_TEST_CASE(same_state_vector)
{
  FeDisableException disable_fp;
  auto rt = small_rt(atm);
  const int nfull = statev->state().rows();
  const ArrayAd<double, 1> full = rt->stokes_and_jacobian_single_wn(wn, 0);
  BOOST_CHECK_EQUAL(full.number_variable(), nfull);

  // The temperature, the gases and the aerosols aren't retrieved any more
  const Array<double, 1> x = small_state(*atm);
  statev->clear_observers(true);
  attach_small(*statev, *atm);
  statev->update_state(x);
  BOOST_REQUIRE_LT(statev->state().rows(), nfull);
  const ArrayAd<double, 1> r = rt->stokes_and_jacobian_single_wn(wn, 0);
  BOOST_CHECK_CLOSE(r.value()(0), full.value()(0), 1e-10);
  check_step(*rt, *statev, 0);
}

BOOST_AUTO_TEST_CASE(new_state_vector)
{
  FeDisableException disable_fp;
  auto rt = small_rt(atm);
  const double full = rt->stokes_and_jacobian_single_wn(wn, 0).value()(0);
  const Array<double, 1> x = small_state(*atm);
  statev->clear_observers(true);
  auto next = boost::make_shared<StateVector>();
  attach_small(*next, *atm);
  next->update_state(x);
  BOOST_CHECK_CLOSE(rt->stokes_and_jacobian_single_wn(wn, 0).value()(0), full,
                    1e-10);
  check_step(*rt, *next, 0);
}

// The parts never hear that the first state vector is gone, and keep
// derivatives of its size. Using them again is an error, not a wrong
// Jacobian.
BOOST_AUTO_TEST_CASE(state_vector_destroyed)
{
  FeDisableException disable_fp;
  auto rt = small_rt(atm);
  rt->stokes_and_jacobian_single_wn(wn, 0);
  statev.reset(new StateVector);
  CHECK_THROW_EXCEPTION_CONTAINS(attach_small(*statev, *atm),
                                 "only be attached to one state vector");
}

BOOST_AUTO_TEST_SUITE_END()

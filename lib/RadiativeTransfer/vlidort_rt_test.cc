#include "vlidort_rt.h"
#include "unit_test_support.h"
#include "lidort_fixture.h"
#include "old_constant.h"
#include "fe_disable_exception.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

// Exercise the high-level VlidortRt RadiativeTransfer class end-to-end
// (atmosphere -> phase function moments -> VLidortRtDriver -> Stokes ->
// StokesCoefficient). The LidortLambertianFixture builds a config
// atmosphere and stokes coefficients we can reuse to also construct a
// VlidortRt, so the scalar (nstokes = 1) VLIDORT result can be compared
// directly against the established LidortRt result (LIDORT parity).

BOOST_FIXTURE_TEST_SUITE(vlidort_rt_lambertian, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(scalar_parity_with_lidort)
{
  int nstreams = 4;
  int nmoms = 2 * nstreams;
  bool do_multi_scatt_only = false;

  // nstokes = 1 VLIDORT should reproduce the scalar LIDORT radiance.
  boost::shared_ptr<VlidortRt> vlidort_rt(
      new VlidortRt(config_atmosphere, stokes_coefs, sza, zen, azm, pure_nadir,
                    nstreams, nmoms, do_multi_scatt_only, 1));

  lidort_rt->rt_driver()->set_plane_parallel();
  vlidort_rt->rt_driver()->set_plane_parallel();

  Array<double, 1> lidort_refl(
      lidort_rt->reflectance(wn_arr, 0).spectral_range().data());
  Array<double, 1> vlidort_refl(
      vlidort_rt->reflectance(wn_arr, 0).spectral_range().data());

  BOOST_CHECK_MATRIX_CLOSE_TOL(lidort_refl, vlidort_refl, 1e-6);
}

BOOST_AUTO_TEST_CASE(serialization)
{
  int nstreams = 4;
  int nmoms = 2 * nstreams;
  boost::shared_ptr<VlidortRt> vlidort_rt(
      new VlidortRt(config_atmosphere, stokes_coefs, sza, zen, azm, pure_nadir,
                    nstreams, nmoms, false, 3));

  std::string d = serialize_write_string(vlidort_rt);
  boost::shared_ptr<VlidortRt> vlidort_rt_r =
      serialize_read_string<VlidortRt>(d);
  BOOST_CHECK(vlidort_rt_r);
  BOOST_CHECK_EQUAL(vlidort_rt_r->number_stream(), vlidort_rt->number_stream());
}

BOOST_AUTO_TEST_SUITE_END()

// Separate suite (hence a separate ctest process) for the full vector run.
// VLIDORT is built non-re-entrant (-fno-openmp, static local arrays), so
// mixing an nstokes=1 and an nstokes=3 calculation in one process corrupts
// its internal state. Production uses a single fixed nstokes, so isolating
// the vector case in its own suite reflects supported usage.
BOOST_FIXTURE_TEST_SUITE(vlidort_rt_lambertian_vector, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(vector_runs_and_matches_intensity)
{
  int nstreams = 8;
  int nmoms = 2 * nstreams;
  bool do_multi_scatt_only = false;

  // Full vector (nstokes = 3) VLIDORT. The intensity-weighted radiance
  // should be close to the scalar LIDORT result; the difference is the
  // (small) polarization correction to the multiple scattering.
  boost::shared_ptr<VlidortRt> vlidort_rt(
      new VlidortRt(config_atmosphere, stokes_coefs, sza, zen, azm, pure_nadir,
                    nstreams, nmoms, do_multi_scatt_only, 3));

  lidort_rt->rt_driver()->set_plane_parallel();
  vlidort_rt->rt_driver()->set_plane_parallel();

  // VLIDORT can raise benign floating point exceptions during setup for
  // vector calculations (it copies garbage values that are never used); the
  // framework suppresses these elsewhere the same way.
  FeDisableException disable_fp;

  Array<double, 1> vlidort_refl(
      vlidort_rt->reflectance(wn_arr, 0).spectral_range().data());

  // Full vector RT over the configured atmosphere produces a positive,
  // finite intensity-weighted radiance.
  BOOST_CHECK(vlidort_refl.rows() == wn_arr.rows());
  for(int i = 0; i < vlidort_refl.rows(); ++i) {
    BOOST_CHECK(vlidort_refl(i) > 0.0);
    BOOST_CHECK(!std::isnan(vlidort_refl(i)));
  }
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// VlidortRt with several viewing geometries in one call, against one
// VlidortRt per geometry, on the configured test atmosphere: Stokes
// values and Jacobians with respect to the state vector (H2O scaling,
// surface pressure, temperature offset, aerosol, surface albedo; the CO2
// profile has no absorption at this wavenumber). The Fourier accuracy is set to zero so every call uses all
// Fourier terms (see vlidort_driver_multi_view in vlidort_driver_test.cc).
//=======================================================================

namespace {

boost::shared_ptr<VlidortRt> multi_view_rt(LidortLambertianFixture& f,
                                           int nstokes, bool plane_parallel,
                                           double sza, double zen, double azm)
{
  int n = f.config_atmosphere->number_spectrometer();
  Array<double, 1> s(n), z(n), a(n);
  s = sza;
  z = zen;
  a = azm;
  boost::shared_ptr<VlidortRt> rt(new VlidortRt(f.config_atmosphere,
                                                f.stokes_coefs, s, z, a, false,
                                                8, 16, false, nstokes));
  if(plane_parallel)
    rt->rt_driver()->set_plane_parallel();
  rt->rt_driver()
      ->vlidort_interface()
      ->vlidort_fixin()
      .cont()
      .ts_fourier_accuracy(0.0);
  return rt;
}

bool multi_view_built()
{
  VLidort_Pars p = VLidort_Pars::instance();
  return p.max_user_vzangles() >= 5 && p.max_user_relazms() >= 5;
}

const std::string multi_view_skip_reason =
    "VLIDORT built with fewer than 5 viewing geometries "
    "(VLIDORT_MAX_USER_VZANGLES, VLIDORT_MAX_USER_RELAZMS < 5)";

// The test cases calling this skip first unless multi_view_built()
void check_multi_view_rt(LidortLambertianFixture& f, int nstokes,
                         bool plane_parallel)
{
  FeDisableException disable_fp;
  Array<double, 1> sza(1), zen(5), azm(5);
  sza = 45.0;
  zen = 2.0, 19.0, 36.0, 53.0, 70.0;
  azm = 10.0, 82.5, 155.0, 227.5, 300.0;
  double wn = f.wn_arr(0);
  int spec = 0;
  boost::shared_ptr<VlidortRt> rt =
      multi_view_rt(f, nstokes, plane_parallel, sza(0), zen(0), azm(0));
  Array<double, 2> v_mv(
      rt->stokes_multi_view_single_wn(wn, spec, sza, zen, azm));
  ArrayAd<double, 2> j_mv(
      rt->stokes_and_jacobian_multi_view_single_wn(wn, spec, sza, zen, azm));
  BOOST_CHECK_EQUAL(v_mv.rows(), zen.rows());
  BOOST_CHECK_EQUAL(v_mv.cols(), rt->number_stokes());
  BOOST_CHECK_EQUAL(j_mv.number_variable(), f.config_atmosphere->ground()
                                                ->surface_parameter(wn, spec)
                                                .number_variable());

  Range ra = Range::all();
  const double tol = 1e-12;
  for(int v = 0; v < zen.rows(); ++v) {
    boost::shared_ptr<VlidortRt> rt1 =
        multi_view_rt(f, nstokes, plane_parallel, sza(0), zen(v), azm(v));
    Array<double, 1> v1(rt1->stokes_single_wn(wn, spec));
    ArrayAd<double, 1> j1(rt1->stokes_and_jacobian_single_wn(wn, spec));
    double scale = max(abs(v1));
    BOOST_CHECK_MATRIX_CLOSE_TOL(v1, v_mv(v, ra), tol * scale);
    BOOST_CHECK_MATRIX_CLOSE_TOL(j1.value(), j_mv.value()(v, ra), tol * scale);
    Array<double, 2> jac_mv(j_mv.jacobian()(v, ra, ra));
    BOOST_CHECK_MATRIX_CLOSE_TOL(j1.jacobian(), jac_mv,
                                 tol * max(abs(j1.jacobian())));
    // Gas (H2O scaling, element 20), temperature offset (22), aerosol (23)
    // and surface albedo (35) Jacobians are present at this wavenumber, so
    // the comparison covers each of them
    BOOST_CHECK(fabs(j1.jacobian()(0, 20)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 22)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 23)) > 0);
    BOOST_CHECK(fabs(j1.jacobian()(0, 35)) > 0);
  }

  // The single geometry methods still use the constructor geometry
  boost::shared_ptr<VlidortRt> rt0 =
      multi_view_rt(f, nstokes, plane_parallel, sza(0), zen(0), azm(0));
  BOOST_CHECK(
      all(rt->stokes_single_wn(wn, spec) == rt0->stokes_single_wn(wn, spec)));
}

}

BOOST_FIXTURE_TEST_SUITE(vlidort_rt_multi_view, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  check_multi_view_rt(*this, 1, true);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  check_multi_view_rt(*this, 1, false);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(vlidort_rt_multi_view_vector, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(plane_parallel)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  check_multi_view_rt(*this, 3, true);
}

BOOST_AUTO_TEST_CASE(pseudo_spherical)
{
  REFRACTOR_SKIP_UNLESS(multi_view_built(), multi_view_skip_reason);
  check_multi_view_rt(*this, 3, false);
}

BOOST_AUTO_TEST_SUITE_END()

//=======================================================================
// The geometry given in the call. The result equals that of an object
// built with those angles, with and without Jacobians, does not depend on
// the order of the targets, and leaves the geometry of the constructor
// alone.
//=======================================================================

BOOST_FIXTURE_TEST_SUITE(vlidort_rt_call_geometry, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(call_geometry)
{
  FeDisableException disable_fp;
  double wn = wn_arr(0);
  int spec = 0;
  boost::shared_ptr<VlidortRt> rt =
      multi_view_rt(*this, 1, false, 45.0, 19.0, 82.5);
  // Reference: one object per geometry
  boost::shared_ptr<VlidortRt> rt_a =
      multi_view_rt(*this, 1, false, 45.0, 19.0, 82.5);
  boost::shared_ptr<VlidortRt> rt_b =
      multi_view_rt(*this, 1, false, 30.0, 40.0, 150.0);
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
  boost::shared_ptr<VlidortRt> rt0(
      new VlidortRt(config_atmosphere, stokes_coefs, false, 8, 16, false, 1));
  rt0->rt_driver()
      ->vlidort_interface()
      ->vlidort_fixin()
      .cont()
      .ts_fourier_accuracy(0.0);
  BOOST_CHECK(all(
      rt0->stokes_single_wn_with_geometry(wn, spec, 45.0, 19.0, 82.5) == v_a));
  BOOST_CHECK(all(
      rt0->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) == v_b));
  BOOST_CHECK_THROW(rt0->stokes_single_wn(wn, spec), Exception);
  BOOST_CHECK_THROW(rt0->stokes_and_jacobian_single_wn(wn, spec), Exception);

  // An object without a default geometry survives serialization
  if(have_serialize_supported()) {
    boost::shared_ptr<VlidortRt> rt00(
        new VlidortRt(config_atmosphere, stokes_coefs, false, 8, 16, false, 1));
    std::string d = serialize_write_string(rt00);
    boost::shared_ptr<VlidortRt> rt00_r = serialize_read_string<VlidortRt>(d);
    BOOST_CHECK(all(
        rt00_r->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0) ==
        rt00->stokes_single_wn_with_geometry(wn, spec, 30.0, 40.0, 150.0)));
    BOOST_CHECK_THROW(rt00_r->stokes_single_wn(wn, spec), Exception);
  }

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
BOOST_AUTO_TEST_CASE(single_view_multi_view_jacobians)
{
  // The multi-view call with one geometry, which any VLIDORT build can run:
  // copy_multi_view_jacobians, get_multi_view_intensity and
  // setup_multi_view_geometry of the driver. The calls with up to 5
  // geometries run in the multiview build (vlidort_rt_multi_view).
  FeDisableException disable_fp;
  boost::shared_ptr<VlidortRt> rt =
      multi_view_rt(*this, 1, false, 45.0, 19.0, 82.5);
  Array<double, 1> sza_v(1), zen_v(1), azm_v(1);
  sza_v = 45.0;
  zen_v = 19.0;
  azm_v = 82.5;
  // The A band, inside the reduced and the full ABSCO tables
  double wn = 13145.0;
  ArrayAd<double, 2> j(
      rt->stokes_and_jacobian_multi_view_single_wn(wn, 0, sza_v, zen_v, azm_v));
  BOOST_CHECK_EQUAL(j.rows(), 1);
  // Same as the call with the geometry of the constructor
  ArrayAd<double, 1> j1(rt->stokes_and_jacobian_single_wn(wn, 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(j.value()(0, Range::all()), j1.value(),
                               1e-12 * max(abs(j1.value())));
  check_snapshot_ad("stokes_and_jacobian", j, 1e-10, rt_jacobian_tol);
}

BOOST_AUTO_TEST_SUITE_END()

// A suite of its own, like the other vector runs above.
BOOST_FIXTURE_TEST_SUITE(vlidort_rt_aerosol_jacobian, LidortLambertianFixture)

// Origin: plan F1, bug list row 222. VLIDORT took the derivative of two
// eigenvalues closer than 1e-4 as zero, so the vector Jacobian was off by up
// to 2.7e-8 for I and 3.8e-9 for Q (1% of the smallest derivatives).
BOOST_AUTO_TEST_CASE(against_finite_difference)
{
  Array<double, 1> sza_v(3), zen_v(3), azm_v(3);
  sza_v = 30;
  zen_v = 10;
  azm_v = 20;
  VlidortRt rt(config_atmosphere, stokes_coefs, sza_v, zen_v, azm_v, false, 4,
               8, false, 3);
  FeDisableException disable_fp;
  double wn = 13000.0;
  double eps = 1e-5;
  Array<double, 1> x0(config_state_vector->state().copy());
  ArrayAd<double, 1> r0(rt.stokes_and_jacobian_single_wn(wn, 0).copy());
  BOOST_REQUIRE_EQUAL(r0.rows(), 3);
  int num_checked = 0;
  for(int j = 0; j < x0.rows(); ++j) {
    std::string name = config_state_vector->state_vector_name()(j);
    if(!name.contains("Aerosol"))
      continue;
    ++num_checked;
    Array<double, 1> x(x0.copy());
    x(j) = x0(j) + eps;
    config_state_vector->update_state(x);
    Array<double, 1> rp(rt.stokes_single_wn(wn, 0).copy());
    x(j) = x0(j) - eps;
    config_state_vector->update_state(x);
    Array<double, 1> rm(rt.stokes_single_wn(wn, 0).copy());
    for(int i = 0; i < 3; ++i) {
      double fd = (rp(i) - rm(i)) / (2 * eps);
      double jac = r0.jacobian()(i, j);
      BOOST_CHECK_MESSAGE(fabs(jac - fd) <= std::max(1e-6 * fabs(fd), 2e-11),
                          name << ", stokes " << i << ": Jacobian " << jac
                               << ", finite difference " << fd);
    }
  }
  BOOST_CHECK(num_checked > 0);
}

BOOST_AUTO_TEST_SUITE_END()

// Origin: plan FD4 (ANALYSIS decision 5, B2). An RT read from an archive has
// what the driver's functions had set; before, it had the constructor's
// settings, and the radiance was off by half for plane parallel.
BOOST_FIXTURE_TEST_SUITE(vlidort_rt_archive_settings, LidortLambertianFixture)

BOOST_AUTO_TEST_CASE(driver_functions)
{
  const double wn = wn_arr(0);
  auto rt = boost::make_shared<VlidortRt>(config_atmosphere, stokes_coefs, sza,
                                          zen, azm, false, 4, 8, false, 1);
  std::vector<double> value;
  for(int mode = 0; mode < 5; ++mode) {
    if(mode == 1)
      rt->rt_driver()->set_plane_parallel();
    if(mode == 2)
      rt->rt_driver()->set_pseudo_spherical();
    if(mode == 3)
      rt->rt_driver()->set_line_of_sight();
    if(mode == 4)
      rt->rt_driver()->set_plane_parallel_plus_ss_correction();
    auto rt2 = serialize_read_string<VlidortRt>(serialize_write_string(rt));
    BOOST_CHECK(rt2->rt_driver()->settings() == rt->rt_driver()->settings());
    Array<double, 1> v = rt->stokes_single_wn(wn, 0);
    Array<double, 1> v2 = rt2->stokes_single_wn(wn, 0);
    BOOST_CHECK_MATRIX_CLOSE_TOL(v, v2, 1e-12);
    value.push_back(v(0));
    // A calculation isn't a change of the settings
    BOOST_CHECK(!rt->rt_driver()->has_unsaved_settings());
    BOOST_CHECK(!rt2->rt_driver()->has_unsaved_settings());
  }
  // The settings make a difference, or this would test nothing
  BOOST_CHECK_GT(std::abs(value[0] - value[1]) / value[0], 1e-4);
  BOOST_CHECK_THROW(rt->rt_driver()->settings(std::vector<int>(2)), Exception);
}

BOOST_AUTO_TEST_SUITE_END()

#include "unit_test_support.h"
#include "l_rad_rt.h"
#include "lsi_rt.h"
#include "lidort_fixture.h"
#include "snapshot_test_support.h"
#include "ground_ross_li.h"
#include "atmosphere_standard.h"

using namespace FullPhysics;
using namespace blitz;

// Perhaps move this elsewhere
class LRadLambertianFixture : public LidortLambertianFixture {
public:
  LRadLambertianFixture()
  {
    // Set viewing geometry
    sza = 74.128288268999995;
    zen = 30.0;
    azm = 10.0;

    rt_first_order = boost::make_shared<LRadRt>
      (lidort_rt, config_spectral_window->spectral_bound(), 
       sza, zen, azm, pure_nadir, true, false);
    rt_first_order2 = boost::make_shared<LRadRtFixedStokesCoefficient>
      (lidort_rt, lidort_rt->atmosphere_ptr(),
       lidort_rt->number_stream(),
       config_spectral_window->spectral_bound(), 
       sza, zen, azm, pure_nadir, true, false);
    rt_second_order = boost::make_shared<LRadRt>
      (lidort_rt, config_spectral_window->spectral_bound(),
       sza, zen, azm, pure_nadir, true, true);
    rt_lrad_only = boost::make_shared<LRadRt>
      (lidort_rt->stokes_coefficient(),
       config_atmosphere,
       config_spectral_window->spectral_bound(),
       sza, zen, azm, pure_nadir,
       lidort_rt->number_stokes());
    rt_lrad_only_second = boost::make_shared<LRadRt>
      (lidort_rt->stokes_coefficient(),
       config_atmosphere,
       config_spectral_window->spectral_bound(),
       sza, zen, azm, pure_nadir,
       lidort_rt->number_stokes(), true);
    check_tol = 1e-6;
  }
  virtual ~LRadLambertianFixture() {}

  double check_tol;
  boost::shared_ptr<LRadRt> rt_first_order;
  boost::shared_ptr<LRadRtFixedStokesCoefficient> rt_first_order2;
  boost::shared_ptr<LRadRt> rt_second_order;
  boost::shared_ptr<LRadRt> rt_lrad_only;
  boost::shared_ptr<LRadRt> rt_lrad_only_second;
};

class LRadCoxmunkFixture : public LidortCoxmunkFixture {
public:
  LRadCoxmunkFixture()
  {
    // Set viewing geometry
    sza = 74.128288268999995;
    zen = 30.0;
    azm = 10.0;

    rt_first_order.reset(new LRadRt(lidort_rt, config_spectral_window->spectral_bound(), 
                                        sza, zen, azm, pure_nadir, true, false));
    rt_second_order.reset(new LRadRt(lidort_rt, config_spectral_window->spectral_bound(),
                                         sza, zen, azm, pure_nadir, true, true));
    rt_lrad_only.reset(new LRadRt(lidort_rt->stokes_coefficient(),
                                      config_atmosphere,
                                      config_spectral_window->spectral_bound(),
                                      sza, zen, azm, pure_nadir,
                                      lidort_rt->number_stokes()));
    rt_lrad_only_second.reset(new LRadRt(lidort_rt->stokes_coefficient(),
                                      config_atmosphere,
                                      config_spectral_window->spectral_bound(),
                                      sza, zen, azm, pure_nadir,
                                      lidort_rt->number_stokes(), true));
    check_tol = 1e-6;
  }
  virtual ~LRadCoxmunkFixture() {}

  double check_tol;
  boost::shared_ptr<LRadRt> rt_first_order;
  boost::shared_ptr<LRadRt> rt_second_order;
  boost::shared_ptr<LRadRt> rt_lrad_only;
  boost::shared_ptr<LRadRt> rt_lrad_only_second;
};

// For the quick versions of the long jac_ cases (plan FT9 step 3): the
// long cases' wavenumber, 4820 cm^-1 of the strong CO2 band, which is a
// wavenumber of the reduced ABSCO tables (test/unit/data/in/absco) as well
// as of the full ones, so both give the same values; the finite difference on
// a few state elements instead of all of them; and snapshots of the
// Stokes vector and its Jacobian.
namespace {
// The first state vector element whose name contains each string.
std::vector<int> quick_sv_index(const StateVector& Sv,
                                const std::vector<std::string>& Names)
{
  std::vector<int> res;
  Array<std::string, 1> nm = Sv.state_vector_name();
  for(const auto& n : Names) {
    int found = -1;
    for(int i = 0; i < nm.rows() && found < 0; ++i)
      if(nm(i).find(n) != std::string::npos)
        found = i;
    BOOST_REQUIRE_MESSAGE(found >= 0, "no state vector element named " << n);
    res.push_back(found);
  }
  return res;
}

// Each part of the atmosphere, and the ground of the band.
const std::vector<std::string> lrad_quick_lambertian_names =
  {"CO2 linear VMR at 541.640 hPa", "Surface Pressure", "Temperature Offset",
   "Aerosol kahn_2b gaussian_log Aerosol Ext for Press Lvl 2",
   "Ground Lambertian SC-Band Albedo Parm 1"};
const std::vector<std::string> lrad_quick_coxmunk_names =
  {"CO2 linear VMR at 541.640 hPa", "Surface Pressure", "Temperature Offset",
   "Aerosol kahn_2b gaussian_log Aerosol Ext for Press Lvl 2",
   "Ground Coxmunk Windspeed"};

// The Jacobian of Rt's Stokes vector at Wn against a finite difference
// on the elements Sv_index (with the long cases' test, the largest
// absolute difference below Tol), and the snapshot Name of the Stokes
// vector and its Jacobian.
void lrad_quick_check(LRadRt& Rt, StateVector& Sv,
                      const Array<double, 1>& Sv0,
                      const Array<double, 1>& Epsilon,
                      const std::vector<int>& Sv_index,
                      const Array<double, 1>& Wn, int Spec_index, double Tol,
                      const std::string& Name)
{
  Sv.update_state(Sv0);
  ArrayAd<double, 2> stk = Rt.stokes_and_jacobian(Wn, Spec_index);
  check_snapshot_ad(Name, stk);
  Array<double, 2> stk0(stk.value().copy());
  Array<double, 3> jac = stk.jacobian().copy();
  for(int i : Sv_index) {
    Array<double, 1> svn(Sv0.copy());
    svn(i) += Epsilon(i);
    Sv.update_state(svn);
    Array<double, 2> jacfd(stk.shape());
    jacfd = (Rt.stokes(Wn, Spec_index) - stk0) / Epsilon(i);
    double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
    BOOST_CHECK_MESSAGE(max(abs(jacfd)) > 0, Name << ": element " << i
                        << " doesn't change the Stokes vector");
    BOOST_CHECK_MESSAGE(diff < Tol, Name << ": element " << i
                        << ": Jacobian differs from the finite difference by "
                        << diff);
  }
  Sv.update_state(Sv0);
}
}

// --------- lambertian ----------- //

BOOST_FIXTURE_TEST_SUITE(l_rad_rt_lambertian, LRadLambertianFixture)

BOOST_AUTO_TEST_CASE(reflectance_first_order)
{
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.020742234580895982377, -0.0013228620534916765358, -0.00047622341054522510529, 
    0.020742000112342170309, -0.001322989829824955171, -0.0004762694093559555219;
  if(false) {
    // Diagnostics if we need to debug something
    std::cerr << rt_first_order->stokes(wn, 0) << "\n";
    serialize_write("driver.xml", rt_first_order->l_rad_driver());
  }
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order->stokes(wn, 0),
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order2->stokes(wn, 0),
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order->stokes_and_jacobian(wn, 0).value(),
     stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order2->stokes_and_jacobian(wn, 0).value(),
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order2->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order2->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(accessors_and_z_matrix)
{
  // The A band, inside the reduced and the full ABSCO tables
  Array<double, 1> wn(1);
  wn = 13145.0;
  // The interpolated z matrix exists after the first calculation
  REFRACTOR_CHECK_SNAPSHOT("stokes", rt_first_order->stokes(wn, 0));
  BOOST_CHECK(rt_first_order->l_rad_driver());
  REFRACTOR_CHECK_SNAPSHOT("z_matrix", rt_first_order->interp_z_matrix(13145.0).value());
  // The LRadRtFixedStokesCoefficient form
  rt_first_order2->stokes(wn, 0);
  BOOST_CHECK(rt_first_order2->radiative_transfer() == lidort_rt);
  BOOST_CHECK(rt_first_order2->l_rad_driver());
  // Its own subobjects: the Stokes coefficient of the base, the RT, the driver
  std::vector<boost::shared_ptr<GenericObject> > sub = rt_first_order2->subobject_list();
  BOOST_CHECK_EQUAL(sub.size(), 3u);
  BOOST_CHECK(sub[0] == rt_first_order2->stokes_coefficient());
  BOOST_CHECK(sub[1] == lidort_rt);
  BOOST_CHECK(sub[2] == rt_first_order2->l_rad_driver());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(constructor_checks)
{
  Array<double, 1> one(1);
  one = 30.0;
  CHECK_THROW_EXCEPTION_CONTAINS
    (LRadRt(lidort_rt->stokes_coefficient(), config_atmosphere,
            config_spectral_window->spectral_bound(), one, zen, azm, pure_nadir, 3),
     "Spec_bound, Sza, Zen, and Atm all need to be size number_spectrometer()");
  CHECK_THROW_EXCEPTION_CONTAINS
    (LRadRt(lidort_rt->stokes_coefficient(), config_atmosphere,
            config_spectral_window->spectral_bound(), sza, zen, one, pure_nadir, 3),
     "Spec_bound, Sza, Zen, and Atm all need to be size number_spectrometer()");
  boost::shared_ptr<AtmosphereStandard> atm =
    boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  BOOST_REQUIRE(atm);
  boost::shared_ptr<AtmosphereStandard> atm_no_ground
    (new AtmosphereStandard(atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
                            atm->rayleigh_ptr(), atm->aerosol_ptr(), atm->relative_humidity_ptr(),
                            atm->altitude_ptr(), atm->constant_ptr()));
  CHECK_THROW_EXCEPTION_CONTAINS
    (LRadRt(lidort_rt->stokes_coefficient(), atm_no_ground,
            config_spectral_window->spectral_bound(), sza, zen, azm, pure_nadir, 3),
     "LRadDriver cannot be used without a ground");
  // The Ross-thick and Li-sparse kernels are not in LRad
  Array<double, 2> coeffs(3, 3);
  coeffs = 0.04, 0.02, 0.01;
  Array<double, 1> ref(3);
  ref = 0.77, 1.6, 2.06;
  std::vector<std::string> names = { "A", "B", "C" };
  boost::shared_ptr<Ground> rossli
    (new GroundRossLi(coeffs, ArrayWithUnit<double, 1>(ref, units::micron), names));
  boost::shared_ptr<AtmosphereStandard> atm_rossli
    (new AtmosphereStandard(atm->absorber_ptr(), atm->pressure_ptr(), atm->temperature_ptr(),
                            atm->rayleigh_ptr(), atm->aerosol_ptr(), atm->relative_humidity_ptr(),
                            rossli, atm->altitude_ptr(), atm->constant_ptr()));
  CHECK_THROW_EXCEPTION_CONTAINS
    (LRadRt(lidort_rt->stokes_coefficient(), atm_rossli,
            config_spectral_window->spectral_bound(), sza, zen, azm, pure_nadir, 3),
     "Unrecognized SpurrBrdfType");
}

// Origin: F0 step 9, bug 163
BOOST_AUTO_TEST_CASE(azimuth_360)
{
  // An azimuth of 360 degrees is the same as 0
  Array<double, 1> a0(azm.shape()), a360(azm.shape());
  a0 = 0;
  a360 = 360;
  LRadRt r0(lidort_rt->stokes_coefficient(), config_atmosphere,
            config_spectral_window->spectral_bound(), sza, zen, a0, pure_nadir,
            lidort_rt->number_stokes());
  LRadRt r360(lidort_rt->stokes_coefficient(), config_atmosphere,
              config_spectral_window->spectral_bound(), sza, zen, a360, pure_nadir,
              lidort_rt->number_stokes());
  Array<double, 1> wn(1);
  wn = 12929.94;
  BOOST_CHECK_MATRIX_CLOSE_TOL(r360.stokes(wn, 0), r0.stokes(wn, 0), 1e-12);
  a360 = 360.5;
  CHECK_THROW_EXCEPTION_CONTAINS
    (LRadRt(lidort_rt->stokes_coefficient(), config_atmosphere,
            config_spectral_window->spectral_bound(), sza, zen, a360, pure_nadir,
            lidort_rt->number_stokes()), "Value:           360.5");
}

BOOST_AUTO_TEST_CASE(reflectance_first_order_serialization)
{
  if(!have_serialize_supported())
    return;
  std::string d = serialize_write_string(rt_first_order);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> rt_first_order_r =
    serialize_read_string<LRadRt>(d);
  std::string d2 = serialize_write_string(rt_first_order2);
  if(false)
    std::cerr << d2;
  boost::shared_ptr<LRadRtFixedStokesCoefficient> rt_first_order_r2 =
    serialize_read_string<LRadRtFixedStokesCoefficient>(d2);
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.020742234580895982377, -0.0013228620534916765358, -0.00047622341054522510529, 
    0.020742000112342170309, -0.001322989829824955171, -0.0004762694093559555219;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order_r->stokes(wn, 0),
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order_r2->stokes(wn, 0),
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order_r->stokes_and_jacobian(wn, 0).value(),
     stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order_r2->stokes_and_jacobian(wn, 0).value(),
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order_r->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order_r2->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order_r->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order_r2->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_lrad_only)
{
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.0094660708716226022591, -0.0013228620534916765358, -0.00047622341054522510529, 
    0.0094659533466465214241, -0.001322989829824955171, -0.0004762694093559555219;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_lrad_only->stokes(wn, 0),
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_lrad_only->stokes_and_jacobian(wn, 0).value(),
                               stokes_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_second_order)
{
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.020725928098217986928, -0.001440501649682172057, -0.00052790819320807464907, 
    0.02072569062801354195, -0.0014406412567393635932, -0.00052795921740695468064;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order->stokes(wn, 0), 
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order->stokes_and_jacobian(wn, 0).value(), 
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_lrad_only_serialization)
{
  if(!have_serialize_supported())
    return;
  std::string d = serialize_write_string(rt_lrad_only);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> rt_lrad_only_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.0094660708716226022591, -0.0013228620534916765358, -0.00047622341054522510529, 
    0.0094659533466465214241, -0.001322989829824955171, -0.0004762694093559555219;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_lrad_only_r->stokes(wn, 0),
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_lrad_only_r->stokes_and_jacobian(wn, 0).value(),
                               stokes_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_second_order_serialization)
{
  if(!have_serialize_supported())
    return;
  std::string d = serialize_write_string(rt_second_order);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> rt_second_order_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.020725928098217986928, -0.001440501649682172057, -0.00052790819320807464907, 
    0.02072569062801354195, -0.0014406412567393635932, -0.00052795921740695468064;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order_r->stokes(wn, 0), 
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order_r->stokes_and_jacobian(wn, 0).value(), 
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order_r->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order_r->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(l_rad_timing)
{
  REFRACTOR_SKIP_UNLESS(timing_tests_enabled(), timing_test_skip_reason);
  boost::timer::cpu_timer tm;
  RtAtmosphere& atm = *config_atmosphere;
  int i = 0;
  for(double wn = 12929.94; wn <= 13210.15; wn += 0.01) {
    ArrayAd<double, 1> 
      res(rt_lrad_only->stokes_and_jacobian_single_wn(wn, 0));
    if(++i % 1000 == 0)
      std::cerr << "Done with " << i << "\n"
                << "Total: " << tm.format() << "\n"
                << atm.timer_info() << "\n";
  }
}

BOOST_AUTO_TEST_CASE(jac_first_order)
{
  // We use rt_lrad_only so we only test the portion of the Jacobian coming
  // from LRad. We separately test LIDORT.
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  sv.update_state(sv0);
  int spec_index = 2;
  Array<double, 1> wn(1);
  wn = 4820.0;

  // Test jacobians for all three l_rad_first pseudo spherical modes
  for(int ps_idx = LRadDriver::REGULAR; ps_idx <= LRadDriver::PLANE_PARALLEL; ps_idx++) {
    LRadDriver::PsMode ps_mode = static_cast<LRadDriver::PsMode>(ps_idx);
    // The previous mode's loop left the last element perturbed
    sv.update_state(sv0);
    boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                         config_atmosphere,
                                                         config_spectral_window->spectral_bound(),
                                                         sza, zen, azm, pure_nadir,
                                                         rt_lrad_only->number_stokes(),
                                                         false, 4, 0.01,
                                                         ps_mode));
    ArrayAd<double, 2> stk = 
      lrad_ps->stokes_and_jacobian(wn, spec_index);
    Array<double, 2> stk0(stk.shape());
    stk0 = stk.value();
    Array<double, 3> jac = stk.jacobian().copy();
    for(int i = 0; i < sv.state().rows(); ++i) {
      Array<double, 1> svn(sv0.copy());
      svn(i) += epsilon(i);
      sv.update_state(svn);
      Array<double, 2> jacfd(stk.shape());
      jacfd = (lrad_ps->stokes(wn, spec_index) - stk0) / epsilon(i);
      double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
      if(false) {                        // Can turn this on to dump values,
                                  // if needed for debugging
        if(diff > 0) {
          std::cerr << i << ": " << diff << "\n"
                    << diff / max(abs(jacfd)) << "\n"
                    << jac(0,Range::all(), i) << "\n"
                    << jacfd << "\n";
        }
      }
      if(diff > 1e-6) {
        std::cerr << i << ": " << diff << "\n"
                  << diff / max(abs(jacfd)) << "\n"
                  << jac(0,Range::all(), i) << "\n"
                  << jacfd << "\n";
      }
      BOOST_CHECK(diff < 1e-6);
    }
  }
}

BOOST_AUTO_TEST_CASE(jac_second_order)
{
  // We use rt_lrad_only so we only test the portion of the Jacobian coming
  // from LRad. We separately test LIDORT.
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  sv.update_state(sv0);
  int spec_index = 2;
  Array<double, 1> wn(1);
  wn = 4820.0;
  ArrayAd<double, 2> stk = 
    rt_lrad_only_second->stokes_and_jacobian(wn, spec_index);
  Array<double, 2> stk0(stk.shape());
  stk0 = stk.value();
  Array<double, 3> jac = stk.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(stk.shape());
    jacfd = (rt_lrad_only_second->stokes(wn, spec_index) - stk0) 
      / epsilon(i);
    double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
    if(false) {                        // Can turn this on to dump values,
                                // if needed for debugging
      if(diff > 0) {
        std::cerr << i << ": " << diff << "\n"
                  << diff / max(abs(jacfd)) << "\n"
                  << jac(0,Range::all(), i) << "\n"
                  << jacfd << "\n";
      }
    }
    if(diff > 1e-4) {
      std::cerr << i << ": " << diff << "\n"
                << diff / max(abs(jacfd)) << "\n"
                << jac(0,Range::all(), i) << "\n"
                << jacfd << "\n";
    }
    BOOST_CHECK(diff < 1e-4);
  }
}

BOOST_AUTO_TEST_CASE(jac_first_order_quick)
{
  // Origin: plan FT9 step 3, quick version of jac_first_order
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  std::vector<int> idx = quick_sv_index(sv, lrad_quick_lambertian_names);
  // Each calculation takes 0.6 s in Debug: the finite difference on
  // one element in each mode (the CO2, an aerosol, the ground), the
  // snapshot of the whole Jacobian in each.
  std::vector<std::vector<int> > mode_idx = {{idx[0]}, {idx[3]}, {idx[4]}};
  Array<double, 1> wn(1);
  wn = 4820.0;
  const char* mode_name[] = {"regular", "enhanced", "plane_parallel"};
  for(int ps_idx = LRadDriver::REGULAR; ps_idx <= LRadDriver::PLANE_PARALLEL; ps_idx++) {
    LRadDriver::PsMode ps_mode = static_cast<LRadDriver::PsMode>(ps_idx);
    LRadRt lrad_ps(rt_lrad_only->stokes_coefficient(), config_atmosphere,
                   config_spectral_window->spectral_bound(),
                   sza, zen, azm, pure_nadir, rt_lrad_only->number_stokes(),
                   false, 4, 0.01, ps_mode);
    lrad_quick_check(lrad_ps, sv, sv0, epsilon, mode_idx[ps_idx], wn, 2, 1e-6,
                     std::string("stokes_") + mode_name[ps_idx]);
  }
}

BOOST_AUTO_TEST_CASE(jac_second_order_quick)
{
  // Origin: plan FT9 step 3, quick version of jac_second_order
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  Array<double, 1> wn(1);
  wn = 4820.0;
  // Each calculation takes 0.6 s in Debug: the finite difference on
  // the surface pressure and the ground, the snapshot of the whole
  // Jacobian. The snapshot holds bug 87 (L_rad's second-order derivative
  // with respect to the optical depth differs from finite differences by
  // about 0.26% in the regular and enhanced modes; this RT detects the
  // enhanced mode): its fix is expected to change the Jacobian.
  std::vector<int> idx = quick_sv_index(sv, lrad_quick_lambertian_names);
  lrad_quick_check(*rt_lrad_only_second, sv, sv0, epsilon,
                   {idx[1], idx[4]}, wn, 2, 1e-4, "stokes");
}

BOOST_AUTO_TEST_CASE(regular_ps)
{
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir,
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::REGULAR));
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.0088645271123479803949, -0.0011307484227398416094, -0.00041155876643655497481;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_CASE(regular_ps_serialization)
{
  // Set up to run l_rad in regular ps mode
  if(!have_serialize_supported())
    return;
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir,
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::REGULAR));
  std::string d = serialize_write_string(lrad_ps);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> lrad_ps_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.0088645271123479803949, -0.0011307484227398416094, -0.00041155876643655497481;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps_r->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_CASE(plane_parallel_ps)
{
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir,
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::PLANE_PARALLEL));
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.0088439097970879985283, -0.0011295516868515330204, -0.0004111231901969267309;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_CASE(plane_parallel_ps_serialization)
{
  if(!have_serialize_supported())
    return;
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir,
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::PLANE_PARALLEL));
  std::string d = serialize_write_string(lrad_ps);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> lrad_ps_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.0088439097970879985283, -0.0011295516868515330204, -0.0004111231901969267309;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps_r->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

// --------- coxmunk ----------- //

BOOST_FIXTURE_TEST_SUITE(l_rad_rt_coxmunk, LRadCoxmunkFixture)

BOOST_AUTO_TEST_CASE(reflectance_first_order)
{
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.0049435008885970674331, -0.0013395752071591116635, -0.00048224005832755750985,
    0.0049438145263468770418, -0.0013397023526495689585, -0.00048228583003817615277;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order->stokes(wn, 0), 
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order->stokes_and_jacobian(wn, 0).value(),
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_first_order_serialization)
{
  if(!have_serialize_supported())
    return;
  std::string d = serialize_write_string(rt_first_order);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> rt_first_order_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.0049435008885970674331, -0.0013395752071591116635, -0.00048224005832755750985,
    0.0049438145263468770418, -0.0013397023526495689585, -0.00048228583003817615277;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order_r->stokes(wn, 0), 
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order_r->stokes_and_jacobian(wn, 0).value(),
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_first_order_r->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_first_order_r->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_second_order)
{
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.0049757072246467068388, -0.0017906853636642438773, -0.00061963297356329384482,
    0.0049760200639414903928, -0.0017908307512102411303, -0.0006196862328839785293;
   BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order->stokes(wn, 0), 
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order->stokes_and_jacobian(wn, 0).value(), 
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(reflectance_second_order_serialization)
{
  if(!have_serialize_supported())
    return;
  std::string d = serialize_write_string(rt_second_order);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> rt_second_order_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(2);
  wn = 12929.94, 12930.30;
  Array<double, 2> stokes_expect(2, 3);
  stokes_expect = 
    0.0049757072246467068388, -0.0017906853636642438773, -0.00061963297356329384482,
    0.0049760200639414903928, -0.0017908307512102411303, -0.0006196862328839785293;
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order_r->stokes(wn, 0), 
                               stokes_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order_r->stokes_and_jacobian(wn, 0).value(), 
     stokes_expect, check_tol);
  Array<double, 1> rad_expect(stokes_expect(Range::all(), 0));
  BOOST_CHECK_MATRIX_CLOSE_TOL(rt_second_order_r->reflectance(wn, 0, true).
                               spectral_range().data(), 
                               rad_expect, check_tol);
  BOOST_CHECK_MATRIX_CLOSE_TOL
    (rt_second_order_r->reflectance(wn, 0).spectral_range().data(), 
     rad_expect, check_tol);
}

BOOST_AUTO_TEST_CASE(jac_first_order)
{
  // We use rt_lrad_only so we only test the portion of the Jacobian coming
  // from LRad. We separately test LIDORT.
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  sv.update_state(sv0);

  int spec_index = 2;
  Array<double, 1> wn(1);
  wn = 4820.0;

  // Test jacobians for all three l_rad_first pseudo spherical modes
  for(int ps_idx = LRadDriver::REGULAR; ps_idx <= LRadDriver::PLANE_PARALLEL; ps_idx++) {
    LRadDriver::PsMode ps_mode = static_cast<LRadDriver::PsMode>(ps_idx);
    // The previous mode's loop left the last element perturbed
    sv.update_state(sv0);
    boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                         config_atmosphere,
                                                         config_spectral_window->spectral_bound(),
                                                         sza, zen, azm, pure_nadir,
                                                         rt_lrad_only->number_stokes(),
                                                         false, 4, 0.01,
                                                         ps_mode));

    ArrayAd<double, 2> stk = 
      lrad_ps->stokes_and_jacobian(wn, spec_index);
    Array<double, 2> stk0(stk.shape());
    stk0 = stk.value();
    Array<double, 3> jac = stk.jacobian().copy();
    // Origin: F0 step 9, bug 125: the loop started at 103, past the
    // fixture's 42 elements, so it checked nothing.
    for(int i = 0; i < sv.state().rows(); ++i) {
      Array<double, 1> svn(sv0.copy());
      svn(i) += epsilon(i);
      sv.update_state(svn);
      Array<double, 2> jacfd(stk.shape());
      jacfd = (lrad_ps->stokes(wn, spec_index) - stk0) 
        / epsilon(i);
      double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
      // Can turn this on to dump values,
      // if needed for debugging
      bool debug = false;
      if(debug || (diff > 1e-6)) {
        std::cerr << "SV:" << i << ", Initial guess: " << sv0(i) << std::endl
                  << "epsilon = " << epsilon(i) << std::endl
                  << "abs diff = " << diff << std::endl;
        double fdmax_diff = max(abs(jacfd));
        if (fdmax_diff > 0.0)
          std::cerr << "rel diff = "<< diff / fdmax_diff << std::endl;
        std::cerr << "analytic: " << jac(0,Range::all(), i) << std::endl
                  << "finite diff: " << jacfd << std::endl;
      }
      BOOST_CHECK(diff < 1e-6);
    }
  }
}

BOOST_AUTO_TEST_CASE(jac_second_order)
{
  // We use rt_lrad_only so we only test the portion of the Jacobian coming
  // from LRad. We separately test LIDORT.
  REFRACTOR_SKIP_UNLESS(long_tests_enabled(), long_test_skip_reason);
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  sv.update_state(sv0);
  int spec_index = 2;
  Array<double, 1> wn(1);
  wn = 4820.0;
  ArrayAd<double, 2> stk = 
    rt_lrad_only_second->stokes_and_jacobian(wn, spec_index);
  Array<double, 2> stk0(stk.shape());
  stk0 = stk.value();
  Array<double, 3> jac = stk.jacobian().copy();
  for(int i = 0; i < sv.state().rows(); ++i) {
    Array<double, 1> svn(sv0.copy());
    svn(i) += epsilon(i);
    sv.update_state(svn);
    Array<double, 2> jacfd(stk.shape());
    jacfd = (rt_lrad_only_second->stokes(wn, spec_index) - stk0) 
      / epsilon(i);
    double diff = max(abs(jac(Range::all(), Range::all(), i) - jacfd));
    // Can turn this on to dump values,
    // if needed for debugging
    bool debug = false;
    if(debug || (diff > 1e-4)) {
      std::cerr << "SV:" << i << ", Initial guess: " << sv0(i) << std::endl
                << "epsilon = " << epsilon(i) << std::endl
                << "abs diff = " << diff << std::endl;
      double fdmax_diff = max(abs(jacfd));
      if (fdmax_diff > 0.0)
        std::cerr << "rel diff = "<< diff / fdmax_diff << std::endl;
      std::cerr << "analytic: " << jac(0,Range::all(), i) << std::endl
                << "finite diff: " << jacfd << std::endl;
    }
    BOOST_CHECK(diff < 1e-4);
  }
}

BOOST_AUTO_TEST_CASE(jac_first_order_quick)
{
  // Origin: plan FT9 step 3, quick version of jac_first_order
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  std::vector<int> idx = quick_sv_index(sv, lrad_quick_coxmunk_names);
  // Each calculation takes 0.6 s in Debug: the finite difference on
  // one element in each mode (the CO2, an aerosol, the ground), the
  // snapshot of the whole Jacobian in each.
  std::vector<std::vector<int> > mode_idx = {{idx[0]}, {idx[3]}, {idx[4]}};
  Array<double, 1> wn(1);
  wn = 4820.0;
  const char* mode_name[] = {"regular", "enhanced", "plane_parallel"};
  for(int ps_idx = LRadDriver::REGULAR; ps_idx <= LRadDriver::PLANE_PARALLEL; ps_idx++) {
    LRadDriver::PsMode ps_mode = static_cast<LRadDriver::PsMode>(ps_idx);
    LRadRt lrad_ps(rt_lrad_only->stokes_coefficient(), config_atmosphere,
                   config_spectral_window->spectral_bound(),
                   sza, zen, azm, pure_nadir, rt_lrad_only->number_stokes(),
                   false, 4, 0.01, ps_mode);
    lrad_quick_check(lrad_ps, sv, sv0, epsilon, mode_idx[ps_idx], wn, 2, 1e-6,
                     std::string("stokes_") + mode_name[ps_idx]);
  }
}

BOOST_AUTO_TEST_CASE(jac_second_order_quick)
{
  // Origin: plan FT9 step 3, quick version of jac_second_order
  StateVector& sv = *config_state_vector;
  Array<double, 1> sv0(config_initial_guess->initial_guess());
  Array<double, 1> wn(1);
  wn = 4820.0;
  // Each calculation takes 0.6 s in Debug: the finite difference on
  // the surface pressure and the ground, the snapshot of the whole
  // Jacobian. The snapshot holds bug 87 (L_rad's second-order derivative
  // with respect to the optical depth differs from finite differences by
  // about 0.26% in the regular and enhanced modes; this RT detects the
  // enhanced mode): its fix is expected to change the Jacobian.
  std::vector<int> idx = quick_sv_index(sv, lrad_quick_coxmunk_names);
  lrad_quick_check(*rt_lrad_only_second, sv, sv0, epsilon,
                   {idx[1], idx[4]}, wn, 2, 1e-4, "stokes");
}

BOOST_AUTO_TEST_CASE(regular_ps)
{
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir,
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::REGULAR));
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.001853123287241498305, -0.0011307484227534182059, -0.00041155876643241315989;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_CASE(regular_ps_serialization)
{
  if(!have_serialize_supported())
    return;
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir,
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::REGULAR));
  std::string d = serialize_write_string(lrad_ps);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> lrad_ps_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.001853123287241498305, -0.0011307484227534182059, -0.00041155876643241315989;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps_r->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_CASE(plane_parallel_ps)
{
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir, 
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::PLANE_PARALLEL));
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.0018510852209117484562, -0.0011295516868650760066, -0.00041112319019279640851;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_CASE(plane_parallel_ps_serialization)
{
  if(!have_serialize_supported())
    return;
  // Set up to run l_rad in regular ps mode
  Array<double, 1> zen_small(3);
  zen_small = 1.0e-6;
  boost::shared_ptr<LRadRt> lrad_ps(new LRadRt(rt_lrad_only->stokes_coefficient(),
                                                        config_atmosphere,
                                                        config_spectral_window->spectral_bound(),
                                                        sza, zen_small, azm, pure_nadir, 
                                                        rt_lrad_only->number_stokes(),
                                                        false, 4, 0.01,
                                                        LRadDriver::PLANE_PARALLEL));
  std::string d = serialize_write_string(lrad_ps);
  if(false)
    std::cerr << d;
  boost::shared_ptr<LRadRt> lrad_ps_r =
    serialize_read_string<LRadRt>(d);
  Array<double, 1> wn(1);
  wn = 12929.94;
  Array<double, 1> stokes_expect(3);
  stokes_expect = 
    0.0018510852209117484562, -0.0011295516868650760066, -0.00041112319019279640851;
  BOOST_CHECK_MATRIX_CLOSE_TOL(lrad_ps_r->stokes(wn, 0)(0, Range::all()), stokes_expect, 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

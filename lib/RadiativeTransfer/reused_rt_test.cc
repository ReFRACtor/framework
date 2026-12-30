#include "absorber_vmr_level.h"
#include "absorber_xsec.h"
#include "altitude_hydrostatic.h"
#include "atmosphere_standard.h"
#include "default_constant.h"
#include "first_order_rt.h"
#include "ground_coxmunk.h"
#include "ground_lambertian.h"
#include "ground_with_cloud_handling.h"
#include "l_rad_rt.h"
#include "lidort_rt.h"
#include "pressure_sigma.h"
#include "rayleigh_bodhaine.h"
#include "relative_humidity.h"
#include "stokes_coefficient_constant.h"
#include "surface_temperature_direct.h"
#include "temperature_level.h"
#include "twostream_rt.h"
#include "unit_test_support.h"
#include "vlidort_rt.h"
#include "xsec_table_simple.h"
#include <functional>

using namespace FullPhysics;
using namespace blitz;

// An RT keeps a lot between its calls (its driver, the Fortran's inputs,
// work arrays). Whatever was calculated before, a call has to give what a
// new RT gives. Each RT is called in an order that has every pair of the
// steps below one right after the other.

namespace {
const int nlev = 6;

struct Scene {
  boost::shared_ptr<GroundWithCloudHandling> ground;
  boost::shared_ptr<AtmosphereStandard> atm;
  boost::shared_ptr<StokesCoefficient> stokes;
  boost::shared_ptr<StateVector> sv;
  Array<double, 1> sza, zen, azm;
};

// Rayleigh scattering and one gas, over a Cox-Munk surface that a bright
// Lambertian one replaces when there is a cloud. Gas, temperature and the
// surface parameters are in the state vector.
Scene make_scene(int Number_stokes)
{
  firstIndex i1;
  Scene s;
  Array<double, 1> zero(nlev), b(nlev), tlev(nlev), vlev(nlev);
  zero = 0;
  b = 0.01 + i1 * (0.99 / (nlev - 1));
  tlev = 220 + i1 * 14.0;
  vlev = 2e-7 * (1 + i1);
  auto p = boost::make_shared<PressureSigma>(zero, b, 100e3);
  auto t = boost::make_shared<TemperatureLevel>(tlev, p);
  auto v = boost::make_shared<AbsorberVmrLevel>(p, vlev, "O3");
  std::vector<boost::shared_ptr<Altitude>> alts{
      boost::make_shared<AltitudeHydrostatic>(p, t, DoubleWithUnit(10, "deg"),
                                              DoubleWithUnit(0, "m"))};
  Array<double, 1> grid(4);
  grid = 300, 340, 9000, 12000;
  Array<double, 2> xsec(4, 1);
  xsec = 4e-19, 1e-21, 1e-19, 3e-19;
  std::vector<boost::shared_ptr<XSecTable>> tables{
      boost::make_shared<XSecTableSimple>(
          ArrayWithUnit<double, 1>(grid, "nm"),
          ArrayWithUnit<double, 2>(xsec, "cm^2"), 1.0)};
  std::vector<boost::shared_ptr<AbsorberVmr>> vmrs{v};
  auto absorber = boost::make_shared<AbsorberXSec>(vmrs, p, t, alts, tables);
  boost::shared_ptr<Constant> c = boost::make_shared<DefaultConstant>();
  auto rayleigh = boost::make_shared<RayleighBodhaine>(p, alts, c);
  auto rh = boost::make_shared<RelativeHumidity>(absorber, t, p);

  Array<double, 1> refr(1);
  refr = 1.334;
  auto clear = boost::make_shared<GroundCoxmunk>(7.0, refr);
  Array<double, 2> albedo(1, 1);
  albedo = 0.8;
  Array<double, 1> ref_point(1);
  ref_point = 320;
  std::vector<std::string> band{"band"};
  auto cloud = boost::make_shared<GroundLambertian>(
      albedo, ArrayWithUnit<double, 1>(ref_point, "nm"), band);
  s.ground = boost::make_shared<GroundWithCloudHandling>(clear, cloud);

  Array<double, 1> tsurf(1);
  tsurf = 295;
  auto surface_temperature = boost::make_shared<SurfaceTemperatureDirect>(
      ArrayWithUnit<double, 1>(tsurf, "K"));
  s.atm = boost::make_shared<AtmosphereStandard>(absorber, p, t, rayleigh,
                                                 nullptr, rh, s.ground,
                                                 surface_temperature, alts, c);

  s.sv = boost::make_shared<StateVector>();
  s.sv->add_observer(*v);
  s.sv->add_observer(*t);
  s.sv->add_observer(*clear);
  s.sv->add_observer(*cloud);
  s.sv->add_observer(*surface_temperature);
  s.sv->add_observer(*s.atm);
  Array<double, 1> x(2 * nlev + 3);
  x(Range(0, nlev - 1)) = vlev;
  x(Range(nlev, 2 * nlev - 1)) = tlev;
  x(2 * nlev) = 7.0;
  x(2 * nlev + 1) = 0.8;
  x(2 * nlev + 2) = 295;
  s.sv->update_state(x);

  Array<double, 2> coeff(1, Number_stokes);
  coeff = 0;
  coeff(0, 0) = 1;
  s.stokes = boost::make_shared<StokesCoefficientConstant>(coeff);
  s.sza.resize(1);
  s.zen.resize(1);
  s.azm.resize(1);
  s.sza = 50;
  s.zen = 30;
  s.azm = 40;
  return s;
}

struct Step {
  const char* name;
  double wn;
  bool cloud;
  bool jacobian;
};
std::vector<Step> make_steps(double Wn1, double Wn2)
{
  return {
      {.name = "radiance", .wn = Wn1, .cloud = false, .jacobian = false},
      {.name = "jacobian", .wn = Wn1, .cloud = false, .jacobian = true},
      {.name = "other wavenumber",
       .wn = Wn2,
       .cloud = false,
       .jacobian = false},
      {.name = "cloud", .wn = Wn1, .cloud = true, .jacobian = false},
      {.name = "cloud jacobian", .wn = Wn2, .cloud = true, .jacobian = true}};
}
const std::vector<Step> solar_steps = make_steps(1e7 / 320, 1e7 / 310);
const std::vector<Step> thermal_steps = make_steps(1e7 / 11000, 1e7 / 9500);

using Rt = RadiativeTransferSingleWn;
using MakeRt = std::function<boost::shared_ptr<Rt>(const Scene&)>;

ArrayAd<double, 1> run(const Scene& S, const Rt& R, const Step& T)
{
  S.ground->do_cloud(T.cloud);
  if(T.jacobian)
    return R.stokes_and_jacobian_single_wn(T.wn, 0);
  return ArrayAd<double, 1>(R.stokes_single_wn(T.wn, 0));
}

double largest(const Array<double, 1>& A)
{
  return max(abs(A));
}

void check_same(const ArrayAd<double, 1>& A, const ArrayAd<double, 1>& Expect,
                double Tol)
{
  BOOST_REQUIRE_EQUAL(A.rows(), Expect.rows());
  BOOST_REQUIRE_EQUAL(A.number_variable(), Expect.number_variable());
  BOOST_CHECK_LE(largest(Array<double, 1>(A.value() - Expect.value())),
                 Tol * largest(Expect.value()));
  // Each state element by its own scale
  for(int i = 0; i < A.number_variable(); ++i) {
    const Array<double, 1> a(A.jacobian()(Range::all(), i));
    const Array<double, 1> e(Expect.jacobian()(Range::all(), i));
    BOOST_TEST_CONTEXT("state element " << i)
    BOOST_CHECK_LE(largest(Array<double, 1>(a - e)), Tol * largest(e));
  }
}

void check_reused_equals_new(int Number_stokes, const MakeRt& Make,
                             const std::vector<Step>& steps = solar_steps,
                             double Tol = 1e-10)
{
  const Scene s = make_scene(Number_stokes);
  const int n = static_cast<int>(steps.size());
  std::vector<ArrayAd<double, 1>> expect;
  for(const Step& t : steps) {
    s.ground->do_cloud(t.cloud);
    expect.push_back(run(s, *Make(s), t).copy());
  }
  // The steps differ, or the comparison would see nothing
  for(int i = 1; i < n; ++i)
    if(i != 1)
      BOOST_CHECK_GT(abs(expect[static_cast<std::size_t>(i)].value()(0) -
                         expect[0].value()(0)),
                     1e-5 * abs(expect[0].value()(0)));

  // Every ordered pair of steps once
  std::vector<int> order{0};
  for(int i = 0; i < n; ++i) {
    order.push_back(i);
    for(int j = i + 1; j < n; ++j) {
      order.push_back(j);
      order.push_back(i);
    }
    if(i + 1 < n)
      order.push_back(i + 1);
  }

  s.ground->do_cloud(false);
  const auto rt = Make(s);
  // Kept as they were returned: a later call may not change them
  std::vector<ArrayAd<double, 1>> result;
  const char* before = "nothing";
  for(int i : order) {
    const Step& t = steps[static_cast<std::size_t>(i)];
    BOOST_TEST_CONTEXT(t.name << " after " << before)
    {
      result.push_back(run(s, *rt, t));
      check_same(result.back(), expect[static_cast<std::size_t>(i)], Tol);
    }
    before = t.name;
  }
  for(std::size_t k = 0; k < order.size(); ++k)
    BOOST_TEST_CONTEXT("result " << k << " at the end")
  check_same(result[k], expect[static_cast<std::size_t>(order[k])], Tol);
}

SpectralBound bound()
{
  return SpectralBound(
      std::vector<DoubleWithUnit>{DoubleWithUnit(1e7 / 330, "cm^-1")},
      std::vector<DoubleWithUnit>{DoubleWithUnit(1e7 / 305, "cm^-1")});
}

boost::shared_ptr<LidortRt> make_lidort(const Scene& S, bool Thermal = false)
{
  return boost::make_shared<LidortRt>(S.atm, S.stokes, S.sza, S.zen, S.azm,
                                      false, 4, 8, false, true, Thermal);
}
} // namespace

BOOST_FIXTURE_TEST_SUITE(reused_rt, GlobalFixture)

// Origin: review pass 1, R4 (bug 243)
BOOST_AUTO_TEST_CASE(lidort)
{
  check_reused_equals_new(1, [](const Scene& S) { return make_lidort(S); });
}

// Origin: review pass 1, R4 (bug 243)
BOOST_AUTO_TEST_CASE(vlidort)
{
  check_reused_equals_new(3, [](const Scene& S) {
    return boost::make_shared<VlidortRt>(S.atm, S.stokes, S.sza, S.zen, S.azm,
                                         false, 4, 8, false);
  });
}

// Origin: review pass 1, R4 (bug 243)
BOOST_AUTO_TEST_CASE(first_order)
{
  check_reused_equals_new(1, [](const Scene& S) {
    return boost::make_shared<FirstOrderRt>(S.atm, S.stokes, S.sza, S.zen,
                                            S.azm, 4, 8);
  });
}

// Origin: review pass 1, R4 (bug 243)
BOOST_AUTO_TEST_CASE(twostream)
{
  check_reused_equals_new(1, [](const Scene& S) {
    return boost::make_shared<TwostreamRt>(S.atm, S.stokes, S.sza, S.zen,
                                           S.azm);
  });
}

// Origin: review pass 1, R1, R4 and R6 (bugs 242, 243 and 244)
BOOST_AUTO_TEST_CASE(l_rad)
{
  for(bool first : {true, false})
    for(bool second : {true, false}) {
      if(!first && !second)
        continue;
      BOOST_TEST_CONTEXT("first order " << first << ", second " << second)
      check_reused_equals_new(3, [=](const Scene& S) {
        return boost::make_shared<LRadRt>(make_lidort(S), bound(), S.sza, S.zen,
                                          S.azm, false, first, second);
      });
    }
}

// The settings of the driver stay when its interfaces are made again for
// another surface type
// Origin: review pass 1, R4 (bug 243)
BOOST_AUTO_TEST_CASE(first_order_settings)
{
  auto make = [](const Scene& S) {
    auto rt = boost::make_shared<FirstOrderRt>(S.atm, S.stokes, S.sza, S.zen,
                                               S.azm, 4, 8);
    rt->rt_driver()->set_plane_parallel();
    rt->rt_driver()->do_deltam_scaling(false);
    return rt;
  };
  check_reused_equals_new(1, make);
  const Scene s = make_scene(1);
  auto rt = make(s);
  run(s, *rt, solar_steps[3]);
  BOOST_CHECK(!rt->rt_driver()->do_deltam_scaling());
}

// Origin: review pass 1, R2 and R3 (bugs 245 and 246)
BOOST_AUTO_TEST_CASE(twostream_thermal)
{
  auto make = [](const Scene& S) {
    return boost::make_shared<TwostreamRt>(S.atm, S.stokes, S.sza, S.zen, S.azm,
                                           true, false, true);
  };
  check_reused_equals_new(1, make, thermal_steps);
}

// LIDORT and VLIDORT write the flags they changed back into their inputs,
// which isn't a setting of ours that an archive would lose.
// Origin: the review of Phase FD, 2026-12-29
BOOST_AUTO_TEST_CASE(thermal_calculation_changes_no_setting)
{
  for(int mode = 0; mode < 4; ++mode) {
    const bool scattering = mode % 2 == 1, solar = mode >= 2;
    BOOST_TEST_CONTEXT("scattering " << scattering << ", solar " << solar)
    {
      const Scene s = make_scene(1);
      LidortRt lid(s.atm, s.stokes, s.sza, s.zen, s.azm, false, 4, 8, false,
                   solar, true, scattering);
      VlidortRt vlid(s.atm, s.stokes, s.sza, s.zen, s.azm, false, 4, 8, false,
                     1, solar, true, scattering);
      if(solar && !scattering) {
        // Both refuse this combination
        BOOST_CHECK_THROW(run(s, lid, thermal_steps[0]), Exception);
        BOOST_CHECK_THROW(run(s, vlid, thermal_steps[0]), Exception);
        continue;
      }
      run(s, lid, thermal_steps[0]);
      run(s, vlid, thermal_steps[0]);
      BOOST_CHECK(!lid.rt_driver()->has_unsaved_settings());
      BOOST_CHECK(!vlid.rt_driver()->has_unsaved_settings());
    }
  }
}

// Origin: review pass 1, R3 (bug 246)
BOOST_AUTO_TEST_CASE(twostream_thermal_jacobian)
{
  // With and without the sun: the blackbody Jacobians are of the thermal
  // part alone
  const Scene s = make_scene(1);
  const double wn = 1e7 / 11000;
  for(bool solar : {false, true})
    BOOST_TEST_CONTEXT("solar " << solar)
    {
      const TwostreamRt rt(s.atm, s.stokes, s.sza, s.zen, s.azm, true, solar,
                           true);
      const Array<double, 1> x0(s.sv->state().copy());
      const ArrayAd<double, 1> r(
          rt.stokes_and_jacobian_single_wn(wn, 0).copy());
      // The levels' temperatures and the surface temperature
      std::vector<int> elements;
      for(int i = nlev; i < 2 * nlev; ++i)
        elements.push_back(i);
      elements.push_back(2 * nlev + 2);
      for(int i : elements) {
        const double dx = 0.01;
        Array<double, 1> x(x0.copy());
        x(i) = x0(i) + dx;
        s.sv->update_state(x);
        const double plus = rt.stokes_single_wn(wn, 0)(0);
        x(i) = x0(i) - dx;
        s.sv->update_state(x);
        const double minus = rt.stokes_single_wn(wn, 0)(0);
        const double fd = (plus - minus) / (2 * dx);
        BOOST_TEST_CONTEXT("state element " << i)
        BOOST_CHECK_CLOSE(r.jacobian()(0, i), fd, 1e-2);
      }
      s.sv->update_state(x0);
    }
}

BOOST_AUTO_TEST_SUITE_END()

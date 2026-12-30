#include "spurr_rt_driver.h"
#include "twostream_driver.h"
#include "spurr_brdf_types.h"
#include "serialized_configuration_fixture.h"
#include "unit_test_support.h"
#include "first_order_driver.h"
#include "lidort_rt_driver.h"
#include "vlidort_rt_driver.h"
#include <cmath>
#include <limits>

using namespace FullPhysics;
using namespace blitz;

namespace {
// A SpurrRtDriver that computes one geometry per call and uses the
// defaults of the multi-view methods. It keeps the geometry it was given.
class OneGeometryDriver : public SpurrRtDriver {
public:
  explicit OneGeometryDriver(bool With_thermal = false)
    : with_thermal_(With_thermal)
  {
    brdf_driver_ =
        boost::make_shared<TwostreamBrdfDriver>(SpurrBrdfType::LAMBERTIAN);
    brdf_driver_->initialize_brdf_inputs(SpurrBrdfType::LAMBERTIAN);
  }
  void setup_height_grid(const Array<double, 1>&) override {}
  void setup_geometry(double sza, double azm, double zen) override
  {
    sza_ = sza;
    azm_ = azm;
    zen_ = zen;
  }
  void setup_thermal_inputs(double, const Array<double, 1>&) override {}
  void setup_optical_inputs(const Array<double, 1>&, const Array<double, 1>&,
                            const Array<double, 3>&) override
  {
  }
  void clear_linear_inputs() override {}
  void setup_linear_inputs(const ArrayAd<double, 1>&, const ArrayAd<double, 1>&,
                           const ArrayAd<double, 3>&, bool) override
  {
  }
  void calculate_rt() const override {}
  const Array<double, 1> get_intensity() const override
  {
    Array<double, 1> r(2);
    r = 1.5, 2.5;
    return r;
  }
  void copy_jacobians(Array<double, 3>& jac_atm,
                      Array<double, 2>& jac_surf_params,
                      Array<double, 1>& jac_surf_temp,
                      Array<double, 2>& jac_atm_temp) const override
  {
    jac_atm.resize(3, 2, 2);
    jac_atm = 1;
    jac_surf_params.resize(2, 2);
    jac_surf_params = 2;
    if(with_thermal_) {
      jac_surf_temp.resize(2);
      jac_surf_temp = 3;
      jac_atm_temp.resize(4, 2);
      jac_atm_temp = 4;
    } else {
      jac_surf_temp.resize(0);
      jac_atm_temp.resize(0, 0);
    }
  }
  double sza_{-1}, azm_{-1}, zen_{-1};
private:
  bool with_thermal_;
};
}

BOOST_FIXTURE_TEST_SUITE(spurr_rt_driver, LambertianConfigurationFixture)

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(default_multi_view)
{
  OneGeometryDriver d;
  BOOST_CHECK_EQUAL(d.number_geometry(), 1);
  BOOST_CHECK_EQUAL(d.number_scattering_matrix_elements(), 1);
  // Not set up for a surface type, which is not the type of a ground that has none
  // Origin: FD7, DR28
  BOOST_CHECK(d.surface_type() == SpurrBrdfType::NOT_SET);
  static_assert(SpurrBrdfType::NOT_SET != SpurrBrdfType::UNKNOWN);
  // Nothing to do with the atmosphere by default
  d.notify_update(*config_atmosphere);
  Array<double, 1> sza(1), azm(1), zen(1);
  sza = 30.0;
  azm = 100.0;
  zen = 20.0;
  d.setup_multi_view_geometry(sza, azm, zen);
  BOOST_CHECK_EQUAL(d.sza_, 30.0);
  BOOST_CHECK_EQUAL(d.azm_, 100.0);
  BOOST_CHECK_EQUAL(d.zen_, 20.0);
  // One row per geometry
  Array<double, 2> i = d.get_multi_view_intensity();
  BOOST_CHECK_EQUAL(i.rows(), 1);
  BOOST_CHECK_EQUAL(i.cols(), 2);
  BOOST_CHECK_EQUAL(i(0, 0), 1.5);
  BOOST_CHECK_EQUAL(i(0, 1), 2.5);
  // A calculation without thermal emission: no thermal Jacobians
  Array<double, 4> ja;
  Array<double, 3> jsp, jat;
  Array<double, 2> jst;
  d.copy_multi_view_jacobians(ja, jsp, jst, jat);
  BOOST_CHECK(all(ja.shape() == TinyVector<int, 4>(1, 3, 2, 2)));
  BOOST_CHECK(all(ja == 1));
  BOOST_CHECK(all(jsp.shape() == TinyVector<int, 3>(1, 2, 2)));
  BOOST_CHECK(all(jsp == 2));
  BOOST_CHECK_EQUAL(jst.rows(), 1);
  BOOST_CHECK_EQUAL(jst.cols(), 0);
  BOOST_CHECK_EQUAL(jat.size(), 0);
  // And with it
  OneGeometryDriver dt(true);
  dt.copy_multi_view_jacobians(ja, jsp, jst, jat);
  BOOST_CHECK(all(jst.shape() == TinyVector<int, 2>(1, 2)));
  BOOST_CHECK(all(jst == 3));
  BOOST_CHECK(all(jat.shape() == TinyVector<int, 3>(1, 4, 2)));
  BOOST_CHECK(all(jat == 4));
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(default_multi_view_checks)
{
  OneGeometryDriver d;
  Array<double, 1> one(1), two(2);
  one = 30.0;
  two = 10.0, 20.0;
  CHECK_THROW_EXCEPTION_CONTAINS(d.setup_multi_view_geometry(one, one, two),
                                 "azm and zen need to be the same size");
  CHECK_THROW_EXCEPTION_CONTAINS(
      d.setup_multi_view_geometry(one, two, two),
      "This RT driver only computes one geometry per call");
  CHECK_THROW_EXCEPTION_CONTAINS(
      d.setup_multi_view_geometry(two, one, one),
      "This RT driver only computes one geometry per call");
  // Nothing was set up by the refused calls
  BOOST_CHECK_EQUAL(d.sza_, -1.0);
}

namespace {
// Layers with a phase function of Number_moment rows (all but the first
// three small), the inputs of one driver call
struct DriverInput {
  Array<double, 1> heights, od, ssa, surface;
  Array<double, 3> pf;
};
DriverInput driver_input(int Number_layer, int Number_moment)
{
  firstIndex i1;
  DriverInput r;
  r.heights.resize(Number_layer + 1);
  r.heights = 60.0 * (Number_layer - i1) / Number_layer;
  r.od.resize(Number_layer);
  r.od = 0.05 * (1 + i1);
  r.ssa.resize(Number_layer);
  r.ssa = 0.9;
  r.pf.resize(Number_moment, Number_layer, 1);
  r.pf = 0;
  for(int m = 0; m < Number_moment; ++m)
    r.pf(m, Range::all(), 0) = (2 * m + 1) * std::pow(0.6, m);
  r.surface.resize(1);
  r.surface = 0.2;
  return r;
}

Array<double, 1> driver_radiance(SpurrRtDriver& D, const DriverInput& I)
{
  return D
      .reflectance_calculate(I.heights, 40, 30, 20, SpurrBrdfType::LAMBERTIAN,
                             I.surface, I.od, I.ssa, I.pf)
      .copy();
}

std::vector<boost::shared_ptr<SpurrRtDriver>> make_drivers(int Number_layer)
{
  Array<double, 1> zen(1);
  zen = 20;
  return {boost::make_shared<LidortRtDriver>(
              4, 16, false, SpurrBrdfType::LAMBERTIAN, zen, false),
          boost::make_shared<VLidortRtDriver>(
              4, 16, false, SpurrBrdfType::LAMBERTIAN, zen, false, 3),
          boost::make_shared<FirstOrderDriver>(
              Number_layer, SpurrBrdfType::LAMBERTIAN, 4, 16),
          boost::make_shared<TwostreamRtDriver>(Number_layer,
                                                SpurrBrdfType::LAMBERTIAN)};
}
} // namespace

// Origin: review pass 1, R5 (bug 247)
BOOST_FIXTURE_TEST_CASE(moments_of_the_last_call, GlobalFixture)
{
  const DriverInput many = driver_input(4, 17);
  const DriverInput few = driver_input(4, 3);
  const auto fresh = make_drivers(4);
  const auto reused = make_drivers(4);
  for(std::size_t i = 0; i < fresh.size(); ++i)
    BOOST_TEST_CONTEXT("driver " << i)
    {
      const Array<double, 1> expect(driver_radiance(*fresh[i], few));
      driver_radiance(*reused[i], many);
      BOOST_CHECK_MATRIX_CLOSE_TOL(driver_radiance(*reused[i], few), expect,
                                   1e-12);
    }
}

// Origin: review pass 1, R12 (bug 249)
BOOST_FIXTURE_TEST_CASE(input_sizes, GlobalFixture)
{
  for(const auto& d : make_drivers(4)) {
    DriverInput short_od = driver_input(4, 17);
    short_od.od.resize(3);
    short_od.od = 0.1;
    CHECK_THROW_EXCEPTION_CONTAINS(
        driver_radiance(*d, short_od),
        "need one value for each of the 4 layers of the height grid");
    DriverInput not_finite = driver_input(4, 17);
    not_finite.ssa(2) = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROW_EXCEPTION_CONTAINS(driver_radiance(*d, not_finite),
                                   "of layer 2 is not finite");
    DriverInput no_moment = driver_input(4, 17);
    no_moment.pf.resize(0, 4, 1);
    CHECK_THROW_EXCEPTION_CONTAINS(driver_radiance(*d, no_moment),
                                   "The phase function needs at least");
    // A constant phase function with an optical depth that isn't
    const DriverInput in = driver_input(4, 17);
    const ArrayAd<double, 1> od(in.od, 2), ssa(in.ssa, 2);
    CHECK_THROW_EXCEPTION_CONTAINS(
        d->setup_linear_inputs(od, ssa, ArrayAd<double, 3>(in.pf), false),
        "need derivatives with respect to the same variables");
  }
}

BOOST_AUTO_TEST_SUITE_END()

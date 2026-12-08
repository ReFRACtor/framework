#include "level_1b.h"
#include "level_1b_info.h"
#include "level_1b_sample_coefficient.h"
#include "meteorology.h"
#include "log_interpolate.h"
#include "spectral_window.h"
#include "example_level_1b.h"
#include "example_level_1b_info.h"
#include "example_met_file.h"
#include "fp_time.h"
#include "serialize_all_instances.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

// A Meteorology with one array for each profile.
class TestMet : public Meteorology {
public:
  TestMet() : p(5), sh(5), tt(5)
  {
    p = 10000.0, 30000.0, 50000.0, 70000.0, 90000.0;
    sh = 0.0001, 0.0005, 0.002, 0.005, 0.008;
    tt = 220.0, 245.0, 265.0, 280.0, 290.0;
  }
  virtual ~TestMet() {}
  virtual Array<double, 1> pressure_levels() const { return p; }
  virtual Array<double, 1> specific_humidity() const { return sh; }
  virtual Array<double, 1> temperature() const { return tt; }
  virtual double surface_pressure() const { return 95000.0; }
  virtual double windspeed_u() const { return 3.0; }
  virtual double windspeed_v() const { return 4.0; }
  double pl(int i) const { return p(i); }
  double t(int i) const { return tt(i); }
  using Meteorology::specific_humidity;
  using Meteorology::temperature;
  using Meteorology::pressure_levels;
private:
  Array<double, 1> p, sh, tt;
};
}

BOOST_FIXTURE_TEST_SUITE(level_1b, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(level_1b_signal_and_print)
{
  boost::shared_ptr<Level1b> l = fixture_object<Level1b>(lamb, "level_1b");
  BOOST_CHECK_EQUAL(base_print<Level1b>(*l), "Level1b");
  DoubleWithUnit all = l->signal(0, std::vector<int>());
  REFRACTOR_CHECK_SNAPSHOT("signal_all", all.value);
  BOOST_CHECK_EQUAL(all.units.name(), l->radiance(0).units().name());
  std::vector<int> idx;
  idx.push_back(2);
  idx.push_back(5);
  idx.push_back(7);
  DoubleWithUnit some = l->signal(0, idx);
  REFRACTOR_CHECK_SNAPSHOT("signal_some", some.value);
  // Three samples: the mean of them
  Array<double, 1> d = l->radiance(0).data();
  BOOST_CHECK_CLOSE(some.value, (d(2) + d(5) + d(7)) / 3.0, 1e-10);
  boost::shared_ptr<ExampleLevel1b> e =
    fixture_find<ExampleLevel1b>(lamb, "ExampleLevel1b");
  BOOST_CHECK_EQUAL(base_print<Level1bSampleCoefficient>(*e),
                    "Level1bSampleCoefficient");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(level_1b_info)
{
  ExampleLevel1bInfo info(test_data_dir() + "in/common/l1b_example_data.h5");
  // Level1bInfo::print is private (bug 78), it can't be called
  boost::shared_ptr<Level1b> c =
    info.Level1bInfo::closest_obs(Time::parse_time("2014-09-09T15:30:25.645049Z"), 0);
  BOOST_REQUIRE(c);
  REFRACTOR_CHECK_SNAPSHOT("closest_latitude", c->latitude(0).value);
  REFRACTOR_CHECK_SNAPSHOT("closest_longitude", c->longitude(0).value);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(meteorology)
{
  // The interpolating overloads with a class that keeps one array;
  // ExampleMetFile, which makes a new one each call, is below.
  TestMet m;
  Array<double, 1> grid(4);
  grid = 80000.0, 60000.0, 45000.0, 20000.0;
  REFRACTOR_CHECK_SNAPSHOT("specific_humidity", m.Meteorology::specific_humidity(grid));
  REFRACTOR_CHECK_SNAPSHOT("vmr_h2o", m.Meteorology::vmr("H2O", grid));
  REFRACTOR_CHECK_SNAPSHOT("temperature", m.Meteorology::temperature(grid));
  CHECK_THROW_EXCEPTION_CONTAINS(m.Meteorology::vmr("XX", grid),
     "Can not return VMR species XX handling has not been defined.");
  // At a level the profile is the value there
  Array<double, 1> at(1);
  at = m.pl(3);
  BOOST_CHECK_CLOSE(m.Meteorology::temperature(at)(0), m.t(3), 1e-8);
  BOOST_CHECK_CLOSE(m.Meteorology::windspeed(), 5.0, 1e-10);
  // The windspeed of the example file
  ExampleMetFile f(test_data_dir() + "in/meteorology/example_met_data.h5",
                   "20091009203401");
  BOOST_CHECK_CLOSE(f.Meteorology::windspeed(),
                    sqrt(f.windspeed_u() * f.windspeed_u() +
                         f.windspeed_v() * f.windspeed_v()), 1e-10);
  REFRACTOR_CHECK_SNAPSHOT("example_windspeed", f.Meteorology::windspeed());
  // Origin: plan FT9 step 4f, bug list row 160: ExampleMetFile returns
  // a new array from each pressure_levels() call; interpolating took
  // begin() and end() from two of them and aborted in Debug.
  Array<double, 1> plev = f.pressure_levels();
  Array<double, 1> tprof = f.temperature();
  LogLogInterpolate<double, double> texpect(plev.begin(), plev.end(), tprof.begin());
  Array<double, 1> tgrid = f.Meteorology::temperature(grid);
  BOOST_REQUIRE_EQUAL(tgrid.rows(), grid.rows());
  for(int i = 0; i < grid.rows(); ++i)
    BOOST_CHECK_CLOSE(tgrid(i), texpect(grid(i)), 1e-10);
  BOOST_CHECK_EQUAL(f.Meteorology::specific_humidity(grid).rows(), grid.rows());
  BOOST_CHECK_EQUAL(f.Meteorology::vmr("H2O", grid).rows(), grid.rows());
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(spectral_window_apply)
{
  // The window of the fixture is in sample indexes, (90, 925) for the
  // first spectrometer
  boost::shared_ptr<SpectralWindow> w =
    fixture_find<SpectralWindow>(lamb, "SpectralWindowRange");
  BOOST_CHECK_EQUAL(base_print<SpectralWindow>(*w), "SpectralWindow");
  const int n = 1000;
  Array<double, 1> wl(n), unc(n);
  Array<int, 1> si(n);
  ArrayAd<double, 1> r(n, 2);
  for(int i = 0; i < n; ++i) {
    wl(i) = 0.76 + 1e-5 * i;
    si(i) = i + 1;
    unc(i) = 0.01 * (1 + i % 5);
    r(i) = AutoDerivative<double>(1.0 + i, 0, 2);
  }
  // With uncertainty and sample indexes
  Spectrum s(SpectralDomain(wl, si, units::micron),
             SpectralRange(r, units::dimensionless, unc));
  Spectrum a = w->SpectralWindow::apply(s, 0);
  BOOST_CHECK_EQUAL(a.spectral_domain().data().rows(), 836);
  BOOST_CHECK_EQUAL(a.spectral_domain().sample_index().rows(), 836);
  BOOST_CHECK_EQUAL(a.spectral_range().uncertainty().rows(), 836);
  BOOST_CHECK_EQUAL(a.spectral_range().data_ad().number_variable(), 2);
  BOOST_CHECK_EQUAL(a.spectral_domain().sample_index()(0), 90);
  REFRACTOR_CHECK_SNAPSHOT("apply_domain", a.spectral_domain().data());
  REFRACTOR_CHECK_SNAPSHOT("apply_range", a.spectral_range().data());
  REFRACTOR_CHECK_SNAPSHOT("apply_uncertainty", a.spectral_range().uncertainty());
  REFRACTOR_CHECK_SNAPSHOT("apply_jacobian", a.spectral_range().data_ad().jacobian());
  // Sample indexes but no uncertainty
  Spectrum s2(SpectralDomain(wl, si, units::micron),
              SpectralRange(r, units::dimensionless));
  Spectrum b = w->SpectralWindow::apply(s2, 0);
  BOOST_CHECK_EQUAL(b.spectral_domain().data().rows(), 836);
  BOOST_CHECK_EQUAL(b.spectral_range().uncertainty().rows(), 0);
  // No sample indexes: nothing is inside a window in sample indexes
  Spectrum s3(SpectralDomain(wl, units::micron),
              SpectralRange(r, units::dimensionless));
  Spectrum c = w->SpectralWindow::apply(s3, 0);
  BOOST_CHECK_EQUAL(c.spectral_domain().data().rows(), 0);
  BOOST_CHECK_EQUAL(c.spectral_domain().sample_index().rows(), 0);
}

BOOST_AUTO_TEST_SUITE_END()

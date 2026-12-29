#include <boost/make_shared.hpp>

#include "unit_test_support.h"
#include "hdf_file.h"
#include "example_met_file.h"
#include "meteorology.h"
#include "fe_disable_exception.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(example_met_file, GlobalFixture)

BOOST_AUTO_TEST_CASE(load_file)
{
  boost::shared_ptr<HdfFile> h_file = boost::make_shared<HdfFile>(
      test_data_dir() + "in/meteorology/example_met_data.h5");
  ExampleMetFile met_file(h_file, "20091009203401");

  blitz::Array<double, 1> pressure_levels_read = h_file->read_field<double, 2>(
      "/Meteorology/pressure_levels")(0, Range::all());
  BOOST_CHECK_MATRIX_CLOSE_TOL(met_file.pressure_levels(), pressure_levels_read,
                               1e-12);

  blitz::Array<double, 1> specific_humidity_read =
      h_file->read_field<double, 2>("/Meteorology/specific_humidity")(
          0, Range::all());
  BOOST_CHECK_MATRIX_CLOSE_TOL(met_file.specific_humidity(),
                               specific_humidity_read, 1e-12);

  blitz::Array<double, 1> temperature_read = h_file->read_field<double, 2>(
      "/Meteorology/temperature")(0, Range::all());
  BOOST_CHECK_MATRIX_CLOSE_TOL(met_file.temperature(), temperature_read, 1e-12);

  double surface_pressure_read =
      h_file->read_field<double, 1>("/Meteorology/surface_pressure")(0);
  BOOST_CHECK_CLOSE(met_file.surface_pressure(), surface_pressure_read, 1e-12);

  double windspeed_u_read =
      h_file->read_field<double, 1>("/Meteorology/windspeed_u")(0);
  BOOST_CHECK_CLOSE(met_file.windspeed_u(), windspeed_u_read, 1e-12);

  double windspeed_v_read =
      h_file->read_field<double, 1>("/Meteorology/windspeed_v")(0);
  BOOST_CHECK_CLOSE(met_file.windspeed_v(), windspeed_v_read, 1e-12);
}

namespace {
// Four levels, with the profile given
class ProfileMet : public Meteorology {
public:
  explicit ProfileMet(const Array<double, 1>& P) : p(P) {}
  using Meteorology::specific_humidity;
  using Meteorology::temperature;
  Array<double, 1> pressure_levels() const override
  {
    Array<double, 1> r(4);
    r = 100, 1000, 10000, 100000;
    return r;
  }
  Array<double, 1> specific_humidity() const override { return p; }
  Array<double, 1> temperature() const override { return p; }
  double surface_pressure() const override { return 100000; }
  double windspeed_u() const override { return 0; }
  double windspeed_v() const override { return 0; }

private:
  Array<double, 1> p;
};
}

// Origin: review pass 1, A11
BOOST_AUTO_TEST_CASE(profile_with_zero)
{
  Array<double, 1> q(4), pres(1);
  q = 1e-6, 0, 1e-3, 1e-2;
  ProfileMet met(q);
  // The logarithm of 0 is a division by zero
  const FeDisableException disable_fp;
  // Not next to the zero, still good
  pres = 31622.776601683792;
  BOOST_CHECK_CLOSE(met.specific_humidity(pres)(0), 3.1622776601683792e-3,
                    1e-8);
  // Was NaN
  pres = 5000;
  CHECK_THROW_EXCEPTION_CONTAINS(met.specific_humidity(pres),
                                 "level 1 (1000 Pa) is 0");
}

// Origin: review pass 1, A11
BOOST_AUTO_TEST_CASE(profile_of_wrong_size)
{
  Array<double, 1> t(3), pres(1);
  t = 200, 250, 280;
  pres = 50000;
  CHECK_THROW_EXCEPTION_CONTAINS(
      ProfileMet(t).temperature(pres),
      "the profile has 3 values, but there are 4 pressure levels");
}

BOOST_AUTO_TEST_SUITE_END()

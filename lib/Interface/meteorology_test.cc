#include "meteorology.h"
#include "log_interpolate.h"
#include "example_met_file.h"
#include "unit_test_support.h"
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(meteorology, GlobalFixture)

BOOST_AUTO_TEST_CASE(interpolate_to_grid)
{
  Array<double, 1> grid(4);
  grid = 80000.0, 60000.0, 45000.0, 20000.0;
  ExampleMetFile f(test_data_dir() + "in/meteorology/example_met_data.h5",
                   "20091009203401");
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

BOOST_AUTO_TEST_SUITE_END()

#include "absorber_vmr_met.h"
#include "met_data_fixture.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(absorber_vmr_met, MetDataFixture)

BOOST_AUTO_TEST_CASE(basic)
{
    AbsorberVmrMet avmr(met_data, pressure, 1.0, "H2O");
    AbsorberVmrMet avmr2(met_data, pressure_reverse, 1.0, "H2O");
    Array<double, 1> grid_expect(19);
    grid_expect = 6.52839575e-06, 4.74787247e-06, 4.92904187e-06, 7.15214080e-06, 3.08558918e-05, 
        7.61965519e-05, 1.16499294e-04, 1.36102208e-04, 1.84245383e-04, 2.64503160e-04, 3.69431451e-04,
        4.66057518e-04, 5.48717085e-04, 5.73098800e-04, 6.15544205e-04, 7.41377218e-04, 
        9.09569234e-04, 1.30658765e-03, 1.46738835e-03;
    for(int i = 0; i < grid_expect.rows(); ++i) {
        BOOST_CHECK_CLOSE(avmr.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(), grid_expect(i), 1e-3);
        BOOST_CHECK_CLOSE(avmr2.volume_mixing_ratio(pressure->pressure_grid()(i).value).value(), grid_expect(i), 1e-3);
    }
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(specific_humidity)
{
    AbsorberVmrMet avmr(met_data, pressure, 1.0, "H2O");
    BOOST_CHECK_MATRIX_CLOSE(avmr.specific_humidity(),
                             met_data->specific_humidity());
    REFRACTOR_CHECK_SNAPSHOT("specific_humidity", avmr.specific_humidity());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(error_checks)
{
    CHECK_THROW_EXCEPTION_CONTAINS(AbsorberVmrMet(met_data, pressure, 1.0, "CO2"),
                                   "Only H2O and O3 is supported by AbsorberVmrMet");
    // The name is case insensitive
    AbsorberVmrMet o3(met_data, pressure, 1.0, "o3");
}

BOOST_AUTO_TEST_SUITE_END()

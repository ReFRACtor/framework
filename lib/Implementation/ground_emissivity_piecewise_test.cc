#include "ground_emissivity_piecewise.h"
#include "unit_test_support.h"
#include "state_vector.h"
#include "state_mapping_at_indexes.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ground_emissivity_piecewise, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
    IfstreamCs emiss_input(test_data_dir() + "in/emissivity/piecewise_emissivity");
    Array<double, 2> emiss_data;
    emiss_input >> emiss_data;

    ArrayWithUnit<double, 1> grid(emiss_data(Range::all(), 0), units::inv_cm);
    Array<double, 1> values(emiss_data(Range::all(), 1));

    auto emiss = GroundEmissivityPiecewise(grid, values);

    // Test mid point between each pair of wavenumbers
    for (int tst_idx = 0; tst_idx < values.rows() - 1; tst_idx++) {
        double wn1 = emiss_data(tst_idx, 0);
        double wn2 = emiss_data(tst_idx+1, 0);

        double tst_wn = (wn1 + wn2) / 2;
        double expt_value = (values(tst_idx) * (wn2 - tst_wn) + values(tst_idx+1) * (tst_wn - wn1)) / (wn2 - wn1);

        BOOST_CHECK_CLOSE(expt_value, emiss.value_at_point(DoubleWithUnit(tst_wn, units::inv_cm)).value(), 1e-10);
    }
}

// Origin: F0 step 9a, bug 192 (GroundPiecewise, shared with
// GroundLambertianPiecewise): the interpolation uses every spectral
// point when the mapping retrieves fewer values than there are points.
BOOST_AUTO_TEST_CASE(mapping_changes_size)
{
    Array<double, 1> wn(3), v(3);
    wn = 1000, 1100, 1200;
    v = 0.9, 0.8, 0.6;
    Array<bool, 1> flag(3);
    flag = false, true, true;
    GroundEmissivityPiecewise g(ArrayWithUnit<double, 1>(wn, units::inv_cm), v,
                                boost::make_shared<StateMappingAtIndexes>(flag));
    BOOST_CHECK_EQUAL(g.coefficient().rows(), 2);
    BOOST_CHECK_CLOSE(g.value_at_point(DoubleWithUnit(1050, units::inv_cm)).value(), 0.85, 1e-10);
    BOOST_CHECK_CLOSE(g.value_at_point(DoubleWithUnit(1150, units::inv_cm)).value(), 0.7, 1e-10);
}

// Origin: bug 81. The load() that rebuilds the interpolation never ran, so
// surface_parameter of an object read back aborted on a null pointer.
BOOST_AUTO_TEST_CASE(surface_parameter_after_round_trip)
{
    if(!have_serialize_supported())
        return;
    Array<double, 1> wn(3), v(3);
    wn = 1000, 1100, 1200;
    v = 0.1, 0.2, 0.4;
    boost::shared_ptr<GroundEmissivityPiecewise> g(new GroundEmissivityPiecewise(ArrayWithUnit<double, 1>(wn, units::inv_cm), v));
    boost::shared_ptr<GroundEmissivityPiecewise> gr =
        serialize_read_string<GroundEmissivityPiecewise>(serialize_write_string(g));
    BOOST_CHECK_MATRIX_CLOSE(gr->surface_parameter(1150, 0).value(),
                             g->surface_parameter(1150, 0).value());
}

BOOST_AUTO_TEST_SUITE_END()

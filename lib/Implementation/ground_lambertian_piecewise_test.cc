#include "ground_lambertian_piecewise.h"
#include "unit_test_support.h"
#include "state_vector.h"
#include "state_mapping_at_indexes.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ground_lambertian_piecewise, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
    IfstreamCs lamb_input(test_data_dir() + "in/lambertian/piecewise_lambertian");
    Array<double, 2> lamb_data;
    lamb_input >> lamb_data;

    ArrayWithUnit<double, 1> grid(lamb_data(Range::all(), 0), units::inv_cm);
    Array<double, 1> values(lamb_data(Range::all(), 1));

    auto emiss = GroundLambertianPiecewise(grid, values);

    // Test mid point between each pair of wavenumbers
    for (int tst_idx = 0; tst_idx < values.rows() - 1; tst_idx++) {
        double wn1 = lamb_data(tst_idx, 0);
        double wn2 = lamb_data(tst_idx+1, 0);

        double tst_wn = (wn1 + wn2) / 2;
        double expt_value = (values(tst_idx) * (wn2 - tst_wn) + values(tst_idx+1) * (tst_wn - wn1)) / (wn2 - wn1);

        BOOST_CHECK_CLOSE(expt_value, emiss.value_at_point(DoubleWithUnit(tst_wn, units::inv_cm)).value(), 1e-10);
    }
}

// Origin: F0 step 9a, bug 192. GroundPiecewise paired the spectral
// points with the mapped values over the retrieval size, so with a
// mapping that retrieves fewer values than there are points the last
// points were left out of the interpolation. A mapping that gives the
// wrong number of values is refused.
BOOST_AUTO_TEST_CASE(mapping_changes_size)
{
    Array<double, 1> wn(3), v(3);
    wn = 1000, 1100, 1200;
    v = 0.1, 0.2, 0.4;
    Array<bool, 1> flag(3);
    flag = true, false, true;
    GroundLambertianPiecewise g(ArrayWithUnit<double, 1>(wn, units::inv_cm), v,
                                boost::make_shared<StateMappingAtIndexes>(flag));
    BOOST_CHECK_EQUAL(g.coefficient().rows(), 2);
    BOOST_CHECK_CLOSE(g.value_at_point(DoubleWithUnit(1150, units::inv_cm)).value(), 0.3, 1e-10);
    BOOST_CHECK_CLOSE(g.value_at_point(DoubleWithUnit(1200, units::inv_cm)).value(), 0.4, 1e-10);
    StateVector sv;
    sv.add_observer(g);
    Array<double, 1> x(2);
    x = 0.3, 0.8;
    sv.update_state(x);
    BOOST_CHECK_CLOSE(g.value_at_point(DoubleWithUnit(1150, units::inv_cm)).value(), 0.5, 1e-10);
    // d value / d x at 1150 is 0 for the first retrieved value, 1/2 for
    // the second (the point at 1100 isn't retrieved)
    AutoDerivative<double> a = g.value_at_point(DoubleWithUnit(1150, units::inv_cm));
    BOOST_CHECK_SMALL(a.gradient()(0), 1e-15);
    BOOST_CHECK_CLOSE(a.gradient()(1), 0.5, 1e-10);
    // Two points and three values
    Array<double, 1> wn2(2);
    wn2 = 1000, 1100;
    BOOST_CHECK_THROW(GroundLambertianPiecewise(ArrayWithUnit<double, 1>(wn2, units::inv_cm), v),
                      Exception);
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
    boost::shared_ptr<GroundLambertianPiecewise> g(new GroundLambertianPiecewise(ArrayWithUnit<double, 1>(wn, units::inv_cm), v));
    boost::shared_ptr<GroundLambertianPiecewise> gr =
        serialize_read_string<GroundLambertianPiecewise>(serialize_write_string(g));
    BOOST_CHECK_MATRIX_CLOSE(gr->surface_parameter(1150, 0).value(),
                             g->surface_parameter(1150, 0).value());
}

BOOST_AUTO_TEST_SUITE_END()

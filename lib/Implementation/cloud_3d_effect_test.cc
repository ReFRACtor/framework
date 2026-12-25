#include "cloud_3d_effect.h"
#include "state_mapping_log.h"
#include "state_vector.h"
#include "snapshot_test_support.h"
#include "unit_test_support.h"
#include "global_fixture.h"
#include <sstream>

#include "forward_model_spectral_grid.h"

using namespace FullPhysics;
using namespace blitz;

class Cloud3dFixture : public GlobalFixture {
public:
    Cloud3dFixture()
    {
        initial_offset = 0.2;;
        initial_slope = 0.0002;
        band_name = "TEST";

        cloud_3d.reset(new Cloud3dEffect(initial_offset, initial_slope, band_name));
    }
    virtual ~Cloud3dFixture() = default;

    double initial_offset;
    double initial_slope;
    std::string band_name;
 
    boost::shared_ptr<Cloud3dEffect> cloud_3d;
};

BOOST_FIXTURE_TEST_SUITE(cloud_3d_effect, Cloud3dFixture)

BOOST_AUTO_TEST_CASE(init)
{
    BOOST_CHECK_CLOSE(initial_offset, cloud_3d->offset().value(), 1e-10);
    BOOST_CHECK_CLOSE(initial_slope, cloud_3d->slope().value(), 1e-10);
}

BOOST_AUTO_TEST_CASE(apply)
{
    Array<double, 1> inp_vals(10);
    firstIndex i1;
    inp_vals = i1;

    Array<double, 1> expt_vals(inp_vals.shape());
    expt_vals = inp_vals(i1) * (1 + initial_offset + initial_slope * inp_vals(i1));

    Spectrum spec(SpectralDomain(inp_vals, units::inv_cm), SpectralRange(inp_vals, units::dimensionless));

    ForwardModelSpectralGrid ignored;
    cloud_3d->apply_effect(spec, ignored);

    BOOST_CHECK_MATRIX_CLOSE(expt_vals, spec.spectral_range().data());
}

// Origin: F0 step 9, bug 122 (a sibling): offset() and slope() returned
// the retrieval view (apply_effect used the mapped one): with
// StateMappingLog, log(offset) and log(slope).
BOOST_AUTO_TEST_CASE(log_mapping)
{
    Cloud3dEffect c(initial_offset, initial_slope, band_name,
                    boost::make_shared<StateMappingLog>());
    BOOST_CHECK_CLOSE(c.offset().value(), initial_offset, 1e-10);
    BOOST_CHECK_CLOSE(c.slope().value(), initial_slope, 1e-10);
    BOOST_CHECK_CLOSE(c.coefficient().value()(0), log(initial_offset), 1e-10);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(names)
{
    BOOST_CHECK(check_snapshot("sub_state_identifier", cloud_3d->sub_state_identifier()));
    BOOST_CHECK(check_snapshot("name", cloud_3d->name()));
    // Cloud3dEffect::print(Os) hides SpectrumEffect::print(Os, bool)
    // rather than overriding it (known, F0 step 9), so call it by name
    std::ostringstream os;
    cloud_3d->Cloud3dEffect::print(os);
    BOOST_CHECK_EQUAL(os.str(), "Cloud3dEffect\n");
}

// Origin: the review of maintain_1.12 (V13), bug 228: with the effect in a
// state vector, a spectrum that has no Jacobian yet threw "Size of gradient
// in AutoDerivative doesn't match". It gets the coefficients' Jacobian.
BOOST_AUTO_TEST_CASE(spectrum_without_jacobian)
{
    Array<double, 1> vals(4);
    vals = 1, 2, 3, 4;
    StateVector sv;
    sv.add_observer(*cloud_3d);
    Array<double, 1> x(2);
    x = initial_offset, initial_slope;
    sv.update_state(x);

    Spectrum spec(SpectralDomain(vals.copy(), units::inv_cm), SpectralRange(vals.copy(), units::dimensionless));
    ForwardModelSpectralGrid ignored;
    cloud_3d->apply_effect(spec, ignored);

    // r (1 + offset + slope r): the derivatives are r and r^2
    Array<double, 1> expt_vals(4);
    expt_vals = vals * (1 + initial_offset + initial_slope * vals);
    Array<double, 2> expt_jac(4, 2);
    expt_jac(Range::all(), 0) = vals;
    expt_jac(Range::all(), 1) = vals * vals;
    BOOST_CHECK_MATRIX_CLOSE(expt_vals, spec.spectral_range().data());
    BOOST_REQUIRE_EQUAL(spec.spectral_range().data_ad().number_variable(), 2);
    BOOST_CHECK_MATRIX_CLOSE(expt_jac, spec.spectral_range().data_ad().jacobian());
}

BOOST_AUTO_TEST_SUITE_END()

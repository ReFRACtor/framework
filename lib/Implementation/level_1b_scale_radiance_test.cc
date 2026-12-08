#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "level_1b_scale_radiance.h"
#include "fp_exception.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(level_1b_scale_radiance, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(basic)
{
    Array<double, 1> scaling(3);
    scaling = 0.1, 0.2, 0.3;
    Level1bScaleRadiance scaled_l1b(config_level_1b, scaling);
    for (int spec_idx = 0; spec_idx < scaling.rows(); spec_idx++) {
        SpectralRange orig_rad = config_level_1b->radiance(spec_idx);
        SpectralRange scale_rad = scaled_l1b.radiance(spec_idx);

        Array<double, 1> scale_check(orig_rad.data() * scaling(spec_idx));
        BOOST_CHECK_MATRIX_CLOSE(scale_rad.data(), scale_check);
        BOOST_CHECK_EQUAL(scale_rad.units().name(), orig_rad.units().name());
        BOOST_CHECK_MATRIX_CLOSE(scale_rad.uncertainty(), orig_rad.uncertainty());
    }
}

// Origin: plan FT4, triage D4. Everything but the radiance is passed
// through unchanged; a band past the scaling array is refused.
BOOST_AUTO_TEST_CASE(pass_through)
{
    Array<double, 1> scaling(2);
    scaling = 2.0, 3.0;
    Level1bScaleRadiance s(config_level_1b, scaling);
    const Level1b& l = *config_level_1b;
    BOOST_CHECK_EQUAL(s.number_spectrometer(), l.number_spectrometer());
    for(int i = 0; i < l.number_spectrometer(); ++i) {
        BOOST_CHECK_EQUAL(s.latitude(i).value, l.latitude(i).value);
        BOOST_CHECK_EQUAL(s.longitude(i).value, l.longitude(i).value);
        BOOST_CHECK_EQUAL(s.sounding_zenith(i).value, l.sounding_zenith(i).value);
        BOOST_CHECK_EQUAL(s.sounding_azimuth(i).value, l.sounding_azimuth(i).value);
        BOOST_CHECK_EQUAL(s.solar_zenith(i).value, l.solar_zenith(i).value);
        BOOST_CHECK_EQUAL(s.solar_azimuth(i).value, l.solar_azimuth(i).value);
        BOOST_CHECK_EQUAL(s.altitude(i).value, l.altitude(i).value);
        BOOST_CHECK_EQUAL(s.relative_velocity(i).value, l.relative_velocity(i).value);
        BOOST_CHECK_EQUAL(s.time(i).unix_time(), l.time(i).unix_time());
        BOOST_CHECK_MATRIX_CLOSE(s.stokes_coefficient(i), l.stokes_coefficient(i));
        BOOST_CHECK_MATRIX_CLOSE(s.sample_grid(i).data(), l.sample_grid(i).data());
    }
    BOOST_CHECK_MATRIX_CLOSE(s.radiance(1).data(),
                             (Array<double, 1>(l.radiance(1).data() * 3.0)));
    // Three bands, two scale factors
    BOOST_CHECK_THROW(s.radiance(2), Exception);
    BOOST_CHECK_THROW(s.radiance(-1), Exception);
    std::ostringstream os;
    os << s;
    BOOST_CHECK_EQUAL(os.str(), "Level1bScaleRadiance");
}

BOOST_AUTO_TEST_SUITE_END()

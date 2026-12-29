#include "float_with_unit.h"
#include "spectral_domain.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(scalar_with_unit, GlobalFixture)

// Origin: review pass 1 of 2026-12, design_families B6: the .cc wasn't built,
// so this didn't link
BOOST_AUTO_TEST_CASE(convert_wave_of_a_sample_index)
{
  Array<double, 1> wn(3);
  wn = 1000, 2000, 4000;
  SpectralDomain grid(wn, units::inv_cm);
  FloatWithUnit second(2.0f, units::sample_index);
  BOOST_CHECK_CLOSE(second.convert_wave(units::inv_cm, grid).value, 2000.0f,
                    1e-4);
  BOOST_CHECK_CLOSE(second.convert_wave(units::micron, grid).value, 5.0f, 1e-4);
  BOOST_CHECK_THROW(FloatWithUnit(4.0f, units::sample_index)
                        .convert_wave(units::inv_cm, grid),
                    Exception);
  ScalarWithUnit<double> w(5.0, units::micron);
  BOOST_CHECK_CLOSE(w.convert_wave(units::inv_cm, grid).value, 2000.0, 1e-10);
}

// Origin: review pass 1 of 2026-12, S28: the value was left unset
BOOST_AUTO_TEST_CASE(default_value)
{
  BOOST_CHECK_EQUAL(FloatWithUnit().value, 0.0f);
}

// Origin: review pass 1 of 2026-12 (bug 318): min and max of float values
// didn't compile
BOOST_AUTO_TEST_CASE(min_max)
{
  FloatWithUnit a(2.0f, units::m), b(150.0f, units::cm);
  BOOST_CHECK_CLOSE(std::min(a, b).value, 1.5f, 1e-4);
  BOOST_CHECK_CLOSE(std::max(a, b).value, 2.0f, 1e-4);
  BOOST_CHECK_EQUAL(std::min(a, b).units.name(), units::m.name());
}

BOOST_AUTO_TEST_SUITE_END()

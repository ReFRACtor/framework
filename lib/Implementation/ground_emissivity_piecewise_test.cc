#include "ground_emissivity_piecewise.h"
#include "unit_test_support.h"
#include <sstream>
#include "state_vector.h"
#include "state_mapping_at_indexes.h"
#include <clocale>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ground_emissivity_piecewise, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  IfstreamCs emiss_input(test_data_dir() +
                         "in/emissivity/piecewise_emissivity");
  Array<double, 2> emiss_data;
  emiss_input >> emiss_data;

  ArrayWithUnit<double, 1> grid(emiss_data(Range::all(), 0), units::inv_cm);
  Array<double, 1> values(emiss_data(Range::all(), 1));

  auto emiss = GroundEmissivityPiecewise(grid, values);

  // Test mid point between each pair of wavenumbers
  for(int tst_idx = 0; tst_idx < values.rows() - 1; tst_idx++) {
    double wn1 = emiss_data(tst_idx, 0);
    double wn2 = emiss_data(tst_idx + 1, 0);

    double tst_wn = (wn1 + wn2) / 2;
    double expt_value = (values(tst_idx) * (wn2 - tst_wn) +
                         values(tst_idx + 1) * (tst_wn - wn1)) /
                        (wn2 - wn1);

    BOOST_CHECK_CLOSE(
        expt_value,
        emiss.value_at_point(DoubleWithUnit(tst_wn, units::inv_cm)).value(),
        1e-10);
  }
}

// Origin: plan FT4, triage A13. The BRDF type, the identifier, the
// state vector names (one per grid point, with its wavenumber), and the
// value after a state vector update.
BOOST_AUTO_TEST_CASE(names_and_update)
{
  Array<double, 1> wn(3), v(3);
  wn = 1000, 1100, 1200;
  v = 0.1, 0.2, 0.4;
  GroundEmissivityPiecewise g(ArrayWithUnit<double, 1>(wn, units::inv_cm), v);
  BOOST_CHECK(g.spurr_brdf_type() == SpurrBrdfType::EMISSIVITY);
  BOOST_CHECK_EQUAL(g.sub_state_identifier(), "ground/emissivity_piecewise");
  StateVector sv;
  sv.add_observer(g);
  Array<double, 1> x(3);
  x = 0.3, 0.5, 0.7;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(sv.state_vector_name()(0),
                    "Ground Emissivity Piecewise at 1000 cm^-1");
  BOOST_CHECK_EQUAL(sv.state_vector_name()(2),
                    "Ground Emissivity Piecewise at 1200 cm^-1");
  BOOST_CHECK_CLOSE(
      g.value_at_point(DoubleWithUnit(1050, units::inv_cm)).value(), 0.4,
      1e-10);
  BOOST_CHECK_CLOSE(
      g.value_at_point(DoubleWithUnit(1200, units::inv_cm)).value(), 0.7,
      1e-10);
  // d value / d x at the midpoint of the first interval is 1/2, 1/2, 0
  AutoDerivative<double> a =
      g.value_at_point(DoubleWithUnit(1050, units::inv_cm));
  BOOST_CHECK_CLOSE(a.gradient()(0), 0.5, 1e-10);
  BOOST_CHECK_CLOSE(a.gradient()(1), 0.5, 1e-10);
  BOOST_CHECK_SMALL(a.gradient()(2), 1e-15);
  std::ostringstream os;
  os << g;
  BOOST_CHECK(!os.str().empty());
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
  BOOST_CHECK_CLOSE(
      g.value_at_point(DoubleWithUnit(1050, units::inv_cm)).value(), 0.85,
      1e-10);
  BOOST_CHECK_CLOSE(
      g.value_at_point(DoubleWithUnit(1150, units::inv_cm)).value(), 0.7,
      1e-10);
}

// Origin: review pass 1, A23
BOOST_AUTO_TEST_CASE(state_vector_name_other_locale)
{
  Array<double, 1> x(3), v(3);
  x = 1000, 12345.5, 13000.25;
  v = 0.5;
  GroundEmissivityPiecewise g(ArrayWithUnit<double, 1>(x, units::inv_cm), v);
  const std::string old = std::setlocale(LC_NUMERIC, nullptr);
  REFRACTOR_SKIP_UNLESS(std::setlocale(LC_NUMERIC, "de_DE.UTF-8") != nullptr,
                        "the locale de_DE.UTF-8 is not installed");
  std::string n0 = g.state_vector_name_i(0), n1 = g.state_vector_name_i(1),
              n2 = g.state_vector_name_i(2);
  std::setlocale(LC_NUMERIC, old.c_str());
  const std::string& u = units::inv_cm.name();
  BOOST_CHECK_EQUAL(n0, "Ground Emissivity Piecewise at 1000 " + u);
  BOOST_CHECK_EQUAL(n1, "Ground Emissivity Piecewise at 12345.5 " + u);
  BOOST_CHECK_EQUAL(n2, "Ground Emissivity Piecewise at 13000.25 " + u);
}

// Origin: bug hunt round 1, bug list row 332
BOOST_AUTO_TEST_CASE(bad_index)
{
  // Python can call these with any index
  Array<double, 1> grid(2), values(2);
  grid = 900, 1000;
  values = 0.1, 0.2;
  auto g = boost::make_shared<GroundEmissivityPiecewise>(
      ArrayWithUnit<double, 1>(grid, units::inv_cm), values);
  for(int i : {-1, 2})
    CHECK_THROW_EXCEPTION_CONTAINS(g->state_vector_name_i(i),
                                   "Value:           " + std::to_string(i));
}

BOOST_AUTO_TEST_SUITE_END()

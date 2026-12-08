#include "ground.h"
#include "ground_imp_base.h"
#include "ground_piecewise.h"
#include "ground_lambertian_piecewise.h"
#include "serialize_all_instances.h"
#include "state_vector.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

boost::shared_ptr<GroundLambertianPiecewise> piecewise()
{
  Array<double, 1> v(3);
  v = 0.1, 0.2, 0.3;
  ArrayWithUnit<double, 1> p;
  p.value.resize(3);
  p.value = 12900, 13000, 13100;
  p.units = units::inv_cm;
  return boost::make_shared<GroundLambertianPiecewise>(p, v);
}
}

BOOST_FIXTURE_TEST_SUITE(ground, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(ground_defaults)
{
  boost::shared_ptr<Ground> g = fixture_find<Ground>(lamb, "GroundLambertian");
  BOOST_CHECK_EQUAL(base_print<Ground>(*g), "Ground");
  check_add_remove_observer<Ground>(*g);
  // The default of the base class, not the override
  BOOST_CHECK_EQUAL(static_cast<int>(g->Ground::spurr_brdf_type()),
                    static_cast<int>(SpurrBrdfType::UNKNOWN));
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(ground_imp_base_and_piecewise)
{
  boost::shared_ptr<GroundLambertianPiecewise> g = piecewise();
  BOOST_CHECK_EQUAL(base_print<GroundImpBase>(*g), "GroundImpBase");
  BOOST_CHECK_EQUAL(base_print<GroundPiecewise>(*g), "GroundPiecewise");
  const ArrayWithUnit<double, 1>& sp = g->GroundPiecewise::spectral_points();
  Array<double, 1> expect(3);
  expect = 12900, 13000, 13100;
  BOOST_CHECK_MATRIX_CLOSE_TOL(sp.value, expect, 1e-12);
  BOOST_CHECK_EQUAL(sp.units.name(), units::inv_cm.name());
  StateVector sv;
  boost::shared_ptr<GroundLambertianPiecewise> other = piecewise();
  sv.add_observer(*other);
  sv.add_observer(*g);
  Array<double, 1> x(6);
  x = 0.1, 0.2, 0.3, 0.4, 0.5, 0.6;
  sv.update_state(x);
  Array<bool, 1> used = g->state_used();
  Array<bool, 1> used2 = other->state_used();
  BOOST_CHECK_EQUAL(used.rows(), 6);
  BOOST_CHECK_EQUAL(sum(where(used, 1, 0)), 3);
  BOOST_CHECK_EQUAL(sum(where(used2, 1, 0)), 3);
  BOOST_CHECK_EQUAL(sum(where(used && used2, 1, 0)), 0);
}

BOOST_AUTO_TEST_SUITE_END()

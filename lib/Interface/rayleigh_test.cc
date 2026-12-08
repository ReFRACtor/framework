// The defaults of the atmosphere component interfaces that have no
// test of their own, called through a configuration fixture object.
#include "rayleigh.h"
#include "rayleigh_imp_base.h"
#include "gas_absorption.h"
#include "pcloud.h"
#include "scale_cloud.h"
#include "initial_guess.h"
#include "rt_atmosphere.h"
#include "xsec_table.h"
#include "xsec_table_imp_base.h"
#include "xsec_table_simple.h"
#include "pcloud_direct.h"
#include "scale_cloud_direct.h"
#include "serialize_all_instances.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";
}

BOOST_FIXTURE_TEST_SUITE(rayleigh, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(rayleigh_prints)
{
  boost::shared_ptr<RayleighImpBase> r =
    fixture_find<RayleighImpBase>(lamb, "RayleighYoung");
  BOOST_CHECK_EQUAL(base_print<Rayleigh>(*r), "Rayleigh");
  BOOST_CHECK_EQUAL(base_print<RayleighImpBase>(*r), "RayleighImpBase");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(gas_absorption_defaults)
{
  boost::shared_ptr<GasAbsorption> g =
    fixture_find<GasAbsorption>(lamb, "AbscoHdf");
  BOOST_CHECK_EQUAL(base_print<GasAbsorption>(*g), "GasAbsorption");
  // The default of the base class, not the override
  BOOST_CHECK_EQUAL(g->GasAbsorption::number_broadener(), 0);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(cloud_and_initial_guess_prints)
{
  ArrayWithUnit<double, 1> p;
  p.value.resize(2);
  p.value = 50000, 60000;
  p.units = units::Pa;
  PcloudDirect pc(p);
  BOOST_CHECK_EQUAL(base_print<Pcloud>(pc), "Pcloud");
  Array<double, 1> s(2);
  s = 1.1, 1.2;
  ScaleCloudDirect sc(s);
  BOOST_CHECK_EQUAL(base_print<ScaleCloud>(sc), "ScaleCloud");
  boost::shared_ptr<InitialGuess> ig =
    fixture_find<InitialGuess>(lamb, "CompositeInitialGuess");
  BOOST_CHECK_EQUAL(base_print<InitialGuess>(*ig), "InitialGuess");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(rt_atmosphere_defaults)
{
  boost::shared_ptr<RtAtmosphere> a =
    fixture_find<RtAtmosphere>(lamb, "AtmosphereStandard");
  BOOST_CHECK_EQUAL(base_print<RtAtmosphere>(*a), "RtAtmosphere");
  BOOST_CHECK_EQUAL(a->RtAtmosphere::subobject_list().size(), 0u);
  check_add_remove_observer<RtAtmosphere>(*a);
  // Starts the timer again; nothing to see without reading the time
  a->RtAtmosphere::reset_timer();
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(xsec_table_imp_base)
{
  ArrayWithUnit<double, 1> g;
  g.value.resize(5);
  g.value = 755, 760, 765, 770, 776;
  g.units = units::nm;
  ArrayWithUnit<double, 2> v;
  v.value.resize(5, 1);
  for(int i = 0; i < 5; ++i)
    v.value(i, 0) = 1e-20 + 1e-21 * i;
  v.units = Unit("cm^2");
  XSecTableSimple t(g, v, 1e20);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.XSecTableImpBase::spectral_grid().value,
                               g.value, 1e-12);
  // clone makes the table with the constructor that takes the interpolators
  boost::shared_ptr<XSecTable> c = t.clone();
  boost::shared_ptr<XSecTableImpBase> ci =
    boost::dynamic_pointer_cast<XSecTableImpBase>(c);
  BOOST_REQUIRE(ci);
  BOOST_CHECK_MATRIX_CLOSE_TOL(ci->spectral_grid().value, g.value, 1e-12);
  BOOST_CHECK_EQUAL(ci->spectral_grid().units.name(), units::nm.name());
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(xsec_table_value_checks)
{
  ArrayWithUnit<double, 1> g;
  g.value.resize(5);
  g.value = 755, 760, 765, 770, 776;
  g.units = units::nm;
  // At least one set of values and two grid points
  ArrayWithUnit<double, 2> one_row;
  one_row.value.resize(1, 1);
  one_row.value = 1e-20;
  one_row.units = Unit("cm^2");
  CHECK_THROW_EXCEPTION_CONTAINS(XSecTableSimple(g, one_row, 1e20),
                                 "No cross section values defined");
  // One value for each grid point
  ArrayWithUnit<double, 2> short_values;
  short_values.value.resize(4, 1);
  short_values.value = 1e-20;
  short_values.units = Unit("cm^2");
  CHECK_THROW_EXCEPTION_CONTAINS(XSecTableSimple(g, short_values, 1e20),
     "The number of cross section values: 4 must be the same as the number of spectral grid values: 5");
}

BOOST_AUTO_TEST_SUITE_END()

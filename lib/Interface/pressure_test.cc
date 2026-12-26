#include "altitude.h"
#include "pressure.h"
#include "pressure_imp_base.h"
#include "temperature.h"
#include "temperature_imp_base.h"
#include "temperature_offset.h"
#include "surface_temperature.h"
#include "surface_temperature_direct.h"
#include "serialize_all_instances.h"
#include "state_vector.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"
#include "deep_copy.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

// Smallest concrete PressureImpBase: three levels at fixed fractions
// of the surface pressure, which is the one coefficient.
class TestPressure : public PressureImpBase {
public:
  TestPressure(const Array<double, 1>& C,
               Pressure::TypePreference T = Pressure::PREFER_INCREASING_PRESSURE)
    : PressureImpBase(C, T) {}
  virtual ~TestPressure() {}
  virtual boost::shared_ptr<Pressure> clone() const
  { return boost::make_shared<TestPressure>(coeff.value(), type_preference_); }
protected:
  virtual void calc_pressure_grid() const
  {
    cache.pgrid.units = units::Pa;
    cache.pgrid.value.resize(3, coeff.number_variable());
    cache.pgrid.value(0) = coefficient()(0) * 0.1;
    cache.pgrid.value(1) = coefficient()(0) * 0.5;
    cache.pgrid.value(2) = coefficient()(0);
  }
};

// Smallest concrete TemperatureImpBase: a constant temperature, the
// coefficient.
class TestTemperature : public TemperatureImpBase {
public:
  TestTemperature(const Array<double, 1>& C,
                  const boost::shared_ptr<Pressure>& P)
    : TemperatureImpBase(C, P) {}
  virtual ~TestTemperature() {}
  virtual boost::shared_ptr<Temperature> clone() const
  { return boost::make_shared<TestTemperature>(coeff.value(), press); }
protected:
  virtual void calc_temperature_grid() const
  {
    AutoDerivative<double> t = coefficient()(0);
    cache.tgrid = [t](AutoDerivative<double>) { return t; };
  }
};

// A temperature offset whose pressure and temperature profiles have the
// sizes given
class TestTemperatureOffsetSized : public TemperatureOffset {
public:
  TestTemperatureOffsetSized(const boost::shared_ptr<Pressure>& P, int Npress, int Ntemp)
    : TemperatureOffset(P, 0.0), npress(Npress), ntemp(Ntemp) {}
  virtual ~TestTemperatureOffsetSized() {}
  virtual boost::shared_ptr<Temperature> clone() const
  { return boost::shared_ptr<Temperature>(); }
  virtual Array<double, 1> temperature_profile() const
  { Array<double, 1> r(ntemp); r = 270.0; return r; }
  virtual Array<double, 1> pressure_profile() const
  { Array<double, 1> r(npress); for(int i = 0; i < npress; ++i) r(i) = 1e4 * (i + 1); return r; }
private:
  int npress, ntemp;
};
}

BOOST_FIXTURE_TEST_SUITE(pressure, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(altitude_defaults)
{
  boost::shared_ptr<Altitude> a =
    fixture_find<Altitude>(lamb, "AltitudeHydrostatic");
  BOOST_CHECK_EQUAL(base_print<Altitude>(*a), "Altitude");
  check_add_remove_observer<Altitude>(*a);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(pressure_defaults)
{
  boost::shared_ptr<Pressure> p = fixture_object<Pressure>(lamb, "pressure");
  BOOST_CHECK_EQUAL(base_print<Pressure>(*p), "Pressure");
  check_add_remove_observer<Pressure>(*p);
  BOOST_CHECK_EQUAL(p->Pressure::max_number_level(), p->number_level());
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(pressure_imp_base)
{
  Array<double, 1> c(1);
  c = 1e5;
  TestPressure p(c);
  BOOST_CHECK_EQUAL(base_print<PressureImpBase>(p), "PressureImpBase");
  BOOST_CHECK_EQUAL(p.type_preference(), Pressure::PREFER_INCREASING_PRESSURE);
  BOOST_CHECK_EQUAL(p.number_level(), 3);
  BOOST_CHECK_EQUAL(p.max_number_level(), 3);
  TestPressure q(c, Pressure::PREFER_DECREASING_PRESSURE);
  BOOST_CHECK_EQUAL(q.type_preference(), Pressure::PREFER_DECREASING_PRESSURE);
  BOOST_CHECK_CLOSE(p.pressure_grid().value.value()(1), 5e4, 1e-8);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(temperature_defaults)
{
  boost::shared_ptr<Temperature> t =
    fixture_find<Temperature>(lamb, "TemperatureMet");
  BOOST_CHECK_EQUAL(base_print<Temperature>(*t), "Temperature");
  check_add_remove_observer<Temperature>(*t);
  // The default of the base class, not the override
  ArrayWithUnit<double, 1> pl = t->Temperature::important_pressure_level();
  BOOST_CHECK_EQUAL(pl.value.rows(), 0);
  BOOST_CHECK_EQUAL(pl.units.name(), units::Pa.name());
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(temperature_imp_base)
{
  boost::shared_ptr<Pressure> p = fixture_object<Pressure>(lamb, "pressure");
  Array<double, 1> c(1);
  c = 270.0;
  TestTemperature t(c, p);
  BOOST_CHECK_EQUAL(base_print<TemperatureImpBase>(t), "TemperatureImpBase");
  AutoDerivativeWithUnit<double> pr(5e4, units::Pa);
  BOOST_CHECK_CLOSE(t.temperature(pr).value.value(), 270.0, 1e-10);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(temperature_offset)
{
  boost::shared_ptr<TemperatureOffset> t0 =
    fixture_find<TemperatureOffset>(lamb, "TemperatureMet");
  // Origin: plan FT9 step 4f, bug list row 158 (the snapshot held a
  // trailing newline)
  REFRACTOR_CHECK_SNAPSHOT("print", base_print<TemperatureOffset>(*t0));
  BOOST_CHECK_EQUAL(base_print<TemperatureOffset>(*t0), "TemperatureOffset");
  boost::shared_ptr<TemperatureOffset> t = deep_copy(t0);
  // Release the copy from the fixture's state vector
  StateVector none;
  t->notify_remove(none);
  BOOST_CHECK_EQUAL(t->TemperatureOffset::sub_state_identifier(),
                    "temperature_offset");
  BOOST_CHECK_EQUAL(t->temperature_offset_uncertainty(), 0.0);
  StateVector sv;
  sv.add_observer(*t);
  Array<double, 1> x(1);
  x = 0.5;
  Array<double, 2> cov(1, 1);
  cov = 4.0;
  sv.update_state(x, cov);
  BOOST_CHECK_CLOSE(t->temperature_offset_uncertainty(), 2.0, 1e-8);
  cov = -1.0;
  sv.update_state(x, cov);
  BOOST_CHECK_EQUAL(t->temperature_offset_uncertainty(), 0.0);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(surface_temperature_defaults)
{
  Array<double, 1> v(1);
  v = 288.0;
  ArrayWithUnit<double, 1> val(v, units::K);
  SurfaceTemperatureDirect s(val);
  BOOST_CHECK_EQUAL(base_print<SurfaceTemperature>(s), "SurfaceTemperature");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(temperature_offset_profile_checks)
{
  boost::shared_ptr<Pressure> p = fixture_object<Pressure>(lamb, "pressure");
  AutoDerivativeWithUnit<double> pr(5e4, units::Pa);
  // The temperature profile has a value for each pressure level
  TestTemperatureOffsetSized bad(p, 3, 2);
  CHECK_THROW_EXCEPTION_CONTAINS(bad.temperature(pr),
     "Size of pressure grid: 3 != size of temperature levels: 2");
  // And the interpolation needs two of them
  TestTemperatureOffsetSized one(p, 1, 1);
  CHECK_THROW_EXCEPTION_CONTAINS(one.temperature(pr),
     "Must have at least 2 pressure level");
}

// Origin: F0 step 9, bug 63: the caches of PressureImpBase and
// TemperatureImpBase, written through a GenericObject pointer (the path
// pickling takes), threw "unregistered void cast ...<-GenericObject":
// their serialize() names CalculationCache as the base, which registers
// no cast to GenericObject
BOOST_AUTO_TEST_CASE(caches_written_as_generic_object)
{
  boost::shared_ptr<GenericObject> pc = boost::make_shared<PressureImpBaseCache>();
  boost::shared_ptr<GenericObject> tc = boost::make_shared<TemperatureImpBaseCache>();
  BOOST_CHECK(serialize_read_string<PressureImpBaseCache>
              (serialize_write_string(pc)));
  BOOST_CHECK(serialize_read_string<TemperatureImpBaseCache>
              (serialize_write_string(tc)));
  BOOST_CHECK(serialize_read_binary_string<PressureImpBaseCache>
              (serialize_write_binary(pc)));
  BOOST_CHECK(serialize_read_binary_string<TemperatureImpBaseCache>
              (serialize_write_binary(tc)));
}

BOOST_AUTO_TEST_SUITE_END()

#include "absorber.h"
#include "absorber_vmr.h"
#include "absorber_vmr_imp_base.h"
#include "absorber_vmr_scaled.h"
#include "serialize_all_instances.h"
#include "state_vector.h"
#include "pressure.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

// Smallest concrete AbsorberVmrImpBase: constant VMR.
class TestVmr : public AbsorberVmrImpBase {
public:
  TestVmr(const Array<double, 1>& C, const boost::shared_ptr<Pressure>& P)
    : AbsorberVmrImpBase("CO2", C, P) {}
  virtual ~TestVmr() {}
  virtual boost::shared_ptr<AbsorberVmr> clone() const
  { return boost::make_shared<TestVmr>(coeff.value(), mapped_pressure); }
protected:
  virtual void calc_vmr() const
  {
    double v = coefficient()(0).value();
    vmr = [v](AutoDerivative<double>) { return AutoDerivative<double>(v); };
  }
};

// Smallest concrete AbsorberVmrScaled: a flat profile.
class TestVmrScaled : public AbsorberVmrScaled {
public:
  TestVmrScaled(const boost::shared_ptr<Pressure>& P, double Scale)
    : AbsorberVmrScaled(P, Scale, "CO2"), press(P) {}
  virtual ~TestVmrScaled() {}
  virtual boost::shared_ptr<AbsorberVmr> clone() const
  { return boost::make_shared<TestVmrScaled>(press, scale_factor()); }
  virtual Array<double, 1> vmr_profile() const
  { Array<double, 1> r(press->number_level()); r = 1e-4; return r; }
  virtual Array<double, 1> pressure_profile() const
  { return press->pressure_grid().value.value().copy(); }
private:
  boost::shared_ptr<Pressure> press;
};
// A scaled VMR whose pressure and VMR profiles have the sizes given
class TestVmrScaledSized : public AbsorberVmrScaled {
public:
  TestVmrScaledSized(const boost::shared_ptr<Pressure>& P, int Npress, int Nvmr)
    : AbsorberVmrScaled(P, 1.0, "CO2"), npress(Npress), nvmr(Nvmr) {}
  virtual ~TestVmrScaledSized() {}
  virtual boost::shared_ptr<AbsorberVmr> clone() const
  { return boost::make_shared<TestVmrScaledSized>(mapped_pressure, npress, nvmr); }
  virtual Array<double, 1> vmr_profile() const
  { Array<double, 1> r(nvmr); r = 1e-4; return r; }
  virtual Array<double, 1> pressure_profile() const
  { Array<double, 1> r(npress); for(int i = 0; i < npress; ++i) r(i) = 1e4 * (i + 1); return r; }
private:
  int npress, nvmr;
};
}

BOOST_FIXTURE_TEST_SUITE(absorber, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(absorber_defaults)
{
  boost::shared_ptr<Absorber> a = fixture_find<Absorber>(lamb, "AbsorberAbsco");
  // The default of the base class, not the override
  BOOST_CHECK_EQUAL(a->Absorber::number_species(), 0);
  BOOST_CHECK(a->number_species() > 0);
  BOOST_CHECK_EQUAL(a->Absorber::subobject_list().size(), 0u);
  BOOST_CHECK_EQUAL(base_print<Absorber>(*a), "Absorber");
  check_add_remove_observer<Absorber>(*a);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(absorber_vmr_defaults)
{
  boost::shared_ptr<AbsorberVmr> v =
    fixture_find<AbsorberVmr>(lamb, "AbsorberVmrLevel");
  BOOST_CHECK_EQUAL(base_print<AbsorberVmr>(*v), "AbsorberVmr");
  check_add_remove_observer<AbsorberVmr>(*v);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(absorber_vmr_imp_base)
{
  boost::shared_ptr<Pressure> p = fixture_object<Pressure>(lamb, "pressure");
  Array<double, 1> c(1);
  c = 2.5e-4;
  TestVmr v(c, p);
  BOOST_CHECK_EQUAL(base_print<AbsorberVmrImpBase>(v), "AbsorberVmrImpBase");
  BOOST_CHECK_EQUAL(v.gas_name(), "CO2");
  // Not attached to a state vector yet
  CHECK_THROW_EXCEPTION_CONTAINS(v.state_used(),
     "Must attach SubStateVectorObserver to state vector before checking used state.");
  StateVector sv;
  boost::shared_ptr<TestVmr> other = boost::make_shared<TestVmr>(c, p);
  sv.add_observer(*other);
  sv.add_observer(v);
  Array<double, 1> x(2);
  x = 1.0e-4, 3.0e-4;
  sv.update_state(x);
  Array<bool, 1> used = v.state_used();
  BOOST_CHECK_EQUAL(used.rows(), 2);
  BOOST_CHECK_EQUAL(sum(where(used, 1, 0)), 1);
  Array<bool, 1> used2 = other->state_used();
  BOOST_CHECK_EQUAL(sum(where(used2, 1, 0)), 1);
  BOOST_CHECK(used(0) != used2(0));
  BOOST_CHECK_CLOSE(v.volume_mixing_ratio(1e5).value(),
                    v.coefficient()(0).value(), 1e-10);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(absorber_vmr_scaled)
{
  boost::shared_ptr<Pressure> p = fixture_object<Pressure>(lamb, "pressure");
  TestVmrScaled v(p, 1.5);
  // Origin: plan FT9 step 4f, bug list row 158 (the snapshot held
  // "Abosorber" and a trailing newline)
  REFRACTOR_CHECK_SNAPSHOT("print", base_print<AbsorberVmrScaled>(v));
  BOOST_CHECK_EQUAL(base_print<AbsorberVmrScaled>(v), "AbsorberVmrScaled");
  BOOST_CHECK_EQUAL(v.AbsorberVmrScaled::sub_state_identifier(),
                    "absorber_scaled/CO2");
  // No covariance yet
  BOOST_CHECK_EQUAL(v.scale_uncertainty(), 0.0);
  StateVector sv;
  sv.add_observer(v);
  Array<double, 1> x(1);
  x = 2.0;
  Array<double, 2> cov(1, 1);
  cov = 0.04;
  sv.update_state(x, cov);
  BOOST_CHECK_CLOSE(v.scale_uncertainty(), 0.2, 1e-8);
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(absorber_vmr_scaled_profile_checks)
{
  boost::shared_ptr<Pressure> p = fixture_object<Pressure>(lamb, "pressure");
  // The VMR profile has a value for each pressure level
  TestVmrScaledSized bad(p, 3, 2);
  CHECK_THROW_EXCEPTION_CONTAINS(bad.volume_mixing_ratio(1e4),
     "Size of pressure grid: 3 != size of vmr levels: 2");
  // And the interpolation needs two of them
  TestVmrScaledSized one(p, 1, 1);
  CHECK_THROW_EXCEPTION_CONTAINS(one.volume_mixing_ratio(1e4),
     "Must have at least 2 pressure level");
}

BOOST_AUTO_TEST_SUITE_END()

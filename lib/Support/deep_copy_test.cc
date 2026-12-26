#include "unit_test_support.h"
#include "aerosol_optical.h"
#include "atmosphere_standard.h"
#include "deep_copy.h"
#include "pressure_sigma.h"
#include "serialized_configuration_fixture.h"

using namespace FullPhysics;
using namespace blitz;

// Origin: plan F1 step 2b, DR1 (deep_copy in place of the component clone())
BOOST_FIXTURE_TEST_SUITE(deep_copy_object, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(null_pointer)
{
  BOOST_CHECK(!deep_copy(boost::shared_ptr<Pressure>()));
  BOOST_CHECK(
      !detached_copy(boost::shared_ptr<Pressure>(), config_state_vector));
}

// The parts of an atmosphere share one Pressure, and so do the copy's
BOOST_AUTO_TEST_CASE(shared_part_stays_shared)
{
  auto atm = boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere);
  BOOST_REQUIRE(atm);
  auto c = deep_copy(atm);
  BOOST_CHECK(c != atm);
  BOOST_CHECK(c->pressure_ptr() != atm->pressure_ptr());
  auto aer = boost::dynamic_pointer_cast<AerosolOptical>(atm->aerosol_ptr());
  auto caer = boost::dynamic_pointer_cast<AerosolOptical>(c->aerosol_ptr());
  BOOST_REQUIRE(aer && caer);
  BOOST_REQUIRE(aer->pressure() == atm->pressure_ptr());
  BOOST_CHECK(caer->pressure() == c->pressure_ptr());
  BOOST_CHECK_MATRIX_CLOSE(c->optical_depth_wrt_rt(12929.94, 0).value(),
                           atm->optical_depth_wrt_rt(12929.94, 0).value());
}

// An object copied with its state vector follows the copied one
BOOST_AUTO_TEST_CASE(copy_with_state_vector)
{
  Array<double, 1> a(3), b(3);
  a = 0, 0, 0;
  b = 0.3, 0.6, 1.0;
  auto p = boost::make_shared<PressureSigma>(a, b, 1e5);
  auto sv = boost::make_shared<StateVector>();
  sv->add_observer(*p);
  Array<double, 1> x(1);
  x = 9e4;
  sv->update_state(x);
  auto both = boost::make_shared<GenericObjectMap>();
  (*both)["p"] = p;
  (*both)["sv"] = sv;
  both = deep_copy(both);
  auto pc = both->get<PressureSigma>("p");
  auto svc = both->get<StateVector>("sv");
  BOOST_CHECK_CLOSE(pc->surface_pressure().value.value(), 9e4, 1e-12);
  x = 8e4;
  svc->update_state(x);
  BOOST_CHECK_CLOSE(pc->surface_pressure().value.value(), 8e4, 1e-12);
  BOOST_CHECK_CLOSE(p->surface_pressure().value.value(), 9e4, 1e-12);
  x = 7e4;
  sv->update_state(x);
  BOOST_CHECK_CLOSE(pc->surface_pressure().value.value(), 8e4, 1e-12);
  BOOST_CHECK_CLOSE(p->surface_pressure().value.value(), 7e4, 1e-12);

  // deep_copy keeps the place in the state vector, detached_copy doesn't
  StateVector sv2;
  auto pd = deep_copy(p);
  BOOST_CHECK_THROW(sv2.add_observer(*pd), Exception);
  StateVector sv3;
  auto pe = detached_copy(p, sv);
  BOOST_CHECK_EQUAL(pe->state_vector_start_index(), -1);
  BOOST_CHECK_CLOSE(pe->surface_pressure().value.value(), 7e4, 1e-12);
  sv3.add_observer(*pe);
  x = 6e4;
  sv3.update_state(x);
  BOOST_CHECK_CLOSE(pe->surface_pressure().value.value(), 6e4, 1e-12);
  BOOST_CHECK_CLOSE(p->surface_pressure().value.value(), 7e4, 1e-12);
  BOOST_CHECK_EQUAL(p->state_vector_start_index(), 0);
}

// The copy of an attached atmosphere, on a state vector of its own: its
// Jacobian is the derivative by finite difference. (The component clone()
// gave the absorber a Pressure and a Temperature of its own, not the
// atmosphere's, and those two columns were wrong.)
BOOST_AUTO_TEST_CASE(detached_atmosphere_jacobian)
{
  auto atm = detached_copy(
      boost::dynamic_pointer_cast<AtmosphereStandard>(config_atmosphere),
      config_state_vector);
  StateVector sv;
  sv.add_observer(*atm);
  atm->attach_children_to_sv(sv);
  Array<double, 1> x0(config_initial_guess.copy());
  sv.update_state(x0);
  double wn = 12929.94;
  // The optical depth's Jacobian is with respect to the variables the RT
  // uses; the intermediate Jacobian takes it to the state vector.
  ArrayAd<double, 1> od(atm->optical_depth_wrt_rt(wn, 0).copy());
  Array<double, 3> ij(atm->intermediate_jacobian(wn, 0).copy());
  Array<double, 2> jac(od.rows(), ij.depth());
  for(int i = 0; i < jac.rows(); ++i)
    for(int v = 0; v < jac.cols(); ++v)
      jac(i, v) = sum(od.jacobian()(i, Range::all()) * ij(i, Range::all(), v));
  BOOST_CHECK_EQUAL(jac.cols(), x0.rows());
  int nshared = 0;
  for(int v = 0; v < jac.cols(); ++v) {
    // The surface pressure, the temperature offset and every eighth of
    // the others (it is slow)
    std::string name = sv.state_vector_name()(v);
    if(name.starts_with("Surface Pressure") ||
       name.starts_with("Temperature Offset"))
      ++nshared;
    else if(v % 8 != 0)
      continue;
    // Small enough not to cross a temperature of the ABSCO table
    double h = (x0(v) == 0 ? 1e-3 : std::abs(x0(v)) * 1e-5);
    Array<double, 1> x(x0.copy());
    x(v) = x0(v) + h;
    sv.update_state(x);
    Array<double, 1> up(atm->optical_depth_wrt_rt(wn, 0).value().copy());
    x(v) = x0(v) - h;
    sv.update_state(x);
    Array<double, 1> dn(atm->optical_depth_wrt_rt(wn, 0).value().copy());
    Array<double, 1> fd((up - dn) / (2 * h));
    double err = max(abs(fd - jac(Range::all(), v)));
    double big = std::max(max(abs(fd)), max(abs(jac(Range::all(), v))));
    BOOST_CHECK_MESSAGE(err <= 1e-4 * big + 1e-10 / h * max(abs(od.value())),
                        "column " << v << " (" << name
                                  << "): largest "
                                     "difference "
                                  << err << " of " << big);
  }
  BOOST_CHECK_EQUAL(nshared, 2);
}

BOOST_AUTO_TEST_SUITE_END()

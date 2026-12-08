#include "optical_properties_imp_base.h"
#include "optical_properties_init_base.h"
#include "optical_properties_wrt_input.h"
#include "aerosol.h"
#include "serialize_all_instances.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";

// 3 layers, 2 input variables
ArrayAd<double, 1> rayleigh()
{
  ArrayAd<double, 1> r(3, 2);
  for(int i = 0; i < 3; ++i)
    r(i) = AutoDerivative<double>(0.1 * (i + 1), 0, 2);
  return r;
}

ArrayAd<double, 2> per_layer(int NPart, double Scale)
{
  ArrayAd<double, 2> r(3, NPart, 2);
  for(int i = 0; i < 3; ++i)
    for(int j = 0; j < NPart; ++j) {
      r.value()(i, j) = Scale * (i + 1) * (j + 1);
      r.jacobian()(i, j, 0) = Scale;
      r.jacobian()(i, j, 1) = 0.5 * Scale;
    }
  return r;
}

// 6 moments, 3 layers, 3 scattering matrix elements, 2 variables
std::vector<ArrayAd<double, 3> > moments()
{
  std::vector<ArrayAd<double, 3> > res;
  for(int p = 0; p < 2; ++p) {
    ArrayAd<double, 3> m(6, 3, 3, 2);
    for(int i = 0; i < 6; ++i)
      for(int l = 0; l < 3; ++l)
        for(int s = 0; s < 3; ++s) {
          m.value()(i, l, s) = (p + 1) * 100 + 10 * i + l + 0.1 * s;
          m.jacobian()(i, l, s, 0) = 0.01 * (i + 1);
          m.jacobian()(i, l, s, 1) = 0.02 * (l + 1);
        }
    res.push_back(m);
  }
  return res;
}
}

BOOST_FIXTURE_TEST_SUITE(optical_properties, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(init_without_aerosol)
{
  OpticalPropertiesWrtInput o;
  o.OpticalPropertiesInitBase::initialize(rayleigh(), per_layer(2, 0.01), 2);
  BOOST_CHECK_EQUAL(o.number_layers(), 3);
  BOOST_CHECK_EQUAL(o.number_gas_particles(), 2);
  BOOST_CHECK_EQUAL(o.number_aerosol_particles(), 0);
  BOOST_CHECK(!o.aerosol_phase_function_helper());
  check_snapshot_ad("total_optical_depth", o.total_optical_depth());
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(aerosol_phase_function_helpers)
{
  OpticalPropertiesWrtInput o;
  o.initialize(rayleigh(), per_layer(2, 0.01), per_layer(1, 0.02),
               per_layer(1, 0.015), moments(), 2);
  boost::shared_ptr<AerosolPhaseFunctionHelper> h =
    o.OpticalPropertiesImpBase::aerosol_phase_function_helper();
  BOOST_REQUIRE(h);
  BOOST_CHECK_EQUAL(h->print_to_string(), "AerosolPhaseFunctionPassThruHelper");
  BOOST_CHECK_EQUAL(base_print<AerosolPhaseFunctionHelper>(*h),
                    "AerosolPhaseFunctionHelper");
  // No sizes given: the input
  std::vector<ArrayAd<double, 3> > all = h->phase_function_moments_per_particle();
  BOOST_CHECK_EQUAL(all.size(), 2u);
  BOOST_CHECK_EQUAL(all[0].rows(), 6);
  // Trimmed moments and scattering elements
  std::vector<ArrayAd<double, 3> > t = h->phase_function_moments_per_particle(4, 2);
  BOOST_CHECK_EQUAL(t.size(), 2u);
  BOOST_CHECK_EQUAL(t[1].rows(), 4);
  BOOST_CHECK_EQUAL(t[1].cols(), 3);
  BOOST_CHECK_EQUAL(t[1].depth(), 2);
  BOOST_CHECK_EQUAL(t[1].number_variable(), 2);
  REFRACTOR_CHECK_SNAPSHOT("trimmed_value", t[1].value());
  REFRACTOR_CHECK_SNAPSHOT("trimmed_jacobian", t[1].jacobian());
  // Only one of them
  std::vector<ArrayAd<double, 3> > m = h->phase_function_moments_per_particle(3, -1);
  BOOST_CHECK_EQUAL(m[0].rows(), 3);
  BOOST_CHECK_EQUAL(m[0].depth(), 3);
  std::vector<ArrayAd<double, 3> > s = h->phase_function_moments_per_particle(-1, 1);
  BOOST_CHECK_EQUAL(s[0].rows(), 6);
  BOOST_CHECK_EQUAL(s[0].depth(), 1);
  // More than there are
  BOOST_CHECK_THROW(h->phase_function_moments_per_particle(7, -1), Exception);
  BOOST_CHECK_THROW(h->phase_function_moments_per_particle(-1, 7), Exception);
  // Origin: plan FT9 step 4f, bug list row 141: the scattering elements
  // were compared with the moments (6), so asking for 5 of 3 passed the
  // check and aborted in Debug on the Blitz slice check
  CHECK_THROW_EXCEPTION_CONTAINS(h->phase_function_moments_per_particle(-1, 5),
                                 "Number of scattering matrix elements requested 5 exceeds the number available 3");
  // The class through the generic archive
  boost::shared_ptr<GenericObject> g = h;
  boost::shared_ptr<AerosolPhaseFunctionHelper> r =
    boost::dynamic_pointer_cast<AerosolPhaseFunctionHelper>
    (serialize_read_binary(serialize_write_binary(g)));
  BOOST_REQUIRE(r);
  BOOST_CHECK_EQUAL(r->phase_function_moments_per_particle(4, 2).size(), 2u);
  // The helper that computes from an Aerosol
  AerosolPhaseFunctionComputeHelper ch
    (DoubleWithUnit(13000.0, units::inv_cm),
     fixture_find<Aerosol>(lamb, "AerosolOptical"));
  BOOST_CHECK_EQUAL(ch.print_to_string(), "AerosolPhaseFunctionComputeHelper");
}

// Origin: plan FT9 step 4f, bug list row 142
BOOST_AUTO_TEST_CASE(aerosol_portion_cache)
{
  // The cached portion is kept only for the same number of moments
  OpticalPropertiesWrtInput o;
  o.initialize(rayleigh(), per_layer(2, 0.01), per_layer(2, 0.02),
               per_layer(2, 0.015), moments(), 2);
  BOOST_CHECK_EQUAL(o.aerosol_phase_function_moments_portion(3, 3).rows(), 3);
  BOOST_CHECK_EQUAL(o.aerosol_phase_function_moments_portion(5, 3).rows(), 5);
  BOOST_CHECK_EQUAL(o.aerosol_phase_function_moments_portion(3, 3).rows(), 3);
  // Origin: plan FT9 step 4f, bug list row 149: these moments aren't
  // normalized, and the message names the layer (it said "moment index")
  CHECK_THROW_EXCEPTION_CONTAINS(o.total_phase_function_moments(3, 3),
                                 "Instead the value at layer index 0 is");
}

namespace {
// Sets only the per layer gas optical depth, as OpticalPropertiesLsi
// and OpticalPropertiesPca do
class GasPerLayerOnly : public OpticalPropertiesImpBase {
public:
  GasPerLayerOnly(int Ngas_layer)
  {
    rayleigh_optical_depth_.reference(rayleigh());
    gas_optical_depth_per_layer_.resize(Ngas_layer, 2);
    gas_optical_depth_per_layer_ = 0.1;
    initialized = true;
  }
};
}

// Origin: plan FT9 step 4f, bug list row 143
BOOST_AUTO_TEST_CASE(gas_per_layer_size_check)
{
  BOOST_CHECK_EQUAL(GasPerLayerOnly(3).number_layers(), 3);
  CHECK_THROW_EXCEPTION_CONTAINS(GasPerLayerOnly(4).number_layers(),
                                 "Gas optical depth per layer value has inconsistent number of layers");
}

BOOST_AUTO_TEST_SUITE_END()

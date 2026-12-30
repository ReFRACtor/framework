#include "optical_properties.h"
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
std::vector<ArrayAd<double, 3>> moments()
{
  std::vector<ArrayAd<double, 3>> res;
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
// ArrayAd with the number of layers given, as per_layer
ArrayAd<double, 2> layers(int NLayer, int NPart, double Scale)
{
  ArrayAd<double, 2> r(NLayer, NPart, 2);
  r.value() = Scale;
  r.jacobian() = 0.0;
  return r;
}

// Gives access to the initialization with a helper of our own
class ExposedWrtInput : public OpticalProperties {
public:
  ExposedWrtInput() : OpticalProperties(WRT_INPUT) {}
  using OpticalProperties::initialize_with_jacobians;
  void check_sizes() const { assert_sizes(); }
  void finish_initialize() { initialized = true; }
};

// A phase function helper that returns one array for each given number
// of variables
class OddHelper : public AerosolPhaseFunctionHelper {
public:
  explicit OddHelper(const std::vector<int>& Nvar) : nvar(Nvar) {}
  const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int = -1, int = -1) const override
  {
    std::vector<ArrayAd<double, 3>> res;
    for(int n : nvar) {
      ArrayAd<double, 3> m(6, 3, 3, n);
      m.value() = 1.0;
      m.jacobian() = 0.0;
      res.push_back(m);
    }
    return res;
  }
private:
  std::vector<int> nvar;
};
}

BOOST_FIXTURE_TEST_SUITE(optical_properties, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(init_without_aerosol)
{
  OpticalProperties o(OpticalProperties::WRT_INPUT);
  o.initialize(rayleigh(), per_layer(2, 0.01), 2);
  BOOST_CHECK_EQUAL(o.number_layers(), 3);
  BOOST_CHECK_EQUAL(o.number_gas_particles(), 2);
  BOOST_CHECK_EQUAL(o.number_aerosol_particles(), 0);
  BOOST_CHECK(!o.aerosol_phase_function_helper());
  check_snapshot_ad("total_optical_depth", o.total_optical_depth());
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(aerosol_phase_function_helpers)
{
  OpticalProperties o(OpticalProperties::WRT_INPUT);
  o.initialize(rayleigh(), per_layer(2, 0.01), per_layer(1, 0.02),
               per_layer(1, 0.015), moments(), 2);
  boost::shared_ptr<AerosolPhaseFunctionHelper> h =
      o.aerosol_phase_function_helper();
  BOOST_REQUIRE(h);
  BOOST_CHECK_EQUAL(h->print_to_string(), "AerosolPhaseFunctionPassThruHelper");
  BOOST_CHECK_EQUAL(base_print<AerosolPhaseFunctionHelper>(*h),
                    "AerosolPhaseFunctionHelper");
  // No sizes given: the input
  std::vector<ArrayAd<double, 3>> all =
      h->phase_function_moments_per_particle();
  BOOST_CHECK_EQUAL(all.size(), 2u);
  BOOST_CHECK_EQUAL(all[0].rows(), 6);
  // Trimmed moments and scattering elements
  std::vector<ArrayAd<double, 3>> t =
      h->phase_function_moments_per_particle(4, 2);
  BOOST_CHECK_EQUAL(t.size(), 2u);
  BOOST_CHECK_EQUAL(t[1].rows(), 4);
  BOOST_CHECK_EQUAL(t[1].cols(), 3);
  BOOST_CHECK_EQUAL(t[1].depth(), 2);
  BOOST_CHECK_EQUAL(t[1].number_variable(), 2);
  REFRACTOR_CHECK_SNAPSHOT("trimmed_value", t[1].value());
  REFRACTOR_CHECK_SNAPSHOT("trimmed_jacobian", t[1].jacobian());
  // Only one of them
  std::vector<ArrayAd<double, 3>> m =
      h->phase_function_moments_per_particle(3, -1);
  BOOST_CHECK_EQUAL(m[0].rows(), 3);
  BOOST_CHECK_EQUAL(m[0].depth(), 3);
  std::vector<ArrayAd<double, 3>> s =
      h->phase_function_moments_per_particle(-1, 1);
  BOOST_CHECK_EQUAL(s[0].rows(), 6);
  BOOST_CHECK_EQUAL(s[0].depth(), 1);
  // More than there are
  CHECK_THROW_EXCEPTION_CONTAINS(h->phase_function_moments_per_particle(7, -1),
                                 "Number of moments requested 7 exceeds the "
                                 "number available 6 from particle at index 0");
  CHECK_THROW_EXCEPTION_CONTAINS(
      h->phase_function_moments_per_particle(-1, 7),
      "Number of scattering matrix elements requested 7 exceeds the number "
      "available 3 from particle at index 0");
  // Origin: plan FT9 step 4f, bug list row 141: the scattering elements
  // were compared with the moments (6), so asking for 5 of 3 passed the
  // check and aborted in Debug on the Blitz slice check
  CHECK_THROW_EXCEPTION_CONTAINS(h->phase_function_moments_per_particle(-1, 5),
                                 "Number of scattering matrix elements "
                                 "requested 5 exceeds the number available 3");
  // The class through the generic archive
  boost::shared_ptr<GenericObject> g = h;
  boost::shared_ptr<AerosolPhaseFunctionHelper> r =
      boost::dynamic_pointer_cast<AerosolPhaseFunctionHelper>(
          serialize_read_binary(serialize_write_binary(g)));
  BOOST_REQUIRE(r);
  BOOST_CHECK_EQUAL(r->phase_function_moments_per_particle(4, 2).size(), 2u);
  // The helper that computes from an Aerosol
  AerosolPhaseFunctionComputeHelper ch(
      DoubleWithUnit(13000.0, units::inv_cm),
      fixture_find<Aerosol>(lamb, "AerosolOptical"));
  BOOST_CHECK_EQUAL(ch.print_to_string(), "AerosolPhaseFunctionComputeHelper");
}

// Origin: plan FT9 step 4f, bug list row 142
BOOST_AUTO_TEST_CASE(aerosol_portion_cache)
{
  // The cached portion is kept only for the same number of moments
  OpticalProperties o(OpticalProperties::WRT_INPUT);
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

// Origin: F0 step 9, bug 162
BOOST_AUTO_TEST_CASE(phase_function_caches_kept_apart)
{
  // Asking for the moments per particle with other sizes doesn't make
  // the aerosol portion or the total look up to date for those sizes.
  std::vector<ArrayAd<double, 3>> m = moments();
  for(auto& p : m)
    p.value()(0, Range::all(), 0) = 1.0;
  OpticalProperties o(OpticalProperties::WRT_INPUT);
  o.initialize(rayleigh(), per_layer(2, 0.01), per_layer(2, 0.02),
               per_layer(2, 0.015), m, 2);
  BOOST_CHECK_EQUAL(o.aerosol_phase_function_moments_portion(3, 3).rows(), 3);
  BOOST_CHECK_EQUAL(
      o.aerosol_phase_function_moments_per_particle(5, 3)[0].rows(), 5);
  BOOST_CHECK_EQUAL(o.aerosol_phase_function_moments_portion(5, 3).rows(), 5);
  BOOST_CHECK_EQUAL(o.total_phase_function_moments(3, 3).rows(), 3);
  BOOST_CHECK_EQUAL(
      o.aerosol_phase_function_moments_per_particle(4, 3)[0].rows(), 4);
  BOOST_CHECK_EQUAL(o.total_phase_function_moments(4, 3).rows(), 4);
}

// The totals of the first inputs were kept when an object was given others.
// Origin: FD5 (DR16)
BOOST_AUTO_TEST_CASE(initialize_twice)
{
  for(auto basis : {OpticalProperties::WRT_RT, OpticalProperties::WRT_INPUT}) {
    OpticalProperties o(basis), fresh(basis);
    BOOST_CHECK_EQUAL(o.jacobian_basis(), basis);
    o.initialize(rayleigh(), per_layer(2, 0.01), 2);
    const ArrayAd<double, 1> first = o.total_optical_depth();
    const Array<double, 1> first_value = first.value().copy();
    const Array<double, 3> first_jac = o.intermediate_jacobian();
    const Array<double, 3> first_jac_value = first_jac.copy();
    o.gas_optical_depth_per_layer();
    o.initialize(rayleigh(), per_layer(2, 0.03), 2);
    fresh.initialize(rayleigh(), per_layer(2, 0.03), 2);
    BOOST_CHECK_MATRIX_CLOSE_TOL(o.total_optical_depth().value(),
                                 fresh.total_optical_depth().value(), 1e-15);
    BOOST_CHECK_MATRIX_CLOSE_TOL(o.gas_optical_depth_per_layer().value(),
                                 fresh.gas_optical_depth_per_layer().value(),
                                 1e-15);
    BOOST_CHECK(all(first.value() == first_value));
    BOOST_CHECK(all(first_jac == first_jac_value));
  }
}

// The identity had zeros for the variables a constant Rayleigh optical depth
// doesn't have.
// Origin: FD5 (DR16)
BOOST_AUTO_TEST_CASE(wrt_input_constant_rayleigh)
{
  OpticalProperties o(OpticalProperties::WRT_INPUT);
  o.initialize(ArrayAd<double, 1>(rayleigh().value()), per_layer(2, 0.01));
  const Array<double, 3> j = o.intermediate_jacobian();
  BOOST_REQUIRE_EQUAL(j.cols(), 2);
  BOOST_REQUIRE_EQUAL(j.depth(), 2);
  for(int i = 0; i < 2; ++i)
    for(int k = 0; k < 2; ++k)
      BOOST_CHECK(all(j(Range::all(), i, k) == (i == k ? 1.0 : 0.0)));
}

// The totals and fractions had the number of variables of one of their
// inputs, so when that one was constant the derivatives of the others were
// lost, or written outside.
// Origin: the review of Phase FD, 2026-12-29
BOOST_AUTO_TEST_CASE(wrt_input_one_input_constant)
{
  // Derivatives that are zero, in place of none
  auto zero1 = [](ArrayAd<double, 1> A) {
    A.jacobian() = 0;
    return A;
  };
  auto zero2 = [](ArrayAd<double, 2> A) {
    A.jacobian() = 0;
    return A;
  };
  auto none1 = [](const ArrayAd<double, 1>& A) {
    return ArrayAd<double, 1>(A.value());
  };
  auto none2 = [](const ArrayAd<double, 2>& A) {
    return ArrayAd<double, 2>(A.value());
  };
  std::vector<ArrayAd<double, 3>> pf;
  for(const auto& m : moments()) {
    // The first moment is 1
    Array<double, 3> v(m.value().copy());
    v(0, Range::all(), 0) = 1;
    pf.emplace_back(v);
  }
  const auto ray = [] { return rayleigh(); };
  const auto gas = [] { return per_layer(1, 0.01); };
  const auto ext = [] { return per_layer(2, 0.05); };
  const auto sca = [] { return per_layer(2, 0.04); };
  for(int constant = 0; constant < 3; ++constant)
    for(bool aerosol : {false, true}) {
      BOOST_TEST_CONTEXT("constant " << constant << ", aerosol " << aerosol)
      {
        if(constant == 2 && !aerosol)
          continue;
        OpticalProperties a(OpticalProperties::WRT_INPUT),
            b(OpticalProperties::WRT_INPUT);
        const ArrayAd<double, 1> ra = constant == 0 ? none1(ray()) : ray(),
                                 rb = constant == 0 ? zero1(ray()) : ray();
        const ArrayAd<double, 2> ga = constant == 1 ? none2(gas()) : gas(),
                                 gb = constant == 1 ? zero2(gas()) : gas();
        if(aerosol) {
          a.initialize(ra, ga, constant == 2 ? none2(ext()) : ext(),
                       constant == 2 ? none2(sca()) : sca(), pf);
          b.initialize(rb, gb, constant == 2 ? zero2(ext()) : ext(),
                       constant == 2 ? zero2(sca()) : sca(), pf);
        } else {
          a.initialize(ra, ga);
          b.initialize(rb, gb);
        }
        auto same = [](const auto& A, const auto& B) {
          BOOST_REQUIRE_EQUAL(B.number_variable(), 2);
          BOOST_REQUIRE_EQUAL(A.number_variable(), 2);
          BOOST_CHECK(max(abs(A.value() - B.value())) < 1e-14);
          BOOST_CHECK(max(abs(A.jacobian() - B.jacobian())) < 1e-13);
        };
        same(a.total_optical_depth(), b.total_optical_depth());
        same(a.total_single_scattering_albedo(),
             b.total_single_scattering_albedo());
        if(aerosol) {
          same(a.rayleigh_fraction(), b.rayleigh_fraction());
          same(a.aerosol_fraction(), b.aerosol_fraction());
          same(a.total_phase_function_moments(6, 3),
               b.total_phase_function_moments(6, 3));
        }
      }
    }
  // Nothing has derivatives, and there is no aerosol
  OpticalProperties c(OpticalProperties::WRT_INPUT);
  c.initialize(none1(ray()), none2(gas()));
  BOOST_CHECK(c.total_optical_depth().is_constant());
  BOOST_CHECK(c.total_single_scattering_albedo().is_constant());
  // The scattering has to have as many variables as the others
  ArrayAd<double, 2> three(3, 2, 3);
  three.value() = 0.04;
  three.jacobian() = 0;
  OpticalProperties o(OpticalProperties::WRT_INPUT);
  BOOST_CHECK_THROW(o.initialize(ray(), gas(), ext(), three, pf), Exception);
}

namespace {
// Sets only the per layer gas optical depth, as OpticalPropertiesLsi
// and OpticalPropertiesPca do
class GasPerLayerOnly : public OpticalProperties {
public:
  explicit GasPerLayerOnly(int Ngas_layer)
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
  CHECK_THROW_EXCEPTION_CONTAINS(
      GasPerLayerOnly(4).number_layers(),
      "Gas optical depth per layer value has inconsistent number of layers");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(size_checks)
{
  // Used before one of the initialize methods
  OpticalProperties o0(OpticalProperties::WRT_INPUT);
  CHECK_THROW_EXCEPTION_CONTAINS(o0.total_optical_depth(),
                                 "This optical properties instance has not yet "
                                 "been initalized. Call an initialize method.");
  // The optical depths have the layers of the Rayleigh optical depth
  {
    OpticalProperties o(OpticalProperties::WRT_INPUT);
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.initialize(rayleigh(), layers(4, 2, 0.01), 2),
        "Gas optical depth per particle value has inconsistent number of "
        "layers");
  }
  {
    OpticalProperties o(OpticalProperties::WRT_INPUT);
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.initialize(rayleigh(), per_layer(2, 0.01), layers(4, 1, 0.02),
                     layers(4, 1, 0.015), moments(), 2),
        "Aerosol extinction optical depth has inconsistent number of layers");
  }
  {
    OpticalProperties o(OpticalProperties::WRT_INPUT);
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.initialize(rayleigh(), per_layer(2, 0.01), per_layer(1, 0.02),
                     layers(4, 1, 0.015), moments(), 2),
        "Aerosol scattering optical depth has inconsistent number of layers");
  }
  // The same number of aerosols in extinction and scattering
  {
    OpticalProperties o(OpticalProperties::WRT_INPUT);
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.initialize(rayleigh(), per_layer(2, 0.01), per_layer(2, 0.02),
                     per_layer(1, 0.015), moments(), 2),
        "Aerosol extinction and scattering optical depth has inconsistent "
        "number of particles");
  }
  // And a helper for the phase function of them
  {
    ExposedWrtInput o;
    boost::shared_ptr<AerosolPhaseFunctionHelper> none;
    o.initialize_with_jacobians(rayleigh(), per_layer(2, 0.01),
                                per_layer(1, 0.02), per_layer(1, 0.015), none,
                                2);
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.check_sizes(), "Number of aerosol particles is greater than zero but "
                         "there is no aerosol phase function helper defined");
  }
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(helper_sizes)
{
  // The helper gives the phase function of each aerosol
  {
    ExposedWrtInput o;
    std::vector<int> nvar(1, 2);
    o.initialize_with_jacobians(rayleigh(), per_layer(2, 0.01),
                                per_layer(2, 0.02), per_layer(2, 0.015),
                                boost::make_shared<OddHelper>(nvar), 2);
    o.finish_initialize();
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.aerosol_phase_function_moments_per_particle(-1, -1),
        "Aerosol extinction optical depth and aerosol phase function moments "
        "have inconsistent number of particles");
  }
  // And with the same number of Jacobians
  {
    ExposedWrtInput o;
    std::vector<int> nvar;
    nvar.push_back(2);
    nvar.push_back(3);
    o.initialize_with_jacobians(rayleigh(), per_layer(2, 0.01),
                                per_layer(2, 0.02), per_layer(2, 0.015),
                                boost::make_shared<OddHelper>(nvar), 2);
    o.finish_initialize();
    CHECK_THROW_EXCEPTION_CONTAINS(
        o.aerosol_phase_function_moments_portion(3, 3),
        "Phase function moments per particle have inconsistent number of "
        "jacobians");
  }
}

BOOST_AUTO_TEST_SUITE_END()

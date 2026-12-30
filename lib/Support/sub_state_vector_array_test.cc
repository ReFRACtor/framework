#include "sub_state_vector_array.h"
#include "observation_sv_imp_base.h"
#include "temperature.h"
#include "absorber_vmr_level_scaled.h"
#include "aerosol_shape_gaussian.h"
#include "aerosol_property_hdf.h"
#include "dispersion_polynomial.h"
#include "empirical_orthogonal_function.h"
#include "fluorescence_effect.h"
#include "ground_brdf.h"
#include "ground_lambertian_piecewise.h"
#include "pressure_with_cloud_handling.h"
#include "radiance_scaling_sv_fit.h"
#include "radiance_scaling_sv_muses_fit.h"
#include "raman_sioris.h"
#include "stokes_coefficient_fraction.h"
#include "surface_temperature_direct.h"
#include "temperature_level_offset.h"
#include "state_vector.h"
#include "state_mapping_at_indexes.h"
#include "state_mapping_composite.h"
#include "state_mapping_offset.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Smallest concrete Temperature on SubStateVectorArray.
class TestTemperature : public SubStateVectorArray<Temperature> {
public:
  explicit TestTemperature(const Array<double, 1>& Coeff,
                           boost::shared_ptr<StateMapping> M =
                               boost::make_shared<StateMappingLinear>())
  {
    init(Coeff, M);
  }
  AutoDerivativeWithUnit<double>
  temperature(const AutoDerivativeWithUnit<double>& Press) const override
  {
    return AutoDerivativeWithUnit<double>(Press.value, units::K);
  }
};

// Smallest concrete ObservationSv: two channels of three and two points.
class TestObservationSv : public ObservationSvImpBase {
public:
  explicit TestObservationSv(const Array<double, 1>& Coeff,
                             boost::shared_ptr<StateMapping> M =
                                 boost::make_shared<StateMappingLinear>())
  {
    init(Coeff, M);
  }
  int num_channels() const override { return 2; }
  SpectralDomain spectral_domain(int i) const override
  {
    Array<double, 1> w(i == 0 ? 3 : 2);
    if(i == 0)
      w = 1.0, 2.0, 3.0;
    else
      w = 4.0, 5.0;
    return SpectralDomain(w, units::micron);
  }
  Spectrum radiance(int i,
                    [[maybe_unused]] bool skip_jacobian = false) const override
  {
    int n = spectral_domain(i).rows();
    ArrayAd<double, 1> r(n, 1);
    for(int k = 0; k < n; ++k)
      r(k) = AutoDerivative<double>(10.0 * (i + 1) + k, 0, 1);
    return Spectrum(spectral_domain(i), SpectralRange(r, units::dimensionless));
  }
};
}

BOOST_FIXTURE_TEST_SUITE(sub_state_vector_array, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(array_of_temperature)
{
  Array<double, 1> c(2);
  c = 250.0, 260.0;
  TestTemperature t(c);
  BOOST_CHECK_EQUAL(t.state_vector_name_i(1), "Coeff2");
  BOOST_CHECK_EQUAL(t.statevector_covariance().rows(), 0);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.coefficient().value(), c, 1e-12);
  StateVector sv;
  sv.add_observer(t);
  Array<double, 1> x(2);
  x = 251.0, 261.0;
  Array<double, 2> cov(2, 2);
  cov = 4, 1, 1, 5;
  sv.update_state(x, cov);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.statevector_covariance(), cov, 1e-12);
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.coefficient().value(), x, 1e-12);
  REFRACTOR_CHECK_SNAPSHOT("covariance", t.statevector_covariance());
}

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(array2_of_observation)
{
  Array<double, 1> c(2);
  c = 1.0, 2.0;
  boost::shared_ptr<StateMapping> m =
      boost::make_shared<StateMappingOffset>(0.5, c);
  TestObservationSv o(c, m);
  BOOST_CHECK_EQUAL(o.state_vector_name_i(0), "Coeff1");
  BOOST_CHECK(o.state_mapping() == m);
  BOOST_CHECK_EQUAL(o.coefficient().rows(), 1);
  BOOST_CHECK_EQUAL(o.coefficient().value()(0), 0.5);
  BOOST_CHECK_EQUAL(o.sub_state_vector_values().value()(0), 0.5);
  Array<double, 1> mapped(2);
  mapped = 1.5, 2.5;
  BOOST_CHECK_MATRIX_CLOSE_TOL(o.mapped_state().value(), mapped, 1e-12);
  BOOST_CHECK_EQUAL(o.statevector_covariance().rows(), 0);
  o.update_sub_state_hook();
  StateVector sv;
  sv.add_observer(o);
  Array<std::string, 1> names(sv.state_vector_name());
  BOOST_CHECK_EQUAL(names(0), "Coeff1");
  Array<double, 1> x(1);
  x = 3.0;
  Array<double, 2> cov(1, 1);
  cov = 2.0;
  sv.update_state(x, cov);
  BOOST_CHECK_EQUAL(o.coefficient().value()(0), 3.0);
  BOOST_CHECK_EQUAL(o.statevector_covariance()(0, 0), 2.0);
  BOOST_CHECK_EQUAL(o.mapped_state().value()(1), 5.0);
  sv.remove_observer(o);
  // The default is to keep the state when detached
  BOOST_CHECK_EQUAL(o.coefficient().rows(), 1);
  // The constructor without coefficients
  TestObservationSv o2(Array<double, 1>(0));
  BOOST_CHECK_EQUAL(o2.coefficient().rows(), 0);
}

// Origin: FD0 (DR25). A class above its interface with plain inheritance:
// the interface is at the start of the object, so it can be the base class
// in the Python bindings, and isinstance(pressure_sigma, Pressure) is true.
// A cast down from a virtual base doesn't compile.
template<class Base, class Derived>
concept PlainBase = requires(Base* B) { static_cast<Derived*>(B); };
static_assert(PlainBase<AbsorberVmr, AbsorberVmrLevelScaled>);
static_assert(PlainBase<AerosolExtinction, AerosolShapeGaussian>);
static_assert(PlainBase<AerosolProperty, AerosolPropertyHdf>);
static_assert(PlainBase<Ground, GroundLambertianPiecewise>);
static_assert(PlainBase<Ground, GroundBrdfVeg>);
static_assert(PlainBase<InstrumentCorrection, EmpiricalOrthogonalFunction>);
static_assert(PlainBase<InstrumentCorrection, RadianceScalingSvFit>);
static_assert(PlainBase<InstrumentCorrection, RadianceScalingSvMusesFit>);
static_assert(PlainBase<RadianceScaling, RadianceScalingSvMusesFit>);
static_assert(PlainBase<Observation, ObservationSvImpBase>);
static_assert(PlainBase<Pressure, PressureWithCloudHandling>);
static_assert(PlainBase<SampleGrid, DispersionPolynomial>);
static_assert(PlainBase<SpectrumEffect, FluorescenceEffect>);
static_assert(PlainBase<SpectrumEffect, RamanSiorisEffect>);
static_assert(PlainBase<StokesCoefficient, StokesCoefficientFraction>);
static_assert(PlainBase<SurfaceTemperature, SurfaceTemperatureDirect>);
static_assert(PlainBase<Temperature, TemperatureLevelOffset>);

BOOST_AUTO_TEST_CASE(interface_at_start)
{
  Array<double, 1> c(2);
  c = 1.0, 0.0;
  auto at_start = [](const auto& Obj, const auto& Base) {
    return static_cast<const void*>(&Obj) == static_cast<const void*>(&Base);
  };
  TestTemperature t(c);
  BOOST_CHECK(at_start(t, static_cast<const Temperature&>(t)));
  TestObservationSv o(c);
  BOOST_CHECK(at_start(o, static_cast<const Observation&>(o)));
  RadianceScalingSvMusesFit r(c, DoubleWithUnit(1, units::micron), "A");
  BOOST_CHECK(at_start(r, static_cast<const InstrumentCorrection&>(r)));
  BOOST_CHECK(at_start(r, static_cast<const RadianceScaling&>(r)));
}

// Origin: FD2 (DC3). One mapping given to two objects: the second one's
// values replaced those the first doesn't retrieve.
BOOST_AUTO_TEST_CASE(mapping_shared_by_two_objects)
{
  Array<int, 1> ind(2);
  ind = 0, 2;
  auto at = boost::make_shared<StateMappingAtIndexes>(ind);
  std::vector<boost::shared_ptr<StateMapping>> maps = {
      boost::make_shared<StateMappingLinear>(), at};
  auto comp = boost::make_shared<StateMappingComposite>(maps);
  Array<double, 1> a(3), b(3);
  a = 1, 2, 3;
  b = 10, 20, 30;
  for(const boost::shared_ptr<StateMapping>& m :
      std::vector<boost::shared_ptr<StateMapping>>{at, comp}) {
    TestTemperature ta(a, m);
    TestTemperature tb(b, m);
    BOOST_CHECK_MATRIX_CLOSE(ta.mapped_state().value(), a);
    BOOST_CHECK_MATRIX_CLOSE(tb.mapped_state().value(), b);
  }
}

BOOST_AUTO_TEST_SUITE_END()

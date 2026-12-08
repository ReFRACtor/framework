#include "instrument.h"
#include "instrument_correction.h"
#include "spectrum_effect.h"
#include "spectrum_effect_imp_base.h"
#include "stokes_coefficient.h"
#include "stokes_coefficient_imp_base.h"
#include "stokes_coefficient_fraction.h"
#include "sample_grid.h"
#include "sample_grid_imp_base.h"
#include "radiance_scaling_linear_fit.h"
#include "serialize_all_instances.h"
#include "state_vector.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"
#include "observer_count_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";
const std::string fluor = "fluorescence_example_config.bin.gz";

// Smallest concrete SpectrumEffectImpBase, made with the scalar
// constructor.
class TestEffect : public SpectrumEffectImpBase {
public:
  TestEffect(double C)
    : SpectrumEffectImpBase(C, boost::make_shared<StateMappingLinear>()) {}
  virtual ~TestEffect() {}
  virtual void apply_effect(Spectrum&, const ForwardModelSpectralGrid&) const {}
  virtual boost::shared_ptr<SpectrumEffect> clone() const
  { return boost::make_shared<TestEffect>(coeff(0).value()); }
  virtual std::string name() const { return "test_effect"; }
  virtual std::string sub_state_identifier() const { return "test_effect"; }
};

// Smallest concrete SampleGridImpBase, made with the array constructor.
class TestGrid : public SampleGridImpBase {
public:
  TestGrid(const Array<double, 1>& C) : SampleGridImpBase(C) {}
  virtual ~TestGrid() {}
  virtual boost::shared_ptr<SampleGrid> clone() const
  { return boost::make_shared<TestGrid>(coeff.value()); }
  virtual SpectralDomain sample_grid() const
  { return SpectralDomain(coeff.value(), units::micron); }
  virtual std::string sub_state_identifier() const { return "test_grid"; }
};

boost::shared_ptr<StokesCoefficientFraction> fraction()
{
  Array<double, 2> s(3, 4);
  s = 0.5, 0.5, 0, 0,
      0.5, 0.4, 0, 0,
      0.5, 0.3, 0, 0;
  Array<double, 1> c(3);
  c = 0.1, 0.2, 0.3;
  return boost::make_shared<StokesCoefficientFraction>(s, c);
}
}

BOOST_FIXTURE_TEST_SUITE(instrument, GlobalFixture)

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(instrument_defaults)
{
  boost::shared_ptr<Instrument> i =
    fixture_find<Instrument>(lamb, "IlsInstrument");
  BOOST_CHECK_EQUAL(base_print<Instrument>(*i), "Instrument");
  check_add_remove_observer<Instrument>(*i);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(instrument_correction_defaults)
{
  Array<double, 1> d(5);
  for(int k = 0; k < 5; ++k)
    d(k) = 1.0 + 0.01 * k;
  RadianceScalingLinearFit c(SpectralRange(d, Unit("W / cm^2 / sr / cm^-1")),
                             DoubleWithUnit(0.77, units::micron), "ABO2");
  BOOST_CHECK_EQUAL(base_print<InstrumentCorrection>(c),
                    "InstrumentCorrection");
  check_add_remove_observer<InstrumentCorrection>(c);
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(spectrum_effect)
{
  boost::shared_ptr<SpectrumEffect> e =
    fixture_find<SpectrumEffect>(fluor, "FluorescenceEffect");
  check_add_remove_observer<SpectrumEffect>(*e);
  TestEffect t(0.25);
  BOOST_CHECK_EQUAL(base_print<SpectrumEffectImpBase>(t),
                    "SpectrumEffectImpBase");
  BOOST_CHECK_CLOSE(t.coefficient()(0).value(), 0.25, 1e-12);
  BOOST_CHECK_EQUAL(t.name(), "test_effect");
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(stokes_coefficient)
{
  boost::shared_ptr<StokesCoefficientFraction> s = fraction();
  BOOST_CHECK_EQUAL(base_print<StokesCoefficient>(*s), "StokesCoefficient");
  BOOST_CHECK_EQUAL(base_print<StokesCoefficientImpBase>(*s),
                    "StokesCoefficientImpBase");
  check_add_remove_observer<StokesCoefficient>(*s);
  REFRACTOR_CHECK_SNAPSHOT("stokes_coefficient", s->stokes_coefficient().value());
  // Writing the class through the generic archive
  boost::shared_ptr<GenericObject> g = s;
  boost::shared_ptr<StokesCoefficient> r =
    boost::dynamic_pointer_cast<StokesCoefficient>
    (serialize_read_binary(serialize_write_binary(g)));
  BOOST_REQUIRE(r);
  // Not calling stokes_coefficient() on the copy: bug 82 (the cache isn't
  // saved, Debug aborts)
}

// Origin: plan FT9 step 4b
BOOST_AUTO_TEST_CASE(sample_grid)
{
  boost::shared_ptr<SampleGrid> g =
    fixture_find<SampleGrid>(lamb, "DispersionPolynomial");
  check_add_remove_observer<SampleGrid>(*g);
  BOOST_CHECK_EQUAL(base_print<SampleGrid>(*g), "SampleGrid");
  Array<double, 1> c(2);
  c = 0.76, 0.77;
  TestGrid t(c);
  BOOST_CHECK_EQUAL(base_print<SampleGridImpBase>(t), "SampleGridImpBase");
  BOOST_CHECK_MATRIX_CLOSE_TOL(t.sample_grid().data(), c, 1e-12);
}

BOOST_AUTO_TEST_SUITE_END()

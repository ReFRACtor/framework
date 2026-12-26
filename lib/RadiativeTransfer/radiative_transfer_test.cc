// The interface classes RadiativeTransfer, RadiativeTransferFixedStokesCoefficient,
// RadiativeTransferRetrievable and RadiativeTransferImpBase.
#include "radiative_transfer.h"
#include "radiative_transfer_fixed_stokes_coefficient.h"
#include "radiative_transfer_imp_base.h"
#include "lidort_fixture.h"
#include "observer_count_test_support.h"
#include "state_vector.h"
#include "fe_disable_exception.h"
#include "unit_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
// Smallest concrete RadiativeTransferImpBase: one coefficient, which is
// the reflectance at every wavenumber (the base class has no
// implementation in the library, subclasses are in Python).
class TestRt : public RadiativeTransferImpBase {
public:
  TestRt() = default;
  explicit TestRt(const Array<double, 1>& C) : RadiativeTransferImpBase(C) {}
  ~TestRt() override = default;
  int number_stokes() const override { return 1; }
  int number_spectrometer() const override { return 1; }
  boost::shared_ptr<Spectrum> reflectance_ptr(const SpectralDomain& D, int,
                                              bool) const override
  {
    Array<double, 1> r(D.data().rows());
    r = coefficient().value()(0);
    return boost::make_shared<Spectrum>(D, SpectralRange(r, units::inv_sr));
  }
  Array<double, 2> stokes(const SpectralDomain& D, int) const override
  {
    Array<double, 2> r(D.data().rows(), 1);
    r = coefficient().value()(0);
    return r;
  }
  ArrayAd<double, 2> stokes_and_jacobian(const SpectralDomain& D,
                                         int) const override
  {
    return ArrayAd<double, 2>(stokes(D, 0));
  }
  std::string sub_state_identifier() const override { return "test_rt"; }
};
}

BOOST_FIXTURE_TEST_SUITE(radiative_transfer, LidortLambertianFixture)

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(base_defaults)
{
  // What RadiativeTransfer itself prints and lists (the qualified calls
  // run its version, which LidortRt overrides)
  BOOST_CHECK_EQUAL(base_print<RadiativeTransfer>(*lidort_rt),
                    "RadiativeTransfer");
  BOOST_CHECK_EQUAL(lidort_rt->RadiativeTransfer::subobject_list().size(), 0u);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(fixed_stokes_coefficient_observers)
{
  FeDisableException disable_fp;
  CountObserver<std::vector<boost::shared_ptr<NamedSpectrum>>> c;
  lidort_rt->RadiativeTransferFixedStokesCoefficient::add_observer(c);
  // The A band, inside the reduced and the full ABSCO tables
  Array<double, 1> wn(1);
  wn = 13145.0;
  lidort_rt->reflectance(wn, 0, true);
  BOOST_CHECK_EQUAL(c.n_update, 1);
  lidort_rt->RadiativeTransferFixedStokesCoefficient::remove_observer(c);
  lidort_rt->reflectance(wn, 0, true);
  BOOST_CHECK_EQUAL(c.n_update, 1);
}

// Origin: plan FT9 step 4d
BOOST_AUTO_TEST_CASE(imp_base_and_retrievable)
{
  Array<double, 1> coeff(1);
  coeff = 0.25;
  TestRt rt(coeff);
  BOOST_CHECK_EQUAL(rt.coefficient().rows(), 1);
  BOOST_CHECK_EQUAL(base_print<RadiativeTransferImpBase>(rt),
                    "RadiativeTransferImpBase");
  BOOST_CHECK_EQUAL(base_print<RadiativeTransferRetrievable>(rt),
                    "RadiativeTransferRetrievable");
  std::ostringstream os;
  os << rt;
  BOOST_CHECK_EQUAL(os.str(), "RadiativeTransferImpBase");
  check_add_remove_observer<RadiativeTransferRetrievable>(rt);
  // reflectance gives what reflectance_ptr gives
  Array<double, 1> wn(2);
  wn = 13145.0, 13146.0;
  SpectralDomain sd(wn, units::inv_cm);
  Spectrum s = rt.reflectance(sd, 0);
  BOOST_CHECK_EQUAL(s.spectral_range().data().rows(), 2);
  BOOST_CHECK_EQUAL(s.spectral_range().data()(1), 0.25);
  // The state vector sets the coefficient
  StateVector sv;
  sv.add_observer(rt);
  Array<double, 1> x(1);
  x = 0.5;
  sv.update_state(x);
  BOOST_CHECK_EQUAL(rt.reflectance(sd, 0).spectral_range().data()(0), 0.5);
  // The default constructor, then init
  TestRt rt0;
  BOOST_CHECK_EQUAL(rt0.coefficient().rows(), 0);
  rt0.init(coeff);
  BOOST_CHECK_EQUAL(rt0.coefficient().rows(), 1);
}

BOOST_AUTO_TEST_SUITE_END()

#include "stacked_radiance_mixin.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
class TestStacked : public StackedRadianceMixin {
public:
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
    Array<double, 1> r(spectral_domain(i).rows());
    r = 10.0 * (i + 1);
    return Spectrum(spectral_domain(i), SpectralRange(r, units::dimensionless));
  }
};
// Channels without pixels
class TestStackedEmpty : public StackedRadianceMixin {
public:
  int num_channels() const override { return 2; }
  SpectralDomain spectral_domain(int) const override
  {
    return SpectralDomain(Array<double, 1>(0), units::micron);
  }
  Spectrum radiance(int i,
                    [[maybe_unused]] bool skip_jacobian = false) const override
  {
    Array<double, 1> r(0);
    return Spectrum(spectral_domain(i), SpectralRange(r, units::dimensionless));
  }
};

// Channels with Jacobians of a different number of variables
class TestStackedJacobian : public StackedRadianceMixin {
public:
  int num_channels() const override { return 2; }
  SpectralDomain spectral_domain(int) const override
  {
    Array<double, 1> w(2);
    w = 1.0, 2.0;
    return SpectralDomain(w, units::micron);
  }
  Spectrum radiance(int i,
                    [[maybe_unused]] bool skip_jacobian = false) const override
  {
    ArrayAd<double, 1> r(2, 2 + i);
    r.value() = 1.0;
    r.jacobian() = 0.0;
    return Spectrum(spectral_domain(i), SpectralRange(r, units::dimensionless));
  }
};
}

BOOST_FIXTURE_TEST_SUITE(stacked_radiance_mixin, GlobalFixture)

// Origin: plan FT9 step 4a
BOOST_AUTO_TEST_CASE(stacked)
{
  TestStacked s;
  SpectralDomain sd = s.spectral_domain_all();
  REFRACTOR_CHECK_SNAPSHOT("domain_all", sd.data());
  BOOST_CHECK_EQUAL(sd.rows(), 5);
  Spectrum r = s.radiance_all();
  REFRACTOR_CHECK_SNAPSHOT("radiance_all", r.spectral_range().data());
  BOOST_CHECK_EQUAL(s.print_to_string(), "StackedRadianceMixin");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(argument_checks)
{
  // No pixels in any of the channels
  TestStackedEmpty e;
  CHECK_THROW_EXCEPTION_CONTAINS(
      e.radiance_all(),
      "Measured radiance Spectrum empty, pixel ranges must be empty");
  CHECK_THROW_EXCEPTION_CONTAINS(
      e.spectral_domain_all(),
      "Measured radiance Spectrum empty, pixel ranges must be empty");
  // The Jacobians of the channels have the same variables
  TestStackedJacobian j;
  CHECK_THROW_EXCEPTION_CONTAINS(
      j.radiance_all(),
      "Spectrum Jacobians need to be constant or all the same size");
}

BOOST_AUTO_TEST_SUITE_END()

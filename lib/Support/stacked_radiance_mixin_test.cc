#include "stacked_radiance_mixin.h"
#include "unit_test_support.h"
#include "snapshot_test_support.h"

using namespace FullPhysics;
using namespace blitz;

namespace {
class TestStacked : public StackedRadianceMixin {
public:
  virtual int num_channels() const { return 2; }
  virtual SpectralDomain spectral_domain(int i) const
  {
    Array<double, 1> w(i == 0 ? 3 : 2);
    if(i == 0)
      w = 1.0, 2.0, 3.0;
    else
      w = 4.0, 5.0;
    return SpectralDomain(w, units::micron);
  }
  virtual Spectrum radiance(int i, bool UNUSED(skip_jacobian) = false) const
  {
    Array<double, 1> r(spectral_domain(i).rows());
    r = 10.0 * (i + 1);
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

BOOST_AUTO_TEST_SUITE_END()

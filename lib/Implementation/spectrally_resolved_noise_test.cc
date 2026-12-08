#include "unit_test_support.h"
#include "expected_failure_support.h"
#include "spectrally_resolved_noise.h"
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

// Origin: plan FT4, triage B1 (DR4). The test was never built: it used a
// GosatNoiseModel (gosat_noise_model.h) that no longer exists. The base
// model is now a small one written here.

namespace {
// A noise model whose uncertainty is a fixed array per band, returned as
// a blitz Array sharing the stored data (as a model holding its values
// would; BadSampleNoiseModel's test does the same).
class FixedNoiseModel : public NoiseModel {
public:
  FixedNoiseModel(const std::vector<Array<double, 1> >& U) : u(U) {}
  virtual Array<double, 1> uncertainty(int Spec_index,
                                      const Array<double, 1>& UNUSED(Radiance))
    const
  { return u[Spec_index]; }
  virtual void print(std::ostream& Os) const { Os << "FixedNoiseModel"; }
  std::vector<Array<double, 1> > u;
};

// A noise model that makes a new array on each call: sqrt of the
// radiance.
class SqrtNoiseModel : public NoiseModel {
public:
  virtual Array<double, 1> uncertainty(int UNUSED(Spec_index),
                                      const Array<double, 1>& Radiance) const
  { Array<double, 1> res(sqrt(Radiance)); return res; }
  virtual void print(std::ostream& Os) const { Os << "SqrtNoiseModel"; }
};
}

BOOST_FIXTURE_TEST_SUITE(spectrally_resolved_noise, GlobalFixture)

BOOST_AUTO_TEST_CASE(base)
{
  boost::shared_ptr<NoiseModel> base_noise(new SqrtNoiseModel);
  SpectrallyResolvedNoise spec_noise(base_noise);

  std::vector<Array<double,1> > rad;
  for(int sz : {5, 7, 3}) {
    Array<double, 1> r(sz);
    for(int i = 0; i < sz; ++i)
      r(i) = 4.0 + i;
    rad.push_back(r);
  }

  // The uncertainty is passed through if no coefficients are set
  for(int spec_idx = 0; spec_idx < (int) rad.size(); spec_idx++)
    BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(spec_idx, rad[spec_idx]),
                                 base_noise->uncertainty(spec_idx, rad[spec_idx]),
                                 1e-14);

  // Coefficients for band 1 only: band 1 scaled element by element,
  // bands 0 and 2 still passed through.
  Array<double, 1> coeffs(7);
  coeffs = 1, 2, 3, 4, 5, 6, 7;
  spec_noise.set_noise_coefficients(1, coeffs);
  Array<double, 1> expect(sqrt(rad[1]) * coeffs);
  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(1, rad[1]), expect, 1e-14);
  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(0, rad[0]),
                               base_noise->uncertainty(0, rad[0]), 1e-14);
  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(2, rad[2]),
                               base_noise->uncertainty(2, rad[2]), 1e-14);

  // Coefficients for band 2, set after band 1 (any order), and band 0
  // set last
  for(int spec_idx : {2, 0}) {
    double scaling = (spec_idx + 1) / 100.0;
    Array<double, 1> c(rad[spec_idx].rows());
    c = scaling;
    spec_noise.set_noise_coefficients(spec_idx, c);
    Array<double, 1> e(sqrt(rad[spec_idx]) * scaling);
    BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(spec_idx, rad[spec_idx]),
                                 e, 1e-14);
  }
  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(1, rad[1]), expect, 1e-14);

  // An empty coefficient array means "pass through" again
  spec_noise.set_noise_coefficients(1, Array<double, 1>());
  BOOST_CHECK_MATRIX_CLOSE_TOL(spec_noise.uncertainty(1, rad[1]),
                               base_noise->uncertainty(1, rad[1]), 1e-14);

  std::ostringstream os;
  os << spec_noise;
  BOOST_CHECK(os.str().find("Spectrally Resolved Noise") != std::string::npos);
  BOOST_CHECK(os.str().find("[2]: 3") != std::string::npos);
}

// bug 119: SpectrallyResolvedNoise::uncertainty
// (spectrally_resolved_noise.cc:35-37) scales the base model's result in
// place. A base model that returns its stored array (a blitz Array
// returned by value shares the data) gets its own values multiplied, so
// each call scales again: the second call gives the uncertainty times the
// coefficients squared, and the base model's uncertainty has changed.
// BadSampleNoiseModel writes into a new array instead.
BOOST_AUTO_TEST_CASE(base_model_not_changed,
                     *boost::unit_test::expected_failures(2))
{
  Array<double, 1> u0(3);
  u0 = 1, 2, 3;
  boost::shared_ptr<FixedNoiseModel> base_noise
    (new FixedNoiseModel({u0.copy()}));
  SpectrallyResolvedNoise spec_noise(base_noise);
  Array<double, 1> c(3);
  c = 10;
  spec_noise.set_noise_coefficients(0, c);
  Array<double, 1> rad(3);
  rad = 0;
  Array<double, 1> expect(u0 * 10.0);
  Array<double, 1> first(spec_noise.uncertainty(0, rad).copy());
  Array<double, 1> second(spec_noise.uncertainty(0, rad).copy());
  // The first call is right; the second and the base model are not.
  BOOST_CHECK_MATRIX_CLOSE_TOL(first, expect, 1e-14);
  BOOST_CHECK_MATRIX_CLOSE_TOL(second, expect, 1e-14);
  BOOST_CHECK_MATRIX_CLOSE_TOL(base_noise->uncertainty(0, rad), u0, 1e-14);
  check_expected_failures(2);
}

BOOST_AUTO_TEST_SUITE_END()

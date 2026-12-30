#include "ils_fast_apply.h"
#include "unit_test_support.h"
#include "hdf_file.h"
#include "sample_grid_spectral_domain.h"
#include "deep_copy.h"
#include <complex>
#include <numbers>

using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ils_fast_apply, GlobalFixture)

BOOST_AUTO_TEST_CASE(omi_muses_case)
{
  // Extract expected values and inputs
  HdfFile inp_vals(test_data_dir() +
                   "expected/ils_fast_apply/omi_muses_case.h5");

  Array<double, 2> svh_isrf_fft_real =
      inp_vals.read_field<double, 2>("ILS_Parameters/svh_isrf_fft_real");
  Array<double, 2> svh_isrf_fft_imag =
      inp_vals.read_field<double, 2>("ILS_Parameters/svh_isrf_fft_imag");
  Array<double, 2> scaled_uh_isrf =
      inp_vals.read_field<double, 2>("ILS_Parameters/scaled_uh_isrf");
  Array<int, 1> extract_indices =
      inp_vals.read_field<int, 1>("ILS_Parameters/extract_indices");

  Array<double, 1> mono_grid =
      inp_vals.read_field<double, 1>("Monochromatic/grid");
  Array<double, 1> mono_rad =
      inp_vals.read_field<double, 1>("Monochromatic/radiance");
  Array<double, 2> mono_jac =
      inp_vals.read_field<double, 2>("Monochromatic/jacobian");

  Array<double, 1> conv_expt_grid =
      inp_vals.read_field<double, 1>("Convolved/grid");
  Array<double, 1> conv_expt_rad =
      inp_vals.read_field<double, 1>("Convolved/radiance");
  Array<double, 2> conv_expt_jac =
      inp_vals.read_field<double, 2>("Convolved/jacobian");

  // Some hard coded values
  std::string band_name = "Band_1";
  DoubleWithUnit high_res_ext = DoubleWithUnit(0.315, units::nm);

  // Set up SampleGrid object
  SpectralDomain conv_sd(conv_expt_grid, units::nm);
  boost::shared_ptr<SampleGridSpectralDomain> samp_grid(
      new SampleGridSpectralDomain(conv_sd, band_name));

  // Create IlsFastApply object
  IlsFastApply ils =
      IlsFastApply(scaled_uh_isrf, svh_isrf_fft_real, svh_isrf_fft_imag,
                   extract_indices, samp_grid, high_res_ext, band_name);

  // Create a pixel list that references all samples on the convolved grid
  std::vector<int> pixel_list;
  pixel_list.reserve(static_cast<std::size_t>(conv_expt_grid.rows()));
  for(int i = 0; i < conv_expt_grid.rows(); i++) {
    pixel_list.push_back(i);
  }

  // Convert mono grid units to wavenumbers to meet interface requirements
  Array<double, 1> mono_wn = ArrayWithUnit<double, 1>(mono_grid, units::nm)
                                 .convert_wave(units::inv_cm)
                                 .value;

  // Apply ILS convolution for no jacobian case
  Array<double, 1> conv_calc_rad = ils.apply_ils(mono_wn, mono_rad, pixel_list);

  BOOST_CHECK_MATRIX_CLOSE_TOL(conv_expt_rad, conv_calc_rad, 1e-10);

  // Apply ILS convolution for jacobian case
  ArrayAd<double, 1> mono_rad_jac(mono_rad, mono_jac);

  ArrayAd<double, 1> conv_calc_rad_jac =
      ils.apply_ils(mono_wn, mono_rad_jac, pixel_list);

  BOOST_CHECK_MATRIX_CLOSE_TOL(conv_expt_rad, conv_calc_rad_jac.value(), 1e-10);
  BOOST_CHECK_MATRIX_CLOSE_TOL(conv_expt_jac, conv_calc_rad_jac.jacobian(),
                               1e-10);
}

// Origin: plan FT4, triage D5 (refractor-muses constructs IlsFastApply).
// A made-up instrument line shape that is the same for every pixel
// (shifted), as two components, so the FFT convolution can be checked
// against the direct sum
//   conv(p) = sum_s uh(p, s) sum_j k_s((e_p - j) mod N) r(j),
// with e_p the extract index of pixel p and N the FFT size.
namespace {
struct FastApplyCase {
  FastApplyCase()
    : uh(npix, nsv), kr(n, nsv), ki(n, nsv), kern(n, nsv), extract(npix),
      rad(nhr)
  {
    extract = 10, 15, 20, 25, 30;
    kern = 0;
    for(int m = -6; m <= 6; ++m) {
      int idx = (m + n) % n;
      kern(idx, 0) = exp(-m * m / 8.0);
      kern(idx, 1) = m * exp(-m * m / 4.0);
    }
    for(int p = 0; p < npix; ++p) {
      uh(p, 0) = 1.0 + 0.01 * p;
      uh(p, 1) = 0.1 * (p - 2);
    }
    // The FFT of each kernel, by the definition GSL uses (forward,
    // exp(-2 pi i j k / N)).
    for(int s = 0; s < nsv; ++s)
      for(int k = 0; k < n; ++k) {
        std::complex<double> v(0, 0);
        for(int j = 0; j < n; ++j)
          v += kern(j, s) * std::exp(std::complex<double>(
                                0, -2 * std::numbers::pi * j * k / n));
        kr(k, s) = v.real();
        ki(k, s) = v.imag();
      }
    for(int j = 0; j < nhr; ++j)
      rad(j) = 1 + 0.3 * sin(0.4 * j) + 0.01 * j;
    Array<double, 1> g(npix);
    g = 500, 501, 502, 503, 504;
    grid = boost::make_shared<SampleGridSpectralDomain>(
        SpectralDomain(g, units::nm), "Band_1");
  }
  Array<double, 1> direct(const Array<double, 1>& R,
                          const std::vector<int>& Plist) const
  {
    Array<double, 1> res(static_cast<int>(Plist.size()));
    res = 0;
    for(int i = 0; i < static_cast<int>(Plist.size()); ++i) {
      int p = Plist[static_cast<std::size_t>(i)];
      for(int s = 0; s < nsv; ++s) {
        double c = 0;
        for(int j = 0; j < R.rows(); ++j)
          c += kern(((extract(p) - j) % n + n) % n, s) * R(j);
        res(i) += uh(p, s) * c;
      }
    }
    return res;
  }
  IlsFastApply ils() const
  {
    return IlsFastApply(uh, kr, ki, extract, grid,
                        DoubleWithUnit(0.3, units::nm), "Band_1");
  }
  int n{64}, nhr{40}, npix{5}, nsv{2};
  Array<double, 2> uh, kr, ki, kern;
  Array<int, 1> extract;
  Array<double, 1> rad;
  boost::shared_ptr<SampleGrid> grid;
};
}

BOOST_AUTO_TEST_CASE(direct_convolution)
{
  FastApplyCase c;
  auto ils = boost::make_shared<IlsFastApply>(
      c.uh, c.kr, c.ki, c.extract, c.grid, DoubleWithUnit(0.3, units::nm),
      "Band_1");
  std::vector<int> plist = {0, 1, 2, 3, 4};
  Array<double, 1> wn(c.nhr);
  wn = 20000 - tensor::i;
  Array<double, 1> expect = c.direct(c.rad, plist);
  BOOST_CHECK_MATRIX_CLOSE_TOL(ils->apply_ils(wn, c.rad, plist), expect, 1e-12);
  // The pixels in another order.
  std::vector<int> plist2 = {4, 2, 0, 1, 3};
  BOOST_CHECK_MATRIX_CLOSE_TOL(ils->apply_ils(wn, c.rad, plist2),
                               c.direct(c.rad, plist2), 1e-12);
  // The Jacobian is the convolution of each column.
  ArrayAd<double, 1> radad(c.nhr, 2);
  radad.value() = c.rad;
  for(int j = 0; j < c.nhr; ++j) {
    radad.jacobian()(j, 0) = cos(0.2 * j);
    radad.jacobian()(j, 1) = 0.5;
  }
  ArrayAd<double, 1> res = ils->apply_ils(wn, radad, plist);
  BOOST_CHECK_MATRIX_CLOSE_TOL(res.value(), expect, 1e-12);
  for(int k = 0; k < 2; ++k)
    BOOST_CHECK_MATRIX_CLOSE_TOL(
        res.jacobian()(Range::all(), k),
        c.direct(Array<double, 1>(radad.jacobian()(Range::all(), k).copy()),
                 plist),
        1e-12);
  // The accessors and the copy.
  BOOST_CHECK_EQUAL(ils->band_name(), "Band_1");
  BOOST_CHECK_MATRIX_CLOSE(ils->pixel_grid().data(),
                           c.grid->pixel_grid().data());
  BOOST_CHECK_CLOSE(ils->high_res_extension().value, 0.3, 1e-12);
  boost::shared_ptr<Ils> cl = deep_copy(ils);
  BOOST_CHECK_MATRIX_CLOSE_TOL(cl->apply_ils(wn, c.rad, plist), expect, 1e-12);
  BOOST_CHECK(ils->print_to_string().find("IlsFastApply") == 0);
  BOOST_CHECK(ils->print_to_string().contains("Band_1"));
}

BOOST_AUTO_TEST_CASE(bad_input)
{
  FastApplyCase c;
  DoubleWithUnit ext(0.3, units::nm);
  Array<int, 1> ex4(4);
  ex4 = 10, 15, 20, 25;
  BOOST_CHECK_THROW(IlsFastApply(c.uh, c.kr, c.ki, ex4, c.grid, ext, "B"),
                    Exception);
  Array<double, 2> kr1(c.n, 1), kr_short(c.n - 1, 2);
  kr1 = 0;
  kr_short = 0;
  BOOST_CHECK_THROW(IlsFastApply(c.uh, kr1, kr1, c.extract, c.grid, ext, "B"),
                    Exception);
  BOOST_CHECK_THROW(
      IlsFastApply(c.uh, c.kr, kr_short, c.extract, c.grid, ext, "B"),
      Exception);
  BOOST_CHECK_THROW(IlsFastApply(c.uh, c.kr, kr1, c.extract, c.grid, ext, "B"),
                    Exception);
  // The pixel list must have every pixel.
  auto ils = boost::make_shared<IlsFastApply>(c.uh, c.kr, c.ki, c.extract,
                                              c.grid, ext, "B");
  Array<double, 1> wn(c.nhr);
  wn = 1;
  std::vector<int> plist = {0, 1, 2};
  BOOST_CHECK_THROW(ils->apply_ils(wn, c.rad, plist), Exception);
}

BOOST_AUTO_TEST_SUITE_END()

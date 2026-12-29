#include "ils_instrument.h"
#include "ils_grating.h"
#include "hdf_file.h"
#include "dispersion_polynomial.h"
#include "sample_grid_spectral_domain.h"
#include "ils_table.h"
#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "accumulated_timer.h"
#include "observer_count_test_support.h"
#include "snapshot_test_support.h"
#include "empirical_orthogonal_function.h"
#include "radiance_scaling_sv_fit.h"
#include "radiance_scaling_sv_muses_fit.h"
#include <iostream>
#include <functional>
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(ils_instrument, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  Array<double, 1> disp_coeff(2);
  boost::shared_ptr<IlsTableLinear> ils_tab(
      new IlsTableLinear(hf, 0, "A-Band"));

  disp_coeff = 1.28695614e+04, 1.99492886e-01;
  firstIndex i1;
  Array<double, 1> disp_var_1(1805);
  disp_var_1 = i1 + 1;

  boost::shared_ptr<DispersionPolynomial> d(new DispersionPolynomial(
      disp_coeff, units::inv_cm, disp_var_1, ils_tab->band_name()));

  std::vector<boost::shared_ptr<Ils>> ils;
  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(d, ils_tab)));

  ils_tab.reset(new IlsTableLinear(hf, 1, "WC-Band"));

  disp_coeff = 5.74982835e+03, 1.99492886e-01;
  Array<double, 1> disp_var_2(3508);
  disp_var_2 = i1 + 1;

  d.reset(new DispersionPolynomial(disp_coeff, units::inv_cm, disp_var_2,
                                   ils_tab->band_name()));
  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(d, ils_tab)));

  ils_tab.reset(new IlsTableLinear(hf, 2, "SC-Band"));

  disp_coeff = 4.74980283e+03, 1.99492886e-01;
  Array<double, 1> disp_var_3(2005);
  disp_var_3 = i1 + 1;

  d.reset(new DispersionPolynomial(disp_coeff, units::inv_cm, disp_var_3,
                                   ils_tab->band_name()));

  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(d, ils_tab)));

  IlsInstrument inst(ils);
  StateVector sv;
  sv.add_observer(inst);
  Array<double, 1> x(4);
  x = 1.28695614e+04, 5.74982835e+03, 4.74980283e+03, 0;
  sv.update_state(x);

  std::vector<int> plist;
  // Arbitrary list of pixels.
  plist.push_back(403);
  plist.push_back(405);
  for(int i = 407; i <= 414; ++i)
    plist.push_back(i);

  IfstreamCs expected(test_data_dir() + "expected/ils_grating/basic");
  Array<double, 1> wn_in, rad_hres_in, rad_out_expect;
  expected >> wn_in >> rad_hres_in >> rad_out_expect;
  SpectralDomain sd(wn_in, units::inv_cm);
  SpectralRange sr(rad_hres_in, units::dimensionless); // Ignore units
  BOOST_CHECK_MATRIX_CLOSE(
      inst.apply_instrument_model(Spectrum(sd, sr), plist, 0)
          .spectral_range()
          .data(),
      rad_out_expect);

  Array<double, 2> jac_rad_fake(rad_hres_in.rows(), 4);
  jac_rad_fake = 0;
  jac_rad_fake(Range::all(), 3) = rad_hres_in;
  ArrayAd<double, 1> rad_hres_in2(rad_hres_in, jac_rad_fake);
  SpectralRange sr2(rad_hres_in2, units::dimensionless); // Ignore units
  BOOST_CHECK_MATRIX_CLOSE(
      inst.apply_instrument_model(Spectrum(sd, sr), plist, 0)
          .spectral_range()
          .data(),
      rad_out_expect);
  Array<double, 2> jac =
      inst.apply_instrument_model(Spectrum(sd, sr2), plist, 0)
          .spectral_range()
          .data_ad()
          .jacobian();
  Array<double, 1> v0 = inst.apply_instrument_model(Spectrum(sd, sr2), plist, 0)
                            .spectral_range()
                            .data();
  double epsilon = 1e-3;
  x(0) += epsilon;
  sv.update_state(x);
  Array<double, 1> v1 = inst.apply_instrument_model(Spectrum(sd, sr2), plist, 0)
                            .spectral_range()
                            .data();
  Array<double, 2> jacd(jac.shape());
  jacd = 0;
  jacd(Range::all(), 0) = (v1 - v0) / epsilon;
  x(0) -= epsilon;
  sv.update_state(x);
  rad_hres_in2.value() *= 1 + epsilon;
  SpectralRange sr3(rad_hres_in2, units::dimensionless); // Ignore units
  Array<double, 1> v2 = inst.apply_instrument_model(Spectrum(sd, sr2), plist, 0)
                            .spectral_range()
                            .data();
  jacd(Range::all(), 3) = (v2 - v0) / epsilon;
  BOOST_CHECK_MATRIX_CLOSE(jac, jacd);
}
// Origin: plan FT9 step 4f, bug list row 140
BOOST_AUTO_TEST_CASE(size_mismatch_message)
{
  std::vector<boost::shared_ptr<Ils>> ils;
  std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>> corr(2);
  CHECK_THROW_EXCEPTION_CONTAINS(
      IlsInstrument inst(ils, corr),
      "Ils has 0 entries and Instrument_correction 2");
}

namespace {
// One band of 40 pixels whose only state vector elements belong to the
// instrument, so the radiance that comes in has no Jacobian
struct InstrumentOnly {
  boost::shared_ptr<DispersionPolynomial> disp;
  boost::shared_ptr<IlsInstrument> inst;
  std::vector<int> plist;
  Array<double, 1> wn, rad;

  explicit InstrumentOnly(
      const std::vector<boost::shared_ptr<InstrumentCorrection>>& Correction)
  {
    Array<double, 1> coeff(2), var(40), center(2);
    coeff = 13000, 0.2;
    firstIndex i1;
    var = i1;
    disp = boost::make_shared<DispersionPolynomial>(coeff, units::inv_cm, var,
                                                    "A-Band");
    // A Gaussian of sigma 0.2 on 401 points
    center = 12900, 13100;
    Array<double, 2> dl(2, 401), resp(2, 401);
    secondIndex i2;
    dl = -2 + 0.01 * i2;
    resp = exp(-dl * dl / (2 * 0.2 * 0.2));
    auto func = boost::make_shared<IlsTableLinear>(center, dl, resp, "A-Band");
    inst = boost::make_shared<IlsInstrument>(
        std::vector<boost::shared_ptr<Ils>>{boost::make_shared<IlsGrating>(
            disp, func, DoubleWithUnit(1.5, units::inv_cm))},
        std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>>{
            Correction});
    for(int i = 5; i < 35; i += 3)
      plist.push_back(i);
    wn.resize(1200);
    // The points are between those of the table, whose interpolation has a
    // derivative there
    wn = 12998.003 + 0.01 * i1;
    rad.resize(wn.shape());
    rad = 2 + sin(wn(i1) * 1.3);
  }

  ArrayAd<double, 1> radiance() const
  {
    return inst
        ->apply_instrument_model(
            Spectrum(SpectralDomain(wn, units::inv_cm),
                     SpectralRange(rad, units::dimensionless)),
            plist, 0)
        .spectral_range()
        .data_ad();
  }

  // Compares the Jacobian with finite differences, all of it
  void check(StateVector& Sv, const Array<double, 1>& X,
             const Array<double, 1>& Eps) const
  {
    Sv.update_state(X);
    ArrayAd<double, 1> r(radiance());
    BOOST_REQUIRE_EQUAL(r.number_variable(), X.rows());
    for(int j = 0; j < X.rows(); ++j) {
      Array<double, 1> x(X.copy());
      x(j) += Eps(j);
      Sv.update_state(x);
      Array<double, 1> up(radiance().value().copy());
      x(j) -= 2 * Eps(j);
      Sv.update_state(x);
      Array<double, 1> down(radiance().value().copy());
      Array<double, 1> fd((up - down) / (2 * Eps(j)));
      Array<double, 1> jac(r.jacobian()(Range::all(), j));
      BOOST_TEST_MESSAGE("element " << j << " largest " << max(abs(fd)));
      BOOST_CHECK_GT(max(abs(fd)), 0);
      BOOST_CHECK_MATRIX_CLOSE_TOL(jac, fd, 2e-4 * max(abs(fd)));
    }
    Sv.update_state(X);
  }
};
}

// The radiance had no Jacobian at all if no element of the state vector
// belongs to the RT or a spectrum effect.
// Origin: review pass 1, I1
BOOST_AUTO_TEST_CASE(state_of_dispersion_only)
{
  InstrumentOnly s({});
  StateVector sv;
  sv.add_observer(*s.disp);
  Array<double, 1> x(2), eps(2);
  x = 13000, 0.2;
  eps = 1e-3, 1e-5;
  s.check(sv, x, eps);
}

// Origin: review pass 1, I1
BOOST_AUTO_TEST_CASE(state_of_eof_only)
{
  Array<double, 1> wave(40);
  firstIndex i1;
  wave = 0.01 * (1 + i1);
  auto eof = boost::make_shared<EmpiricalOrthogonalFunction>(
      0.5, ArrayWithUnit<double, 1>(wave, units::dimensionless), 1, "A-Band");
  InstrumentOnly s({eof});
  StateVector sv;
  sv.add_observer(*eof);
  Array<double, 1> x(1), eps(1);
  x = 0.5;
  eps = 1e-3;
  s.check(sv, x, eps);
}

// The scaling's slope is times a wavenumber that depends on the dispersion,
// a term that was left out.
// Origin: review pass 1, I1 and I4
BOOST_AUTO_TEST_CASE(state_of_scaling_and_dispersion)
{
  Array<double, 1> coeff(2);
  coeff = 0.9, 0.05;
  DoubleWithUnit ref(13004, units::inv_cm);
  {
    auto a = boost::make_shared<RadianceScalingSvFit>(coeff, ref, "A-Band");
    InstrumentOnly s({a});
    StateVector sv;
    sv.add_observer(*a);
    Array<double, 1> x(2), eps(2);
    x = coeff;
    eps = 1e-3, 1e-3;
    s.check(sv, x, eps);
  }
  {
    auto b =
        boost::make_shared<RadianceScalingSvMusesFit>(coeff, ref, "A-Band");
    InstrumentOnly s({b});
    StateVector sv;
    sv.add_observer(*b);
    Array<double, 1> x(2), eps(2);
    x = coeff;
    eps = 1e-3, 1e-3;
    s.check(sv, x, eps);
  }
  {
    auto a = boost::make_shared<RadianceScalingSvFit>(coeff, ref, "A-Band");
    InstrumentOnly s({a});
    StateVector sv;
    sv.add_observer(*s.disp);
    sv.add_observer(*a);
    Array<double, 1> x(4), eps(4);
    x = 13000, 0.2, 0.9, 0.05;
    eps = 1e-3, 1e-5, 1e-3, 1e-3;
    s.check(sv, x, eps);
  }
  {
    auto b =
        boost::make_shared<RadianceScalingSvMusesFit>(coeff, ref, "A-Band");
    InstrumentOnly s({b});
    StateVector sv;
    sv.add_observer(*s.disp);
    sv.add_observer(*b);
    Array<double, 1> x(4), eps(4);
    x = 13000, 0.2, 0.9, 0.05;
    eps = 1e-3, 1e-5, 1e-3, 1e-3;
    s.check(sv, x, eps);
  }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ils_instrument_static, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(basic_static_test)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils_tab(
      new IlsTableLinear(hf, 0, "A-Band"));
  IfstreamCs sd_in_data(test_data_dir() +
                        "expected/dispersion_polynomial/gosat");
  Array<double, 1> pwn_in;
  sd_in_data >> pwn_in;
  SpectralDomain sd_in(pwn_in, units::inv_cm);
  boost::shared_ptr<SampleGridSpectralDomain> sg(
      new SampleGridSpectralDomain(sd_in, ils_tab->band_name()));
  std::vector<boost::shared_ptr<Ils>> ils;
  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(sg, ils_tab)));

  IlsInstrument inst(ils);

  std::vector<int> plist;
  // Arbitrary list of pixels.
  plist.push_back(403);
  plist.push_back(405);
  for(int i = 407; i <= 414; ++i)
    plist.push_back(i);

  IfstreamCs expected(test_data_dir() + "expected/ils_grating/basic");
  Array<double, 1> wn_in, rad_hres_in, rad_out_expect;
  expected >> wn_in >> rad_hres_in >> rad_out_expect;
  SpectralDomain sd(wn_in, units::inv_cm);
  SpectralRange sr(rad_hres_in, units::dimensionless); // Ignore units
  BOOST_CHECK_MATRIX_CLOSE(
      inst.apply_instrument_model(Spectrum(sd, sr), plist, 0)
          .spectral_range()
          .data(),
      rad_out_expect);
}

// Origin: plan FT9 step 4c
BOOST_AUTO_TEST_CASE(extension_notify_and_corrections)
{
  boost::shared_ptr<IlsInstrument> inst =
      boost::dynamic_pointer_cast<IlsInstrument>(config_instrument);
  BOOST_REQUIRE(inst);
  DoubleWithUnit ext = inst->high_res_extension(0);
  REFRACTOR_CHECK_SNAPSHOT("high_res_extension_0", ext.value);
  // The corrections of each spectrometer, and the notification when an
  // Ils or a correction changes
  BOOST_CHECK_EQUAL(inst->subobject_list().size() >=
                        static_cast<size_t>(inst->number_spectrometer()),
                    true);
  CountObserver<Instrument> c;
  inst->add_observer(c);
  inst->notify_update(*inst->ils(0));
  BOOST_CHECK_EQUAL(c.n_update, 1);
  if(!inst->instrument_correction(0).empty())
    inst->notify_update(*inst->instrument_correction(0)[0]);
  else
    inst->notify_update(*inst->ils(1));
  BOOST_CHECK_EQUAL(c.n_update, 2);
  inst->remove_observer(c);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ils_instrument_diff_static,
                         LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(basic_static_different_units_test)
{
  HdfFile hf(test_data_dir() + "in/ils/ils_linear_table.h5");
  boost::shared_ptr<IlsTableLinear> ils_tab(
      new IlsTableLinear(hf, 0, "A-Band"));
  IfstreamCs sd_in_data(test_data_dir() +
                        "expected/dispersion_polynomial/gosat");
  Array<double, 1> pwn_in;
  sd_in_data >> pwn_in;
  SpectralDomain sd_in(pwn_in, units::inv_cm);
  boost::shared_ptr<SampleGridSpectralDomain> sg(
      new SampleGridSpectralDomain(sd_in, ils_tab->band_name()));
  std::vector<boost::shared_ptr<Ils>> ils;
  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(sg, ils_tab)));

  IlsInstrument inst(ils);

  std::vector<int> plist;
  // Arbitrary list of pixels.
  plist.push_back(403);
  plist.push_back(405);
  for(int i = 407; i <= 414; ++i)
    plist.push_back(i);

  IfstreamCs expected(test_data_dir() + "expected/ils_grating/basic");
  Array<double, 1> wn_in, rad_hres_in, rad_out_expect;
  expected >> wn_in >> rad_hres_in >> rad_out_expect;
  SpectralDomain sd(wn_in, units::inv_cm);
  Array<double, 1> sd_convert_data(wn_in.rows());
  sd_convert_data =
      sd.convert_wave(units::micron).reverse(firstDim)(Range::all());
  SpectralDomain sd_micron(sd_convert_data, units::micron);

  Array<double, 1> sr_convert_data(rad_hres_in.rows());
  sr_convert_data = rad_hres_in.reverse(firstDim)(Range::all());
  SpectralRange sr(sr_convert_data, units::dimensionless); // Ignore units
  BOOST_CHECK_MATRIX_CLOSE(
      inst.apply_instrument_model(Spectrum(sd_micron, sr), plist, 0)
          .spectral_range()
          .data(),
      rad_out_expect);
}
BOOST_AUTO_TEST_SUITE_END()

BOOST_FIXTURE_TEST_SUITE(ils_instrument_timing, LambertianConfigurationFixture)

BOOST_AUTO_TEST_CASE(timing)
{
  REFRACTOR_SKIP_UNLESS(timing_tests_enabled(), timing_test_skip_reason);
  const Instrument& inst = *config_instrument;
  IfstreamCs expected(test_data_dir() + "expected/ils_grating/basic");
  Array<double, 1> wn_in, rad_hres_val;
  expected >> wn_in >> rad_hres_val;
  Array<double, 2> rad_hres_jac(rad_hres_val.rows(),
                                config_state_vector->state().rows());
  for(int i = 0; i < rad_hres_jac.cols(); ++i)
    rad_hres_jac(Range::all(), i) = rad_hres_val;
  ArrayAd<double, 1> rad_hres(rad_hres_val, rad_hres_jac);
  std::vector<int> plist =
      config_spectral_window->grid_indexes(inst.pixel_spectral_domain(0), 0);
  Spectrum s(SpectralDomain(wn_in, units::inv_cm),
             SpectralRange(rad_hres, units::dimensionless));
  AccumulatedTimer tm("IlsInstrument");
  {
    FunctionTimer ft = tm.function_timer();
    Spectrum res = inst.apply_instrument_model(s, plist, 0);
  }
  std::cout << tm << "\n";
}

BOOST_AUTO_TEST_SUITE_END()

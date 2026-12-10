#include "empirical_orthogonal_function.h"
#include "ils_instrument.h"
#include "ils_grating.h"
#include "hdf_file.h"
#include "dispersion_polynomial.h"
#include "ils_table.h"
#include "unit_test_support.h"
#include "serialized_configuration_fixture.h"
#include "accumulated_timer.h"
#include "sample_grid_spectral_domain.h"
#include "expected_failure_support.h"
#include <cstring>
#include <new>
#include <iostream>
using namespace FullPhysics;
using namespace blitz;

BOOST_FIXTURE_TEST_SUITE(empirical_orthogonal_function, GlobalFixture)

BOOST_AUTO_TEST_CASE(basic)
{
  std::vector<std::vector<boost::shared_ptr<InstrumentCorrection> > > corr(3);

  HdfFile hf_ils(test_data_dir() + "in/ils/ils_linear_table.h5");
  HdfFile hf_eof(test_data_dir() + "in/eof/eof.h5");
  Array<double, 1> disp_coeff(2);

  boost::shared_ptr<IlsTableLinear> ils_tab(new IlsTableLinear(hf_ils, 0, "A-Band", "o2"));

  disp_coeff = 1.28695614e+04, 1.99492886e-01;
  firstIndex i1;
  Array<double, 1> disp_var_1(1805);
  disp_var_1 = i1 + 1;

  boost::shared_ptr<DispersionPolynomial>
    d(new DispersionPolynomial(disp_coeff, units::inv_cm, disp_var_1, ils_tab->band_name()));

  std::vector<boost::shared_ptr<Ils> > ils;
  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(d, ils_tab)));
  boost::shared_ptr<EmpiricalOrthogonalFunction> 
    eof(new EmpiricalOrthogonalFunction(1.0, *d, hf_eof, 0, 0, 1, ils_tab->band_name()));
  corr[0].push_back(eof);

  ils_tab.reset(new IlsTableLinear(hf_ils, 1, "WC-Band", "weak_co2"));

  disp_coeff = 5.74982835e+03, 1.99492886e-01;
  Array<double, 1> disp_var_2(3508);
  disp_var_2 = i1 + 1;

  d.reset(new DispersionPolynomial(disp_coeff, units::inv_cm, disp_var_2, ils_tab->band_name()));

  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(d, ils_tab)));

  ils_tab.reset(new IlsTableLinear(hf_ils, 2, "SC-Band", "strong_co2"));

  disp_coeff = 4.74980283e+03, 1.99492886e-01;
  Array<double, 1> disp_var_3(2005);
  disp_var_3 = i1 + 1;

  d.reset(new DispersionPolynomial(disp_coeff, units::inv_cm, disp_var_3, ils_tab->band_name()));
  ils.push_back(boost::shared_ptr<Ils>(new IlsGrating(d, ils_tab)));

  IlsInstrument inst(ils, corr);
  StateVector sv;
  sv.add_observer(inst);
  Array<double,1> x(5);
  x = 1.28695614e+04, 5.74982835e+03,4.74980283e+03,1.0,0;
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
  for(int i = 0; i < (int) plist.size(); ++i)
    rad_out_expect(i) += eof->eof().value(plist[i]);

  SpectralDomain sd(wn_in, units::inv_cm);
  SpectralRange sr(rad_hres_in, Unit("W / cm^2 / sr / cm^-1")); 
  BOOST_CHECK_MATRIX_CLOSE(inst.apply_instrument_model(Spectrum(sd, sr),
                                                       plist, 0).
                           spectral_range().data(), rad_out_expect);

  Array<double, 2> jac_rad_fake(rad_hres_in.rows(), 5);
  jac_rad_fake = 0;
  jac_rad_fake(Range::all(), 4) = rad_hres_in;
  ArrayAd<double, 1> rad_hres_in2(rad_hres_in, jac_rad_fake);
  SpectralRange sr2(rad_hres_in2, Unit("W / cm^2 / sr / cm^-1")); 
  BOOST_CHECK_MATRIX_CLOSE(inst.apply_instrument_model(Spectrum(sd, sr2),
                                                       plist, 0).
                           spectral_range().data(), rad_out_expect);
  Array<double, 2> jac = inst.apply_instrument_model(Spectrum(sd, sr2),
                                                     plist, 0).
    spectral_range().data_ad().jacobian();
  Array<double, 1> v0 = inst.apply_instrument_model(Spectrum(sd, sr2),
                                                    plist, 0).
    spectral_range().data();
  double epsilon = 1e-3;
  x(0) += epsilon;
  sv.update_state(x);
  Array<double, 1> v1 = inst.apply_instrument_model(Spectrum(sd, sr2),
                                                    plist, 0).
    spectral_range().data();
  Array<double, 2> jacd(jac.shape());
  jacd = 0;
  jacd(Range::all(), 0) = (v1 - v0) / epsilon;
  x(0) -= epsilon;
  x(3) += epsilon;
  sv.update_state(x);
  Array<double, 1> v2 = inst.apply_instrument_model(Spectrum(sd, sr2),
                                                    plist, 0).
    spectral_range().data();
  jacd(Range::all(), 3) = (v2 - v0) / epsilon;
  x(3) -= epsilon;
  sv.update_state(x);
  rad_hres_in2.value() *= 1 + epsilon;
  Array<double, 1> v3 = inst.apply_instrument_model(Spectrum(sd, sr2),
                                                    plist, 0).
    spectral_range().data();
  jacd(Range::all(), 4) = (v3 - v0) / epsilon;
  BOOST_CHECK_MATRIX_CLOSE(jac, jacd);
}
// Origin: plan FT4, triage A5. The constructors other than the
// SampleGrid one, apply_correction's units and Jacobian, the a priori
// uncertainty scaling and the error paths. Small HDF files are written
// here, since the test data has only the 2D table form.
namespace {
// A name without a comma, for the arguments of the check macros.
typedef Array<double, 1> A1;
const Unit rad_unit("W / cm^2 / sr / cm^-1");

ArrayWithUnit<double, 1> test_waveform()
{
  Array<double, 1> v(6);
  v = 1.0, -2.0, 0.5, 3.0, -1.5, 0.25;
  return ArrayWithUnit<double, 1>(v, rad_unit);
}

// Two soundings of 6 pixels and a single waveform, as the constructors
// that read the waveform directly expect, and two tables of
// (wavenumber or wavelength, value) for the SampleGrid one: a 2D table in
// nm and a 3D one (sounding, row, column) without wave units (cm^-1).
std::string write_eof_file()
{
  std::string fname = "empirical_orthogonal_function_test.h5";
  HdfFile f(fname, HdfFile::CREATE);
  Array<double, 2> by_sounding(2, 6);
  by_sounding(0, Range::all()) = test_waveform().value;
  by_sounding(1, Range::all()) = test_waveform().value * 2;
  f.write_field("Eof/EOF_1_waveform_1", by_sounding);
  f.write_attribute("Eof/EOF_1_waveform_1/Units", "W / cm^2 / sr / cm^-1");
  f.write_field("Eof/EOF_2_waveform_1", test_waveform().value);
  f.write_attribute("Eof/EOF_2_waveform_1/Units", "W / cm^2 / sr / cm^-1");
  f.write_field("Eof/EOF_2_waveform_2", test_waveform().value);
  f.write_attribute("Eof/EOF_2_waveform_2/Units", "W / cm^2 / sr / cm^-1");
  Array<double, 2> table(3, 2);
  // Wavelengths of 1000 to 1002 cm^-1 in nm, decreasing wavenumber.
  table = 1e7 / 1002.0, 30,
          1e7 / 1001.0, 20,
          1e7 / 1000.0, 10;
  f.write_field("Grid/EOF_1_waveform_1", table);
  f.write_attribute("Grid/EOF_1_waveform_1/Units", "W / cm^2 / sr / cm^-1");
  f.write_attribute("Grid/EOF_1_waveform_1/WaveUnits", "nm");
  Array<double, 3> table3(2, 3, 2);
  for(int i = 0; i < 3; ++i) {
    table3(0, i, 0) = table3(1, i, 0) = 1000 + i;
    table3(0, i, 1) = 1 + i;
    table3(1, i, 1) = 4 + i;
  }
  f.write_field("Grid3/EOF_1_waveform_2", table3);
  f.write_attribute("Grid3/EOF_1_waveform_2/Units", "W / cm^2 / sr / cm^-1");
  return fname;
}
}

BOOST_AUTO_TEST_CASE(apply_correction_and_jacobian)
{
  EmpiricalOrthogonalFunction eof(0.5, test_waveform(), 1, "Band A");
  BOOST_CHECK_EQUAL(eof.order(), 1);
  BOOST_CHECK_CLOSE(eof.scale(), 0.5, 1e-12);
  BOOST_CHECK_EQUAL(eof.hdf_group_name(), "N/A");
  BOOST_CHECK_EQUAL(eof.state_vector_name_i(0), "EOF order 1 scale factor Band A");
  BOOST_CHECK_MATRIX_CLOSE(eof.eof().value,
                           A1(test_waveform().value * 0.5));
  // No state vector yet: no uncertainty.
  BOOST_CHECK_EQUAL(eof.scale_uncertainty(), 0.0);
  std::vector<int> plist = {1, 3, 4};
  Array<double, 1> wn(3), rad(3);
  wn = 1, 2, 3;
  rad = 10, 20, 30;
  SpectralDomain sd(wn, units::inv_cm);
  // The radiance in W/m^2/sr/cm^-1, the waveform in W/cm^2/sr/cm^-1.
  // (A SpectralRange shares the array it is given, so each gets a copy.)
  SpectralRange sr(rad.copy(), Unit("W / m^2 / sr / cm^-1"));
  eof.apply_correction(sd, plist, sr);
  Array<double, 1> expect(3);
  expect = 10 + 0.5 * -2.0e4, 20 + 0.5 * 3.0e4, 30 + 0.5 * -1.5e4;
  BOOST_CHECK_MATRIX_CLOSE(sr.data(), expect);
  // With a state vector: d/d scale is the waveform; the radiance's own
  // Jacobian passes through.
  StateVector sv;
  sv.add_observer(eof);
  Array<double, 1> x(1);
  Array<double, 2> cov(1, 1);
  x = 2.0;
  cov = 0.09;
  sv.update_state(x, cov);
  BOOST_CHECK_CLOSE(eof.scale_uncertainty(), 0.3, 1e-10);
  ArrayAd<double, 1> radad(rad.copy(), 1);
  radad.jacobian() = 1.0;
  SpectralRange sr2(radad, rad_unit);
  eof.apply_correction(sd, plist, sr2);
  expect = 10 + 2 * -2.0, 20 + 2 * 3.0, 30 + 2 * -1.5;
  BOOST_CHECK_MATRIX_CLOSE(sr2.data(), expect);
  Array<double, 2> jexpect(3, 1);
  jexpect = 1 - 2.0, 1 + 3.0, 1 - 1.5;
  BOOST_CHECK_MATRIX_CLOSE(sr2.data_ad().jacobian(), jexpect);
  // A pixel past the waveform.
  std::vector<int> bad = {1, 3, 6};
  SpectralRange sr3(rad.copy(), rad_unit);
  BOOST_CHECK_THROW(eof.apply_correction(sd, bad, sr3), Exception);
  BOOST_CHECK(eof.print_to_string().find("Band A") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(read_waveform)
{
  std::string fname = write_eof_file();
  HdfFile f(fname);
  // Sounding dependent (2D field): the row for the sounding.
  EmpiricalOrthogonalFunction e1(1.0, f, 0, 1, 1, "B1", "Eof");
  BOOST_CHECK_MATRIX_CLOSE(e1.eof().value,
                           A1(test_waveform().value * 2));
  BOOST_CHECK_EQUAL(e1.sub_state_identifier(), "eof_1_1");
  BOOST_CHECK(e1.print_to_string().find("Depend on sounding number: yes") !=
              std::string::npos);
  BOOST_CHECK_THROW(EmpiricalOrthogonalFunction(1.0, f, 0, 2, 1, "B1", "Eof"),
                    Exception);
  BOOST_CHECK_THROW(EmpiricalOrthogonalFunction(1.0, f, 0, -1, 1, "B1", "Eof"),
                    Exception);
  // One waveform for all soundings (1D field).
  EmpiricalOrthogonalFunction e2(1.0, f, 0, 5, 2, "B1", "Eof");
  BOOST_CHECK_MATRIX_CLOSE(e2.eof().value, test_waveform().value);
  BOOST_CHECK_EQUAL(e2.eof().units.name(), rad_unit.name());
  BOOST_CHECK(e2.print_to_string().find("Depend on sounding number: no") !=
              std::string::npos);
}

BOOST_AUTO_TEST_CASE(scale_by_uncertainty)
{
  std::string fname = write_eof_file();
  HdfFile f(fname);
  Array<double, 1> u(6);
  u = 1, 2, 3, 4, 5, 6;
  ArrayWithUnit<double, 1> unc(u, rad_unit);
  double stddev = 2.5;
  EmpiricalOrthogonalFunction e(1.0, f, unc, 0, 0, 1, "B1", "Eof", stddev);
  // waveform * uncertainty, scaled so its sample standard deviation is
  // stddev.
  Array<double, 1> w(test_waveform().value * u);
  double sd = sqrt(sum(sqr(w - mean(w))) / (w.rows() - 1));
  BOOST_CHECK_MATRIX_CLOSE(e.eof().value, A1(w * stddev / sd));
  Array<double, 1> ev(e.eof().value);
  BOOST_CHECK_CLOSE(sqrt(sum(sqr(ev - mean(ev))) / (ev.rows() - 1)), stddev,
                    1e-10);
  BOOST_CHECK(e.print_to_string().find("Scale to stddev") != std::string::npos);
  // The 1D form.
  EmpiricalOrthogonalFunction e2(1.0, f, unc, 0, 0, 2, "B1", "Eof", stddev);
  BOOST_CHECK_MATRIX_CLOSE(e2.eof().value, A1(w * stddev / sd));
  // Uncertainty of another size.
  ArrayWithUnit<double, 1> unc5(Array<double, 1>(u(Range(0, 4)).copy()),
                                rad_unit);
  BOOST_CHECK_THROW(EmpiricalOrthogonalFunction(1.0, f, unc5, 0, 0, 1, "B1",
                                                "Eof", stddev), Exception);
  BOOST_CHECK_THROW(EmpiricalOrthogonalFunction(1.0, f, unc, 0, 3, 1, "B1",
                                                "Eof", stddev), Exception);
}

BOOST_AUTO_TEST_CASE(interpolate_to_sample_grid)
{
  std::string fname = write_eof_file();
  HdfFile f(fname);
  Array<double, 1> pix(4);
  pix = 999.0, 1000.5, 1001.25, 1003.0;
  SampleGridSpectralDomain grid(SpectralDomain(pix, units::inv_cm), "B1");
  // Table in nm: 10, 20, 30 at 1000, 1001, 1002 cm^-1; interpolated
  // linearly in nm, clipped outside.
  EmpiricalOrthogonalFunction e(1.0, grid, f, 0, 0, 1, "B1", "Grid");
  Array<double, 1> tnm(3), tv(3), expect(4);
  tnm = 1e7 / 1002.0, 1e7 / 1001.0, 1e7 / 1000.0;
  tv = 30, 20, 10;
  for(int i = 0; i < 4; ++i) {
    double x = 1e7 / pix(i);
    if(x <= tnm(0))
      expect(i) = tv(0);
    else if(x >= tnm(2))
      expect(i) = tv(2);
    else {
      int k = (x < tnm(1) ? 0 : 1);
      expect(i) = tv(k) + (tv(k + 1) - tv(k)) * (x - tnm(k)) /
        (tnm(k + 1) - tnm(k));
    }
  }
  BOOST_CHECK_MATRIX_CLOSE_TOL(e.eof().value, expect, 1e-9);
  BOOST_CHECK(e.print_to_string().find("Depend on sounding number: no") !=
              std::string::npos);
  // 3D table: the sounding's table, wavenumbers in cm^-1 by default.
  EmpiricalOrthogonalFunction e3(1.0, grid, f, 1, 1, 1, "B2", "Grid3");
  expect = 4, 4.5, 5.25, 6;
  BOOST_CHECK_MATRIX_CLOSE(e3.eof().value, expect);
  BOOST_CHECK_EQUAL(e3.sub_state_identifier(), "eof_1_2");
  BOOST_CHECK_THROW(EmpiricalOrthogonalFunction(1.0, grid, f, 1, 2, 1, "B2",
                                                "Grid3"), Exception);
  // No such field.
  BOOST_CHECK_THROW(EmpiricalOrthogonalFunction(1.0, grid, f, 4, 0, 1, "B2",
                                                "Grid"), Exception);
}

// Origin: F0 step 6 (golden archives), bug 116. The constructor from a
// waveform (empirical_orthogonal_function.h, the first one, also what
// clone() used) left spec_index_, eof_scale_uncertainty_ and
// scale_to_stddev_ uninitialized, so sub_state_identifier()
// ("eof_<order>_<spec_index+1>") and print() read indeterminate values,
// and serialization wrote them (the golden archive differed run to run).
// Shown by building the object over memory filled with two different
// byte patterns: the identifier followed the pattern. An optimized build
// drops the fill (the storage is dead until the constructor starts,
// gcc's lifetime dead store elimination), so the probe shows nothing
// there and is skipped.
BOOST_AUTO_TEST_CASE(waveform_constructor_initializes_members)
{
#ifdef __OPTIMIZE__
  REFRACTOR_SKIP_UNLESS(false, "an optimized build removes the memory fill this probe needs");
#endif
  std::string id[2];
  unsigned char fill[2] = {0x00, 0x7f};
  for(int k = 0; k < 2; ++k) {
    alignas(EmpiricalOrthogonalFunction) unsigned char
      buf[sizeof(EmpiricalOrthogonalFunction)];
    std::memset(buf, fill[k], sizeof(buf));
    auto* e = new(buf) EmpiricalOrthogonalFunction(1.0, test_waveform(), 1,
                                                   "B1");
    id[k] = e->sub_state_identifier();
    e->~EmpiricalOrthogonalFunction();
  }
  BOOST_CHECK_EQUAL(id[0], "eof_1_1");
  BOOST_CHECK_EQUAL(id[1], "eof_1_1");
}

// Origin: F0 step 6, bug 116 (the sibling). clone() went through the
// waveform constructor, so the clone of an EOF for another spectral index
// had another sub_state_identifier(), and lost the scale to stddev.
BOOST_AUTO_TEST_CASE(clone_keeps_members)
{
  std::string fname = write_eof_file();
  HdfFile f(fname);
  Array<double, 1> u(6);
  u = 1, 2, 3, 4, 5, 6;
  ArrayWithUnit<double, 1> unc(u, rad_unit);
  EmpiricalOrthogonalFunction e(1.0, f, unc, 1, 0, 2, "B2", "Eof", 2.5);
  BOOST_CHECK_EQUAL(e.sub_state_identifier(), "eof_2_2");
  boost::shared_ptr<InstrumentCorrection> c = e.clone();
  auto ce = boost::dynamic_pointer_cast<EmpiricalOrthogonalFunction>(c);
  BOOST_REQUIRE(ce);
  BOOST_CHECK_EQUAL(ce->sub_state_identifier(), "eof_2_2");
  BOOST_CHECK_EQUAL(ce->print_to_string(), e.print_to_string());
  BOOST_CHECK_MATRIX_CLOSE(ce->eof().value, e.eof().value);
}

BOOST_AUTO_TEST_SUITE_END()



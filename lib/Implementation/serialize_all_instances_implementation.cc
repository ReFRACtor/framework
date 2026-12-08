// Table entries for the classes in lib/Implementation and lib/Example
// that aren't in the fixtures, built by hand (some on a fixture's
// pressure, or a file of the test data).
#include "serialize_all_instances.h"
#include <boost/filesystem.hpp>
#include "absco_aer.h"
#include "absco_coeff.h"
#include "absorber_absco.h"
#include "absorber_vmr_level.h"
#include "absorber_xsec.h"
#include "atmosphere_standard.h"
#include "default_constant.h"
#include "fluorescence_effect.h"
#include "ground_brdf.h"
#include "ground_coxmunk.h"
#include "ground_coxmunk_plus_lambertian.h"
#include "ground_lambertian.h"
#include "ils_imp_base.h"
#include "raman_sioris.h"
#include "rayleigh_bodhaine.h"
#include "sample_grid_spectral_domain.h"
#include "solar_model.h"
#include "solar_reference_spectrum.h"
#include "spectrum_sampling.h"
#include "stokes_coefficient.h"
#include "temperature_level.h"
#include "xsec_table_simple.h"
#include "xsec_table_temp_dep.h"
#include "absorber_vmr_level_scaled.h"
#include "aerosol_extinction_level.h"
#include "aerosol_extinction_linear.h"
#include "aerosol_extinction_log.h"
#include "cloud_3d_effect.h"
#include "empirical_orthogonal_function.h"
#include "example_level_1b.h"
#include "example_level_1b_info.h"
#include "example_met_file.h"
#include "forward_model_with_cloud_handling.h"
#include "ground_emissivity_piecewise.h"
#include "ground_emissivity_polynomial.h"
#include "ground_lambertian_piecewise.h"
#include "ground_ross_li.h"
#include "ground_with_cloud_handling.h"
#include "ils_gaussian.h"
#include "ils_table.h"
#include "initial_guess_value.h"
#include "level_1b_cache.h"
#include "nonuniform_spectrum_sampling.h"
#include "pcloud_direct.h"
#include "pressure_sigma.h"
#include "pressure_with_cloud_handling.h"
#include "radiance_scaling_linear_fit.h"
#include "radiance_scaling_sv_fit.h"
#include "radiance_scaling_sv_muses_fit.h"
#include "scale_cloud_direct.h"
#include "scattering_moment_interpolator.h"
#include "simple_fixed_spectrum_sampling.h"
#include "solar_continuum_polynomial.h"
#include "standard_forward_model.h"
#include "stokes_coefficient_fraction.h"
#include "surface_temperature_direct.h"
#include "temperature_level_offset.h"
#include "uniform_spectrum_sampling.h"

using namespace FullPhysics;
using namespace blitz;

// bug 78: Level1bInfo derives from Printable<GenericObject>
// instead of Printable<Level1bInfo> (level_1b_info.h:14) and its print()
// is private (level_1b_info.h:84), so neither it nor ExampleLevel1bInfo
// can be printed: print_to_string() and operator<< don't compile
// (Printable casts this to GenericObject, which has no print_wrapper), and
// print() can't be called. A compile error can't be an expected failure:
// the entry prints a placeholder, is marked known_print_bug, and the
// failure is shown by compiling
//   std::cout << ExampleLevel1bInfo(test_data_dir() + "in/common/l1b_example_data.h5");
namespace FullPhysics {
template<> std::string
serialize_instance_print<ExampleLevel1bInfo>(const ExampleLevel1bInfo&)
{
  return "(ExampleLevel1bInfo can't be printed, 78)";
}
}

namespace {
const std::string lamb = "lambertian_example_config.bin.gz";
const double wn = 13000.0;

boost::shared_ptr<Pressure> fx_press()
{
  return fixture_object<Pressure>(lamb, "pressure");
}

int nlev() { return fx_press()->number_level(); }

boost::shared_ptr<AtmosphereStandard> fx_atm()
{
  return fixture_object<AtmosphereStandard>(lamb, "atmosphere");
}

// A small cross section table on a nm grid that covers 12900 to 13200
// cm^-1, with NCol columns (1 for XSecTableSimple, 3 for the
// temperature dependent one).
template<class T> boost::shared_ptr<T> xsec_table(int NCol)
{
  ArrayWithUnit<double, 1> g;
  g.value.resize(5);
  g.value = 755, 760, 765, 770, 776;
  g.units = units::nm;
  ArrayWithUnit<double, 2> v;
  v.value.resize(5, NCol);
  for(int i = 0; i < 5; ++i)
    for(int j = 0; j < NCol; ++j)
      v.value(i, j) = (1e-20 + 1e-21 * i) / (1 + 10 * j);
  v.units = Unit("cm^2");
  return boost::make_shared<T>(g, v, 1e20);
}

ArrayWithUnit<double, 1> ref_points();
std::vector<std::string> band_names();

// A Lambertian ground not attached to a state vector, so it can be
// combined with the other hand built grounds (the fixture's has the
// state vector's 47 derivatives, these none).
boost::shared_ptr<GroundLambertian> fx_lambertian()
{
  Array<double, 2> c(3, 2);
  c = 0.1, 1e-4,
      0.2, 1e-4,
      0.3, 1e-4;
  return boost::make_shared<GroundLambertian>(c, ref_points(), band_names());
}

Array<double, 2> brdf_coeff()
{
  Array<double, 2> c(3, 7);
  for(int i = 0; i < 3; ++i) {
    c(i, 0) = 1.0; c(i, 1) = 0.1 + 0.02 * i; c(i, 2) = 0.05;
    c(i, 3) = 0.75; c(i, 4) = 0.3; c(i, 5) = 1.0; c(i, 6) = 0.0;
  }
  return c;
}

Array<double, 1> profile(double Start, double Step)
{
  Array<double, 1> r(nlev());
  for(int i = 0; i < r.rows(); ++i)
    r(i) = Start + Step * i;
  return r;
}

void check_ground(const Ground& A, const Ground& B)
{
  BOOST_CHECK_MATRIX_CLOSE(A.surface_parameter(wn, 0).value(),
                           B.surface_parameter(wn, 0).value());
}

void check_aext(const AerosolExtinction& A, const AerosolExtinction& B)
{
  BOOST_CHECK_EQUAL(A.aerosol_name(), B.aerosol_name());
  BOOST_CHECK_CLOSE(A.extinction_for_layer(3).value(),
                    B.extinction_for_layer(3).value(), 1e-10);
}

ArrayWithUnit<double, 1> ref_points()
{
  ArrayWithUnit<double, 1> r;
  r.value.resize(3);
  r.value = 0.77, 1.615, 2.06;
  r.units = units::micron;
  return r;
}

std::vector<std::string> band_names()
{
  return {"ABO2", "WCO2", "SCO2"};
}

SpectralRange sample_range(int N)
{
  Array<double, 1> d(N);
  for(int i = 0; i < N; ++i)
    d(i) = 1.0 + 0.01 * i;
  return SpectralRange(d, Unit("W / cm^2 / sr / cm^-1"));
}

Spectrum sample_spectrum(int N)
{
  Array<double, 1> g(N);
  for(int i = 0; i < N; ++i)
    g(i) = 12950 + 0.5 * i;
  return Spectrum(SpectralDomain(g, units::inv_cm), sample_range(N));
}

// The correction an InstrumentCorrection or SpectrumEffect makes to a
// sample spectrum, original against read back copy.
void check_inst_corr(const InstrumentCorrection& A,
                     const InstrumentCorrection& B)
{
  Spectrum s = sample_spectrum(5);
  SpectralRange ra = s.spectral_range(), rb = s.spectral_range().clone();
  SpectralDomain sd = s.spectral_domain();
  std::vector<int> pl = {0, 1, 2, 3, 4};
  A.apply_correction(sd, pl, ra);
  B.apply_correction(sd, pl, rb);
  BOOST_CHECK_MATRIX_CLOSE(ra.data(), rb.data());
}

void check_spectrum_effect(const SpectrumEffect& A, const SpectrumEffect& B)
{
  Spectrum sa = sample_spectrum(5), sb = sample_spectrum(5);
  ForwardModelSpectralGrid g;
  A.apply_effect(sa, g);
  B.apply_effect(sb, g);
  BOOST_CHECK_MATRIX_CLOSE(sa.spectral_range().data(),
                           sb.spectral_range().data());
}
}

void FullPhysics::add_serialize_instances_implementation(SerializeInstanceTable& T)
{
  const std::string a = "implementation";
  add_object<AbsorberVmrLevelScaled>(T, a, "AbsorberVmrLevelScaled",
    [] { return boost::make_shared<AbsorberVmrLevelScaled>
        (fx_press(), profile(1e-3, 1e-5), 1.2, "H2O"); },
    [](const AbsorberVmr& A, const AbsorberVmr& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.vmr_grid(*fx_press()).value(),
                               B.vmr_grid(*fx_press()).value());
    }).print_name = "AbsorberVmrLevel";
  add_object<AerosolExtinctionLevel>(T, a, "AerosolExtinctionLevel",
    [] { return boost::make_shared<AerosolExtinctionLevel>
        (fx_press(), profile(1e-3, 1e-4), "Kahn_2b"); }, check_aext);
  add_object<AerosolExtinctionLinear>(T, a, "AerosolExtinctionLinear",
    [] { return boost::make_shared<AerosolExtinctionLinear>
        (fx_press(), profile(1e-3, 1e-4), "Kahn_2b"); },
    check_aext).print_name = "AerosolExtinctionLevel";
  add_object<AerosolExtinctionLog>(T, a, "AerosolExtinctionLog",
    [] { return boost::make_shared<AerosolExtinctionLog>
        (fx_press(), profile(1e-3, 1e-4), "Kahn_2b"); },
    check_aext).print_name = "AerosolExtinctionLevel";
  add_object<TemperatureLevelOffset>(T, a, "TemperatureLevelOffset",
    [] { return boost::make_shared<TemperatureLevelOffset>
        (fx_press(), profile(220, 3), 1.5); },
    [](const Temperature& A, const Temperature& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.temperature_grid(*fx_press()).value.value(),
                               B.temperature_grid(*fx_press()).value.value());
    });
  // bug 81: GroundPiecewise::serialize (ground_piecewise.cc:9)
  // doesn't call split_member, so its load(), which rebuilds
  // ground_interp, never runs: a GroundLambertianPiecewise or
  // GroundEmissivityPiecewise read back from an archive (or a pickle)
  // has a null ground_interp, and surface_parameter aborts on the
  // assertion px != 0. A crash can't be an expected failure: these two
  // entries have no value check. Shown by
  //   python script/bug_hunt/ground_piecewise_round_trip_probe.py
  add_object<GroundLambertianPiecewise>(T, a, "GroundLambertianPiecewise",
    [] {
      Array<double, 1> v(3);
      v = 0.1, 0.2, 0.3;
      ArrayWithUnit<double, 1> p;
      p.value.resize(3);
      p.value = 12900, 13000, 13100;
      p.units = units::inv_cm;
      return boost::make_shared<GroundLambertianPiecewise>(p, v);
    });
  add_object<GroundEmissivityPiecewise>(T, a, "GroundEmissivityPiecewise",
    [] {
      Array<double, 1> v(3);
      v = 0.9, 0.95, 0.97;
      ArrayWithUnit<double, 1> p;
      p.value.resize(3);
      p.value = 12900, 13000, 13100;
      p.units = units::inv_cm;
      return boost::make_shared<GroundEmissivityPiecewise>(p, v);
    });
  add_object<GroundEmissivityPolynomial>(T, a, "GroundEmissivityPolynomial",
    [] {
      Array<double, 2> c(3, 2);
      c = 0.9, 1e-3,
          0.8, 2e-3,
          0.7, 3e-3;
      return boost::make_shared<GroundEmissivityPolynomial>
        (c, ref_points(), band_names());
    }, check_ground);
  add_object<GroundRossLi>(T, a, "GroundRossLi",
    [] {
      Array<double, 2> c(3, 3);
      c = 0.1, 0.05, 0.02,
          0.2, 0.05, 0.02,
          0.3, 0.05, 0.02;
      return boost::make_shared<GroundRossLi>(c, ref_points(), band_names());
    }, check_ground);
  // bug 82: StokesCoefficientImpBase's cached stokes_coeff isn't
  // serialized and only StokesCoefficientFraction's constructor gives it
  // its shape (stokes_coefficient_fraction.cc:34), so on a copy read
  // back calc_stokes_coeff (:69) assigns the parallel coefficients to a
  // 0 x 0 array: a Debug build aborts on Blitz's shape check, an
  // optimized one returns an empty array. A crash can't be an expected
  // failure: the entry is printed but not round tripped. Shown by
  //   script/bug_hunt/serialize_round_trip_probe.cc (./probe stokes)
  add_object<StokesCoefficientFraction>(T, a, "StokesCoefficientFraction",
    [] {
      Array<double, 2> s(3, 4);
      s = 0.5, 0.5, 0, 0,
          0.5, 0.4, 0, 0,
          0.5, 0.3, 0, 0;
      Array<double, 1> c(3);
      c = 0.1, 0.2, 0.3;
      return boost::make_shared<StokesCoefficientFraction>(s, c);
    },
    [](const StokesCoefficient& A, const StokesCoefficient& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.stokes_coefficient().value(),
                               B.stokes_coefficient().value());
    }).known_round_trip_bug = "82";
  add_object<SurfaceTemperatureDirect>(T, a, "SurfaceTemperatureDirect",
    [] {
      ArrayWithUnit<double, 1> t;
      t.value.resize(2);
      t.value = 290, 295;
      t.units = units::K;
      return boost::make_shared<SurfaceTemperatureDirect>(t);
    },
    [](const SurfaceTemperature& A, const SurfaceTemperature& B) {
      BOOST_CHECK_CLOSE(A.surface_temperature(1).value.value(),
                        B.surface_temperature(1).value.value(), 1e-12);
    });
  add_object<PcloudDirect>(T, a, "PcloudDirect",
    [] {
      ArrayWithUnit<double, 1> p;
      p.value.resize(2);
      p.value = 50000, 60000;
      p.units = units::Pa;
      return boost::make_shared<PcloudDirect>(p);
    },
    [](const Pcloud& A, const Pcloud& B) {
      BOOST_CHECK_CLOSE(A.pressure_cloud(1).value.value(),
                        B.pressure_cloud(1).value.value(), 1e-12);
    });
  add_object<ScaleCloudDirect>(T, a, "ScaleCloudDirect",
    [] {
      Array<double, 1> s(2);
      s = 1.1, 1.2;
      return boost::make_shared<ScaleCloudDirect>(s);
    },
    [](const ScaleCloud& A, const ScaleCloud& B) {
      BOOST_CHECK_CLOSE(A.scale_cloud(1).value(), B.scale_cloud(1).value(),
                        1e-12);
    });
  add_object<CloudFractionFromState>(T, a, "CloudFractionFromState",
    [] { return boost::make_shared<CloudFractionFromState>(0.35); },
    [](const CloudFraction& A, const CloudFraction& B) {
      BOOST_CHECK_CLOSE(A.cloud_fraction().value(),
                        B.cloud_fraction().value(), 1e-12);
    }).print_name = "Cloud Fraction";
  add_object<Cloud3dEffect>(T, a, "Cloud3dEffect",
    [] { return boost::make_shared<Cloud3dEffect>(0.01, 1e-4, "ABO2"); },
    check_spectrum_effect).known_print_bug =
    "F0 step 9, print overrides that don't override";
  add_object<RadianceScalingLinearFit>(T, a, "RadianceScalingLinearFit",
    [] { return boost::make_shared<RadianceScalingLinearFit>
        (sample_range(5), DoubleWithUnit(0.77, units::micron), "ABO2"); },
    check_inst_corr);
  add_object<RadianceScalingSvFit>(T, a, "RadianceScalingSvFit",
    [] {
      Array<double, 1> c(2);
      c = 1.1, 0.01;
      return boost::make_shared<RadianceScalingSvFit>
        (c, DoubleWithUnit(0.77, units::micron), "ABO2");
    }, check_inst_corr);
  add_object<RadianceScalingSvMusesFit>(T, a, "RadianceScalingSvMusesFit",
    [] {
      Array<double, 1> c(2);
      c = 1.1, 0.01;
      return boost::make_shared<RadianceScalingSvMusesFit>
        (c, DoubleWithUnit(0.77, units::micron), "ABO2");
    }, check_inst_corr);
  add_object<EmpiricalOrthogonalFunction>(T, a, "EmpiricalOrthogonalFunction",
    [] {
      ArrayWithUnit<double, 1> w;
      w.value.resize(5);
      w.value = 0.1, 0.2, 0.3, 0.2, 0.1;
      w.units = Unit("W / cm^2 / sr / cm^-1");
      return boost::make_shared<EmpiricalOrthogonalFunction>
        (1.5, w, 1, "ABO2");
    }, check_inst_corr);
  add_object<SolarContinuumPolynomial>(T, a, "SolarContinuumPolynomial",
    [] {
      ArrayWithUnit<double, 1> p;
      p.value.resize(3);
      p.value = 8.83596E21, -9.48206E20, -1.517E22;
      p.units = units::ph / (units::s * units::m * units::m * units::micron);
      return boost::make_shared<SolarContinuumPolynomial>(p);
    },
    [](const SolarContinuumSpectrum& A, const SolarContinuumSpectrum& B) {
      SpectralDomain sd = sample_spectrum(3).spectral_domain();
      BOOST_CHECK_MATRIX_CLOSE_TOL
        (A.solar_continuum_spectrum(sd).spectral_range().data(),
         B.solar_continuum_spectrum(sd).spectral_range().data(), 1e-20);
    });
  add_object<IlsGaussian>(T, a, "IlsGaussian",
    [] { return boost::make_shared<IlsGaussian>(0.5, "ABO2", "o2"); });
  add_object<IlsTableLog>(T, a, "IlsTableLog",
    [] {
      Array<double, 1> w(2);
      w = 12900, 13100;
      Array<double, 2> dl(2, 3), r(2, 3);
      dl = -0.1, 0, 0.1,
           -0.1, 0, 0.1;
      r = 0.1, 1, 0.1,
          0.1, 1, 0.1;
      return boost::make_shared<IlsTableLog>(w, dl, r, "ABO2", "o2");
    }).print_name = "IlsTable";
  add_object<UniformSpectrumSampling>(T, a, "UniformSpectrumSampling",
    [] {
      ArrayWithUnit<double, 1> s;
      s.value.resize(3);
      s.value = 0.01, 0.02, 0.03;
      s.units = units::inv_cm;
      return boost::make_shared<UniformSpectrumSampling>(s);
    });
  add_object<SimpleFixedSpectrumSampling>(T, a, "SimpleFixedSpectrumSampling",
    [] { return boost::make_shared<SimpleFixedSpectrumSampling>
        (12950, 13000, 0.1); });
  add_object<NonuniformSpectrumSampling>(T, a, "NonuniformSpectrumSampling",
    [] {
      Array<double, 1> g(4);
      g = 12950, 12960, 12961, 12980;
      return boost::make_shared<NonuniformSpectrumSampling>
        (SpectralDomain(g), boost::make_shared<SimpleFixedSpectrumSampling>
         (12950, 13000, 0.1));
    });
  // bug 83: operator()(wn, nummom) tests nummom - 1 > rows
  // where nummom + 1 > rows is meant (scattering_moment_interpolator.h:49
  // and :62), so nummom equal to the number of moments stored (or one
  // more) slices one row past pf0: a Debug build aborts, an optimized one
  // reads past the array. A crash can't be an expected failure: the value
  // check uses nummom = 2 of 3 rows. Shown by
  //   script/bug_hunt/serialize_round_trip_probe.cc (./probe moment)
  add_object<ScatteringMomentInterpolate2Point>(T, a,
                                       "ScatteringMomentInterpolate2Point",
    [] {
      Array<double, 2> p1(3, 6), p2(3, 6);
      p1 = 1; p2 = 2;
      return boost::make_shared<ScatteringMomentInterpolate2Point>
        (12900, p1, 13100, p2);
    },
    [](const ScatteringMomentInterpolate2Point& A,
       const ScatteringMomentInterpolate2Point& B) {
      BOOST_CHECK_MATRIX_CLOSE(A(13000, 2, 6), B(13000, 2, 6));
    });
  add_object<InitialGuessValue>(T, a, "InitialGuessValue",
    [] {
      auto r = boost::make_shared<InitialGuessValue>();
      Array<double, 1> v(2);
      v = 1, 2;
      Array<double, 2> c(2, 2);
      c = 1, 0, 0, 2;
      r->apriori(v);
      r->apriori_covariance(c);
      return r;
    },
    [](const InitialGuessValue& A, const InitialGuessValue& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.apriori(), B.apriori());
      BOOST_CHECK_MATRIX_CLOSE(A.apriori_covariance(), B.apriori_covariance());
    });
  add_object<ExampleMetFile>(T, a, "ExampleMetFile",
    [] { return boost::make_shared<ExampleMetFile>
        (serialize_test_data_dir() + "in/meteorology/example_met_data.h5",
         "20091009203401"); },
    [](const Meteorology& A, const Meteorology& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.temperature(), B.temperature());
    }).print_name = "Meteorology";
  add_object<ExampleLevel1bInfo>(T, a, "ExampleLevel1bInfo",
    [] { return boost::make_shared<ExampleLevel1bInfo>
        (serialize_test_data_dir() + "in/common/l1b_example_data.h5"); })
    .known_print_bug = "78";
  add_object<Level1bCache>(T, a, "Level1bCache",
    [] { return boost::make_shared<Level1bCache>
        (*fixture_object<Level1b>(lamb, "level_1b")); },
    [](const Level1b& A, const Level1b& B) {
      BOOST_CHECK_CLOSE(A.latitude(0).value, B.latitude(0).value, 1e-12);
      BOOST_CHECK_MATRIX_CLOSE(A.radiance(0).data(), B.radiance(0).data());
    });
  // The coeff tables are only in the full ABSCO tables, not in the
  // reduced ones of test/unit/data/in/absco (the default abscodir), so
  // the entry is there only when the file is (as in absco_coeff_test.cc).
  if(boost::filesystem::exists(GlobalFixture().absco_data_dir() +
                       "/coeff/NO2_19840-37879_v0.0_init_new.nc"))
    add_object<AbscoCoeff>(T, a, "AbscoCoeff",
      [] {
        GlobalFixture f;
        return boost::make_shared<AbscoCoeff>(f.absco_data_dir() +
                          "/coeff/NO2_19840-37879_v0.0_init_new.nc");
      },
      [](const AbscoCoeff& A, const AbscoCoeff& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.pressure_grid(), B.pressure_grid());
      });

  // Classes of the other configuration fixtures and of the UV and OMI
  // data (uv_atmosphere.bin.gz, omi_underlying_forward_model.xml), built
  // here on the lambertian fixture: each of those files takes one to
  // three seconds to read in a Debug build.
  add_object<GroundCoxmunk>(T, a, "GroundCoxmunk",
    [] {
      Array<double, 1> r(3);
      r = 1.331, 1.332, 1.334;
      return boost::make_shared<GroundCoxmunk>(7.0, r);
    }, check_ground);
  add_object<GroundCoxmunkPlusLambertian>(T, a, "GroundCoxmunkPlusLambertian",
    [] {
      Array<double, 1> r(3);
      r = 1.331, 1.332, 1.334;
      return boost::make_shared<GroundCoxmunkPlusLambertian>
        (boost::make_shared<GroundCoxmunk>(7.0, r), fx_lambertian());
    }, check_ground);
  add_object<GroundBrdfVeg>(T, a, "GroundBrdfVeg",
    [] { return boost::make_shared<GroundBrdfVeg>(brdf_coeff(), ref_points(),
                                                  band_names()); },
    check_ground).print_name = "GroundBrdf";
  add_object<GroundBrdfSoil>(T, a, "GroundBrdfSoil",
    [] { return boost::make_shared<GroundBrdfSoil>(brdf_coeff(), ref_points(),
                                                   band_names()); },
    check_ground).print_name = "GroundBrdf";
  add_object<GroundWithCloudHandling>(T, a, "GroundWithCloudHandling",
    [] {
      Array<double, 1> r(3);
      r = 1.331, 1.332, 1.334;
      return boost::make_shared<GroundWithCloudHandling>
        (boost::make_shared<GroundCoxmunk>(7.0, r), fx_lambertian());
    }, check_ground);
  add_object<PressureWithCloudHandling>(T, a, "PressureWithCloudHandling",
    [] { return boost::make_shared<PressureWithCloudHandling>(fx_press(),
                                                              60000); },
    [](const Pressure& A, const Pressure& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.pressure_grid().value.value(),
                               B.pressure_grid().value.value());
    });
  add_object<FluorescenceEffect>(T, a, "FluorescenceEffect",
    [] {
      Array<double, 1> c(2);
      c = -1.35039e-09, 0.0016;
      return boost::make_shared<FluorescenceEffect>
        (c, fx_atm(), fixture_find<StokesCoefficient>(lamb,
                                          "StokesCoefficientConstant"),
         DoubleWithUnit(30, units::deg), 0,
         DoubleWithUnit(0.757, units::micron),
         Unit("W / m^2 / sr / micron"));
    }).known_print_bug = "F0 step 9, print overrides that don't override";
  add_object<AbscoAer>(T, a, "AbscoAer",
    [] {
      GlobalFixture f;
      return boost::make_shared<AbscoAer>(f.absco_data_dir() +
                                    "/aer/H2O_06200-06201_v0.0_init.nc");
    },
    [](const AbscoAer& A, const AbscoAer& B) {
      BOOST_CHECK_EQUAL(A.file_name(), B.file_name());
      BOOST_CHECK_MATRIX_CLOSE(A.pressure_grid(), B.pressure_grid());
    });
  add_object<XSecTableSimple>(T, a, "XSecTableSimple",
    [] { return xsec_table<XSecTableSimple>(1); }).print_name = "XSecTable";
  add_object<XSecTableTempDep>(T, a, "XSecTableTempDep",
    [] { return xsec_table<XSecTableTempDep>(3); }).print_name = "XSecTable";
  add_object<AbsorberXSec>(T, a, "AbsorberXSec",
    [] {
      std::vector<boost::shared_ptr<AbsorberVmr> > vmr;
      vmr.push_back(boost::make_shared<AbsorberVmrLevel>
                    (fx_press(), profile(1e-6, 1e-8), "O3"));
      std::vector<boost::shared_ptr<XSecTable> > xs;
      xs.push_back(xsec_table<XSecTableTempDep>(3));
      return boost::make_shared<AbsorberXSec>(vmr, fx_press(),
                fx_atm()->temperature_ptr(), fx_atm()->altitude_ptr(), xs);
    },
    [](const Absorber& A, const Absorber& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.optical_depth_each_layer(wn, 0).value(),
                               B.optical_depth_each_layer(wn, 0).value());
    });
  add_object<RayleighBodhaine>(T, a, "RayleighBodhaine",
    [] { return boost::make_shared<RayleighBodhaine>(fx_press(),
                fx_atm()->altitude_ptr(), fx_atm()->constant_ptr()); },
    [](const Rayleigh& A, const Rayleigh& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.optical_depth_each_layer(wn, 0).value(),
                               B.optical_depth_each_layer(wn, 0).value());
    });
  add_object<TemperatureLevel>(T, a, "TemperatureLevel",
    [] { return boost::make_shared<TemperatureLevel>(profile(220, 3),
                                                     fx_press()); },
    [](const Temperature& A, const Temperature& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.temperature_grid(*fx_press()).value.value(),
                               B.temperature_grid(*fx_press()).value.value());
    }).print_name = "Temperature Level";
  add_object<SampleGridSpectralDomain>(T, a, "SampleGridSpectralDomain",
    [] { return boost::make_shared<SampleGridSpectralDomain>
        (sample_spectrum(5).spectral_domain(), "ABO2"); },
    [](const SampleGrid& A, const SampleGrid& B) {
      BOOST_CHECK_MATRIX_CLOSE(A.sample_grid().data(), B.sample_grid().data());
    });
  add_object<IdentityIls>(T, a, "IdentityIls",
    [] { return boost::make_shared<IdentityIls>
        (boost::make_shared<SampleGridSpectralDomain>
         (sample_spectrum(5).spectral_domain(), "ABO2")); })
    .print_name = "IlsImpBase";
  add_object<IdentitySpectrumSampling>(T, a, "IdentitySpectrumSampling",
    [] { return boost::make_shared<IdentitySpectrumSampling>(3); });
  add_object<SolarReferenceSpectrum>(T, a, "SolarReferenceSpectrum",
    [] { return boost::make_shared<SolarReferenceSpectrum>
        (boost::make_shared<Spectrum>(sample_spectrum(20)),
         fixture_find<SolarDopplerShift>(lamb, "SolarDopplerShiftPolynomial"));
    }).known_print_bug = "79";
  add_object<RamanSiorisEffect>(T, a, "RamanSiorisEffect",
    [] {
      // A Rayleigh only atmosphere, as raman_sioris_test makes.
      auto atm = fx_atm();
      auto c = boost::make_shared<DefaultConstant>();
      auto absorber = boost::make_shared<AbsorberAbsco>
        (std::vector<boost::shared_ptr<AbsorberVmr> >(), atm->pressure_ptr(),
         atm->temperature_ptr(), atm->altitude_ptr(),
         std::vector<boost::shared_ptr<GasAbsorption> >(), c);
      auto atm_r = boost::make_shared<AtmosphereStandard>
        (absorber, atm->pressure_ptr(), atm->temperature_ptr(),
         atm->rayleigh_ptr(), atm->relative_humidity_ptr(), atm->ground(),
         atm->altitude_ptr(), c);
      Array<double, 1> g(30);
      for(int i = 0; i < 30; ++i)
        g(i) = 740 + i;
      SpectralDomain sd(g, units::nm);
      return boost::make_shared<RamanSiorisEffect>
        (sd.add_padding(DoubleWithUnit(3, units::nm)), 1.0, 0,
         DoubleWithUnit(30, units::deg), DoubleWithUnit(10, units::deg),
         DoubleWithUnit(20, units::deg), atm_r,
         fixture_find<SolarModel>(lamb, "SolarAbsorptionAndContinuum"));
    }).known_print_bug = "F0 step 9, print overrides that don't override";
  // Holds the lambertian forward model, so its archive is the size of
  // the fixture's.
  add_object<ForwardModelWithCloudHandling>(T, a,
                                       "ForwardModelWithCloudHandling",
    [] {
      Array<double, 1> r(3);
      r = 1.331, 1.332, 1.334;
      std::vector<boost::shared_ptr<GenericObjectWithCloudHandling> > v;
      v.push_back(boost::make_shared<PressureWithCloudHandling>(fx_press(),
                                                                60000));
      v.push_back(boost::make_shared<GroundWithCloudHandling>
        (boost::make_shared<GroundCoxmunk>(7.0, r), fx_lambertian()));
      return boost::make_shared<ForwardModelWithCloudHandling>
        (fixture_object<ForwardModel>(lamb, "forward_model"),
         boost::make_shared<CloudFractionFromState>(0.35), v);
    }).known_print_bug = "80";
}

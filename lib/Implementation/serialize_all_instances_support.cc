// Table entries for the value types and support classes in lib/Support.
// These are built by hand, they are small.
#include "serialize_all_instances.h"
#include "array_ad.h"
#include "array_ad_with_unit.h"
#include "array_with_unit.h"
#include "auto_derivative.h"
#include "auto_derivative_with_unit.h"
#include "default_constant.h"
#include "director_example.h"
#include "double_with_unit.h"
#include "fp_time.h"
#include "hdf_file.h"
#include "linear_interpolate.h"
#include "named_spectrum.h"
#include "spectral_bound.h"
#include "spectral_domain.h"
#include "spectral_range.h"
#include "spectrum.h"
#include "state_vector.h"
#include "unit.h"

using namespace FullPhysics;
using namespace blitz;

namespace {

template<int D> ArrayAd<double, D> array_ad_sample()
{
  TinyVector<int, D> shp;
  shp = 2;
  ArrayAd<double, D> a(shp, 3);
  double* v = a.value().dataFirst();
  for(int i = 0; i < static_cast<int>(a.value().size()); ++i)
    v[i] = 1.5 + i;
  double* j = a.jacobian().dataFirst();
  for(int i = 0; i < static_cast<int>(a.jacobian().size()); ++i)
    j[i] = 0.25 * i - 1;
  return a;
}

template<int D> void add_array_types(SerializeInstanceTable& T)
{
  std::string d = std::to_string(D);
  add_object<ArrayAd<double, D>>(
      T, "support", "ArrayAd_double_" + d,
      [] {
        return boost::make_shared<ArrayAd<double, D>>(array_ad_sample<D>());
      },
      [](const ArrayAd<double, D>& A, const ArrayAd<double, D>& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.value(), B.value());
        BOOST_CHECK_MATRIX_CLOSE(A.jacobian(), B.jacobian());
      })
      .print_name = "ArrayAd";
  add_object<ArrayWithUnit<double, D>>(
      T, "support", "ArrayWithUnit_double_" + d,
      [] {
        return boost::make_shared<ArrayWithUnit<double, D>>(
            array_ad_sample<D>().value(), units::Pa);
      },
      [](const ArrayWithUnit<double, D>& A, const ArrayWithUnit<double, D>& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.value, B.value);
        BOOST_CHECK_EQUAL(A.units.name(), B.units.name());
      })
      .print_name = "ArrayWithUnit";
  add_object<ArrayAdWithUnit<double, D>>(
      T, "support", "ArrayAdWithUnit_double_" + d,
      [] {
        return boost::make_shared<ArrayAdWithUnit<double, D>>(
            array_ad_sample<D>(), units::K);
      },
      [](const ArrayAdWithUnit<double, D>& A,
         const ArrayAdWithUnit<double, D>& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.value.value(), B.value.value());
        BOOST_CHECK_MATRIX_CLOSE(A.value.jacobian(), B.value.jacobian());
      })
      .print_name = "ArrayAdWithUnit";
}

boost::shared_ptr<SpectralDomain> sample_domain()
{
  Array<double, 1> d(3);
  d = 12950, 12951, 12952.5;
  Array<int, 1> si(3);
  si = 4, 5, 7;
  return boost::make_shared<SpectralDomain>(d, si, units::inv_cm);
}

boost::shared_ptr<SpectralRange> sample_range()
{
  Array<double, 1> d(3), u(3);
  d = 1.5, 2.5, 3.5;
  u = 0.1, 0.2, 0.3;
  return boost::make_shared<SpectralRange>(d, Unit("W / cm^2 / sr / cm^-1"), u);
}

void check_spectrum(const Spectrum& A, const Spectrum& B)
{
  BOOST_CHECK_MATRIX_CLOSE(A.spectral_domain().data(),
                           B.spectral_domain().data());
  BOOST_CHECK_MATRIX_CLOSE(A.spectral_range().data(),
                           B.spectral_range().data());
  BOOST_CHECK_MATRIX_CLOSE(A.spectral_range().uncertainty(),
                           B.spectral_range().uncertainty());
}
}

void FullPhysics::add_serialize_instances_support(SerializeInstanceTable& T)
{
  add_object<Unit>(
      T, "support", "Unit",
      [] { return boost::make_shared<Unit>("W / cm^2 / sr / cm^-1"); },
      [](const Unit& A, const Unit& B) {
        BOOST_CHECK_EQUAL(A.name(), B.name());
        BOOST_CHECK_CLOSE(A.conversion_to_si(), B.conversion_to_si(), 1e-12);
      });
  add_object<DoubleWithUnit>(
      T, "support", "DoubleWithUnit",
      [] { return boost::make_shared<DoubleWithUnit>(12.5, units::km); },
      [](const DoubleWithUnit& A, const DoubleWithUnit& B) {
        BOOST_CHECK_CLOSE(A.convert(units::m).value, B.convert(units::m).value,
                          1e-12);
      })
      .print_name = "*";
  add_array_types<1>(T);
  add_array_types<2>(T);
  add_array_types<3>(T);
  add_array_types<4>(T);
  add_object<AutoDerivative<double>>(
      T, "support", "AutoDerivativeDouble",
      [] {
        Array<double, 1> g(2);
        g = 0.5, -2;
        return boost::make_shared<AutoDerivative<double>>(3.25, g);
      },
      [](const AutoDerivative<double>& A, const AutoDerivative<double>& B) {
        BOOST_CHECK_CLOSE(A.value(), B.value(), 1e-12);
        BOOST_CHECK_MATRIX_CLOSE(A.gradient(), B.gradient());
      })
      .print_name = "AutoDerivative";
  add_object<AutoDerivativeWithUnit<double>>(
      T, "support", "AutoDerivativeWithUnitDouble",
      [] {
        Array<double, 1> g(2);
        g = 0.5, -2;
        return boost::make_shared<AutoDerivativeWithUnit<double>>(
            AutoDerivative<double>(3.25, g), units::K);
      },
      [](const AutoDerivativeWithUnit<double>& A,
         const AutoDerivativeWithUnit<double>& B) {
        BOOST_CHECK_CLOSE(A.value.value(), B.value.value(), 1e-12);
        BOOST_CHECK_MATRIX_CLOSE(A.value.gradient(), B.value.gradient());
      })
      .print_name = "AutoDerivative";
  add_object<Time>(
      T, "support", "Time",
      [] { return boost::make_shared<Time>(Time::time_pgs(215077459.472)); },
      [](const Time& A, const Time& B) {
        BOOST_CHECK_CLOSE(A.unix_time(), B.unix_time(), 1e-12);
      })
      .print_name = "*";
  add_object<SpectralDomain>(
      T, "support", "SpectralDomain", [] { return sample_domain(); },
      [](const SpectralDomain& A, const SpectralDomain& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.data(), B.data());
        BOOST_CHECK(all(A.sample_index() == B.sample_index()));
      });
  add_object<SpectralRange>(
      T, "support", "SpectralRange", [] { return sample_range(); },
      [](const SpectralRange& A, const SpectralRange& B) {
        BOOST_CHECK_MATRIX_CLOSE(A.data(), B.data());
        BOOST_CHECK_MATRIX_CLOSE(A.uncertainty(), B.uncertainty());
      });
  add_object<Spectrum>(
      T, "support", "Spectrum",
      [] {
        return boost::make_shared<Spectrum>(*sample_domain(), *sample_range());
      },
      check_spectrum);
  add_object<NamedSpectrum>(
      T, "support", "NamedSpectrum",
      [] {
        return boost::make_shared<NamedSpectrum>(*sample_domain(),
                                                 *sample_range(), "a_name", 2);
      },
      [](const NamedSpectrum& A, const NamedSpectrum& B) {
        check_spectrum(A, B);
        BOOST_CHECK_EQUAL(A.name(), B.name());
        BOOST_CHECK_EQUAL(A.index(), B.index());
      })
      .print_name = "NamedSpectrum";
  add_object<SpectralBound>(
      T, "support", "SpectralBound",
      [] {
        ArrayWithUnit<double, 2> b;
        b.value.resize(2, 2);
        b.value = 0.755, 0.785, 1.58, 1.65;
        b.units = units::micron;
        return boost::make_shared<SpectralBound>(b);
      },
      [](const SpectralBound& A, const SpectralBound& B) {
        BOOST_CHECK_EQUAL(A.number_spectrometer(), B.number_spectrometer());
        BOOST_CHECK_CLOSE(A.upper_bound(1).value, B.upper_bound(1).value,
                          1e-12);
      });
  add_object<LinearInterpolate<double, double>>(
      T, "support", "LinearInterpolate_double_double",
      [] {
        std::vector<double> x = {0, 2, 6}, y = {1, 5, 20};
        return boost::make_shared<LinearInterpolate<double, double>>(
            x.begin(), x.end(), y.begin());
      },
      [](const LinearInterpolate<double, double>& A,
         const LinearInterpolate<double, double>& B) {
        BOOST_CHECK_CLOSE(A(1), B(1), 1e-12);
        BOOST_CHECK_CLOSE(A(4), B(4), 1e-12);
        BOOST_CHECK_CLOSE(A(7), B(7), 1e-12);
      })
      .print_name = "LinearInterpolate";
  add_object<LinearInterpolate2Point<double, double>>(
      T, "support", "LinearInterpolate2Point_double_double",
      [] {
        return boost::make_shared<LinearInterpolate2Point<double, double>>(
            1, 2, 3, 5);
      },
      [](const LinearInterpolate2Point<double, double>& A,
         const LinearInterpolate2Point<double, double>& B) {
        BOOST_CHECK_CLOSE(A(2.5), B(2.5), 1e-12);
      });
  T.back().print_name = "LinearInterpolate2Point";
  add_object<Return1Point<double, double>>(
      T, "support", "Return1Point_double_double",
      [] { return boost::make_shared<Return1Point<double, double>>(1, 2); },
      [](const Return1Point<double, double>& A,
         const Return1Point<double, double>& B) {
        BOOST_CHECK_CLOSE(A(2.5), B(2.5), 1e-12);
      });
  T.back().print_name = "Return1Point";
  add_object<HdfFile>(
      T, "support", "HdfFile",
      [] {
        return boost::make_shared<HdfFile>(serialize_test_data_dir() +
                                           "lua/example_static_input.h5");
      },
      [](const HdfFile& A, const HdfFile& B) {
        BOOST_CHECK_EQUAL(A.file_name(), B.file_name());
      });
  add_object<DefaultConstant>(
      T, "support", "DefaultConstant",
      [] { return boost::make_shared<DefaultConstant>(); },
      [](const DefaultConstant& A, const DefaultConstant& B) {
        BOOST_CHECK_CLOSE(A.avogadro_constant().value,
                          B.avogadro_constant().value, 1e-12);
      })
      .print_name = "Default constants";
  add_object<GenericObjectMap>(
      T, "support", "GenericObjectMap",
      [] {
        auto m = boost::make_shared<GenericObjectMap>();
        (*m)["unit"] = boost::make_shared<Unit>("m");
        (*m)["time"] = boost::make_shared<Time>(Time::time_pgs(10.0));
        return m;
      },
      [](const GenericObjectMap& A, const GenericObjectMap& B) {
        BOOST_CHECK(A.keys() == B.keys());
      });
  // The SWIG director examples (their constructors and destructors
  // write a line to std::cerr).
  add_object<DirectorExample>(
      T, "support", "DirectorExample",
      [] { return boost::make_shared<DirectorExample>(3, "example"); },
      [](const DirectorExample& A, const DirectorExample& B) {
        BOOST_CHECK_EQUAL(A.func(2), B.func(2));
        BOOST_CHECK_EQUAL(A.name(), B.name());
      });
  add_object<DirectorExampleUser>(
      T, "support", "DirectorExampleUser",
      [] {
        auto u = boost::make_shared<DirectorExampleUser>();
        u->set_value(boost::make_shared<DirectorExample>(3, "example"));
        u->set_vec_int({1, 2, 3});
        return u;
      },
      [](const DirectorExampleUser& A, const DirectorExampleUser& B) {
        BOOST_CHECK_EQUAL(A.apply_func(2), B.apply_func(2));
        BOOST_CHECK(A.value_vec_int() == B.value_vec_int());
      });
  // A weak pointer written alone comes back empty (it is kept only when
  // its target is in the same archive), so it is round tripped in a map
  // with its target.
  add_object<GenericObjectMap>(
      T, "support", "GenericObjectMap_weak_ptr",
      [] {
        auto m = boost::make_shared<GenericObjectMap>();
        auto d = boost::make_shared<DirectorExample>(3, "target");
        (*m)["target"] = d;
        (*m)["weak"] = boost::make_shared<DirectorExampleWeakPtr>(d);
        return m;
      },
      []([[maybe_unused]] const GenericObjectMap& A,
         const GenericObjectMap& B) {
        auto w = boost::dynamic_pointer_cast<DirectorExampleWeakPtr>(
            B.get_generic("weak"));
        BOOST_REQUIRE(w);
        BOOST_CHECK(!w->expired());
        BOOST_CHECK(w->a() == B.get_generic("target"));
      })
      .print_name = "GenericObjectMap";
  add_object<DirectorExampleWeakPtr>(
      T, "support", "DirectorExampleWeakPtr",
      [] {
        // The target is kept alive by the entry's factory for the print.
        static auto d = boost::make_shared<DirectorExample>(3, "target");
        return boost::make_shared<DirectorExampleWeakPtr>(d);
      })
      .round_trip_in = "GenericObjectMap_weak_ptr";
}

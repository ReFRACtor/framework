// Generic serialization round trip and printing tests, for every class in
// the table in serialize_all_instances.h (plan FT3 (a) and (b)).
#include "serialize_all_instances.h"
#include "pressure.h"
#include "pressure_sigma.h"
#include <chrono>
#include <iostream>
#include <locale>
#include <regex>
#include <set>

using namespace FullPhysics;

namespace {

void round_trip(const SerializeInstance& E)
{
  auto start = std::chrono::steady_clock::now();
  BOOST_TEST_CHECKPOINT("round trip " << E.name);
  try {
    std::string a = E.write();
    BOOST_CHECK_MESSAGE(!a.empty(), "Empty archive for " << E.name);
    note_classes_in_archive(a);
    E.check(a);
  } catch(const std::exception& ex) {
    BOOST_ERROR("Round trip of " << E.name << " threw: " << ex.what());
  }
  BOOST_TEST_MESSAGE("round trip "
                     << E.name << " "
                     << std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - start)
                            .count()
                     << " s");
}

void print_names_class(const SerializeInstance& E)
{
  BOOST_TEST_CHECKPOINT("print " << E.name);
  try {
    std::string s = E.print();
    std::string nm = E.print_name.empty() ? E.name : E.print_name;
    BOOST_CHECK_MESSAGE(!s.empty(), "Empty print for " << E.name);
    // "*": a value type, whose print is the value (12.5 km)
    BOOST_CHECK_MESSAGE(nm == "*" || s.contains(nm),
                        "Print of " << E.name << " doesn't contain \"" << nm
                                    << "\": " << s.substr(0, 200));
  } catch(const std::exception& ex) {
    BOOST_ERROR("Printing " << E.name << " threw: " << ex.what());
  }
}

void round_trip_area(const std::string& Area)
{
  int n = 0;
  for(const auto& e : serialize_instances())
    if(e.area == Area && e.known_round_trip_bug.empty() &&
       e.round_trip_in.empty()) {
      round_trip(e);
      ++n;
    }
  BOOST_CHECK(n > 0);
}

void print_area(const std::string& Area)
{
  int n = 0;
  for(const auto& e : serialize_instances())
    if(e.area == Area && e.known_print_bug.empty()) {
      print_names_class(e);
      ++n;
    }
  BOOST_CHECK(n > 0);
}
}

BOOST_FIXTURE_TEST_SUITE(serialize_all, GlobalFixture)

// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(table_sanity)
{
  std::set<std::string> names;
  for(const auto& e : serialize_instances())
    BOOST_CHECK_MESSAGE(names.insert(e.name).second,
                        "Duplicate name " << e.name);
  BOOST_CHECK(names.size() > 100);
  for(const auto& e : serialize_instances())
    if(!e.round_trip_in.empty())
      BOOST_CHECK_MESSAGE(names.count(e.round_trip_in),
                          e.name << " is round tripped in " << e.round_trip_in
                                 << ", which isn't an entry");
}

// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip_support)
{
  round_trip_area("support");
}
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip_state_mapping)
{
  round_trip_area("state_mapping");
}
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip_fixture)
{
  round_trip_area("fixture");
}
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip_implementation)
{
  round_trip_area("implementation");
}
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip_solver)
{
  round_trip_area("solver");
}
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip_rt)
{
  round_trip_area("rt");
}

BOOST_AUTO_TEST_CASE(round_trip_heritage)
{
  round_trip_area("heritage");
}

// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print_support)
{
  print_area("support");
}
// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print_state_mapping)
{
  print_area("state_mapping");
}
// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print_fixture)
{
  print_area("fixture");
}
// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print_implementation)
{
  print_area("implementation");
}
// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print_solver)
{
  print_area("solver");
}
// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print_rt)
{
  print_area("rt");
}

BOOST_AUTO_TEST_CASE(print_heritage)
{
  print_area("heritage");
}

// Every class named in the serialized test data has a table entry, so
// the table follows the fixtures when they gain a class. The names are
// found by scanning the archives, which is fast; classes left out on
// purpose are listed in not_in_table with the reason.
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(fixture_classes_in_table)
{
  const char* files[] = {
      "configuration_fixture/lambertian_example_config.bin.gz",
      "configuration_fixture/coxmunk_example_config.bin.gz",
      "configuration_fixture/coxmunk_lambertian_example_config.bin.gz",
      "configuration_fixture/brdf_veg_example_config.bin.gz",
      "configuration_fixture/brdf_soil_example_config.bin.gz",
      "configuration_fixture/fluorescence_example_config.bin.gz",
      "configuration_fixture/two_broadener_example_config.bin.gz",
      "configuration_fixture/rayleigh_only_example_config.bin.gz",
      "uv_atmosphere/uv_atmosphere.bin.gz",
      "forward_model/omi_underlying_forward_model.xml"};
  std::set<std::string> names;
  for(const auto& e : serialize_instances())
    names.insert(e.name);
  // The caches are members of the class named, held by a pointer that
  // has no accessor; they are round tripped inside its archive.
  std::set<std::string> not_in_table = {
      "AltitudeHydrostaticCache", // AltitudeHydrostatic
      "PressureImpBaseCache",     // PressureImpBase (PressureSigma)
      "TemperatureImpBaseCache",  // TemperatureImpBase (TemperatureMet)
      "AbsorberXSecCache",        // AbsorberXSec
      "ChapmanBoaRTCache",        // ChapmanBoaRT
  };
  for(auto f : files)
    for(const auto& n : archive_class_names(f))
      BOOST_CHECK_MESSAGE(names.contains(n) || not_in_table.contains(n),
                          "Class " << n << " of " << f
                                   << " has no serialize_instances entry");
}

// The classes whose name was found in the archives above, for the
// coverage list (run with --log_level=message to see it). Runs after
// the round trip cases.
// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(classes_in_archives)
{
  std::ostringstream os;
  for(const auto& c : serialize_classes_seen())
    os << c << " ";
  BOOST_TEST_MESSAGE("Classes in the archives ("
                     << serialize_classes_seen().size() << "): " << os.str());
  std::ostringstream os2;
  for(const auto& e : serialize_instances())
    os2 << e.name << " ";
  BOOST_TEST_MESSAGE("Table entries (" << serialize_instances().size()
                                       << "): " << os2.str());
  BOOST_CHECK(!serialize_classes_seen().empty());
}

//-----------------------------------------------------------------------
// The entries that show a bug, each in a case that passes today and
// fails once the bug is fixed (then remove the marker on the entry and
// the case).
//-----------------------------------------------------------------------

// Origin: plan FT3(a), F0 step 9, bug 77: Return1Point and
// LinearInterpolate2Point registered their void cast to InterpolatePoint
// only, so writing one through a GenericObject pointer (serialize_write*,
// the path pickling takes) threw "unregistered void cast"
BOOST_AUTO_TEST_CASE(round_trip_interpolate_point)
{
  round_trip(serialize_instance("Return1Point_double_double"));
  round_trip(serialize_instance("LinearInterpolate2Point_double_double"));
}

// Origin: plan FT3(a), F0 step 9, bug 81: GroundPiecewise::serialize
// didn't call split_member, so its load(), which rebuilds ground_interp,
// never ran: surface_parameter of a copy read back aborted on a null
// pointer
BOOST_AUTO_TEST_CASE(round_trip_ground_piecewise)
{
  round_trip(serialize_instance("GroundLambertianPiecewise"));
  round_trip(serialize_instance("GroundEmissivityPiecewise"));
}

// Origin: plan FT3(a), F0 step 9, bug 82: StokesCoefficientFraction read
// back computed into the empty cached array its base class doesn't
// serialize (a Debug build aborted on Blitz's shape check, an optimized
// one returned an empty array)
BOOST_AUTO_TEST_CASE(round_trip_stokes_coefficient_fraction)
{
  round_trip(serialize_instance("StokesCoefficientFraction"));
}

// Origin: plan FT3(a); F0 step 9a, bug 189 (ruling (e), 2026-12-11): the
// archive of a ChapmanBoaRT written again after reading had 3 more (null)
// cache observers in the atmosphere: the caches aren't serialized, so
// their entries were written as null and kept on reading, and load()
// registers new ones. Entries whose observer isn't in the archive are no
// longer written (an expected failure until then).
BOOST_AUTO_TEST_CASE(round_trip_chapman_boa_rt)
{
  round_trip(serialize_instance("ChapmanBoaRT"));
}

// The four spectrum effects and the two solar models print their own
// names (their print(std::ostream&) hid SpectrumEffect's
// print(std::ostream&, bool), so they printed "SpectrumEffectImpBase" or
// "SpectrumEffect"; expected failures until fixed).
// Origin: plan FT3(b), F0 step 9 (print overrides) and bug 79
BOOST_AUTO_TEST_CASE(print_spectrum_effect_overrides)
{
  for(auto n : {"InstrumentDoppler", "FluorescenceEffect", "RamanSiorisEffect",
                "Cloud3dEffect", "SolarAbsorptionAndContinuum",
                "SolarReferenceSpectrum"})
    print_names_class(serialize_instance(n));
}

// ForwardModelWithCloudHandling printed its name misspelt,
// "FowardModelWithCloudHandling" (an expected failure until fixed).
// Origin: plan FT3(b), F0 step 9, bug 80
BOOST_AUTO_TEST_CASE(print_forward_model_with_cloud_handling)
{
  print_names_class(serialize_instance("ForwardModelWithCloudHandling"));
}

namespace {
struct DecimalComma : std::numpunct<char> {
  char do_decimal_point() const override { return ','; }
  char do_thousands_sep() const override { return '.'; }
  std::string do_grouping() const override { return "\3"; }
};
}

// The numbers in an XML archive were written and read as the program's
// global locale has them.
// Origin: review pass 1, S12
BOOST_AUTO_TEST_CASE(archive_in_another_locale)
{
  blitz::Array<double, 1> a(2), b(2);
  a = 0, 0;
  b = 0.125, 1;
  auto p = boost::make_shared<PressureSigma>(a, b, 123456.5);
  const std::string expect = serialize_write_string(p);
  const std::string f = "serialize_all_locale.xml";
  add_file_to_cleanup(f);
  const std::locale old =
      std::locale::global(std::locale(std::locale(), new DecimalComma));
  std::string text;
  double from_string = 0, from_file = 0;
  try {
    text = serialize_write_string(p);
    from_string = serialize_read_string<PressureSigma>(expect)
                      ->surface_pressure()
                      .value.value();
    serialize_write(f, p);
    from_file =
        serialize_read<PressureSigma>(f)->surface_pressure().value.value();
  } catch(...) {
    std::locale::global(old);
    throw;
  }
  std::locale::global(old);
  BOOST_CHECK_EQUAL(text, expect);
  BOOST_CHECK_EQUAL(from_string, 123456.5);
  BOOST_CHECK_EQUAL(from_file, 123456.5);
}

BOOST_AUTO_TEST_SUITE_END()

// The RT drivers and the Fortran interface classes: a suite of its own,
// so ctest runs it beside the other (writing the VLIDORT classes through
// their Fortran files takes several seconds in Debug).
BOOST_FIXTURE_TEST_SUITE(serialize_all_rt_interface, GlobalFixture)

// Origin: plan FT3(a)
BOOST_AUTO_TEST_CASE(round_trip)
{
  round_trip_area("rt_interface");
}
// Origin: plan FT3(b)
BOOST_AUTO_TEST_CASE(print)
{
  print_area("rt_interface");
}

// Origin: plan FT9 step 4g
BOOST_AUTO_TEST_CASE(lookup_errors)
{
  const std::string f = "lambertian_example_config.bin.gz";
  CHECK_THROW_EXCEPTION_CONTAINS(serialize_instance("NoSuchClass"),
                                 "No serialize_instances entry NoSuchClass");
  CHECK_THROW_EXCEPTION_CONTAINS(
      archive_class_names("no_such_dir/no_such_file.bin.gz"), "Can't open ");
  // A fixture file that isn't there, and one object that isn't there
  CHECK_THROW_EXCEPTION_CONTAINS(
      fixture_object<GenericObject>(f, "no_such_key"),
      "Fixture " + f + " has no object no_such_key of the expected type");
  CHECK_THROW_EXCEPTION_CONTAINS(fixture_find<GenericObject>(f, "NoSuchClass"),
                                 "Fixture " + f +
                                     " has no object of class NoSuchClass");
  // The class is there but of another type
  CHECK_THROW_EXCEPTION_CONTAINS(fixture_find<Pressure>(f, "GroundLambertian"),
                                 "isn't of the expected type");
  CHECK_THROW_EXCEPTION_CONTAINS(
      checked_cast<Pressure>(boost::shared_ptr<GenericObject>(), "Thing"),
      "Thing is not of the expected type");
}

BOOST_AUTO_TEST_SUITE_END()

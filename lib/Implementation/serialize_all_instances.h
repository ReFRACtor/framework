#ifndef SERIALIZE_ALL_INSTANCES_H
#define SERIALIZE_ALL_INSTANCES_H
// Table of one test instance per serializable class (geocal's
// serialize_all_instances, adapted to framework).
//
// Each entry (SerializeInstance) knows how to make an instance of one
// class, print it, and check a read back copy against it. The table is
// used by serialize_all_test.cc (round trip and printing, plan FT3 (a)
// and (b)), and is kept apart from the test so the golden archives of
// F0 step 6 can reuse it: write() each entry to a file once, and in a
// later build read the file and call check() on the contents.
//
// Most instances come from the serialized configuration fixtures
// (test/unit/data/in/configuration_fixture), which hold a whole object
// graph. Those are read once per process (fixture_map below) and shared
// by the entries, which only read them. A test that changes the state
// (the derivative tests) reads its own fixture instead.
//
// To add a class, add one add_object<Class>(...) call in one of the
// add_serialize_instances_*() functions. Pass a factory (lambda) that
// returns the instance, and optionally a compare function with a few
// value checks (BOOST_CHECK on the original and the read back copy).

#include "unit_test_support.h"
#include "generic_object_map.h"
#include "fp_exception.h"
#include <boost/shared_ptr.hpp>
#include <functional>
#include <map>
#include <set>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace FullPhysics {

struct SerializeInstance {
  /// Class name. It is also what the printed text must contain, unless
  /// print_name says otherwise.
  std::string name;
  /// Area, used to split the table into several test cases.
  std::string area;
  /// Text the print must contain, if it isn't the class name (e.g.,
  /// "ArrayAd" for ArrayAd<double, 1>).
  std::string print_name;
  /// Text from print_to_string (or operator<<) of the instance.
  std::function<std::string()> print;
  /// Binary archive of the instance.
  std::function<std::string()> write;
  /// Read the archive, write the copy again and compare the two
  /// archives, compare the printed text, and run the value checks.
  std::function<void(const std::string&)> check;
  /// Read the archive and write the object again (golden archive
  /// rewrite).
  std::function<std::string(const std::string&)> rewrite;
  /// Not empty: the name of another entry whose archive holds this
  /// class (a GenericObjectMap of several objects, or a containing
  /// object). The round trip of a large object graph takes a second or
  /// two in a Debug build, so the classes that share one graph are round
  /// tripped together, once; the print test still runs on this entry.
  std::string round_trip_in;
  /// Not empty: the round trip of this entry shows a recorded bug. The
  /// generic test cases skip the entry, a test case of its own (marked
  /// with expected_failures) runs it.
  std::string known_round_trip_bug;
  /// Same for the print check.
  std::string known_print_bug;
  /// Not empty: why the archive of a fresh instance depends on the
  /// machine (it holds the result of a LAPACK factorization, of an
  /// optical property calculation, or a Fortran record image). The
  /// golden archive test then only reads and rewrites the committed
  /// file, it doesn't compare a fresh write with it.
  std::string fresh_write_machine_dependent;
};

using SerializeInstanceTable = std::vector<SerializeInstance>;

/// All instances.
const SerializeInstanceTable& serialize_instances();
/// The entry with the given name, or an exception.
const SerializeInstance& serialize_instance(const std::string& Name);

void add_serialize_instances_support(SerializeInstanceTable& T);
void add_serialize_instances_state_mapping(SerializeInstanceTable& T);
void add_serialize_instances_fixture(SerializeInstanceTable& T);
void add_serialize_instances_implementation(SerializeInstanceTable& T);
void add_serialize_instances_solver(SerializeInstanceTable& T);
void add_serialize_instances_rt(SerializeInstanceTable& T);
void add_serialize_instances_heritage(SerializeInstanceTable& T);

/// Test data directory (test/unit/data/), with trailing slash.
std::string serialize_test_data_dir();

/// The objects of a configuration fixture file (e.g.,
/// "lambertian_example_config.bin.gz"), read once and shared. Don't
/// change them.
const GenericObjectMap& fixture_map(const std::string& Fname);

/// Forget the fixture objects read so far (fixture_root, fixture_map,
/// fixture_classes), so the next use reads the file again. An instance
/// built on a fixture object registers observers with it, and the
/// expired ones stay in its observer list and are written with it, so
/// what a fixture object's archive holds depends on the entries made
/// before. The golden archives clear the cache before each entry, so a
/// golden file doesn't depend on the entries before it in the table.
/// References and pointers handed out earlier stay valid (the objects
/// are shared), they just aren't returned again.
void clear_fixture_cache();

/// One object of a fixture file, cast to T (throws if it is missing or
/// of another type).
template<class T>
boost::shared_ptr<T> fixture_object(const std::string& Fname,
                                    const std::string& Key)
{
  boost::shared_ptr<T> res =
      boost::dynamic_pointer_cast<T>(fixture_map(Fname).get_generic(Key));
  if(!res)
    throw Exception("Fixture " + Fname + " has no object " + Key +
                    " of the expected type");
  return res;
}

/// The object read from a file under test/unit/data/in (Relpath, e.g.,
/// "uv_atmosphere/uv_atmosphere.bin.gz"; ".xml" is read as XML), read
/// once and shared. Don't change it.
boost::shared_ptr<GenericObject> fixture_root(const std::string& Relpath);

/// One object of each class reachable from the objects of a fixture
/// file (a configuration fixture name, or a path for fixture_root), by
/// class name without the namespace (e.g., "PressureSigma",
/// "LinearInterpolate2Point<double, double>"). The graph is walked
/// through subobject_list, the state mappings and a few accessors.
const std::map<std::string, boost::shared_ptr<GenericObject>>&
fixture_classes(const std::string& Fname);

/// The object of class Class_name in fixture Fname, cast to T (throws
/// if there is none).
template<class T>
boost::shared_ptr<T> fixture_find(const std::string& Fname,
                                  const std::string& Class_name)
{
  const auto& m = fixture_classes(Fname);
  auto i = m.find(Class_name);
  if(i == m.end())
    throw Exception("Fixture " + Fname + " has no object of class " +
                    Class_name);
  boost::shared_ptr<T> res = boost::dynamic_pointer_cast<T>(i->second);
  if(!res)
    throw Exception("Fixture object " + Class_name +
                    " isn't of the "
                    "expected type");
  return res;
}

/// Cast, throwing if the object is of another type.
template<class T, class S>
boost::shared_ptr<T> checked_cast(const boost::shared_ptr<S>& V,
                                  const std::string& What)
{
  boost::shared_ptr<T> res = boost::dynamic_pointer_cast<T>(V);
  if(!res)
    throw Exception(What + " is not of the expected type");
  return res;
}

/// Names (without the namespace) of the classes in a serialized file
/// under test/unit/data/in, found by scanning the archive for the class
/// names Boost writes, without reading it.
std::set<std::string> archive_class_names(const std::string& Relpath);

/// Names of the classes found in the archives written so far (the class
/// names Boost writes for polymorphic pointers), for the coverage list.
std::set<std::string>& serialize_classes_seen();
void note_classes_in_archive(const std::string& Archive);

/// Position of the first byte where two archives differ, -1 if they are
/// the same.
long first_difference(const std::string& A, const std::string& B);

//-----------------------------------------------------------------------
/// Print with print_to_string if the class has it, otherwise
/// operator<<.
//-----------------------------------------------------------------------

struct PrintRank2 {};
struct PrintRank1 : PrintRank2 {};
struct PrintRank0 : PrintRank1 {};

template<class T>
auto serialize_instance_print_os(const T& V, PrintRank0)
    -> decltype(V.print_to_string())
{
  return V.print_to_string();
}

template<class T>
auto serialize_instance_print_os(const T& V, PrintRank1)
    -> decltype(V.print(std::cout), std::string())
{
  std::ostringstream os;
  V.print(os);
  return os.str();
}

template<class T>
std::string serialize_instance_print_os(const T& V, PrintRank2)
{
  std::ostringstream os;
  os << V;
  return os.str();
}

template<class T> std::string serialize_instance_print(const T& V)
{
  return serialize_instance_print_os(V, PrintRank0());
}

//-----------------------------------------------------------------------
/// Add class T. Factory returns a boost::shared_ptr convertible to
/// boost::shared_ptr<T>. Compare is optional, it is called with the
/// original and the read back copy (both const T&) and does a few
/// BOOST_CHECKs.
//-----------------------------------------------------------------------

template<class T, class Factory, class Compare>
SerializeInstance& add_object(SerializeInstanceTable& Tab,
                              const std::string& Area, const std::string& Name,
                              Factory F, Compare Cmp)
{
  SerializeInstance s;
  s.name = Name;
  s.area = Area;
  auto make = [F]() -> boost::shared_ptr<T> { return F(); };
  s.print = [make]() { return serialize_instance_print(*make()); };
  s.write = [make]() {
    boost::shared_ptr<GenericObject> g = make();
    return serialize_write_binary(g);
  };
  s.check = [Name, make, Cmp](const std::string& Archive) {
    boost::shared_ptr<T> orig = make();
    boost::shared_ptr<T> rt =
        boost::dynamic_pointer_cast<T>(serialize_read_binary(Archive));
    BOOST_REQUIRE_MESSAGE(rt, "Read back of " << Name << " failed");
    boost::shared_ptr<GenericObject> g = rt;
    std::string again = serialize_write_binary(g);
    long d = first_difference(Archive, again);
    BOOST_CHECK_MESSAGE(
        d < 0, "Archive of "
                   << Name
                   << " written again "
                      "after reading differs from the first one at byte "
                   << d << " of " << Archive.size() << " and " << again.size());
    BOOST_CHECK_MESSAGE(serialize_instance_print(*orig) ==
                            serialize_instance_print(*rt),
                        "Printed text differs after round trip for " << Name);
    Cmp(*orig, *rt);
  };
  s.rewrite = [](const std::string& Archive) {
    boost::shared_ptr<GenericObject> g = serialize_read_binary(Archive);
    return serialize_write_binary(g);
  };
  Tab.push_back(s);
  return Tab.back();
}

template<class T, class Factory>
SerializeInstance& add_object(SerializeInstanceTable& Tab,
                              const std::string& Area, const std::string& Name,
                              Factory F)
{
  return add_object<T>(Tab, Area, Name, F, [](const T&, const T&) {});
}
}
#endif

#include "golden_archive.h"
#include "string_util.h"
#include "serialize_all_instances.h"
#include "blitz_array_serialize_support.h"
#include "auto_derivative.h"
#include "boost_rational_serialize_support.h"
#include "lidort_interface_types.h"
#include "vlidort_interface_types.h"
#include <algorithm>
#include <boost/archive/polymorphic_binary_iarchive.hpp>
#include <boost/archive/polymorphic_binary_oarchive.hpp>
#include <boost/archive/polymorphic_xml_oarchive.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/serialization/boost_array.hpp>
#include <boost/serialization/optional.hpp>
#include <boost/serialization/vector.hpp>
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>

using namespace FullPhysics;
using namespace blitz;

namespace {
const std::string data_token = "@REFRACTOR_TEST_DATA@/";
const std::string absco_token = "@REFRACTOR_ABSCO_DIR@";

// File name for a table entry: characters other than letters, digits,
// '_', '-' and '.' become '_'.
std::string file_name(const std::string& Name)
{
  std::string r = Name;
  for(char& c : r)
    if(!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' ||
         c == '.'))
      c = '_';
  return r;
}

std::string absco_dir()
{
  GlobalFixture f;
  return f.absco_data_dir();
}

//-----------------------------------------------------------------------
// Replace From by To at the start of the strings of a binary archive
// that start with From. A string is written as its length (a
// std::size_t, in the machine's byte order) followed by its characters, so the
// length in front of the match is rewritten too; a match not preceded by
// a plausible length (one that covers From and stays inside the archive)
// isn't a string start and is left alone.
//-----------------------------------------------------------------------

std::string replace_string_prefix(const std::string& A, const std::string& From,
                                  const std::string& To)
{
  if(From.empty())
    return A;
  const std::size_t nlen = sizeof(std::size_t);
  std::string r;
  r.reserve(A.size());
  std::size_t last = 0;
  for(std::size_t p = A.find(From); p != std::string::npos;
      p = A.find(From, p + 1)) {
    if(p < last + nlen)
      continue;
    std::size_t len;
    std::memcpy(&len, A.data() + p - nlen, nlen);
    if(len < From.size() || len > A.size() - p)
      continue;
    std::size_t new_len = len - From.size() + To.size();
    r.append(A, last, p - nlen - last);
    r.append(reinterpret_cast<const char*>(&new_len), nlen);
    r.append(To);
    last = p + From.size();
  }
  r.append(A, last, std::string::npos);
  return r;
}

//-----------------------------------------------------------------------
// A value written on its own, as a member of a class would be. The Blitz
// array functions are instantiated for the polymorphic archives only
// (blitz_array_serialize_support.cc), which is what the classes are
// written with, so the value goes through the polymorphic base.
//-----------------------------------------------------------------------

template<class T> std::string binary_write_value(const T& V)
{
  std::ostringstream os;
  {
    boost::archive::polymorphic_binary_oarchive oa(os);
    boost::archive::polymorphic_oarchive& poa = oa;
    poa << boost::serialization::make_nvp("value", V);
  }
  return os.str();
}

template<class T> T binary_read_value(const std::string& S)
{
  T res{};
  std::istringstream is(S);
  boost::archive::polymorphic_binary_iarchive ia(is);
  boost::archive::polymorphic_iarchive& pia = ia;
  pia >> boost::serialization::make_nvp("value", res);
  return res;
}

template<class T> std::string xml_write_value(const T& V)
{
  std::ostringstream os;
  {
    boost::archive::polymorphic_xml_oarchive oa(os);
    boost::archive::polymorphic_oarchive& poa = oa;
    poa << boost::serialization::make_nvp("value", V);
  }
  return os.str();
}

template<class T>
GoldenEntry member_entry(const std::string& Name, std::function<T()> Make)
{
  GoldenEntry e;
  e.path = "member/" + Name;
  e.file = golden_archive_dir() + e.path + ".bin.gz";
  e.write = [Make]() { return binary_write_value(Make()); };
  e.rewrite = [](const std::string& S) {
    T v = binary_read_value<T>(S);
    return binary_write_value(v);
  };
  e.to_xml = [](const std::string& S) {
    T v = binary_read_value<T>(S);
    return xml_write_value(v);
  };
  return e;
}

// Element k of a sample array: different values, some not exactly
// representable (so the archive shows the precision written).
template<class T> T element(int K)
{
  return static_cast<T>(K % 7 - 2);
}
template<> double element<double>(int K)
{
  return 0.1 * K - 1.25;
}
template<> bool element<bool>(int K)
{
  return K % 3 != 0;
}
template<> char element<char>(int K)
{
  return static_cast<char>('a' + K % 26);
}
template<> AutoDerivative<double> element<AutoDerivative<double>>(int K)
{
  // Gradient of size 2, with the variable K % 2 set; every third one
  // has no gradient.
  if(K % 3 == 2)
    return AutoDerivative<double>(0.5 * K);
  return AutoDerivative<double>(0.5 * K, K % 2, 2);
}
template<> std::string element<std::string>(int K)
{
  // An empty string, one with a space and one with the characters XML
  // escapes.
  const char* s[] = {"a", "", "with space", "<&>\"'"};
  return s[K % 4];
}

// Sample array of rank D: extent 3 in the first dimension, 2 in the
// others, filled in C order.
template<class T, int D> Array<T, D> sample_array()
{
  TinyVector<int, D> shp;
  shp = 2;
  shp(0) = 3;
  Array<T, D> a(shp);
  int k = 0;
  for(auto i = a.begin(); i != a.end(); ++i, ++k)
    *i = element<T>(k);
  return a;
}

template<class T, int D>
void add_array(std::vector<GoldenEntry>& Res, const std::string& Type)
{
  Res.push_back(
      member_entry<Array<T, D>>("blitz_" + Type + "_" + std::to_string(D) + "d",
                                [] { return sample_array<T, D>(); }));
}

template<class T>
void add_ranks_1_to_5(std::vector<GoldenEntry>& Res, const std::string& Type)
{
  add_array<T, 1>(Res, Type);
  add_array<T, 2>(Res, Type);
  add_array<T, 3>(Res, Type);
  add_array<T, 4>(Res, Type);
  add_array<T, 5>(Res, Type);
}

std::vector<GoldenEntry> member_entries()
{
  std::vector<GoldenEntry> res;
  // The element types blitz_array_serialize_support.h declares
  // serializable (BOOST_SERIALIZATION_SPLIT_FREE). float, unsigned int,
  // short and unsigned short are instantiated in the .cc but not declared
  // split, so a class can't have them as members. AutoDerivative arrays
  // of rank 5 aren't declared split either (the typedef there has rank
  // 15).
  add_ranks_1_to_5<double>(res, "double");
  add_ranks_1_to_5<int>(res, "int");
  add_ranks_1_to_5<bool>(res, "bool");
  add_ranks_1_to_5<char>(res, "char");
  add_array<AutoDerivative<double>, 1>(res, "auto_derivative");
  add_array<AutoDerivative<double>, 2>(res, "auto_derivative");
  add_array<AutoDerivative<double>, 3>(res, "auto_derivative");
  add_array<AutoDerivative<double>, 4>(res, "auto_derivative");
  add_array<std::string, 1>(res, "string");
  add_array<std::string, 2>(res, "string");

  // Storage orders and views. What is written is the values in C order
  // (to_c_order), so these read back as C-order arrays with base 0; their
  // rewrite gives the same bytes.
  res.push_back(
      member_entry<Array<double, 2>>("blitz_double_2d_column_major", [] {
        Array<double, 2> a(3, 2, ColumnMajorArray<2>());
        a = sample_array<double, 2>();
        return a;
      }));
  res.push_back(
      member_entry<Array<double, 3>>("blitz_double_3d_column_major", [] {
        Array<double, 3> a(3, 2, 2, ColumnMajorArray<3>());
        a = sample_array<double, 3>();
        return a;
      }));
  res.push_back(member_entry<Array<int, 2>>("blitz_int_2d_column_major", [] {
    Array<int, 2> a(3, 2, ColumnMajorArray<2>());
    a = sample_array<int, 2>();
    return a;
  }));
  res.push_back(member_entry<Array<double, 2>>("blitz_double_2d_strided", [] {
    Array<double, 2> big(4, 6);
    for(int i = 0; i < 4; ++i)
      for(int j = 0; j < 6; ++j)
        big(i, j) = 10 * i + j;
    Array<double, 2> a(big(Range(0, 2, 2), Range(1, 5, 2)));
    return a;
  }));
  // An array with a nonzero base can't be saved (the archive has no
  // base): blitz_array_serialize_support/nonzero_base.
  res.push_back(member_entry<Array<double, 2>>(
      "blitz_double_2d_empty", [] { return Array<double, 2>(); }));
  res.push_back(member_entry<Array<AutoDerivative<double>, 1>>(
      "blitz_auto_derivative_1d_empty",
      [] { return Array<AutoDerivative<double>, 1>(); }));

  // The other member types with serialization support of their own.
  res.push_back(member_entry<boost::rational<int>>(
      "rational_int", [] { return boost::rational<int>(-3, 7); }));
  res.push_back(member_entry<std::optional<double>>(
      "optional_double_set", [] { return std::optional<double>(0.1); }));
  res.push_back(member_entry<std::optional<double>>(
      "optional_double_empty", [] { return std::optional<double>(); }));
  res.push_back(member_entry<std::optional<int>>(
      "optional_int_empty", [] { return std::optional<int>(); }));
  res.push_back(member_entry<std::optional<int>>(
      "optional_int_set", [] { return std::optional<int>(-3); }));
  res.push_back(member_entry<boost::array<boost::rational<int>, 11>>(
      "array_rational_int_11", [] {
        boost::array<boost::rational<int>, 11> a;
        for(int i = 0; i < 11; ++i)
          a[static_cast<std::size_t>(i)] = boost::rational<int>(i - 5, 3);
        return a;
      }));
  res.push_back(
      member_entry<boost::array<double, 7>>("boost_array_double_7", [] {
        boost::array<double, 7> a = {{1, 0.1, -2, 3.5, 1e-30, 1e30, 0}};
        return a;
      }));
  res.push_back(member_entry<std::vector<double>>(
      "vector_double", [] { return std::vector<double>{0.1, -2, 1e300}; }));
  return res;
}

// Entries of the table with an archive of their own. The fixture cache
// is cleared before each write, so the archive doesn't depend on the
// entries before it (see clear_fixture_cache).
std::vector<GoldenEntry> class_entries()
{
  std::vector<GoldenEntry> res;
  for(const auto& se : serialize_instances()) {
    // In the archive of another entry
    if(!se.round_trip_in.empty())
      continue;
    // A recorded round trip bug (the write throws, or the rewrite
    // differs); the entry gets a golden file when the bug is fixed and
    // the marker removed.
    if(!se.known_round_trip_bug.empty())
      continue;
    // The whole lambertian fixture map, freshly read: its archive is
    // the fixture's rewrite, which golden_archive_fixture checks against
    // the committed fixture.
    if(se.name == "GenericObjectMap_fixture")
      continue;
    const SerializeInstance* sp = &se;
    GoldenEntry e;
    e.path = "class/" + file_name(se.name);
    e.file = golden_archive_dir() + e.path + ".bin.gz";
    e.write = [sp]() {
      clear_fixture_cache();
      return golden_normalize(sp->write());
    };
    e.rewrite = [sp](const std::string& S) {
      return golden_normalize(sp->rewrite(golden_denormalize(S)));
    };
    e.to_xml = [](const std::string& S) {
      boost::shared_ptr<GenericObject> obj =
          serialize_read_binary(golden_denormalize(S));
      return golden_normalize_xml(serialize_write_string(obj));
    };
    e.machine_dependent = se.fresh_write_machine_dependent;
    const auto& opt = golden_optional_paths();
    e.needs_optional_data = std::ranges::find(opt, e.path) != opt.end();
    res.push_back(e);
  }
  return res;
}

// The configuration fixtures are their own golden files: each is read
// and written again. There is no fresh instance to compare (they are
// made by test/unit/serialization/serialize_config_fixtures.py).
std::vector<GoldenEntry> fixture_entries()
{
  std::vector<GoldenEntry> res;
  for(std::string f :
      {"brdf_soil_example_config", "brdf_veg_example_config",
       "coxmunk_example_config", "coxmunk_lambertian_example_config",
       "fluorescence_example_config", "lambertian_example_config",
       "rayleigh_only_example_config", "two_broadener_example_config"}) {
    GoldenEntry e;
    e.path = "configuration_fixture/" + f;
    e.file = serialize_test_data_dir() + "in/" + e.path + ".bin.gz";
    e.rewrite = [](const std::string& S) {
      boost::shared_ptr<GenericObject> obj = serialize_read_binary(S);
      return serialize_write_binary(obj);
    };
    e.to_xml = [](const std::string& S) {
      boost::shared_ptr<GenericObject> obj = serialize_read_binary(S);
      return golden_normalize_xml(serialize_write_string(obj));
    };
    res.push_back(e);
  }
  return res;
}
}

const std::vector<std::string>& FullPhysics::golden_generated_groups()
{
  static const std::vector<std::string> g = {"member", "class"};
  return g;
}

const std::vector<std::string>& FullPhysics::golden_optional_paths()
{
  static const std::vector<std::string> p = {"class/AbscoCoeff"};
  return p;
}

std::vector<GoldenEntry> FullPhysics::golden_entries(const std::string& Group)
{
  if(Group == "member")
    return member_entries();
  if(Group == "class")
    return class_entries();
  if(Group == "configuration_fixture")
    return fixture_entries();
  throw Exception("Unknown golden archive group " + Group);
}

std::string FullPhysics::golden_archive_dir()
{
  return serialize_test_data_dir() + "expected/golden_archive/";
}

std::string FullPhysics::golden_platform()
{
#if defined(__linux__) && defined(__x86_64__)
  return "linux x86_64";
#else
  return "not linux x86_64";
#endif
}

bool FullPhysics::golden_platform_is_reference()
{
#if defined(__linux__) && defined(__x86_64__)
  return true;
#else
  return false;
#endif
}

// The CMake defaults (thirdparty/lidort-3.8, thirdparty/vlidort-2.8)
// the golden archives were written with. The multiview variant builds
// VLIDORT with 5 viewing zenith and 5 azimuth angles.
bool FullPhysics::golden_rt_dimensions_are_reference()
{
  return Lidort_Pars::instance().max_user_relazms() == 3 &&
         VLidort_Pars::instance().max_user_vzangles() == 1 &&
         VLidort_Pars::instance().max_user_relazms() == 1;
}

bool FullPhysics::golden_other_rt_dimensions(const GoldenEntry& E,
                                             const std::string& Archive)
{
  try {
    E.rewrite(Archive);
  } catch(const std::exception& ex) {
    return std::string(ex.what()).contains("written by a build with other");
  }
  return false;
}

std::string FullPhysics::golden_normalize(const std::string& Archive)
{
  // The ABSCO directory first: the default one is under the test data
  // directory.
  std::string r = replace_string_prefix(Archive, absco_dir(), absco_token);
  return replace_string_prefix(r, serialize_test_data_dir(), data_token);
}

std::string FullPhysics::golden_denormalize(const std::string& Archive)
{
  std::string r =
      replace_string_prefix(Archive, data_token, serialize_test_data_dir());
  return replace_string_prefix(r, absco_token, absco_dir());
}

std::string FullPhysics::golden_normalize_xml(const std::string& Xml)
{
  const std::string r = replace_all(Xml, absco_dir(), absco_token);
  return replace_all(r, serialize_test_data_dir(), data_token);
}

bool FullPhysics::golden_read(const std::string& Fname, std::string& Data)
{
  std::ifstream in(Fname, std::ios::binary);
  if(!in)
    return false;
  boost::iostreams::filtering_istream fin;
  fin.push(boost::iostreams::gzip_decompressor());
  fin.push(in);
  std::ostringstream os;
  os << fin.rdbuf();
  Data = os.str();
  return true;
}

void FullPhysics::golden_write(const std::string& Fname,
                               const std::string& Data)
{
  std::filesystem::create_directories(
      std::filesystem::path(Fname).parent_path());
  std::ofstream out(Fname, std::ios::binary | std::ios::trunc);
  if(!out)
    throw Exception("Can't write " + Fname);
  {
    // gzip_params' defaults: no file name and a time of 0 in the header,
    // so the same archive gives the same file.
    boost::iostreams::filtering_ostream fout;
    fout.push(boost::iostreams::gzip_compressor());
    fout.push(out);
    fout.write(Data.data(), static_cast<std::streamsize>(Data.size()));
    fout.reset();
  }
  if(!out)
    throw Exception("Trouble writing " + Fname);
}

std::string FullPhysics::golden_explain(const GoldenEntry& E,
                                        const std::string& Expected,
                                        const std::string& Got)
{
  std::filesystem::path dir =
      std::filesystem::temp_directory_path() / "refractor_golden_archive";
  std::filesystem::create_directories(dir);
  std::string base = (dir / file_name(E.path)).string();
  std::ostringstream os;
  std::string xc, xn;
  bool have_c = false, have_n = false;
  try {
    xc = E.to_xml(Expected);
    have_c = true;
    std::ofstream(base + ".committed.xml", std::ios::binary) << xc;
  } catch(const std::exception& ex) {
    os << "the committed archive no longer loads (" << ex.what() << ")\n";
  }
  try {
    xn = E.to_xml(Got);
    have_n = true;
    std::ofstream(base + ".now.xml", std::ios::binary) << xn;
  } catch(const std::exception& ex) {
    os << "the new archive doesn't load (" << ex.what() << ")\n";
  }
  if(have_c)
    os << "committed as XML: " << base << ".committed.xml\n";
  if(have_n)
    os << "now as XML:       " << base << ".now.xml\n";
  if(have_c && have_n) {
    std::string d = golden_difference(xc, xn);
    if(d.empty())
      os << "the two are the same as XML: the difference is in what only "
            "the binary archive holds (archive version, class or object ids)";
    else
      os << d;
  }
  return os.str();
}

std::string FullPhysics::golden_difference(const std::string& Expected,
                                           const std::string& Got)
{
  long d = first_difference(Expected, Got);
  if(d < 0)
    return "";
  std::size_t pos = static_cast<std::size_t>(d);
  auto line_at = [pos](const std::string& S) {
    std::size_t p = std::min(pos, S.size());
    std::size_t b = 0;
    if(p > 0) {
      b = S.rfind('\n', p - 1);
      b = (b == std::string::npos ? 0 : b + 1);
    }
    std::size_t e = S.find('\n', b);
    std::string l = S.substr(b, (e == std::string::npos ? S.size() : e) - b);
    if(l.size() > 300)
      l = l.substr(0, 300) + "...";
    return l;
  };
  long line =
      1 + std::count(Expected.begin(),
                     Expected.begin() +
                         static_cast<long>(std::min(pos, Expected.size())),
                     '\n');
  std::string cls;
  std::size_t c =
      Expected.rfind("class_name=\"", std::min(pos, Expected.size()));
  if(c != std::string::npos) {
    std::size_t b = c + 12;
    std::size_t e = Expected.find('"', b);
    if(e != std::string::npos)
      cls = Expected.substr(b, e - b);
  }
  std::ostringstream os;
  os << "first difference at line " << line;
  if(!cls.empty())
    os << " (in " << cls << ")";
  os << " of " << Expected.size() << " and " << Got.size() << " bytes\n"
     << "  committed: " << line_at(Expected) << "\n"
     << "  now:       " << line_at(Got);
  return os.str();
}

std::string FullPhysics::golden_generate_command()
{
  return "ninja golden_archive_generator && ninja golden_archive_generate "
         "(REFRACTOR_GOLDEN_FILTER='<regex on the path>' for some entries "
         "only)";
}

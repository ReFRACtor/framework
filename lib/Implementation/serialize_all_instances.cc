#include "serialize_all_instances.h"
#include "absorber.h"
#include "aerosol_optical.h"
#include "forward_model_with_cloud_handling.h"
#include "connor_cost_function.h"
#include "connor_solver.h"
#include "forward_model.h"
#include "absorber_xsec.h"
#include "ground_coxmunk_plus_lambertian.h"
#include "ground_with_cloud_handling.h"
#include "pressure_with_cloud_handling.h"
#include "forward_model_spectral_grid.h"
#include "generic_state.h"
#include "ground.h"
#include "ils_grating.h"
#include "ils_imp_base.h"
#include "ils_instrument.h"
#include "instrument_correction.h"
#include "pcloud.h"
#include "radiative_transfer.h"
#include "radiative_transfer_retrievable.h"
#include "rt_atmosphere.h"
#include "sample_grid.h"
#include "scale_cloud.h"
#include "spectrum_effect.h"
#include "spectrum_sampling.h"
#include "stokes_coefficient.h"
#include "surface_temperature.h"
#include "temperature.h"
#include <boost/core/demangle.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <fstream>
#include <map>
#include <mutex>
#include <regex>
#include <cctype>
#include <typeinfo>

using namespace FullPhysics;

namespace {
// The names following each "FullPhysics::" in D (the class names Boost
// writes in an archive). A plain search: std::regex takes seconds on an
// archive of a few MB.
std::set<std::string> names_after_namespace(const std::string& D)
{
  static const std::string ns = "FullPhysics::";
  std::set<std::string> res;
  for(std::size_t i = D.find(ns); i != std::string::npos;
      i = D.find(ns, i + 1)) {
    std::size_t b = i + ns.size(), e = b;
    while(e < D.size() && (std::isalnum(static_cast<unsigned char>(D[e]))
                           || D[e] == '_'))
      ++e;
    if(e > b)
      res.insert(D.substr(b, e - b));
  }
  return res;
}
}

const SerializeInstanceTable& FullPhysics::serialize_instances()
{
  // Filled in once; a function local static is initialized once, even
  // with several threads.
  static const SerializeInstanceTable table_once = [] {
    SerializeInstanceTable table;
    add_serialize_instances_support(table);
    add_serialize_instances_state_mapping(table);
    add_serialize_instances_fixture(table);
    add_serialize_instances_implementation(table);
    add_serialize_instances_solver(table);
    add_serialize_instances_rt(table);
    return table;
  }();
  return table_once;
}

const SerializeInstance& FullPhysics::serialize_instance(const std::string& Name)
{
  for(const auto& e : serialize_instances())
    if(e.name == Name)
      return e;
  throw Exception("No serialize_instances entry " + Name);
}

std::string FullPhysics::serialize_test_data_dir()
{
  GlobalFixture f;
  return f.test_data_dir();
}

namespace {
// The caches of fixture_root and fixture_classes, at namespace scope so
// clear_fixture_cache can empty them.
std::mutex root_cache_mutex;
std::map<std::string, boost::shared_ptr<GenericObject> > root_cache;
std::mutex classes_cache_mutex;
std::map<std::string, std::map<std::string,
                               boost::shared_ptr<GenericObject> > >
classes_cache;
}

void FullPhysics::clear_fixture_cache()
{
  {
    std::lock_guard<std::mutex> lk(root_cache_mutex);
    root_cache.clear();
  }
  std::lock_guard<std::mutex> lk(classes_cache_mutex);
  classes_cache.clear();
}

boost::shared_ptr<GenericObject>
FullPhysics::fixture_root(const std::string& Relpath)
{
  std::map<std::string, boost::shared_ptr<GenericObject> >& cache =
    root_cache;
  std::lock_guard<std::mutex> lk(root_cache_mutex);
  auto i = cache.find(Relpath);
  if(i != cache.end())
    return i->second;
  std::string fname = serialize_test_data_dir() + "in/" + Relpath;
  boost::shared_ptr<GenericObject> r;
  if(fname.size() > 4 && fname.substr(fname.size() - 4) == ".xml")
    r = serialize_read_generic(fname);
  else
    r = serialize_read_binary_generic(fname);
  if(!r)
    throw Exception("Could not read " + fname);
  cache[Relpath] = r;
  return r;
}

const GenericObjectMap& FullPhysics::fixture_map(const std::string& Fname)
{
  boost::shared_ptr<GenericObjectMap> r =
    boost::dynamic_pointer_cast<GenericObjectMap>
    (fixture_root("configuration_fixture/" + Fname));
  if(!r)
    throw Exception("Fixture " + Fname + " isn't a GenericObjectMap");
  return *r;
}

std::set<std::string>& FullPhysics::serialize_classes_seen()
{
  static std::set<std::string> s;
  return s;
}

void FullPhysics::note_classes_in_archive(const std::string& Archive)
{
  for(const auto& n : names_after_namespace(Archive))
    serialize_classes_seen().insert(n);
}

std::set<std::string> FullPhysics::archive_class_names(const std::string& Relpath)
{
  std::string fname = serialize_test_data_dir() + "in/" + Relpath;
  std::ifstream f(fname, std::ios::binary);
  if(!f)
    throw Exception("Can't open " + fname);
  boost::iostreams::filtering_istream in;
  if(fname.size() > 3 && fname.substr(fname.size() - 3) == ".gz")
    in.push(boost::iostreams::gzip_decompressor());
  in.push(f);
  std::string d((std::istreambuf_iterator<char>(in)),
                std::istreambuf_iterator<char>());
  return names_after_namespace(d);
}

long FullPhysics::first_difference(const std::string& A, const std::string& B)
{
  std::size_t n = std::min(A.size(), B.size());
  for(std::size_t i = 0; i < n; ++i)
    if(A[i] != B[i])
      return static_cast<long>(i);
  if(A.size() != B.size())
    return static_cast<long>(n);
  return -1;
}

namespace {
typedef std::vector<boost::shared_ptr<GenericObject> > ObjList;

template<class I> void add_subobjects(const boost::shared_ptr<GenericObject>& P,
                                      ObjList& Res)
{
  boost::shared_ptr<I> i = boost::dynamic_pointer_cast<I>(P);
  if(i)
    for(auto c : i->subobject_list())
      Res.push_back(c);
}

template<class B> void add_state_mapping(const boost::shared_ptr<GenericObject>& P,
                                         ObjList& Res)
{
  boost::shared_ptr<SubStateVectorArray<B> > i =
    boost::dynamic_pointer_cast<SubStateVectorArray<B> >(P);
  if(i)
    Res.push_back(i->state_mapping());
}

ObjList children(const boost::shared_ptr<GenericObject>& P)
{
  ObjList res;
  if(auto m = boost::dynamic_pointer_cast<GenericObjectMap>(P))
    for(auto& i : *m)
      res.push_back(i.second);
  add_subobjects<Absorber>(P, res);
  add_subobjects<Aerosol>(P, res);
  add_subobjects<ForwardModelSpectralGrid>(P, res);
  add_subobjects<ForwardModel>(P, res);
  add_subobjects<RtAtmosphere>(P, res);
  add_subobjects<SpectrumEffect>(P, res);
  add_subobjects<SpectrumSampling>(P, res);
  add_subobjects<RadiativeTransfer>(P, res);
  add_subobjects<IlsInstrument>(P, res);
  if(auto i = boost::dynamic_pointer_cast<IlsInstrument>(P))
    for(int j = 0; j < i->number_spectrometer(); ++j)
      res.push_back(i->ils(j));
  if(auto i = boost::dynamic_pointer_cast<IlsImpBase>(P))
    res.push_back(i->sample_grid());
  if(auto i = boost::dynamic_pointer_cast<IlsGrating>(P))
    res.push_back(i->ils_function());
  if(auto i = boost::dynamic_pointer_cast<AerosolOptical>(P))
    for(int j = 0; j < i->number_particle(); ++j) {
      res.push_back(i->aerosol_extinction(j));
      res.push_back(i->aerosol_property(j));
    }
  if(auto i = boost::dynamic_pointer_cast<ConnorSolver>(P)) {
    res.push_back(i->cost_function());
    res.push_back(i->convergence_check());
  }
  if(auto i = boost::dynamic_pointer_cast<GroundCoxmunkPlusLambertian>(P)) {
    res.push_back(i->coxmunk());
    res.push_back(i->lambertian());
  }
  if(auto i = boost::dynamic_pointer_cast<GroundWithCloudHandling>(P)) {
    res.push_back(i->ground_clear());
    res.push_back(i->ground_cloud());
  }
  if(auto i = boost::dynamic_pointer_cast<PressureWithCloudHandling>(P))
    res.push_back(i->pressure_clear());
  if(auto i = boost::dynamic_pointer_cast<Absorber>(P))
    for(int j = 0; j < i->number_species(); ++j)
      res.push_back(i->absorber_vmr(i->gas_name(j)));
  if(auto i = boost::dynamic_pointer_cast<AbsorberXSec>(P))
    for(int j = 0; j < i->number_species(); ++j)
      res.push_back(i->xsec_table(i->gas_name(j)));
  if(auto i = boost::dynamic_pointer_cast<ConnorCostFunction>(P))
    res.push_back(i->observation());
  add_state_mapping<AbsorberVmr>(P, res);
  add_state_mapping<AerosolExtinction>(P, res);
  add_state_mapping<AerosolProperty>(P, res);
  add_state_mapping<CloudFraction>(P, res);
  add_state_mapping<GenericState>(P, res);
  add_state_mapping<Ground>(P, res);
  add_state_mapping<InstrumentCorrection>(P, res);
  add_state_mapping<Pcloud>(P, res);
  add_state_mapping<Pressure>(P, res);
  add_state_mapping<RadiativeTransferRetrievable>(P, res);
  add_state_mapping<SampleGrid>(P, res);
  add_state_mapping<ScaleCloud>(P, res);
  add_state_mapping<SpectrumEffect>(P, res);
  add_state_mapping<StokesCoefficient>(P, res);
  add_state_mapping<SurfaceTemperature>(P, res);
  add_state_mapping<Temperature>(P, res);
  return res;
}

// The demangled class name without the namespace, a template written as
// its export key does (LinearInterpolate2Point_double_double), and the
// two IlsTable typedefs by their names.
std::string class_name(const GenericObject& G)
{
  static const std::regex ns("FullPhysics::");
  static const std::regex tmpl("[<>, ]+");
  std::string n = boost::core::demangle(typeid(G).name());
  n = std::regex_replace(n, ns, "");
  n = std::regex_replace(n, tmpl, "_");
  if(!n.empty() && n.back() == '_')
    n.pop_back();
  if(n == "IlsTable_LinearInterpolate_AutoDerivative_double_AutoDerivative_double")
    n = "IlsTableLinear";
  if(n == "IlsTable_LinearLogInterpolate_AutoDerivative_double_AutoDerivative_double")
    n = "IlsTableLog";
  return n;
}

void walk(const boost::shared_ptr<GenericObject>& P,
          std::set<GenericObject*>& Seen,
          std::map<std::string, boost::shared_ptr<GenericObject> >& Res)
{
  if(!P || !Seen.insert(P.get()).second)
    return;
  std::string n = class_name(*P);
  if(Res.find(n) == Res.end())
    Res[n] = P;
  for(auto c : children(P))
    walk(c, Seen, Res);
}
}

const std::map<std::string, boost::shared_ptr<GenericObject> >&
FullPhysics::fixture_classes(const std::string& Fname)
{
  std::map<std::string, std::map<std::string,
           boost::shared_ptr<GenericObject> > >& cache = classes_cache;
  // fixture_root takes its own lock, so call it first.
  boost::shared_ptr<GenericObject> root =
    fixture_root(Fname.find('/') == std::string::npos ?
                 "configuration_fixture/" + Fname : Fname);
  std::lock_guard<std::mutex> lk(classes_cache_mutex);
  auto i = cache.find(Fname);
  if(i != cache.end())
    return i->second;
  std::map<std::string, boost::shared_ptr<GenericObject> > res;
  std::set<GenericObject*> seen;
  walk(root, seen, res);
  cache[Fname] = res;
  return cache[Fname];
}

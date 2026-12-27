#ifndef OBSERVER_SERIALIZE_SUPPORT_H
#define OBSERVER_SERIALIZE_SUPPORT_H
#include "observer.h"
#include "fp_serialize_support.h"
#include <list>

namespace FullPhysics {
//-----------------------------------------------------------------------
/// The entries of an observer list that are written: those whose
/// observer is written in the same archive (marked by its save, see
/// weak_ptr_serialize_support.h). Any other entry (an observer outside
/// the archive, an expired one) would be written as a null pointer and
/// read back as a null entry, so the archive of an object read and
/// written again would differ from the first one.
//-----------------------------------------------------------------------

template<class T>
std::list<boost::weak_ptr<T>>
observer_entries_to_write(const std::list<boost::weak_ptr<T>>& Lst)
{
  std::list<boost::weak_ptr<T>> res;
  for(const auto& w : Lst) {
    boost::shared_ptr<T> p = w.lock();
    if(!p)
      continue;
    auto g = dynamic_cast<const GenericObject*>(p.get());
    if(g && !is_ptr_serialized(g))
      continue;
    res.push_back(w);
  }
  return res;
}
}

#define FP_OBSERVER_SERIALIZE(NAME)                                            \
  template<>                                                                   \
  template<class Archive>                                                      \
  void Observer##NAME::serialize(Archive& ar, const unsigned int version)      \
  {                                                                            \
    FP_GENERIC_BASE(Observer##NAME);                                           \
    std::string p = "empty";                                                   \
    ar& FP_NVP2("placeholder", p);                                             \
    FP_SPLIT_SAVE_LOAD(ar, version);                                           \
  }                                                                            \
  template<>                                                                   \
  template<class Archive>                                                      \
  void Observer##NAME::save(Archive&, const unsigned int) const                \
  {                                                                            \
    add_ptr_serialized_reference(this);                                        \
  }                                                                            \
  template<>                                                                   \
  template<class Archive>                                                      \
  void Observer##NAME::load(Archive&, const unsigned int)                      \
  {                                                                            \
  }                                                                            \
  template<>                                                                   \
  template<class Archive>                                                      \
  void Observable##NAME::serialize(Archive& ar, const unsigned int version)    \
  {                                                                            \
    FP_GENERIC_BASE(Observable##NAME);                                         \
    FP_SPLIT_SAVE_LOAD(ar, version);                                           \
  }                                                                            \
  template<>                                                                   \
  template<class Archive>                                                      \
  void Observable##NAME::save(Archive& ar, const unsigned int) const           \
  {                                                                            \
    const auto written_olist = observer_entries_to_write(olist);               \
    const auto written_colist = observer_entries_to_write(colist);             \
    ar << FP_NVP2("olist", written_olist) << FP_NVP2("colist", written_colist) \
       << FP_NVP(ref_list);                                                    \
  }                                                                            \
  template<>                                                                   \
  template<class Archive>                                                      \
  void Observable##NAME::load(Archive& ar, const unsigned int)                 \
  {                                                                            \
    decltype(olist) loaded_olist;                                              \
    decltype(colist) loaded_colist;                                            \
    ar >> FP_NVP2("olist", loaded_olist) >>                                    \
        FP_NVP2("colist", loaded_colist) >> FP_NVP(ref_list);                  \
    merge_loaded(loaded_olist, loaded_colist);                                 \
  }                                                                            \
  FP_IMPLEMENT(Observer##NAME);                                                \
  FP_IMPLEMENT(Observable##NAME);

#endif

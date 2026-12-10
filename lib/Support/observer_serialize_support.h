#ifndef OBSERVER_SERIALIZE_SUPPORT_H
#define OBSERVER_SERIALIZE_SUPPORT_H
#include "observer.h"
#include "fp_serialize_support.h"

#define FP_OBSERVER_SERIALIZE(NAME) \
template<> template<class Archive>	      \
void Observer ## NAME::serialize(Archive& ar, \
			 const unsigned int version) \
{ \
  FP_GENERIC_BASE(Observer ## NAME); \
  std::string p = "empty"; \
  ar & FP_NVP2("placeholder", p); \
  boost::serialization::split_member(ar, *this, version); \
} \
template<> template<class Archive> \
void Observer ## NAME::save(Archive & , const unsigned int ) const \
{ \
  add_ptr_serialized_reference(this); \
} \
template<> template<class Archive> \
void Observer ## NAME::load(Archive & , const unsigned int)	\
{ \
} \
template<> template<class Archive> \
void Observable ## NAME::serialize(Archive& ar, \
			      const unsigned int version) \
{ \
  FP_GENERIC_BASE(Observable ##NAME); \
  boost::serialization::split_member(ar, *this, version); \
} \
template<> template<class Archive> \
void Observable ## NAME::save(Archive& ar, const unsigned int) const \
{ \
  ar << FP_NVP(olist) << FP_NVP(colist) << FP_NVP(ref_list); \
} \
template<> template<class Archive> \
void Observable ## NAME::load(Archive& ar, const unsigned int) \
{ \
  decltype(olist) loaded_olist; \
  decltype(colist) loaded_colist; \
  ar >> FP_NVP2("olist", loaded_olist) >> FP_NVP2("colist", loaded_colist) \
     >> FP_NVP(ref_list); \
  merge_loaded(loaded_olist, loaded_colist); \
} \
FP_IMPLEMENT(Observer ## NAME); \
FP_IMPLEMENT(Observable ## NAME);

#endif

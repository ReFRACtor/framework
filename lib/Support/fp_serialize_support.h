#ifndef FP_SERIALIZE_SUPPORT_H
#define FP_SERIALIZE_SUPPORT_H
// This contains various support routines for *implementing* the boost
// serialization (as opposed to *using*  the serialization
#include "refractor_config.h"
#include "weak_ptr_serialize_support.h"
#include <boost/serialization/access.hpp>
#include <boost/serialization/nvp.hpp>
#include "serialize_shared_ptr.h"
#include <boost/serialization/optional.hpp>
#include <boost/serialization/string.hpp>
#include <boost/serialization/list.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/serialization/map.hpp>
// At boost 1.64, the header file to include for boost::array changed
// names. Pretty annoying, but select the right file to include. array.hpp
// is always needed too: it has the std::array serializer.
#include <boost/version.hpp>
#if BOOST_VERSION >= 106400
#include <boost/serialization/boost_array.hpp>
#endif
#include <boost/serialization/array.hpp>
#include <boost/archive/polymorphic_iarchive.hpp>
#include <boost/archive/polymorphic_oarchive.hpp>

// Do this a lot, so give a shortcut for this
#define FP_NVP(x) BOOST_SERIALIZATION_NVP(x)
#define FP_NVP_(x) boost::serialization::make_nvp(BOOST_PP_STRINGIZE(x), x##_)
#define FP_NVP2(x, y) boost::serialization::make_nvp(x, y)
// Write or read the base class BASE (by name, as the XML element).
#define FP_BASE_OBJECT_NVP(BASE) BOOST_SERIALIZATION_BASE_OBJECT_NVP(BASE)
// The base class BASE without a name of its own, to write with a name
// chosen here: ar & FP_NVP2("Name", FP_BASE_OBJECT(Base)). For a
// base whose name isn't a usable XML element name (a template instance;
// variadic, so the type may have commas) or whose archives used another
// name.
#define FP_BASE_OBJECT(...)                                                    \
  boost::serialization::base_object<__VA_ARGS__>(*this)
// In serialize(): go on to save() and load() (class declared with
// FP_SERIALIZABLE_WITH_SPLIT).
#define FP_SPLIT_SAVE_LOAD(ar, version)                                        \
  boost::serialization::split_member(ar, *this, version)
#define FP_IMPLEMENT(NAME)                                                     \
  BOOST_CLASS_EXPORT_IMPLEMENT(FullPhysics::NAME);                             \
  template void NAME::serialize(boost::archive::polymorphic_oarchive& ar,      \
                                const unsigned int version);                   \
  template void NAME::serialize(boost::archive::polymorphic_iarchive& ar,      \
                                const unsigned int version);
// Instantiate serialize() of a class, which may be a template (variadic,
// because a template's name can contain commas); FP_IMPLEMENT
// without the export, for a class template's instances.
#define FP_SERIALIZE_INSTANTIATE(...)                                          \
  template void __VA_ARGS__::serialize(                                        \
      boost::archive::polymorphic_oarchive& ar, const unsigned int version);   \
  template void __VA_ARGS__::serialize(                                        \
      boost::archive::polymorphic_iarchive& ar, const unsigned int version);
// The export part of FP_IMPLEMENT alone, for a class that
// instantiates its serialize (or save and load) itself, e.g. a class
// template with FP_SPLIT_INSTANTIATE.
#define FP_EXPORT_IMPLEMENT(NAME)                                              \
  BOOST_CLASS_EXPORT_IMPLEMENT(FullPhysics::NAME)
// Instantiate save() and load() of a class, which may be a template
// (variadic, because a template's name can contain commas).
#define FP_SPLIT_INSTANTIATE(...)                                              \
  template void __VA_ARGS__::save(boost::archive::polymorphic_oarchive& ar,    \
                                  const unsigned int version) const;           \
  template void __VA_ARGS__::load(boost::archive::polymorphic_iarchive& ar,    \
                                  const unsigned int version);
#define FP_SPLIT_IMPLEMENT(NAME)                                               \
  BOOST_CLASS_EXPORT_IMPLEMENT(FullPhysics::NAME);                             \
  template void NAME::save(boost::archive::polymorphic_oarchive& ar,           \
                           const unsigned int version) const;                  \
  template void NAME::load(boost::archive::polymorphic_iarchive& ar,           \
                           const unsigned int version);

#define FP_BASE(NAME, BASE)                                                    \
  boost::serialization::void_cast_register<FullPhysics::NAME,                  \
                                           FullPhysics::BASE>();
#define FP_GENERIC_BASE(NAME) FP_BASE(NAME, GenericObject);

namespace FullPhysics {
//-----------------------------------------------------------------------
/// In serialize() (or save() and load()): register the cast from Derived
/// to Base, what FP_BASE(NAME, BASE) does, for types the macro can't
/// take: a class template's own type or any type with a comma, e.g.
/// register_serialized_base<ArrayAd<T, D>, GenericObject>().
//-----------------------------------------------------------------------

template<class Derived, class Base> void register_serialized_base()
{
  boost::serialization::void_cast_register<Derived, Base>();
}
}

using boost::archive::polymorphic_iarchive;
using boost::archive::polymorphic_oarchive;

#include "blitz_array_serialize_support.h"
#include "observer_serialize_support.h"
#endif

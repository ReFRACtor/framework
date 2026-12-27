#pragma once
#include "refractor_config.h"

#include <boost/serialization/access.hpp>
#include <boost/serialization/export.hpp>
#include <boost/serialization/tracking.hpp>
#include <boost/serialization/split_member.hpp>
#include <boost/serialization/version.hpp>
#define FP_EXPORT_KEY(NAME) BOOST_CLASS_EXPORT_KEY(FullPhysics::NAME)
#define FP_EXPORT_KEY2(NAME, KEY)                                              \
  BOOST_CLASS_EXPORT_KEY2(FullPhysics::NAME, KEY)
#define FP_SPLIT_MEMBER() BOOST_SERIALIZATION_SPLIT_MEMBER()
// In the declaration of a class that is serialized, in the private part
// (class code doesn't name Boost; these macros are the one place that
// does). Use as FP_SERIALIZABLE(); The three shapes:
// - plain: one serialize() for saving and loading;
// - SPLIT: separate save() (const) and load(), no serialize();
// - WITH_SPLIT: a serialize() that writes something and then calls
//   FP_SPLIT_SAVE_LOAD(ar, version) to go on to save() and load().
#define FP_SERIALIZABLE()                                                      \
  friend class boost::serialization::access;                                   \
  template<class Archive>                                                      \
  void serialize(Archive& ar, const unsigned int version)
#define FP_SERIALIZABLE_SPLIT()                                                \
  friend class boost::serialization::access;                                   \
  template<class Archive>                                                      \
  void save(Archive& ar, const unsigned int version) const;                    \
  template<class Archive> void load(Archive& ar, const unsigned int version);  \
  FP_SPLIT_MEMBER()
#define FP_SERIALIZABLE_WITH_SPLIT()                                           \
  friend class boost::serialization::access;                                   \
  template<class Archive>                                                      \
  void serialize(Archive& ar, const unsigned int version);                     \
  template<class Archive>                                                      \
  void save(Archive& ar, const unsigned int version) const;                    \
  template<class Archive> void load(Archive& ar, const unsigned int version)
#define FP_DONT_TRACK(NAME)                                                    \
  BOOST_CLASS_TRACKING(FullPhysics::NAME, boost::serialization::track_never)
#define FP_CLASS_VERSION(NAME, N) BOOST_CLASS_VERSION(FullPhysics::NAME, N)

namespace FullPhysics {
/****************************************************************/ /**
  For use with SWIG, it is useful to have a base class that 
  everything can be cast to. This class doesn't provide any
  functionality, other than allowing casts.
*******************************************************************/
// Copy without move on purpose (see the protected members).
// NOLINTNEXTLINE(cppcoreguidelines-special-member-functions)
class GenericObject {
public:
  GenericObject() = default;
  // Have a virtual member function, which forces RTTI information to
  // be available.
  virtual ~GenericObject() = default;

protected:
  // Copying only as part of a derived class, so a derived object can't be
  // sliced through a GenericObject&. No move operations: this is a virtual
  // base, where a move assignment can run more than once, so a move copies.
  GenericObject(const GenericObject&) = default;
  GenericObject& operator=(const GenericObject&) = default;
private:
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(GenericObject);

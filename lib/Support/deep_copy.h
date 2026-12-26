#ifndef DEEP_COPY_H
#define DEEP_COPY_H
#ifndef SWIG_MAPPER_NAMESPACE
#define SWIG_MAPPER_NAMESPACE FullPhysics
#endif
#include "serialize_function.h"
#include "fp_exception.h"
#include "generic_object_map.h"
#include "state_vector.h"
#include <boost/make_shared.hpp>

namespace FullPhysics {

//-----------------------------------------------------------------------
/// Copy an object with everything it holds, by writing it to memory with
/// boost serialization and reading it back (what copy.deepcopy does in
/// python). Objects that share a part (the Pressure of an Atmosphere)
/// share the copy's part. Observers that aren't part of what is copied
/// are left out, so the copy isn't attached to the StateVector the
/// original is attached to.
///
/// The copy still remembers its place in that StateVector (see
/// SubStateVectorObserver::state_vector_start_index), so it can't be
/// attached to another one. Use detached_copy for that.
//-----------------------------------------------------------------------

template<class T>
inline boost::shared_ptr<T> deep_copy(const boost::shared_ptr<T>& Obj)
{
  if(!Obj)
    return boost::shared_ptr<T>();
  auto res =
    serialize_read_binary_string<T>(serialize_write_binary(Obj));
  if(!res)
    throw Exception("deep_copy: the object read back has another type");
  return res;
}

//-----------------------------------------------------------------------
/// A deep_copy of an object attached to the given StateVector (itself or
/// parts of it) that isn't attached to any, so it can be added to
/// another one. It keeps its values, without the derivatives and the
/// covariance, which belong to the StateVector.
//-----------------------------------------------------------------------

template<class T>
inline boost::shared_ptr<T>
detached_copy(const boost::shared_ptr<T>& Obj,
              const boost::shared_ptr<StateVector>& Sv)
{
  if(!Obj)
    return boost::shared_ptr<T>();
  auto both = boost::make_shared<GenericObjectMap>();
  (*both)["obj"] = Obj;
  (*both)["sv"] = Sv;
  both = deep_copy(both);
  auto sv = both->get<StateVector>("sv");
  sv->clear_observers();
  return both->get<T>("obj");
}

}
#endif

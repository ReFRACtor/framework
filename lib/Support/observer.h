#ifndef OBSERVER_H
#define OBSERVER_H
#include "null_deleter.h"
#include "printable.h"
#include <boost/shared_ptr.hpp>
#include <boost/weak_ptr.hpp>
#include <list>
#include <vector>
#include <iostream>
namespace FullPhysics {
template<class T> class Observable;
/****************************************************************/ /**
  Simple Mixin to be and Observer of another object of class T. We get
  notified when the other object is updated.

  A note on lifetime of objects. When an Observer is destroyed, 
  nothing special needs to be done. The Observable is automatically
  notified that the Object no longer exists, and shouldn't receive 
  notify_update messages anymore. Likewise, nothing special happens
  when the Observable is destroyed, this Observe simple receives no
  more messages from that Observable since it never changes after
  it is dead.

  The relationship between Observer and Observable is m to n, a 
  Observer can be attached to any number of Observables, and likewise
  an Observable can have any number of Observers attached.
*******************************************************************/
template<class T> class Observer : public virtual GenericObject {
public:
  Observer() { this_obj = to_ptr(*this); }
  ~Observer() override = default;

  //-----------------------------------------------------------------------
  /// Not copyable or movable. this_obj points at this object, and the
  /// Observables we are registered with hold weak_ptrs made from it. A
  /// copy of this_obj would point at the original, so registering the
  /// copy would register the original (and the copy would never be
  /// notified). A derived class that needs copies writes its own copy
  /// constructor, calling our default constructor, and decides there
  /// whether the copy registers. (Deleting the copy also removes the
  /// implicit move, which would have the same problem.)
  //-----------------------------------------------------------------------

  Observer(const Observer&) = delete;
  Observer& operator=(const Observer&) = delete;

  //-----------------------------------------------------------------------
  /// Called when the Observed object is updated.
  //-----------------------------------------------------------------------

  virtual void notify_update([[maybe_unused]] const T& Observed_object) {};

  //-----------------------------------------------------------------------
  /// Called when an object is added to an Observable. Default is to
  /// do nothing.
  ///
  /// Note it may seem a bit confusing to have both a notify_add that
  /// takes the Observed_object and that doesn't, but this is to support
  /// our CacheInvalidatedObserver which doesn't want to care about the
  /// type of object that is being updated. So a
  /// CacheInvalidatedObserver will typically pay attention to
  /// notify_add, while a normal Observer would pay attention to
  /// notify_add(T& Observed_object).
  //-----------------------------------------------------------------------

  virtual void notify_add([[maybe_unused]] T& Observed_object) {}
  virtual void notify_add() {}

  //-----------------------------------------------------------------------
  /// Called when an object is removed from an Observable. Default is to
  /// do nothing.
  ///
  /// See description above for notify_add for why there are two
  /// versions of notify_remove.
  //-----------------------------------------------------------------------

  virtual void notify_remove([[maybe_unused]] T& Observed_object) {}
  virtual void notify_remove() {}

private:
  // Shared ptr that we can use to get weak_ptr to. This object has
  // exactly the same lifetime as the containing object.
  boost::shared_ptr<Observer> this_obj;
  friend class Observable<T>;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  Special case observer where  a cache is invalidated in an Observable
  changes  
*******************************************************************/

class CacheInvalidatedObserver : virtual public GenericObject {
public:
  CacheInvalidatedObserver() { this_obj_ = to_ptr(*this); }
  ~CacheInvalidatedObserver() override = default;

  //-----------------------------------------------------------------------
  /// Not copyable or movable, for the reason Observer isn't: a copy of
  /// this_obj_ would register the original.
  //-----------------------------------------------------------------------

  CacheInvalidatedObserver(const CacheInvalidatedObserver&) = delete;
  CacheInvalidatedObserver& operator=(const CacheInvalidatedObserver&) = delete;

  //-----------------------------------------------------------------------
  /// Called when the cache is invalidated.
  //-----------------------------------------------------------------------

  virtual void invalidate_cache() { cache_valid = false; }

  boost::shared_ptr<CacheInvalidatedObserver>& this_obj() { return this_obj_; }

  // Python is happier with functions vs accessing cache_valid. So
  // return and allow setting of cache_valid
  virtual bool cache_valid_flag() const { return cache_valid; }
  virtual void cache_valid_flag(bool V) { cache_valid = V; }
protected:
  bool cache_valid{false};
  // Shared ptr that we can use to get weak_ptr to. This object has
  // exactly the same lifetime as the containing object.
  boost::shared_ptr<CacheInvalidatedObserver> this_obj_;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  Mixin for a class that allows other classes to observe it
  state. When the object state has been updated, the class should
  call notify_update.

  A note on lifetime of objects. When an Observer is destroyed, 
  nothing special needs to be done. The Observable is automatically
  notified that the Object no longer exists, and shouldn't receive 
  notify_update messages anymore. Likewise, nothing special happens
  when the Observable is destroyed, this Observe simple receives no
  more messages from that Observable since it never changes after
  it is dead.

  In some cases, you might actually want the lifetime of the Observer
  to be controlled by the Observable. This would be for a class that
  has no other purpose than to observe another class, say something
  that writes out diagnostic messages whenever a StateVector is
  updated or something like that. In those cases, you can use the
  add_observer_and_keep_reference instead of just add_observer. This
  stashes a copy of the RefPtr so that as long as the Observable
  exists the registered Observer will also.

  The relationship between Observer and Observable is m to n, a 
  Observer can be attached to any number of Observables, and likewise
  an Observable can have any number of Observers attached.

  There are two categories of Observer that we encounter in practice:

  1. Observers that care about what object it is observing, so for
     example a class that does logging for when the state vector
     changes. 
  2. Observers that do some kind of calculation caching, and want to 
     know when the cache is invalid because of a change. These 
     caches often observer multiple objects.
   
  It is useful to separate out the caching observers to:

  1. Make the relationship more explicit
  2. Allow a cache to attach itself to multiple Observables, any
     change will invalidate the cache.

  Another complication is serialization (e.g., calling 
  serializate_write_string). There isn't "one" way to handle
  weak_ptr. The first extreme is to serialize none of them - so
  serialized objects loose all connections. Or we could save all 
  of them, but then serializing a simple object like Pressure might
  pull in the whole world though lots of things pointing to each
  other.

  The way we handle this is to do the serialization twice. The first 
  time, we mark all the Observer<T> that get serialized. The second
  time, we keep all weak_ptr that point to one of these objects. So,
  if you serialize just Pressure you pretty much loose all 
  Observer<Pressure> objects. But if you serialize ForwardModel, you
  get all the Observer<Pressure> that are somehow referenced through
  ForwardModel. 

  This seems like what we will want in general, but we can reevaluate
  this if we change our minds over time.
*******************************************************************/
template<class T> class Observable : public virtual GenericObject {
protected:
  // Not private with T a friend: T is what the observers are told about, which
  // isn't always the derived class (Observable<CloudFraction>).
  // NOLINTNEXTLINE(bugprone-crtp-constructor-accessibility)
  Observable() = default;
public:
  ~Observable() override = default;

  //-----------------------------------------------------------------------
  /// Not copyable or movable. A copy would notify the observers of the
  /// original, which never registered with it and got no notify_add, and
  /// would keep the original's add_observer_and_keep_reference observers
  /// alive too.
  //-----------------------------------------------------------------------

  Observable(const Observable&) = delete;
  Observable& operator=(const Observable&) = delete;

  //-----------------------------------------------------------------------
  /// Add an observer
  //-----------------------------------------------------------------------

  virtual void add_observer(Observer<T>& Obs) = 0;

  //-----------------------------------------------------------------------
  /// Add an CacheInvalidatedObserver
  //-----------------------------------------------------------------------

  void add_cache_invalidated_observer(CacheInvalidatedObserver& Obs)
  {
    CPointerEqual p(Obs.this_obj().get());
    bool already_added =
        std::find_if(colist.begin(), colist.end(), p) != colist.end();
    if(!already_added)
      colist.emplace_back(Obs.this_obj());
  }
  void remove_cache_invalidated_observer(CacheInvalidatedObserver& Obs)
  {
    CPointerEqual p(Obs.this_obj().get());
    colist.remove_if(p);
  }

  //-----------------------------------------------------------------------
  /// Add an observer and keep a reference to it. See the discussion in
  /// the Observer class description for details.
  //-----------------------------------------------------------------------

  void add_observer_and_keep_reference(boost::shared_ptr<Observer<T>>& Obs)
  {
    ref_list.push_back(Obs);
    add_observer(*Obs);
  }

  //-----------------------------------------------------------------------
  /// Remove an observer
  //-----------------------------------------------------------------------

  virtual void remove_observer(Observer<T>& Obs) = 0;

  //-----------------------------------------------------------------------
  /// Remove all observers through calls to the remove_observer routine
  //-----------------------------------------------------------------------
  void clear_observers()
  {
    // Copy out shared_ptrs into a seperate list since olist will be
    // acted upon and have items removed as we iterate
    std::vector<boost::shared_ptr<Observer<T>>> obs_pointers;
    for(boost::weak_ptr<Observer<T>>& obs_ref : olist) {
      boost::shared_ptr<Observer<T>> obs_ptr = obs_ref.lock();
      if(obs_ptr)
        obs_pointers.push_back(obs_ptr);
    }
    std::vector<boost::shared_ptr<CacheInvalidatedObserver>> cobs_pointers;
    for(boost::weak_ptr<CacheInvalidatedObserver>& cobs_ref : colist) {
      boost::shared_ptr<CacheInvalidatedObserver> cobs_ptr = cobs_ref.lock();
      if(cobs_ptr)
        cobs_pointers.push_back(cobs_ptr);
    }

    // Remove each observer with copied list of pointers, olist will
    // be updated on each call to remove_observer
    for(boost::shared_ptr<Observer<T>>& obs_ptr : obs_pointers) {
      remove_observer(*obs_ptr);
    }
    for(boost::shared_ptr<CacheInvalidatedObserver>& cobs_ptr : cobs_pointers) {
      remove_cache_invalidated_observer(*cobs_ptr);
    }
  }

protected:
  //-----------------------------------------------------------------------
  /// Function to call to notify Observers of a state change. The object
  /// should pass itself to this function, so it can be passed to the
  /// Observers.
  //-----------------------------------------------------------------------
  void notify_update_do(const T& Self) const
  {
    const_cast<Observable<T>*>(this)->clean_dead_ptr();
    // Walk copies: an observer may add or remove observers (itself
    // included) when notified, which changes the lists.
    auto ol = olist;
    for(auto& t : ol) {
      boost::shared_ptr<Observer<T>> t2 = t.lock();
      if(t2)
        t2->notify_update(Self);
    }
    auto cl = colist;
    for(auto& t : cl) {
      boost::shared_ptr<CacheInvalidatedObserver> t2 = t.lock();
      if(t2)
        t2->invalidate_cache();
    }
  }

  //-----------------------------------------------------------------------
  // Helper class for comparing against the weak_ptrs used to keep track
  // of observables
  //-----------------------------------------------------------------------

  class PointerEqual {
  public:
    explicit PointerEqual(Observer<T>* t) : t_(t) {}
    bool operator()(const boost::weak_ptr<Observer<T>>& w)
    {
      return w.lock().get() == t_;
    }
    Observer<T>* t_;
  };
  class CPointerEqual {
  public:
    explicit CPointerEqual(CacheInvalidatedObserver* t) : t_(t) {}
    bool operator()(const boost::weak_ptr<CacheInvalidatedObserver>& w)
    {
      return w.lock().get() == t_;
    }
    CacheInvalidatedObserver* t_;
  };

  //-----------------------------------------------------------------------
  /// Add an observer
  //-----------------------------------------------------------------------

  void add_observer_do(Observer<T>& Obs, T& t)
  {
    PointerEqual p(Obs.this_obj.get());
    bool already_added =
        std::find_if(olist.begin(), olist.end(), p) != olist.end();
    if(!already_added) {
      olist.push_back(boost::weak_ptr<Observer<T>>(Obs.this_obj));
      // An observer that refuses (notify_add throws) isn't added.
      try {
        Obs.notify_add(t);
        Obs.notify_add();
      } catch(...) {
        olist.remove_if(p);
        throw;
      }
    }
  }

  void add_observer_do(Observer<T>& Obs)
  {
    PointerEqual p(Obs.this_obj.get());
    bool already_added =
        std::find_if(olist.begin(), olist.end(), p) != olist.end();
    if(!already_added) {
      olist.push_back(boost::weak_ptr<Observer<T>>(Obs.this_obj));
      try {
        Obs.notify_add();
      } catch(...) {
        olist.remove_if(p);
        throw;
      }
    }
  }

  //-----------------------------------------------------------------------
  /// Remove an observer
  //-----------------------------------------------------------------------

  void remove_observer_do(Observer<T>& Obs, T& t)
  {
    PointerEqual p(Obs.this_obj.get());
    olist.remove_if(p);
    Obs.notify_remove(t);
    Obs.notify_remove();
  }

  void remove_observer_do(Observer<T>& Obs)
  {
    PointerEqual p(Obs.this_obj.get());
    olist.remove_if(p);
    Obs.notify_remove();
  }

  class PointerDead {
  public:
    bool operator()(const boost::weak_ptr<Observer<T>>& w)
    {
      return w.expired();
    }
    bool operator()(const boost::weak_ptr<CacheInvalidatedObserver>& w)
    {
      return w.expired();
    }
  };
  //-----------------------------------------------------------------------
  /// Remove any dead pointers.
  //-----------------------------------------------------------------------
  void clean_dead_ptr()
  {
    PointerDead p;
    olist.remove_if(p);
    colist.remove_if(p);
  }
  std::list<boost::weak_ptr<Observer<T>>> olist;
  std::list<boost::weak_ptr<CacheInvalidatedObserver>> colist;
  std::vector<boost::shared_ptr<Observer<T>>> ref_list;

  //-----------------------------------------------------------------------
  /// Used when loading (see observer_serialize_support.h). An observer
  /// that registers itself in its load() can be loaded while our list is
  /// being loaded (it is first reached through the list), so it adds
  /// itself to olist before its entry from the archive is read. Keep the
  /// archive's order (so writing again gives the same archive) and add the
  /// ones registered during the load that aren't already there.
  ///
  /// Archives written before observers outside the archive were left out
  /// (observer_serialize_support.h) have null entries for them. Those are
  /// dropped, so such an archive written again is what a fresh write of
  /// the same object gives.
  //-----------------------------------------------------------------------

  template<class W, class Eq>
  static void merge_loaded(std::list<W>& Lst, std::list<W>& Loaded, Eq Make_eq)
  {
    Loaded.remove_if([](const W& w) { return w.expired(); });
    for(auto& w : Lst) {
      auto p = w.lock();
      if(!p || std::find_if(Loaded.begin(), Loaded.end(), Make_eq(p.get())) ==
                   Loaded.end())
        Loaded.push_back(w);
    }
    Lst.swap(Loaded);
  }
  void merge_loaded(
      std::list<boost::weak_ptr<Observer<T>>>& Loaded_olist,
      std::list<boost::weak_ptr<CacheInvalidatedObserver>>& Loaded_colist)
  {
    merge_loaded(olist, Loaded_olist,
                 [](Observer<T>* p) { return PointerEqual(p); });
    merge_loaded(colist, Loaded_colist,
                 [](CacheInvalidatedObserver* p) { return CPointerEqual(p); });
  }
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
  template<class Archive>
  void save(Archive& ar, const unsigned int version) const;
  template<class Archive> void load(Archive& ar, const unsigned int version);
};
}

#define FP_EXPORT_OBSERVER_KEY(NAME)                                           \
  namespace FullPhysics {                                                      \
  typedef Observer<NAME> Observer##NAME;                                       \
  typedef Observable<NAME> Observable##NAME;                                   \
  }                                                                            \
  FP_EXPORT_KEY(Observer##NAME);                                               \
  FP_EXPORT_KEY(Observable##NAME);

FP_EXPORT_KEY(CacheInvalidatedObserver);
#endif

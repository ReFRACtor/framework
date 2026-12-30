#include "sub_state_vector_observer.h"
#include "fp_serialize_support.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void SubStateVectorObserver::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(StateVectorObserver);
  // Version 0 had the whole state and covariance in each object. Only
  // read, what is written is always the current version.
  if(version < 1) {
    ArrayAd<double, 1> sv_full;
    Array<double, 2> sv_cov_full;
    ar& FP_NVP(sv_full) & FP_NVP(sv_cov_full) & FP_NVP(pstart) & FP_NVP(plen);
    if(pstart >= 0 && plen > 0 && sv_full.rows() > 0)
      set_sub_state(sv_full, sv_cov_full);
    return;
  }
  ar& FP_NVP(sv_sub) & FP_NVP(sv_cov_sub) & FP_NVP(pstart) & FP_NVP(plen);
}

FP_IMPLEMENT(SubStateVectorObserver);

// Copies, so this object doesn't keep the whole state and covariance.
void SubStateVectorObserver::set_sub_state(const ArrayAd<double, 1>& State,
                                           const Array<double, 2>& Cov)
{
  const Range rsub(pstart, pstart + plen - 1);
  sv_sub.reference(ArrayAd<double, 1>(State(rsub)).copy());
  sv_cov_sub.reference(Array<double, 2>(Cov(rsub, rsub)).copy());
}

void SubStateVectorObserver::notify_update(const StateVector& Sv)
{
  if(plen > 0 && Sv.state().rows() < pstart + plen) {
    std::stringstream err_msg;
    err_msg << "StateVector is of size: " << Sv.state().rows()
            << " not the expected size: " << (pstart + plen);
    throw Exception(err_msg.str());
  }

  if(pstart < 0) {
    throw Exception("pstart < 0");
  }

  if(plen > 0)
    set_sub_state(Sv.state_with_derivative(), Sv.state_covariance());

  // So that anything registered as a SubStateVector observer
  // gets notified even if it doesn't contain any SV elements
  update_sub_state(sv_sub, sv_cov_sub);
}

void SubStateVectorObserver::state_vector_name(
    [[maybe_unused]] const StateVector& Sv,
    blitz::Array<std::string, 1>& Sv_name) const
{
  if(plen > 0 && Sv_name.rows() < pstart + plen) {
    throw Exception("StateVector not the expected size");
  }

  if(pstart < 0) {
    throw Exception("pstart < 0");
  }

  if(plen > 0) {
    Array<std::string, 1> sv_name_sub(
        Sv_name(blitz::Range(pstart, pstart + plen - 1)));
    state_vector_name_sub(sv_name_sub);
  }
}

//-----------------------------------------------------------------------
/// Take the given number of state vector parameters. We determine
/// where the starting point to use is when we attach to the state
/// vector.
///
/// Note that it is perfectly legal for Plen to be 0, that just means
/// we don't have any parameters. This is a useful edge case that we
/// support.
//-----------------------------------------------------------------------

void SubStateVectorObserver::state_vector_observer_initialize(int Plen)
{
  range_min_check(Plen, 0);
  plen = Plen;
}

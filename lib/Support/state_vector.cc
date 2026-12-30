#include "state_vector.h"
#include <algorithm>
#include <cmath>
#include "fp_exception.h"
#include "fp_serialize_support.h"
#include "sub_state_vector_observer.h"

using namespace FullPhysics;
using namespace blitz;

template<class Archive>
void StateVector::serialize(Archive& ar, const unsigned int version)
{
  ar& FP_BASE_OBJECT_NVP(ObservableStateVector) & FP_NVP_(x) & FP_NVP_(cov) &
      FP_NVP(pstart);
  // Not 100% sure we want to keep pstart. For now we'll do that, but
  // may need to revisit this. Might want it reset to 1?
  // Before version 1 the names were lost.
  if(version > 0)
    ar& FP_NVP(default_sv_names);
}

FP_IMPLEMENT(StateVector);
FP_OBSERVER_SERIALIZE(StateVector);

#ifdef HAVE_LUA
#include "register_lua.h"
#include "rt_atmosphere.h"
#include "instrument.h"
#include "instrument_correction.h"
#include "stokes_coefficient.h"
#include "absorber_vmr.h"
#include "aerosol_optical.h"
#include "aerosol_extinction.h"
#include "aerosol_property.h"
#include "sample_grid.h"
#include "spectrum_effect.h"

void state_vector_add_observer_instrument(StateVector& Sv, Instrument& inst)
{
  Sv.add_observer(inst);
}

void state_vector_add_observer_atm(StateVector& Sv, RtAtmosphere& atm)
{
  Sv.add_observer(atm);
}

void state_vector_add_observer_scoeff(StateVector& Sv, StokesCoefficient& Scoef)
{
  Sv.add_observer(Scoef);
}

void state_vector_add_observer_spec_effect(
    StateVector& Sv,
    std::vector<std::vector<boost::shared_ptr<SpectrumEffect>>>& se)
{
  for(std::vector<boost::shared_ptr<SpectrumEffect>>& i : se) {
    for(boost::shared_ptr<SpectrumEffect>& j : i)
      Sv.add_observer(*j);
  }
}

void state_vector_add_observer_inst_corr(
    StateVector& Sv,
    std::vector<std::vector<boost::shared_ptr<InstrumentCorrection>>>& se)
{
  for(std::vector<boost::shared_ptr<InstrumentCorrection>>& i : se) {
    for(boost::shared_ptr<InstrumentCorrection>& j : i)
      Sv.add_observer(*j);
  }
}

void state_vector_add_observer_absorber_vmr(StateVector& Sv, AbsorberVmr& avmr)
{
  Sv.add_observer(avmr);
}

void state_vector_add_observer_aerosol_optical(StateVector& Sv,
                                               AerosolOptical& aopt)
{
  Sv.add_observer(aopt);
}

void state_vector_add_observer_aerosol_extinction(StateVector& Sv,
                                                  AerosolExtinction& aext)
{
  Sv.add_observer(aext);
}

void state_vector_add_observer_aerosol_property(StateVector& Sv,
                                                AerosolProperty& aprop)
{
  Sv.add_observer(aprop);
}

void state_vector_add_observer_pressure(StateVector& Sv, Pressure& press)
{
  Sv.add_observer(press);
}

void state_vector_add_observer_temperature(StateVector& Sv, Temperature& temp)
{
  Sv.add_observer(temp);
}

void state_vector_add_observer_ground(StateVector& Sv, Ground& ground)
{
  Sv.add_observer(ground);
}

void state_vector_add_observer_disp(StateVector& Sv, SampleGrid& disp)
{
  Sv.add_observer(disp);
}

void state_vector_print_names(StateVector& Sv)
{
  for(const std::string& s : Sv.state_vector_name())
    std::cout << s << "\n";
}

int state_vector_observer_claimed_size(StateVector& Sv)
{
  return Sv.observer_claimed_size();
}

typedef void (StateVector::*us1)(const blitz::Array<double, 1>&);
typedef void (StateVector::*us2)(const blitz::Array<double, 1>&,
                                 const blitz::Array<double, 2>&);
// clang-format off
REGISTER_LUA_CLASS(StateVector)
.def(luabind::constructor<>())
.def("add_observer", &state_vector_add_observer_instrument)
.def("add_observer", &state_vector_add_observer_atm)
.def("add_observer", &state_vector_add_observer_scoeff)
.def("add_observer", &state_vector_add_observer_spec_effect)
.def("add_observer", &state_vector_add_observer_inst_corr)
.def("add_observer", &state_vector_add_observer_absorber_vmr)
.def("add_observer", &state_vector_add_observer_aerosol_optical)
.def("add_observer", &state_vector_add_observer_aerosol_extinction)
.def("add_observer", &state_vector_add_observer_aerosol_property)
.def("add_observer", &state_vector_add_observer_pressure)
.def("add_observer", &state_vector_add_observer_temperature)
.def("add_observer", &state_vector_add_observer_ground)
.def("add_observer", &state_vector_add_observer_disp)
.def("update_state", ((us1) &StateVector::update_state))
.def("update_state", ((us2) &StateVector::update_state))
.def("print_names", &state_vector_print_names)
.def("state", &StateVector::state)
.def("state_covariance", &StateVector::state_covariance)
.def("observer_claimed_size", &state_vector_observer_claimed_size)
REGISTER_LUA_END()
// clang-format on
#endif

//-----------------------------------------------------------------------
/// Add an observer whose part of the state vector starts at the given
/// index, where add_observer puts it after what is claimed already. The
/// order objects are attached in then doesn't matter, and several can use
/// the same elements.
///
/// The claimed size doesn't change, unless the object goes past it. If we
/// already have a state long enough for the object, it is updated with it
/// (its values, the derivatives and the covariance). So with a state left
/// from another order of the objects, give the new one with update_state
/// before the values are used: what an object kept when it was removed is
/// replaced.
///
/// An object that is attached already stays where it is. It is an error
/// if that isn't the given start.
//-----------------------------------------------------------------------

void StateVector::attach(Observer<StateVector>& Obs, int Start)
{
  range_min_check(Start, 0);
  const auto* sub = dynamic_cast<const SubStateVectorObserver*>(&Obs);
  const std::size_t n_observer = olist.size();
  const int claimed = pstart;
  pstart = Start;
  try {
    add_observer(Obs);
  } catch(...) {
    pstart = claimed;
    throw;
  }
  // Only an object that is new here and has elements claims anything
  const int end = pstart;
  pstart = claimed;
  if(olist.size() != n_observer && end > Start)
    pstart = std::max(claimed, end);
  if(sub && sub->state_vector_start_index() != Start) {
    Exception e;
    e << "StateVector::attach: " << sub->sub_state_identifier()
      << " is attached at " << sub->state_vector_start_index()
      << " already, not at " << Start;
    throw e;
  }
  if(olist.size() == n_observer || x_.rows() == 0)
    return;
  if(!sub || x_.rows() >= Start + sub->sub_vector_size())
    Obs.notify_update(*this);
}

//-----------------------------------------------------------------------
/// The parts of the state vector the attached objects use, in the order
/// of their start. Objects without any elements are left out.
//-----------------------------------------------------------------------

std::vector<StateVectorBlock> StateVector::blocks() const
{
  std::vector<StateVectorBlock> res;
  for(const auto& w : olist) {
    auto p = boost::dynamic_pointer_cast<SubStateVectorObserver>(w.lock());
    if(p && p->sub_vector_size() > 0)
      res.push_back({.name = p->sub_state_identifier(),
                     .start = p->state_vector_start_index(),
                     .length = p->sub_vector_size()});
  }
  std::ranges::stable_sort(res, {}, &StateVectorBlock::start);
  return res;
}

//-----------------------------------------------------------------------
/// Throw an Exception naming the elements that more than one object
/// uses, and the ones up to the claimed size that none does. Both can be
/// intended (e.g. the objects of two forward models retrieving the same
/// gas), so this is only checked when asked for.
//-----------------------------------------------------------------------

void StateVector::check_blocks() const
{
  std::ostringstream problem;
  auto gap = [&problem](int Start, int End) {
    if(End > Start)
      problem << "\n  elements " << Start << " to " << End - 1
              << " are used by no object";
  };
  int end = 0;
  std::string last;
  for(const StateVectorBlock& b : blocks()) {
    gap(end, b.start);
    if(b.start < end)
      problem << "\n  elements " << b.start << " to "
              << std::min(end, b.start + b.length) - 1 << " are used by both "
              << last << " and " << b.name;
    if(b.start + b.length > end) {
      end = b.start + b.length;
      last = b.name;
    }
  }
  gap(end, observer_claimed_size());
  if(!problem.str().empty())
    throw Exception("StateVector:" + problem.str());
}

//-----------------------------------------------------------------------
/// Refuse a state that is too short for an attached object, before
/// anything is stored: the objects before it would have been updated.
/// Not compared with observer_claimed_size, which isn't lowered when an
/// object is removed.
//-----------------------------------------------------------------------

void StateVector::check_size(int Nrow) const
{
  for(const auto& w : olist) {
    auto p = boost::dynamic_pointer_cast<SubStateVectorObserver>(w.lock());
    // One without elements can be past the end
    if(!p || p->sub_vector_size() == 0)
      continue;
    const int need = p->state_vector_start_index() + p->sub_vector_size();
    if(Nrow < need) {
      Exception e;
      e << "StateVector is of size: " << Nrow
        << " not the expected size: " << need << " ("
        << p->sub_state_identifier() << "). The state is unchanged.";
      throw e;
    }
  }
}

//-----------------------------------------------------------------------
/// Refuse a state that isn't finite, or a covariance with a variance that
/// isn't, before anything is stored: an observer that throws in the middle
/// of the notification would leave some observers with the new state and
/// some with the old one.
//-----------------------------------------------------------------------

void StateVector::check_finite(const blitz::Array<double, 1>& X,
                               const blitz::Array<double, 2>* Cov) const
{
  for(int i = 0; i < X.rows(); ++i) {
    bool x_bad = !std::isfinite(X(i));
    if(!x_bad && (!Cov || std::isfinite((*Cov)(i, i))))
      continue;
    Array<std::string, 1> name(state_vector_name());
    Exception e;
    e << "StateVector: the new " << (x_bad ? "value" : "variance")
      << " of element " << i << " ("
      << (i < name.rows() ? name(i) : std::string("no name")) << ") is "
      << (x_bad ? X(i) : (*Cov)(i, i))
      << ", not a finite number. The state is unchanged.";
    throw e;
  }
}

//-----------------------------------------------------------------------
/// Update the state vector. This version keeps the covariance if it
/// has the size of X, and otherwise sets it to a dummy identity matrix
/// of that size.
//-----------------------------------------------------------------------

void StateVector::update_state(const blitz::Array<double, 1>& X)
{
  check_size(X.rows());
  check_finite(X, nullptr);
  x_.resize(X.rows(), X.rows());
  x_.value() = X;
  x_.jacobian() = 0;

  for(int i = 0; i < x_.rows(); ++i) {
    x_.jacobian()(i, i) = 1;
  }

  // Only set dummy covariance values when it is empty or the state vector size change. Don't
  // overwrite anything that may have been written by the other overloaded update_state method
  if(cov_.rows() != x_.rows() or cov_.cols() != x_.rows()) {
    cov_.resize(x_.rows(), x_.rows());
    cov_ = 0;

    for(int i = 0; i < x_.rows(); ++i) {
      cov_(i, i) = 1;
    }
  }

  notify_update_do(*this);
}

//-----------------------------------------------------------------------
/// Update the state vector and covariance.
//-----------------------------------------------------------------------

void StateVector::update_state(const blitz::Array<double, 1>& X,
                               const blitz::Array<double, 2>& Cov)
{
  if(X.rows() != Cov.rows() || X.rows() != Cov.cols()) {
    throw Exception(
        "X and Cov need to be the same size when updating the StateVector");
  }

  check_size(X.rows());
  check_finite(X, &Cov);
  x_.resize(X.rows(), X.rows());
  x_.value() = X;
  x_.jacobian() = 0;

  for(int i = 0; i < x_.rows(); ++i) {
    x_.jacobian()(i, i) = 1;
  }

  cov_.reference(Cov.copy());
  notify_update_do(*this);
}

//-----------------------------------------------------------------------
/// Update the state vector and covariance. This variation sets the
/// jacobian of X directly, rather than assuming it is an identity matrix.
//-----------------------------------------------------------------------

void StateVector::update_state(const ArrayAd<double, 1>& X,
                               const blitz::Array<double, 2>& Cov)
{
  if(X.rows() != Cov.rows() || X.rows() != Cov.cols()) {
    throw Exception(
        "X and Cov need to be the same size when updating the StateVector");
  }

  check_size(X.rows());
  check_finite(X.value(), &Cov);
  x_.reference(X.copy());
  cov_.reference(Cov.copy());
  notify_update_do(*this);
}

//-----------------------------------------------------------------------
/// Return name of each state vector element.
//-----------------------------------------------------------------------

Array<std::string, 1> StateVector::state_vector_name() const
{
  Array<std::string, 1> res(std::max(state().rows(), observer_claimed_size()));

  for(int i = 0; i < res.rows(); ++i) {
    if(i < static_cast<int>(default_sv_names.size())) {
      res(i) = default_sv_names[static_cast<std::size_t>(i)];
    } else {
      res(i) = "State vector " + std::to_string(i + 1);
    }
  }

  // A copy, an observer may remove itself when asked.
  auto ol = olist;
  for(const auto& t : ol) {
    boost::shared_ptr<StateVectorObserver> t2 =
        boost::dynamic_pointer_cast<StateVectorObserver>(t.lock());

    if(t2) {
      t2->state_vector_name(*this, res);
    }
  }
  return res;
}

void StateVector::print(std::ostream& Os) const
{
  const static int sv_num_width = 17;
  Array<std::string, 1> svname = state_vector_name();

  for(int i = 0; i < std::max(svname.rows(), state().rows()); ++i) {
    Os << std::setprecision(sv_num_width - 7) << std::setw(sv_num_width);

    if(i < state().rows()) {
      Os << state()(i);
    } else {
      Os << "Past end state vector";
    }

    Os << "  ";

    if(i < svname.rows()) {
      Os << svname(i);
    } else {
      Os << "Unlabeled row " << i;
    }

    Os << '\n';
  }
}

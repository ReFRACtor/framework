#include "linear_interpolate.h"
#include "fp_serialize_support.h"
#include <boost/serialization/map.hpp>
#include <boost/serialization/vector.hpp>
#include <map>
using namespace FullPhysics;

template<class TX, class TY>
template<class Archive>
void InterpolatePoint<TX, TY>::serialize(
    [[maybe_unused]] Archive& ar, [[maybe_unused]] const unsigned int version)
{
  // Nothing to do
}

template<class TX, class TY>
template<class Archive>
void Return1Point<TX, TY>::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  register_serialized_base<Return1Point<TX, TY>, InterpolatePoint<TX, TY>>();
  // InterpolatePoint isn't a GenericObject, so the cast above doesn't
  // lead there: register it too, for writing through a GenericObject
  // pointer.
  register_serialized_base<Return1Point<TX, TY>, GenericObject>();
  ar& FP_NVP_(x0) & FP_NVP_(y0);
}

template<class TX, class TY>
template<class Archive>
void LinearInterpolate2Point<TX, TY>::serialize(
    Archive& ar, [[maybe_unused]] const unsigned int version)
{
  register_serialized_base<LinearInterpolate2Point<TX, TY>,
                           InterpolatePoint<TX, TY>>();
  // InterpolatePoint isn't a GenericObject, so the cast above doesn't
  // lead there: register it too, for writing through a GenericObject
  // pointer.
  register_serialized_base<LinearInterpolate2Point<TX, TY>, GenericObject>();
  ar& FP_NVP_(x0) & FP_NVP_(x1) & FP_NVP_(y0) & FP_NVP_(delta_y0);
}

template<class TX, class TY>
template<class Archive>
void LinearInterpolate<TX, TY>::serialize(Archive& ar,
                                          const unsigned int version)
{
  register_serialized_base<LinearInterpolate<TX, TY>, GenericObject>();
  FP_SPLIT_SAVE_LOAD(ar, version);
}

template<class TX, class TY>
template<class Archive>
void LinearInterpolate<TX, TY>::save(
    Archive& ar, [[maybe_unused]] const unsigned int version) const
{
  ar& FP_NVP_(x) & FP_NVP_(y) & FP_NVP_(slope) & FP_NVP(out_of_range);
}

template<class TX, class TY>
template<class Archive>
void LinearInterpolate<TX, TY>::load(Archive& ar, const unsigned int version)
{
  if(version > 0) {
    ar& FP_NVP_(x) & FP_NVP_(y) & FP_NVP_(slope) & FP_NVP(out_of_range);
    return;
  }
  // Before version 1 a map from the end of each interval to an object. The
  // slope is taken as it is, so the results are the same.
  std::map<TX, boost::shared_ptr<InterpolatePoint<TX, TY>>> inter;
  ar& FP_NVP(inter) & FP_NVP(out_of_range);
  x_.clear();
  y_.clear();
  slope_.clear();
  for(const auto& [xend, point] : inter) {
    if(auto p = boost::dynamic_pointer_cast<LinearInterpolate2Point<TX, TY>>(
           point)) {
      x_.push_back(p->x_min());
      y_.push_back(p->y0());
      slope_.push_back(p->slope());
    } else {
      x_.push_back(xend);
      y_.push_back((*point)(xend));
    }
  }
  if(!slope_.empty()) {
    const auto& [xend, point] = *inter.rbegin();
    x_.push_back(xend);
    y_.push_back((*point)(xend));
  }
}

FP_IMPLEMENT(InterpolatePoint_double_double);
FP_IMPLEMENT(Return1Point_double_double);
FP_IMPLEMENT(LinearInterpolate2Point_double_double);
FP_IMPLEMENT(LinearInterpolate_double_double);

// See comments in linear_interpolate.h
// FP_IMPLEMENT(InterpolatePoint_double_auto_derivative_double);
// FP_IMPLEMENT(Return1Point_double_auto_derivative_double);
// FP_IMPLEMENT(LinearInterpolate2Point_double_auto_derivative_double);
// FP_IMPLEMENT(LinearInterpolate_double_auto_derivative_double);

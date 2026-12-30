#pragma once
#include "printable.h"
#include "fp_exception.h"
#include "auto_derivative.h"
#include <algorithm>
#include <iterator>
#include <sstream>
#include <vector>
#include <boost/shared_ptr.hpp>

namespace FullPhysics {

template<class TX, class TY> class InterpolatePoint;
template<>
class InterpolatePoint<AutoDerivative<double>, AutoDerivative<double>>;

/****************************************************************/ /**
  Interface for interpolating values
*******************************************************************/

template<class TX, class TY> class InterpolatePoint {
public:
  InterpolatePoint() = default;
  InterpolatePoint(const InterpolatePoint&) = default;
  InterpolatePoint& operator=(const InterpolatePoint&) = default;
  virtual ~InterpolatePoint() = default;
  virtual const TX& x_min() const = 0;
  virtual const TX& x_max() const = 0;
  virtual TY operator()(const TX& x) const = 0;
private:
  FP_SERIALIZABLE();
};

/****************************************************************/ /**
  This just returns the same y value, always
*******************************************************************/

template<class TX, class TY> class Return1Point;
template<> class Return1Point<AutoDerivative<double>, AutoDerivative<double>>;

template<class TX, class TY>
class Return1Point : public InterpolatePoint<TX, TY>,
                     public Printable<Return1Point<TX, TY>> {
public:
  Return1Point(const TX& x0, const TY& y0) : x0_(x0), y0_(y0) {}
  const TX& x_min() const override { return x0_; }
  const TX& x_max() const override { return x0_; }
  TY operator()([[maybe_unused]] const TX& x) const override { return y0_; }
  void print(std::ostream& Os) const { Os << "Return1Point"; }
private:
  TX x0_{};
  TY y0_{};
  Return1Point() = default;
  FP_SERIALIZABLE();
};

template<class TX, class TY> class LinearInterpolate2Point;
template<>
class LinearInterpolate2Point<AutoDerivative<double>, AutoDerivative<double>>;

/****************************************************************/ /**
  This does linear interpolate between two points.
*******************************************************************/

template<class TX, class TY>
class LinearInterpolate2Point
  : public InterpolatePoint<TX, TY>,
    public Printable<LinearInterpolate2Point<TX, TY>> {
public:
  LinearInterpolate2Point(const TX& x0, const TY& y0, const TX& x1,
                          const TY& y1)
    : x0_(x0), x1_(x1), y0_(y0), delta_y0_((y1 - y0) / (x1 - x0))
  {
    range_max_check(x0, x1);
  }
  const TX& x_min() const override { return x0_; }
  const TX& x_max() const override { return x1_; }
  TY operator()(const TX& x) const override
  {
    return TY(y0_ + delta_y0_ * (x - x0_));
  }
  void print(std::ostream& Os) const { Os << "LinearInterpolate2Point"; }
  /// y at x_min(), and the slope
  const TY& y0() const { return y0_; }
  const TY& slope() const { return delta_y0_; }
private:
  TX x0_{};
  TX x1_{};
  TY y0_{};
  TY delta_y0_{};
  LinearInterpolate2Point() = default;
  FP_SERIALIZABLE();
};

template<class TX, class TY> class LinearInterpolate;
template<>
class LinearInterpolate<AutoDerivative<double>, AutoDerivative<double>>;
/****************************************************************/ /**
  This class takes a set of points and values, and linearly
  interpolates between those values. 

  This works for any type TX of x and TY of y. TX is typically a
  double or float, but it might also be something like
  AutoDerivative<double>. TX needs to be ordered by the "<" operator.

  If you request a value for X outside of the range originally passed
  in, then the behavior depends on the value passed in the
  constructor. We can extrapolate, "clip" (i.e., use the minimum value
  for x < min, the maximum value for x > max), or trigger an
  exception. 
*******************************************************************/
template<class TX, class TY>
class LinearInterpolate : public Printable<LinearInterpolate<TX, TY>> {
public:
  // A fixed underlying type makes any int (one from Python, say) a valid
  // value, so the check for a value that is none of these is defined.
  enum BehaviorOutOfRange : int {
    OUT_OF_RANGE_EXTRAPOLATE = 0,
    OUT_OF_RANGE_CLIP,
    OUT_OF_RANGE_ERROR
  };
  LinearInterpolate() = default;

  //-----------------------------------------------------------------------
  /// Constructor. This takes iterators to give x and y, along with the
  /// behavior when called with out of range data.
  //-----------------------------------------------------------------------

  template<class I1, class I2>
  LinearInterpolate(I1 xstart, I1 xend, I2 ystart,
                    BehaviorOutOfRange Out_of_range = OUT_OF_RANGE_EXTRAPOLATE)
    : out_of_range(Out_of_range)
  {
    const auto n = static_cast<std::size_t>(std::distance(xstart, xend));
    x_.reserve(n);
    y_.reserve(n);
    for(; xstart != xend; ++xstart, ++ystart) {
      if(!x_.empty() && *xstart <= x_.back())
        throw Exception("X needs to be sorted");
      x_.push_back(*xstart);
      y_.push_back(*ystart);
    }
    fill_slope();
  }

  //-----------------------------------------------------------------------
  /// Interpolate at x. It is an error if there are no points, and with one
  /// point the result is always its y.
  //-----------------------------------------------------------------------

  TY operator()(const TX& x) const
  {
    if(x_.empty()) {
      throw Exception("Can not interpolate since interpolation map is empty.");
    }
    // The first interval that ends at x or after it
    const std::size_t last = slope_.empty() ? 0 : slope_.size() - 1;
    auto end_begin = x_.begin() + (slope_.empty() ? 0 : 1);
    auto e = std::lower_bound(end_begin, x_.end(), x);
    if(e == x_.end()) { // Are we past the end?
      switch(out_of_range) {
      case OUT_OF_RANGE_ERROR:
        range_error(x, "past the end of");
      case OUT_OF_RANGE_EXTRAPOLATE:
        return interval(last, x);
      case OUT_OF_RANGE_CLIP:
        return interval(last, x_.back());
      default:
        throw Exception("Unknown out_of_range value");
      }
    }
    const auto i = static_cast<std::size_t>(e - end_begin);
    if(x >= x_[i])
      return interval(i, x);
    switch(out_of_range) {
    case OUT_OF_RANGE_ERROR:
      range_error(x, "outside of");
    case OUT_OF_RANGE_EXTRAPOLATE:
      return interval(i, x);
    case OUT_OF_RANGE_CLIP:
      return interval(i, x_[i]);
    default:
      throw Exception("Unknown out_of_range value");
    }
  }
  void print(std::ostream& Os) const { Os << "LinearInterpolate"; }
  static std::string name() { return "linear linear"; }

  /// The range of x of the data. There has to be some.
  const TX& x_min() const { return x_.front(); }
  const TX& x_max() const { return x_.back(); }
private:
  // The points, by increasing x, and the slope of each interval (none for a
  // single point). In arrays, because a table can have a million points.
  std::vector<TX> x_;
  std::vector<TY> y_;
  std::vector<TY> slope_;
  BehaviorOutOfRange out_of_range = OUT_OF_RANGE_EXTRAPOLATE;

  void fill_slope()
  {
    slope_.clear();
    if(x_.size() < 2)
      return;
    slope_.reserve(x_.size() - 1);
    for(std::size_t i = 0; i + 1 < x_.size(); ++i)
      slope_.push_back(TY((y_[i + 1] - y_[i]) / (x_[i + 1] - x_[i])));
  }
  TY interval(std::size_t i, const TX& x) const
  {
    if(slope_.empty())
      return y_.front();
    return TY(y_[i] + slope_[i] * (x - x_[i]));
  }
  [[noreturn]] void range_error(const TX& x, const char* Where) const
  {
    std::stringstream err_msg;
    err_msg << "Linear interpolation point " << x << " is " << Where
            << " interpolation range: "
            << "[" << x_min() << ", " << x_max() << "]";
    throw Exception(err_msg.str());
  }
  FP_SERIALIZABLE_WITH_SPLIT();
};

using InterpolatePoint_double_double = InterpolatePoint<double, double>;
using Return1Point_double_double = Return1Point<double, double>;
using LinearInterpolate2Point_double_double =
    LinearInterpolate2Point<double, double>;
using LinearInterpolate_double_double = LinearInterpolate<double, double>;
using InterpolatePoint_double_auto_derivative_double =
    InterpolatePoint<double, AutoDerivative<double>>;
using Return1Point_double_auto_derivative_double =
    Return1Point<double, AutoDerivative<double>>;
using LinearInterpolate2Point_double_auto_derivative_double =
    LinearInterpolate2Point<double, AutoDerivative<double>>;
using LinearInterpolate_double_auto_derivative_double =
    LinearInterpolate<double, AutoDerivative<double>>;
}
// Specialization for autoderivative
#include "linear_interpolate_ad.h"

FP_EXPORT_KEY(InterpolatePoint_double_double);
FP_EXPORT_KEY(Return1Point_double_double);
FP_EXPORT_KEY(LinearInterpolate2Point_double_double);
FP_EXPORT_KEY(LinearInterpolate_double_double);
FP_CLASS_VERSION(LinearInterpolate_double_double, 1);

// I don't think these work correctly. The serialization is also
// pretty slow. We could probably come up with a more optimized way
// to serialize these, but this is only used in a handful of places
// and the data is easy enough to regenerate from other things we are
// already serializing. Comment out for now so we don't accidentally
// use this. We can uncomment and sort this out if it becomes an issue.
// FP_EXPORT_KEY(InterpolatePoint_double_auto_derivative_double);
// FP_EXPORT_KEY(Return1Point_double_auto_derivative_double);
// FP_EXPORT_KEY(LinearInterpolate2Point_double_auto_derivative_double);
// FP_EXPORT_KEY(LinearInterpolate_double_auto_derivative_double);

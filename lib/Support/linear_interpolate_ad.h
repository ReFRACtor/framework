#pragma once
#include "linear_interpolate.h"
#include "auto_derivative.h"
#include <iostream>

namespace FullPhysics {

template<>
class InterpolatePoint<AutoDerivative<double>, AutoDerivative<double>> {
public:
  virtual ~InterpolatePoint() = default;
  virtual const AutoDerivative<double>& x_min() const = 0;
  virtual const AutoDerivative<double>& x_max() const = 0;
  virtual void interpolate(const AutoDerivative<double>& x,
                           const AutoDerivativeRef<double>& res) const = 0;
};

template<>
class Return1Point<AutoDerivative<double>, AutoDerivative<double>>
  : public InterpolatePoint<AutoDerivative<double>, AutoDerivative<double>>,
    public Printable<
        Return1Point<AutoDerivative<double>, AutoDerivative<double>>> {
public:
  Return1Point(const AutoDerivative<double>& x0,
               const AutoDerivative<double>& y0)
    : x0_(x0), y0_(y0)
  {
  }
  const AutoDerivative<double>& x_min() const override { return x0_; }
  const AutoDerivative<double>& x_max() const override { return x0_; }
  void interpolate([[maybe_unused]] const AutoDerivative<double>& x,
                   const AutoDerivativeRef<double>& res) const override
  {
    res = y0_;
  }
  void print(std::ostream& Os) const { Os << "Return1Point"; }
private:
  AutoDerivative<double> x0_;
  AutoDerivative<double> y0_;
};

namespace detail {
/// y0 + slope * (x - x0) into res, without temporaries for the gradients
inline void interpolate_interval(const AutoDerivative<double>& x0,
                                 const AutoDerivative<double>& y0,
                                 const AutoDerivative<double>& slope,
                                 const AutoDerivative<double>& x,
                                 const AutoDerivativeRef<double>& res)
{
  res.value_ref() = y0.value() + slope.value() * (x.value() - x0.value());
  if(x.is_constant() && y0.is_constant())
    res.gradient_ref() = 0;
  else if(x.is_constant())
    res.gradient_ref() = y0.gradient() +
                         slope.gradient() * (x.value() - x0.value()) -
                         slope.value() * x0.gradient();
  else if(y0.is_constant())
    res.gradient_ref() = slope.value() * x.gradient();
  else
    res.gradient_ref() = y0.gradient() +
                         slope.gradient() * (x.value() - x0.value()) +
                         slope.value() * (x.gradient() - x0.gradient());
}
}

/****************************************************************/ /**
  This is a specialization of LinearInterpolate2Point for AutoDerivative.
  This specialization should run faster.
*******************************************************************/

template<>
class LinearInterpolate2Point<AutoDerivative<double>, AutoDerivative<double>>
  : public InterpolatePoint<AutoDerivative<double>, AutoDerivative<double>>,
    public Printable<LinearInterpolate2Point<AutoDerivative<double>,
                                             AutoDerivative<double>>> {
public:
  LinearInterpolate2Point(const AutoDerivative<double>& x0,
                          const AutoDerivative<double>& y0,
                          const AutoDerivative<double>& x1,
                          const AutoDerivative<double>& y1)
    : x0_(x0), x1_(x1), y0_(y0), delta_y0_((y1 - y0) / (x1 - x0))
  {
    range_max_check(x0, x1);
  }
  const AutoDerivative<double>& x_min() const override { return x0_; }
  const AutoDerivative<double>& x_max() const override { return x1_; }
  void interpolate(const AutoDerivative<double>& x,
                   const AutoDerivativeRef<double>& res) const override
  {
    detail::interpolate_interval(x0_, y0_, delta_y0_, x, res);
  }
  void print(std::ostream& Os) const { Os << "LinearInterpolate2Point"; }
private:
  AutoDerivative<double> x0_;
  AutoDerivative<double> x1_;
  AutoDerivative<double> y0_;
  AutoDerivative<double> delta_y0_;
};

/****************************************************************/ /**
  This is a specialization of LinearInterpolate for AutoDerivative.
  This specialization should run faster.
*******************************************************************/

template<>
class LinearInterpolate<AutoDerivative<double>, AutoDerivative<double>>
  : public Printable<
        LinearInterpolate<AutoDerivative<double>, AutoDerivative<double>>> {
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
    // The number of variables of all the points: constant points are
    // padded to it wherever they are, not only after the first.
    I1 xi = xstart;
    I2 yi = ystart;
    for(; xi != xend; ++xi, ++yi)
      nvar = std::max(nvar,
                      std::max(xi->number_variable(), yi->number_variable()));
    const auto n = static_cast<std::size_t>(std::distance(xstart, xend));
    x_.reserve(n);
    y_.reserve(n);
    for(; xstart != xend; ++xstart, ++ystart) {
      const AutoDerivative<double> x = padded(*xstart);
      const AutoDerivative<double> y = padded(*ystart);
      if(x.number_variable() != nvar || y.number_variable() != nvar)
        throw Exception(
            n == 1 ? "x0 and y0 need  to have the same number of variables"
                   : "All X and Y need to have the same number of variables");
      if(!x_.empty() && x <= x_.back())
        throw Exception("X needs to be sorted");
      if(!x_.empty())
        slope_.push_back((y - y_.back()) / (x - x_.back()));
      x_.push_back(x);
      y_.push_back(y);
    }
  }
  AutoDerivative<double> operator()(const AutoDerivative<double>& x) const
  {
    AutoDerivative<double> res;
    res.gradient().resize(std::max(nvar, x.number_variable()));
    AutoDerivativeRef<double> res2(res.value(), res.gradient());
    interpolate(x, res2);
    return res;
  }
  // Version of operator() that avoids creating a new temporary for
  // returning. Instead we use an existing ArrayRef. Note that this
  // should already be the right size, if it isn't an error will
  // occur.
  void interpolate(const AutoDerivative<double>& x,
                   const AutoDerivativeRef<double>& res) const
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
        interval(last, x, res);
        return;
      case OUT_OF_RANGE_CLIP:
        interval(last, x_.back(), res);
        return;
      default:
        throw Exception("Unknown out_of_range value");
      }
    }
    const auto i = static_cast<std::size_t>(e - end_begin);
    if(x >= x_[i]) {
      interval(i, x, res);
      return;
    }
    switch(out_of_range) {
    case OUT_OF_RANGE_ERROR:
      range_error(x, "outside of");
    case OUT_OF_RANGE_EXTRAPOLATE:
      interval(i, x, res);
      return;
    case OUT_OF_RANGE_CLIP:
      interval(i, x_[i], res);
      return;
    default:
      throw Exception("Unknown out_of_range value");
    }
  }
  void print(std::ostream& Os) const { Os << "LinearInterpolate"; }
  static std::string name() { return "linear linear"; }
private:
  // The points, by increasing x, and the slope of each interval (none for a
  // single point)
  std::vector<AutoDerivative<double>> x_, y_, slope_;
  BehaviorOutOfRange out_of_range{};
  int nvar = 0;
  AutoDerivative<double> padded(AutoDerivative<double> V) const
  {
    if(nvar > 0 && V.is_constant()) {
      V.gradient().resize(nvar);
      V.gradient() = 0;
    }
    return V;
  }
  void interval(std::size_t i, const AutoDerivative<double>& x,
                const AutoDerivativeRef<double>& res) const
  {
    if(slope_.empty())
      res = y_.front();
    else
      detail::interpolate_interval(x_[i], y_[i], slope_[i], x, res);
  }
  [[noreturn]] void range_error(const AutoDerivative<double>& x,
                                const char* Where) const
  {
    std::stringstream err_msg;
    err_msg << "Linear interpolation AD point " << x.value() << " is " << Where
            << " interpolation range: "
            << "[" << x_.front().value() << ", " << x_.back().value() << "]";
    throw Exception(err_msg.str());
  }
};
}

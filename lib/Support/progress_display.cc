#include "progress_display.h"
#include <algorithm>

using namespace FullPhysics;

namespace {
/// A star for each 2%
const double number_step = 50.0;
}

ProgressDisplay::ProgressDisplay(std::size_t Expected_count, std::ostream& Os)
  : os(Os), expected_count_(std::max<std::size_t>(Expected_count, 1))
{
  os << "\n0%   10   20   30   40   50   60   70   80   90   100%\n"
     << "|----|----|----|----|----|----|----|----|----|----|\n"
     << std::flush;
}

ProgressDisplay& ProgressDisplay::operator+=(std::size_t Increment)
{
  count_ += Increment;
  if(count_ < next_star)
    return *this;
  const double expected = static_cast<double>(expected_count_);
  const auto star_due = static_cast<std::size_t>(static_cast<double>(count_) /
                                                 expected * number_step);
  // At least one, so the first count shows that something runs
  do {
    os << '*' << std::flush;
    ++number_star;
  } while(number_star < star_due);
  next_star = static_cast<std::size_t>(static_cast<double>(number_star) /
                                       number_step * expected);
  if(count_ == expected_count_) {
    // The one under the last mark of the scale
    if(number_star < 51)
      os << '*';
    os << '\n' << std::flush;
  }
  return *this;
}

#pragma once
#include <cstddef>
#include <ostream>

namespace FullPhysics {
/****************************************************************/ /**
  Shows the progress of a long calculation as a line of up to 51 stars
  under a scale from 0 to 100%.

  The stream is kept by reference, so it has to outlive this object.
*******************************************************************/
class ProgressDisplay {
public:
  //-----------------------------------------------------------------------
  /// Writes the scale. Expected_count is the count that is 100%.
  //-----------------------------------------------------------------------

  ProgressDisplay(std::size_t Expected_count, std::ostream& Os);

  //-----------------------------------------------------------------------
  /// Add to the count, and write the stars that are due.
  //-----------------------------------------------------------------------

  ProgressDisplay& operator+=(std::size_t Increment);

  std::size_t count() const { return count_; }
  std::size_t expected_count() const { return expected_count_; }
  ~ProgressDisplay() = default;
  ProgressDisplay(const ProgressDisplay&) = delete;
  ProgressDisplay& operator=(const ProgressDisplay&) = delete;
private:
  std::ostream& os;
  std::size_t expected_count_;
  std::size_t count_{0};
  // Count at which the next star is due
  std::size_t next_star{0};
  std::size_t number_star{0};
};
}

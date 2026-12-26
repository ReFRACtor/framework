#ifndef LEVEL_1B_AVERAGE_H
#define LEVEL_1B_AVERAGE_H
#include "level_1b.h"
#include <boost/shared_ptr.hpp>
#include <functional>
#include <vector>

namespace FullPhysics {
/****************************************************************/ /**
  This reads averages a set of Level1b classes to get the various
  values. This is used for example on Gosat, where we average the S
  and P data.
*******************************************************************/
class Level1bAverage : public Level1b {
public:
  explicit Level1bAverage(const std::vector<boost::shared_ptr<Level1b>>& Data)
    : l1b(Data)
  {
  }
  ~Level1bAverage() override = default;
  int number_spectrometer() const override;
  DoubleWithUnit relative_velocity(int Spec_index) const override;
  Time time(int Spec_index) const override;
  SpectralDomain sample_grid(int Spec_index) const override;

  DoubleWithUnit latitude(int i) const override;
  DoubleWithUnit longitude(int i) const override;
  DoubleWithUnit sounding_zenith(int i) const override;
  DoubleWithUnit sounding_azimuth(int i) const override;
  blitz::Array<double, 1> stokes_coefficient(int i) const override;
  DoubleWithUnit solar_zenith(int i) const override;
  DoubleWithUnit solar_azimuth(int i) const override;
  DoubleWithUnit altitude(int i) const override;

  void print(std::ostream& Os) const override;
  SpectralRange radiance(int Spec_index) const override;
private:
  template<typename T> bool check_field_equal(T&& check_field) const;
  template<typename T> bool check_field_equal(T&& check_field, int arg1) const;
  template<typename T>
  void assert_field_equal(T&& check_field, const char* Name) const;
  template<typename T>
  void assert_field_equal(T&& check_field, const char* Name, int arg1) const;
  std::vector<boost::shared_ptr<Level1b>> l1b;
  Level1bAverage() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(Level1bAverage);
#endif

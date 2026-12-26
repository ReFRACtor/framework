#ifndef EXAMPLE_L1B_H
#define EXAMPLE_L1B_H

#include "level_1b_sample_coefficient.h"
#include "hdf_file.h"
#include "unit.h"
#include "double_with_unit.h"

namespace FullPhysics {

/****************************************************************/ /**
  This is an example L1B reader that reads a HDF formatted file
  that corresponds one-to-one with the expected interface.
*******************************************************************/

class ExampleLevel1b : public Level1bSampleCoefficient {
public:
  ExampleLevel1b(const boost::shared_ptr<HdfFile>& input_file,
                 const std::string& observation_id);
  ExampleLevel1b(const std::string& input_filename,
                 const std::string& observation_id);
  ~ExampleLevel1b() override = default;

  int number_spectrometer() const override;
  int number_sample(int i) const override;

  DoubleWithUnit latitude(int i) const override
  {
    return read_scalar_with_unit(group_name + "/latitude", i, units::deg);
  }

  DoubleWithUnit longitude(int i) const override
  {
    return read_scalar_with_unit(group_name + "/longitude", i, units::deg);
  }

  DoubleWithUnit solar_zenith(int i) const override
  {
    return read_scalar_with_unit(group_name + "/solar_zenith", i, units::deg);
  }

  DoubleWithUnit solar_azimuth(int i) const override
  {
    return read_scalar_with_unit(group_name + "/solar_azimuth", i, units::deg);
  }

  DoubleWithUnit altitude(int i) const override
  {
    return read_scalar_with_unit(group_name + "/altitude", i, units::deg);
  }

  DoubleWithUnit sounding_zenith(int i) const override
  {
    return read_scalar_with_unit(group_name + "/observation_zenith", i,
                                 units::deg);
  }

  DoubleWithUnit sounding_azimuth(int i) const override
  {
    return read_scalar_with_unit(group_name + "/observation_azimuth", i,
                                 units::deg);
  }

  blitz::Array<double, 1> stokes_coefficient(int i) const override
  {
    return read_array(group_name + "/stokes_coefficient", i);
  }

  DoubleWithUnit relative_velocity(int i) const override
  {
    return read_scalar_with_unit(group_name + "/relative_velocity", i,
                                 units::deg);
  }

  Time time(int i) const override
  {
    return Time::time_pgs(read_scalar(group_name + "/time_tai93", i));
  }

  ArrayWithUnit<double, 1> spectral_coefficient(int i) const override
  {
    return read_array_with_unit(group_name + "/spectral_coefficient", i,
                                units::micron);
  }

  blitz::Array<double, 1> spectral_variable(int sensor_index) const override;

  void print(std::ostream& Os) const override { Os << "ExampleL1b"; };

  SpectralRange radiance(int Spec_index) const override;

  const boost::shared_ptr<HdfFile>& input() const { return input_; }

  int data_index() const { return data_index_; }
private:
  DoubleWithUnit read_scalar_with_unit(const std::string& dataset_name, int i,
                                       const Unit& default_unit) const;
  double read_scalar(const std::string& dataset_name, int i) const;

  ArrayWithUnit<double, 1> read_array_with_unit(const std::string& dataset_name,
                                                int i,
                                                const Unit& default_unit) const;
  blitz::Array<double, 1> read_array(const std::string& dataset_name,
                                     int i) const;
  boost::shared_ptr<HdfFile> input_;
  int data_index_ = 0;
  ExampleLevel1b() = default;
  const std::string group_name = "Level1b";
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};
}

FP_EXPORT_KEY(ExampleLevel1b)
#endif

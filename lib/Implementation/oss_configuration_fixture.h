#ifndef OSS_CONFIGURATION_FIXTURE_H
#define OSS_CONFIGURATION_FIXTURE_H
#include <blitz/array.h>
#include <boost/shared_ptr.hpp>
#include <boost/make_shared.hpp>

#include "global_fixture.h"
#include "hdf_file.h"
#include "absorber_vmr.h"
#include "temperature.h"
#include "surface_temperature.h"
#include "ground_piecewise.h"
#include "oss_interface.h"

namespace FullPhysics {
/****************************************************************/ /**
  The OSS tests' input and reference. The input
  (test/unit/data/in/oss/oss_airs_input.h5) is a plain atmosphere for
  the AIRS OSS files of refractor_test_data/OSP/OSS_FM (oss_data_dir());
  the reference
  (test/unit/data/expected/oss_interface/oss_airs_reference.h5) is what
  refractor-muses' MusesOssHandle gives for it. Both are written by
  script/make_oss_reference.py, which lists what is in them.

  The input is given twice: as it goes to OssMasters (surface first, in
  float) and as framework objects for OssForwardModel (the usual
  framework order, top of the atmosphere first).
*******************************************************************/
class OssConfigurationFixture : public GlobalFixture {
public:
  OssConfigurationFixture();
  ~OssConfigurationFixture() = default;

  /// True if the OSS data files are there; a test skips otherwise.
  bool have_oss_data;
  static const char* no_oss_data_reason;

  std::string sel_file, od_file, sol_file, fix_file;
  std::vector<std::string> gas_names;
  std::vector<std::string> gas_jacobian_names;
  int num_level;

  /// The input as OssMasters takes it, with the cloud.
  boost::shared_ptr<OssModifiedInputs> modified_inputs;
  float min_extinction_cloud;

  /// The channels of the reference's two sensors.
  std::vector<boost::shared_ptr<SpectralDomain>> sensor_domains;

  boost::shared_ptr<HdfFile> reference;

  /// The same atmosphere as framework objects
  std::vector<boost::shared_ptr<AbsorberVmr>> config_vmr;
  boost::shared_ptr<Pressure> config_pressure;
  boost::shared_ptr<Temperature> config_temperature;
  boost::shared_ptr<SurfaceTemperature> config_skin_temperature;
  boost::shared_ptr<GroundPiecewise> config_ground;
  DoubleWithUnit config_obs_zen_ang;
  DoubleWithUnit config_sol_zen_ang;
  DoubleWithUnit config_lat;
  DoubleWithUnit config_surf_alt;
  bool config_lambertian;

  boost::shared_ptr<OssFixedInputs>
  fixed_inputs(const std::vector<std::string>& Gas_names, int Num_surf_points,
               const std::vector<boost::shared_ptr<SpectralDomain>>&
                   Channel_domains) const;
  void check_outputs(const OssModifiedOutputs& Out,
                     const std::string& Group) const;
};
}
#endif

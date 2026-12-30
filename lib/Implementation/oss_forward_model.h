#pragma once

#include "forward_model.h"
#include "absorber_vmr.h"
#include "temperature.h"
#include "surface_temperature.h"
#include "ground_piecewise.h"
#include "oss_interface.h"
#include "oss_retrieval_flags.h"
#include "observer.h"
#include "named_spectrum.h"

#include <string>

namespace FullPhysics {
/****************************************************************/ /**
  This a forward model class that wraps the AER OSS Forward Model

  The columns of the radiance's Jacobian are the elements the
  OssRetrievalFlags name: the temperature, the skin temperature, the
  gases and the emissivity or reflectivity, in that order. If the
  objects are attached to a state vector, it must have these elements
  in this order, and the columns are the derivatives by them (through
  the state mapping, e.g. of a logarithmic VMR). If not, they are the
  derivatives by the temperature, the VMR (not its logarithm, which is
  OSS's own) and the emissivity or reflectivity themselves.
*******************************************************************/

class OssForwardModel : public ForwardModel,
                        public Observable<boost::shared_ptr<NamedSpectrum>> {
public:
  OssForwardModel(
      const std::vector<boost::shared_ptr<AbsorberVmr>>& Vmr,
      const boost::shared_ptr<Pressure>& Pressure_,
      const boost::shared_ptr<Temperature>& Temperature_,
      const boost::shared_ptr<SurfaceTemperature>& Skin_temperature,
      const boost::shared_ptr<GroundPiecewise>& Ground_,
      DoubleWithUnit Obs_zen_ang, DoubleWithUnit Sol_zen_ang,
      DoubleWithUnit Lat, DoubleWithUnit Surf_alt, bool Lambertian,
      const std::string& Sel_file, const std::string& Od_file,
      const std::string& Sol_file, const std::string& Fix_file,
      const std::string& Ch_sel_file,
      std::vector<boost::shared_ptr<SpectralDomain>> channel_domains =
          std::vector<boost::shared_ptr<SpectralDomain>>(),
      int Max_chans = 20000);
  void setup_grid() override;

  /// One sensor per channel domain given to the constructor, or one
  /// with every OSS channel.
  int num_channels() const override
  {
    return channel_domains.empty() ? 1
                                   : static_cast<int>(channel_domains.size());
  }

  SpectralDomain spectral_domain(int Sensor_index) const override;
  Spectrum radiance(int sensor_index,
                    bool skip_jacobian = false) const override;
  virtual void
  setup_retrieval(const boost::shared_ptr<OssRetrievalFlags>& Retrieval_flags);
  void print(std::ostream& Os) const override { Os << "OssForwardModel"; }

  /// Required observable functions
  void add_observer(Observer<boost::shared_ptr<NamedSpectrum>>& Obs) override
  {
    add_observer_do(Obs);
  }

  void remove_observer(Observer<boost::shared_ptr<NamedSpectrum>>& Obs) override
  {
    remove_observer_do(Obs);
  }

  void notify_spectrum_update(const Spectrum& updated_spec,
                              const std::string& spec_name,
                              int sensor_index) const;

  boost::shared_ptr<OssFixedInputs> fixed_inputs;
  boost::shared_ptr<OssMasters> oss_master;
  mutable boost::shared_ptr<OssModifiedOutputs> cached_outputs;
  mutable boost::shared_ptr<OssRetrievalFlags> retrieval_flags;
private:
  std::vector<boost::shared_ptr<AbsorberVmr>> vmr;
  boost::shared_ptr<Pressure> pressure;
  boost::shared_ptr<Temperature> temperature;
  boost::shared_ptr<SurfaceTemperature> skin_temperature;
  boost::shared_ptr<GroundPiecewise> ground;
  DoubleWithUnit obs_zen_ang;
  DoubleWithUnit sol_zen_ang;
  DoubleWithUnit lat;
  DoubleWithUnit surf_alt;
  bool lambertian;

  std::string sel_file;
  int sel_file_sz;
  std::string od_file;
  int od_file_sz;
  std::string sol_file;
  int sol_file_sz;
  std::string fix_file;
  int fix_file_sz;
  std::string ch_sel_file;
  int ch_sel_file_sz;
  int max_chans;

  std::vector<boost::shared_ptr<SpectralDomain>> channel_domains;
  ArrayWithUnit<double, 1> center_spectral_point;

  bool is_setup;
};
}

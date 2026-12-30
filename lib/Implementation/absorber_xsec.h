#pragma once
#include <vector>

#include "fp_exception.h"

#include "absorber.h"
#include "absorber_vmr.h"
#include "pressure.h"
#include "temperature.h"
#include "altitude.h"
#include "constant.h"
#include "calculation_cache.h"

#include "xsec_table.h"

namespace FullPhysics {

class AbsorberXSec;
class AbsorberXSecCache : public CalculationCache<AbsorberXSec> {
public:
  AbsorberXSecCache() = default;

  void fill_cache(const AbsorberXSec& absorber) override;
  // An input of the absorber changed: the densities are stale, and so is
  // anything that depends on them, so tell the observers of the absorber.
  void invalidate_cache() override;
  void set_owner(const AbsorberXSec* Owner) { owner = Owner; }

  // pressure / temperature grid computed from Pressure / Temperature objects
  ArrayAdWithUnit<double, 1> pgrid;
  ArrayAdWithUnit<double, 1> tgrid;

  // Height of each layer, the difference in the level altitude values
  std::vector<ArrayAdWithUnit<double, 1>> height_delta_layer;

  // Density values
  ArrayAdWithUnit<double, 1> air_density;
  ArrayAdWithUnit<double, 2> gas_density;

private:
  void cache_height_delta(const boost::shared_ptr<Pressure>& press,
                          const std::vector<boost::shared_ptr<Altitude>>& alt);
  void cache_total_air_number_density_level();
  void cache_gas_number_density_level(
      const boost::shared_ptr<Pressure>& press,
      const std::vector<boost::shared_ptr<AbsorberVmr>>& vmr);

  // The absorber this is the cache of, not owned. Not serialized,
  // AbsorberXSec sets it when it is created and loaded.
  const AbsorberXSec* owner{nullptr};

  FP_SERIALIZABLE();
};

/****************************************************************/ /**
  This class maintains the absorber portion of the state. This
  particular implementation uses UV Cross Section (XSec) tables.
*******************************************************************/

class AbsorberXSec : virtual public Absorber {
public:
  AbsorberXSec(const std::vector<boost::shared_ptr<AbsorberVmr>> Vmr,
               const boost::shared_ptr<Pressure>& Press,
               const boost::shared_ptr<Temperature>& Temp,
               const std::vector<boost::shared_ptr<Altitude>>& Alt,
               const std::vector<boost::shared_ptr<XSecTable>>& XSec_tables);

  int number_species() const override { return static_cast<int>(vmr.size()); }
  virtual int number_spectrometer() const
  {
    return static_cast<int>(alt.size());
  }
  virtual int number_layer() const { return press->number_layer(); }
  std::string gas_name(int Species_index) const override
  {
    range_check(Species_index, 0, number_species());
    return vmr[static_cast<std::size_t>(Species_index)]->gas_name();
  }

  //-----------------------------------------------------------------------
  /// Number density of air at each level boundary
  //-----------------------------------------------------------------------

  virtual ArrayAdWithUnit<double, 1> total_air_number_density_level() const;

  //-----------------------------------------------------------------------
  /// Number density of gas molecules at each level boundary
  //-----------------------------------------------------------------------

  virtual ArrayAdWithUnit<double, 2> gas_number_density_level() const;

  //-----------------------------------------------------------------------
  // See base class description
  //-----------------------------------------------------------------------

  ArrayAdWithUnit<double, 1>
  total_air_number_density_layer(int sensor_index) const override;

  //-----------------------------------------------------------------------
  // See base class description
  //-----------------------------------------------------------------------

  ArrayAdWithUnit<double, 2>
  gas_number_density_layer(int sensor_index) const override;

  //-----------------------------------------------------------------------
  // See base class description
  //-----------------------------------------------------------------------

  ArrayAd<double, 2> optical_depth_each_layer(double wn,
                                              int sensor_index) const override;

  void print(std::ostream& Os) const override;
  boost::shared_ptr<AbsorberVmr>
  absorber_vmr(const std::string& Gas_name) const override;
  virtual boost::shared_ptr<XSecTable>
  xsec_table(const std::string& Gas_name) const;

  const boost::shared_ptr<Pressure> pressure() const { return press; }

  const boost::shared_ptr<Temperature> temperature() const { return temp; }

protected:
  // Directors with swig seems to need to have this available
  AbsorberXSec() = default;
private:
  // Objects used to calculate the optical depth
  boost::shared_ptr<Pressure> press;
  boost::shared_ptr<Temperature> temp;
  std::vector<boost::shared_ptr<Altitude>> alt;
  std::vector<boost::shared_ptr<AbsorberVmr>> vmr;

  // Filenames contain cross section data
  std::vector<boost::shared_ptr<XSecTable>> xsec_tables;

  // Cached values that only get recomputed when the cache is invalidated
  friend AbsorberXSecCache;
  mutable AbsorberXSecCache cache;

  void init_cache();
  void notify_observers() const { notify_update_do(*this); }

  FP_SERIALIZABLE_WITH_SPLIT();
};

} // namespace FullPhysics

FP_EXPORT_KEY(AbsorberXSecCache);
FP_EXPORT_KEY(AbsorberXSec);

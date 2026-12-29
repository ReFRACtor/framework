#pragma once
#include "observer.h"
#include "fp_exception.h"
#include "pressure_imp_base.h"
#include "generic_object_with_cloud_handling.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class is an adapter, than takes an existing clear Pressure
  object and handles support for working with cloudy data. If the
  variable "do_cloud" is false, then we just act like the clear
  Pressure object. If it is true, then the pressure grid it truncated 
  at the supplied cloud top pressure level.  This is used to support
  the algorithm done in muses-py, where we do 2 forward model calls
  to generate radiance, once for clear and once for cloudy. The two
  calls are then combined with a cloud fraction - see 
  ForwardModelWithCloudFraction.
*******************************************************************/
class PressureWithCloudHandling : virtual public PressureImpBase,
                                  public Observer<Pressure>,
                                  public GenericObjectWithCloudHandling {
public:
  PressureWithCloudHandling(const boost::shared_ptr<Pressure> Press_clear,
                            double Cloud_pressure_level, bool do_cloud = false);

  void notify_do_cloud_update() override
  {
    cache.invalidate_cache();
    Observable<Pressure>::notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// The clear pressure object
  //-----------------------------------------------------------------------

  const boost::shared_ptr<Pressure> pressure_clear() const
  {
    return pressure_clear_;
  }

  //-----------------------------------------------------------------------
  /// Cloud pressure level, is Pascals
  //-----------------------------------------------------------------------

  double cloud_pressure_level() const { return cloud_pressure_level_; }
  void cloud_pressure_level(double P)
  {
    check_cloud_pressure_level(P);
    cloud_pressure_level_ = P;
    cache.invalidate_cache();
    Observable<Pressure>::notify_update_do(*this);
  }

  void notify_update([[maybe_unused]] const Pressure& P) override
  {
    // Forward notification from pressure_clear to anything
    // observing this object.
    cache.invalidate_cache();
    Observable<Pressure>::notify_update_do(*this);
  }

  //-----------------------------------------------------------------------
  /// The grid is a part of the clear pressure's, so in its order. Asked of
  /// it each time, because archives of this class don't hold
  /// PressureImpBase's own value.
  //-----------------------------------------------------------------------

  TypePreference type_preference() const override
  {
    return pressure_clear_->type_preference();
  }
  int max_number_level() const override
  {
    return pressure_clear_->max_number_level();
  }

  void print(std::ostream& Os) const override;

protected:
  void calc_pressure_grid() const override;
private:
  static void check_cloud_pressure_level(double P);
  boost::shared_ptr<Pressure> pressure_clear_;
  double cloud_pressure_level_ = 0.0;

  // Serialization
  PressureWithCloudHandling() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(PressureWithCloudHandling);

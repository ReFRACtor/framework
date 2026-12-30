#pragma once
#include "state_vector_observer.h"
#include "observer.h"
#include "array_ad_with_unit.h"
#include "accumulated_timer.h"
#include "ground.h"
#include "optical_properties.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class is responsible for setting up the atmosphere and ground
  information needed to run the Radiative transfer code.

  There are many, many properties associated with the atmosphere. This
  class is not meant to model these properties, it is really the very
  limited information needed to run the Radiative transfer code.

  Note that this includes both the atmosphere and surface parameters
  needed by the RT code.

  The calculation of the Jacobians in LIDORT takes a time directly
  proportional to the number of variables we are taking the Jacobian
  with respect to, we use an "intermediate" set of variables for some
  of the reported gradients (e.g., AtmosphereStandard uses taur, taug, and
  tau for each of the aerosol). To support future Atmosphere classes, we
  are purposely vague on exactly what these intermediate variables are, at
  least through the RtAtmosphere interface. The OpticalProperties "intermediate_jacobian"
  function can be used to get the value of these intermediate
  variables and Jacobian with the state vector variables.

  A description of the intermediate variables can be found in
  doc/LIDORT_Jacobian.pdf.

  Other objects may depend on the RtAtmosphere, and should be updated
  when the RtAtmosphere is updated. To facilitate that, this class is
  an Oberverable, and objects can add themselves as Observers to be
  notified when the RtAtmosphere is updated.

  Because the absorber calculation tends to be a bottle neck, we keep
  a timer in this class. This class keeps track of the time used in
  the atmosphere calculations. Other classes can make use of
  this information for logging if desired.

  Thread safety: the timer is one static object, shared by every
  instance and changed without a lock by the calculations, const ones
  included, so two threads can't calculate at the same time even with
  separate objects.
*******************************************************************/

class RtAtmosphere : public Printable<RtAtmosphere>,
                     virtual public StateVectorObserver,
                     public Observable<RtAtmosphere> {
public:
  static AccumulatedTimer timer;
  void add_observer(Observer<RtAtmosphere>& Obs) override
  {
    add_observer_do(Obs, *this);
  }
  void remove_observer(Observer<RtAtmosphere>& Obs) override
  {
    remove_observer_do(Obs, *this);
  }
  virtual std::string timer_info() const;

  //-----------------------------------------------------------------------
  /// Number of layers we currently have.
  //-----------------------------------------------------------------------

  virtual int number_layer() const = 0;

  //-----------------------------------------------------------------------
  /// Number of spectrometers we have.
  //-----------------------------------------------------------------------

  virtual int number_spectrometer() const = 0;

  //-----------------------------------------------------------------------
  /// Altitude grid for current pressure grid.
  //-----------------------------------------------------------------------

  virtual ArrayAdWithUnit<double, 1> altitude(int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// The atmospheric thermal blackbody values per level.
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 1> atmosphere_blackbody(double wn,
                                                  int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// The surface thermal blackbody.
  //-----------------------------------------------------------------------

  virtual AutoDerivative<double> surface_blackbody(double wn,
                                                   int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// This gives the optical properties value for a given wavenumber and
  /// spectral channel.
  //-----------------------------------------------------------------------

  virtual boost::shared_ptr<OpticalProperties>
  optical_properties(double wn, int sensor_index) const = 0;

  //-----------------------------------------------------------------------
  /// Object that represents the ground surface. If null then there
  /// is no surface for this atmosphere.
  //-----------------------------------------------------------------------

  virtual const boost::shared_ptr<Ground> ground() const = 0;

  //-----------------------------------------------------------------------
  /// We have some fairly nested object hierarchies. It can be useful to
  /// be able to search this for things (e.g., which Pressure object is
  /// used by a ForwardModel?). This returns a list of subobjects
  /// "owned" by this object.
  //-----------------------------------------------------------------------

  virtual std::vector<boost::shared_ptr<GenericObject>> subobject_list() const
  {
    std::vector<boost::shared_ptr<GenericObject>> res;
    return res;
  }
  virtual void print(std::ostream& Os) const { Os << "RtAtmosphere"; }
private:
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(RtAtmosphere);
FP_EXPORT_OBSERVER_KEY(RtAtmosphere);

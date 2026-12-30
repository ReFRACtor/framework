%include "fp_common.i"
%{
#include "rt_atmosphere.h"
#include "sub_state_vector_array.h"
#include "pressure.h"
%}

%base_import(observer)
%base_import(state_vector_observer)
%import "array_ad_with_unit.i"
%import "auto_derivative.i"
%import "ground.i"
%import "optical_properties.i"

%fp_shared_ptr(FullPhysics::RtAtmosphere);

namespace FullPhysics {
  class RtAtmosphere;
}

%fp_shared_ptr(FullPhysics::Observable<FullPhysics::RtAtmosphere>);
%fp_shared_ptr(FullPhysics::Observer<FullPhysics::RtAtmosphere>);

namespace FullPhysics {
%template(ObservableRtAtmosphere) FullPhysics::Observable<RtAtmosphere>;
%template(ObserverRtAtmosphere) FullPhysics::Observer<RtAtmosphere>;

class RtAtmosphere : virtual public StateVectorObserver, 
                 public Observable<RtAtmosphere> {
public:
  virtual ~RtAtmosphere();
  virtual void add_observer(Observer<RtAtmosphere>& Obs);
  virtual void remove_observer(Observer<RtAtmosphere>& Obs);
  %python_attribute(timer_info, std::string)
  %python_attribute_abstract(number_layer, int)
  %python_attribute_abstract(number_spectrometer, int)
  virtual ArrayAdWithUnit<double, 1> altitude(int sensor_index) const = 0;
  virtual ArrayAd<double, 1> atmosphere_blackbody(double wn, int sensor_index) const = 0;
  virtual AutoDerivative<double> surface_blackbody(double wn, int sensor_index) const = 0;
  virtual boost::shared_ptr<OpticalProperties> optical_properties(double wn, int sensor_index) const = 0;
  %python_attribute_abstract(ground, boost::shared_ptr<Ground>)
  std::string print_to_string() const;
  std::string print_parent() const;
  %python_attribute(subobject_list, std::vector<boost::shared_ptr<GenericObject> >);
  %pickle_serialization()
};
}


%include "fp_common.i"

%{
#include "optical_properties_packed.h"
#include "sub_state_vector_array.h"
#include "altitude.h"
%}

%base_import(optical_properties)
%import "aerosol_optical.i"

%fp_shared_ptr(FullPhysics::OpticalPropertiesPacked)

namespace FullPhysics {
%nodefaultctor OpticalPropertiesPacked;
class OpticalPropertiesPacked : public OpticalProperties {
public:
  static ArrayAd<double, 2> pack(const boost::shared_ptr<OpticalProperties>& source_properties);
  virtual ArrayAd<double, 2> gas_optical_depth_per_particle() const;
  %pickle_serialization();
};
}

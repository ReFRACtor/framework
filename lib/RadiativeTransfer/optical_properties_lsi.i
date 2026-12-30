%include "fp_common.i"

%{
#include "optical_properties_lsi.h"
#include "sub_state_vector_array.h"
#include "altitude.h"
%}

%base_import(optical_properties_packed)

%import "aerosol_optical.i"

%fp_shared_ptr(FullPhysics::OpticalPropertiesLsi)

%template (vector_optical_properties_lsi) std::vector<boost::shared_ptr<FullPhysics::OpticalPropertiesLsi> >;

namespace FullPhysics {
class OpticalPropertiesLsi : public OpticalPropertiesPacked {
public:
  OpticalPropertiesLsi(const ArrayAd<double, 2>& packed_properties, double wavenumber, const boost::shared_ptr<AerosolOptical>& aerosol, int num_gas, int num_aerosol);
  %pickle_serialization();
};

}


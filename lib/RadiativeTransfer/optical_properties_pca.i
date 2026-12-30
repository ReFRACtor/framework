%include "fp_common.i"

%{
#include "optical_properties_pca.h"
#include "sub_state_vector_array.h"
#include "altitude.h"
%}

%base_import(optical_properties_packed)

%import "aerosol_optical.i"

%fp_shared_ptr(FullPhysics::OpticalPropertiesPca)

%template (vector_optical_properties_pca) std::vector<boost::shared_ptr<FullPhysics::OpticalPropertiesPca> >;

namespace FullPhysics {
class OpticalPropertiesPca : public OpticalPropertiesPacked {
public:
  OpticalPropertiesPca(const ArrayAd<double, 2>& packed_properties, double wavenumber, const boost::shared_ptr<AerosolOptical>& aerosol, int num_gas, int num_aerosol);
  %pickle_serialization();
};

}


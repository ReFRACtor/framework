%include "fp_common.i"
%{
#include "radiative_transfer.h"
%}
%base_import(generic_object)
%fp_shared_ptr(FullPhysics::RadiativeTransfer);
%import "spectrum.i"
%import "spectral_domain.i"

namespace FullPhysics {
class RadiativeTransfer : public GenericObject {
public:
  virtual ~RadiativeTransfer();
  std::string print_to_string() const;
  std::string print_parent() const;
  virtual Spectrum reflectance
  (const SpectralDomain& Spec_domain, int Sensor_index, 
   bool Skip_jacobian = false) const = 0;
  %python_attribute(subobject_list, std::vector<boost::shared_ptr<GenericObject> >);
  %pickle_serialization();
};
}

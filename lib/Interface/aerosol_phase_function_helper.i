%include "fp_common.i"

%{
#include "aerosol_phase_function_helper.h"
#include "sub_state_vector_array.h"
#include "temperature.h"
#include "altitude.h"
%}

%base_import(generic_object)
%import "array_ad.i"
%import "double_with_unit.i"
%fp_shared_ptr(FullPhysics::Aerosol);

%fp_shared_ptr(FullPhysics::AerosolPhaseFunctionHelper)
%fp_shared_ptr(FullPhysics::AerosolPhaseFunctionPassThruHelper)
%fp_shared_ptr(FullPhysics::AerosolPhaseFunctionComputeHelper)

namespace FullPhysics {
class Aerosol;
class AerosolPhaseFunctionHelper : public GenericObject {
public:
  virtual const std::vector<ArrayAd<double, 3> >
  phase_function_moments_per_particle(int num_moments = -1,
				      int num_scattering = -1) const = 0;
  std::string print_to_string() const;
  std::string print_parent() const;
  %pickle_serialization();
};

class AerosolPhaseFunctionPassThruHelper : public AerosolPhaseFunctionHelper {
public:
  AerosolPhaseFunctionPassThruHelper
  (const std::vector<ArrayAd<double, 3> >& aerosol_pf_moments);
  virtual const std::vector<ArrayAd<double, 3> >
  phase_function_moments_per_particle(int num_moments = -1,
				      int num_scattering = -1) const;
  %pickle_serialization();
};

class AerosolPhaseFunctionComputeHelper : public AerosolPhaseFunctionHelper {
public:
  AerosolPhaseFunctionComputeHelper(const DoubleWithUnit spectral_point,
				    const boost::shared_ptr<Aerosol>& aerosol);
  virtual const std::vector<ArrayAd<double, 3> >
  phase_function_moments_per_particle(int num_moments = -1,
				      int num_scattering = -1) const;
  %pickle_serialization();
};
}

%include "fp_common.i"

%{
#include "optical_properties.h"
#include "sub_state_vector_array.h"
#include "rayleigh.h"
#include "absorber.h"
#include "temperature.h"
#include "altitude.h"
%}

%base_import(generic_object)
%import "array_ad.i"
%import "double_with_unit.i"
%import "aerosol_phase_function_helper.i"
// Only the types: importing the .i files here would have every module that
// imports this one need their headers, and would hide the module of
// ObserverAerosol from the modules that inherit from it.
%fp_shared_ptr(FullPhysics::Absorber);
%fp_shared_ptr(FullPhysics::Rayleigh);
%fp_shared_ptr(FullPhysics::Aerosol);
// Note we need the template before its first use, so we have all
// the typemaps in place.
%template(Vector_OpticalProperties) std::vector<boost::shared_ptr<FullPhysics::OpticalProperties> >;

// We also need the shared ptr after the templates, so we override the
// output type maps for std::vector<boost::shared_ptr<T> >
%fp_shared_ptr(FullPhysics::OpticalProperties)

namespace FullPhysics {
class Absorber;
class Rayleigh;
class Aerosol;
class OpticalProperties : public GenericObject {
public:
  enum JacobianBasis { WRT_RT = 0, WRT_INPUT = 1 };
  OpticalProperties(JacobianBasis Basis = WRT_RT);
  void initialize(const ArrayAd<double, 1>& rayleigh_od, 
                          const ArrayAd<double, 2>& gas_od,
                          const int num_jacobians = -1);
  void initialize(const ArrayAd<double, 1>& rayleigh_od, 
                          const ArrayAd<double, 2>& gas_od,
                          const ArrayAd<double, 2>& aerosol_ext_od,
                          const ArrayAd<double, 2>& aerosol_sca_od,
                          const std::vector<ArrayAd<double, 3> >& aerosol_pf_moments,
                          const int num_jacobians = -1);
  void initialize(const DoubleWithUnit spectral_point,
                          const int sensor_index,
                          const boost::shared_ptr<Absorber>& absorber,
                          const boost::shared_ptr<Rayleigh>& rayleigh,
                          const boost::shared_ptr<Aerosol>& aerosol,
                          const int num_jacobians = -1);
  JacobianBasis jacobian_basis() const;
  int number_layers() const;
  int number_gas_particles() const;
  int number_aerosol_particles() const;
  ArrayAd<double, 1> rayleigh_optical_depth() const;
  virtual ArrayAd<double, 2> gas_optical_depth_per_particle() const;
  ArrayAd<double, 2> aerosol_extinction_optical_depth_per_particle()
    const;
  ArrayAd<double, 2> aerosol_scattering_optical_depth_per_particle()
    const;
  const std::vector<ArrayAd<double, 3> >
  aerosol_phase_function_moments_per_particle(int num_moments = -1,
					      int num_scattering = -1) const;
  ArrayAd<double, 1> gas_optical_depth_per_layer() const;
  ArrayAd<double, 1> aerosol_extinction_optical_depth_per_layer() const;
  ArrayAd<double, 1> aerosol_scattering_optical_depth_per_layer() const;
  ArrayAd<double, 1> total_optical_depth() const;
  ArrayAd<double, 1> total_single_scattering_albedo() const;
  ArrayAd<double, 1> rayleigh_fraction() const;
  ArrayAd<double, 2> aerosol_fraction() const;
  boost::shared_ptr<AerosolPhaseFunctionHelper>
  aerosol_phase_function_helper() const;
  ArrayAd<double, 3>
  rayleigh_phase_function_moments_portion(int num_scattering = -1) const;
  ArrayAd<double, 3>
  aerosol_phase_function_moments_portion(int num_moments = -1,
					 int num_scattering = -1) const;
  ArrayAd<double, 3>
  total_phase_function_moments(int num_moments = -1,
			       int num_scattering = -1) const;
  blitz::Array<double, 3> intermediate_jacobian() const;
    std::string print_to_string() const;
  std::string print_parent() const;
  %python_attribute(is_constant, bool);
  %pickle_serialization();
};
}

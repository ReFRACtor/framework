#pragma once
#include "printable.h"
#include "aerosol_phase_function_helper.h"
#include "array_ad.h"
#include "double_with_unit.h"

namespace FullPhysics {
class Absorber;
class Rayleigh;

/****************************************************************/ /**
  Represents the optical properties for a single spectral point.
  The intention is to contain all the information calculated from
  the atmosphere needed for a radiative transfer calculation along
  with intermediate computations useful by approximation methods.

  The Jacobians are with respect to one of two sets of variables:

  WRT_RT, the variables of a radiative transfer calculation: for each
  layer the gas optical depth (of all the gases together), the Rayleigh
  optical depth and the extinction optical depth of each aerosol
  particle. A calculation takes time in proportion to the number of
  variables, and these are few. intermediate_jacobian() goes from
  them to the variables of the inputs.

  WRT_INPUT, the variables of the inputs, normally the state vector.
  intermediate_jacobian() is the identity. Nothing is approximated, so
  this is the check of the other one.
 *******************************************************************/

class OpticalProperties : public Printable<OpticalProperties> {
public:
  enum JacobianBasis { WRT_RT = 0, WRT_INPUT = 1 };

  explicit OpticalProperties(JacobianBasis Basis = WRT_RT) : basis(Basis) {}
  ~OpticalProperties() override = default;

  void initialize(const ArrayAd<double, 1>& rayleigh_od,
                  const ArrayAd<double, 2>& gas_od,
                  const int num_jacobians = -1);

  void initialize(const ArrayAd<double, 1>& rayleigh_od,
                  const ArrayAd<double, 2>& gas_od,
                  const ArrayAd<double, 2>& aerosol_ext_od,
                  const ArrayAd<double, 2>& aerosol_sca_od,
                  const std::vector<ArrayAd<double, 3>>& aerosol_pf_moments,
                  const int num_jacobians = -1);

  void initialize(const DoubleWithUnit spectral_point, const int sensor_index,
                  const boost::shared_ptr<Absorber>& absorber,
                  const boost::shared_ptr<Rayleigh>& rayleigh,
                  const boost::shared_ptr<Aerosol>& aerosol,
                  const int num_jacobians = -1);

  /// The variables the Jacobians are with respect to.
  JacobianBasis jacobian_basis() const { return basis; }

  //-----------------------------------------------------------------------
  // Sizes of types of information stored
  //-----------------------------------------------------------------------

  int number_layers() const;
  int number_gas_particles() const;
  int number_aerosol_particles() const;

  //-----------------------------------------------------------------------
  /// Returns Rayleigh optical depth for each layer: \f$ \tau_{ray,l} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> rayleigh_optical_depth() const;

  //-----------------------------------------------------------------------
  /// Returns Gas Absorber optical depth for each layer and particle type: \f$ \tau_{gas,lp} \f$
  //-----------------------------------------------------------------------

  virtual ArrayAd<double, 2> gas_optical_depth_per_particle() const;

  //-----------------------------------------------------------------------
  /// Returns Aerosol extinction optical depth for each layer and particle type: \f$ \tau_{aer\_ext,lp} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 2> aerosol_extinction_optical_depth_per_particle() const;

  //-----------------------------------------------------------------------
  /// Returns Aerosol scattering optical depth for each layer and particle type: \f$ \tau_{aer\_sca,lp} \f$
  //-----------------------------------------------------------------------
  ArrayAd<double, 2> aerosol_scattering_optical_depth_per_particle() const;

  //-----------------------------------------------------------------------
  /// Returns aerosol phase function moments per particle
  /// Dimensions: num_moments x num_layers x num_scattering
  //-----------------------------------------------------------------------

  const std::vector<ArrayAd<double, 3>>
  aerosol_phase_function_moments_per_particle(int num_moments = -1,
                                              int num_scattering = -1) const;

  //-----------------------------------------------------------------------
  /// Gas Absorber optical depth summed over all particles:
  /// \f$ \tau_{gas,l} = \sum_{p=0}^{P} \tau_{gas,lp} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> gas_optical_depth_per_layer() const;

  //-----------------------------------------------------------------------
  /// Aerosol extinction optical depth summed over all particles
  /// \f$ \tau_{aer\_ext,l} = \sum_{p=0}^{P} \tau_{aer\_ext,lp} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> aerosol_extinction_optical_depth_per_layer() const;

  //-----------------------------------------------------------------------
  /// Aerosol scattering optical depth summed over all particles
  /// \f$ \tau_{aer\_sca,l} = \sum_{p=0}^{P} \tau_{aer\_sca,lp} \f$
  //-----------------------------------------------------------------------
  ArrayAd<double, 1> aerosol_scattering_optical_depth_per_layer() const;

  //-----------------------------------------------------------------------
  /// Total optical depth consisting of rayleigh + gas + aerosol
  /// Gas and aerosol contributions are allowed to possibly be zero.
  /// Computed as:
  /// \f$ \tau_{tot,l} = \tau_{ray,l} + \tau_{gas,l}  + \tau_{aer\_ext,l} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> total_optical_depth() const;

  //-----------------------------------------------------------------------
  /// Total single scattering albedo
  /// Aerosol contribution is allowed to possibly be zero.
  /// Computed as:
  /// \f$ \omega_{tot,l} = \frac{ \tau_{ray,l} + \tau_{aer\_sca,l} }{ \tau_{tot,l} } \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> total_single_scattering_albedo() const;

  //-----------------------------------------------------------------------
  /// Fraction of the scattering attributable to rayleigh at each layer
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> rayleigh_fraction() const;

  //-----------------------------------------------------------------------
  /// Fraction of the scattering attributable to each aerosol particle
  /// at each layer
  //-----------------------------------------------------------------------

  ArrayAd<double, 2> aerosol_fraction() const;

  //-----------------------------------------------------------------------
  /// Compute the portion of the total phase function attributable to
  /// rayleigh scattering. This returns the Rayleigh Greek Moments matrix
  /// multiplied by the fraction of rayleigh.
  ///
  /// Returned dimensions: num_moments x num_layers x num_scattering
  //-----------------------------------------------------------------------

  ArrayAd<double, 3>
  rayleigh_phase_function_moments_portion(int num_scattering = -1) const;

  //-----------------------------------------------------------------------
  /// Returns the portion of the total phase function attributable to
  /// aerosols. This is the summation over particles multiplied by the
  /// fraction of aerosol.
  ///
  /// Output dimensions: num_moments x num_layers x num_scattering
  //-----------------------------------------------------------------------

  ArrayAd<double, 3>
  aerosol_phase_function_moments_portion(int num_moments = -1,
                                         int num_scattering = -1) const;

  //-----------------------------------------------------------------------
  /// Compute the total phase function moments which is the summation
  /// of the rayleigh and aerosol portions
  //-----------------------------------------------------------------------

  ArrayAd<double, 3>
  total_phase_function_moments(int num_moments = -1,
                               int num_scattering = -1) const;

  //-----------------------------------------------------------------------
  /// Matrix that can be multiplied by the jacobians output by this
  /// class to provide jacobians with respect to the original input
  /// variables Size is num_layers x num_intermediate_jacobians x
  /// num_input_jacobians
  //-----------------------------------------------------------------------

  blitz::Array<double, 3> intermediate_jacobian() const;

  //-----------------------------------------------------------------------
  /// True if intermediate_jacobian is zero sized.
  //-----------------------------------------------------------------------

  bool is_constant() const { return intermediate_jacobian().depth() == 0; }

  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  virtual void print(std::ostream& Os) const { Os << "OpticalProperties"; }

  /// Calculates the phase function moments of the aerosol particles.
  const boost::shared_ptr<AerosolPhaseFunctionHelper>&
  aerosol_phase_function_helper() const
  {
    return aerosol_phase_function_helper_;
  }
protected:
  // Initialization protection
  bool initialized{false};
  void assert_init() const;
  void assert_sizes() const;

  /// Forget everything calculated so far, for new inputs.
  void clear_caches();

  /// Set the members from the inputs, in the basis of this object.
  void initialize_with_jacobians(
      const ArrayAd<double, 1>& rayleigh_od, const ArrayAd<double, 2>& gas_od,
      const ArrayAd<double, 2>& aerosol_ext_od,
      const ArrayAd<double, 2>& aerosol_sca_od,
      const boost::shared_ptr<AerosolPhaseFunctionHelper>& aer_pf_helper,
      int num_jacobians = -1);

  // Dim: num_layers x num_gases
  ArrayAd<double, 2> gas_optical_depth_per_particle_;

  // Dim: num_layers
  ArrayAd<double, 1> rayleigh_optical_depth_;

  // Dim: num_layers x num_particles
  ArrayAd<double, 2> aerosol_extinction_optical_depth_per_particle_;
  ArrayAd<double, 2> aerosol_scattering_optical_depth_per_particle_;

  // Dim: num_moments x num_layers x num_scattering
  // The sizes each phase function cache was computed for: the moments
  // per particle, the aerosol portion and the total each have their own,
  // since any of them can be asked for directly with other sizes.
  mutable int cached_num_moments{-1};
  mutable int cached_num_scattering{-1};
  mutable int portion_num_moments{-1};
  mutable int portion_num_scattering{-1};
  mutable int total_num_moments{-1};
  mutable int total_num_scattering{-1};
  boost::shared_ptr<AerosolPhaseFunctionHelper> aerosol_phase_function_helper_;
  mutable std::vector<ArrayAd<double, 3>>
      aerosol_phase_function_moments_per_particle_;

  // Dim: num_layers
  // Summation over all particles
  mutable ArrayAd<double, 1> gas_optical_depth_per_layer_;
  mutable ArrayAd<double, 1> aerosol_extinction_optical_depth_per_layer_;
  mutable ArrayAd<double, 1> aerosol_scattering_optical_depth_per_layer_;

  // Portion of total phase function attributable to aerosol
  mutable ArrayAd<double, 3> rayleigh_phase_function_moments_portion_;
  mutable ArrayAd<double, 3> aerosol_phase_function_moments_portion_;
  mutable ArrayAd<double, 3> total_phase_function_moments_;

  // Primary optical properties intended for radiative transfer
  // mutable since thise are computed on demand
  mutable ArrayAd<double, 1> total_optical_depth_;
  mutable ArrayAd<double, 1> total_single_scattering_albedo_;

  // Helper function and variable for a value used in
  // total_single_scattering_albedo, rayleigh_fraction and
  // aerosol_fraction
  ArrayAd<double, 1> scattering_sum() const;
  mutable ArrayAd<double, 1> scattering_sum_;

  // Convenient values needed in scattering moment calculation
  mutable ArrayAd<double, 1> rayleigh_fraction_;
  mutable ArrayAd<double, 2> aerosol_fraction_;

  // For conversion from jacobians wrt internal value to wrt input values
  // Size is num_layers x num_intermediate_jacobians x num_input_jacobians
  blitz::Array<double, 3> intermediate_jacobian_;
private:
  void set_wrt_input(const ArrayAd<double, 1>& rayleigh_od,
                     const ArrayAd<double, 2>& gas_od,
                     const ArrayAd<double, 2>& aerosol_ext_od,
                     const ArrayAd<double, 2>& aerosol_sca_od, int num_inp_jac);
  void set_wrt_rt(const ArrayAd<double, 1>& rayleigh_od,
                  const ArrayAd<double, 2>& gas_od,
                  const ArrayAd<double, 2>& aerosol_ext_od,
                  const ArrayAd<double, 2>& aerosol_sca_od, int num_inp_jac);
  JacobianBasis basis;
  FP_SERIALIZABLE();
};

/// The chain rule from the variables of a radiative transfer calculation to
/// the variable J of the inputs: the sum over layers l and variables v of
/// Jac(l, v) * Intermediate_jacobian(l, v, J). A Jacobian with the dimensions
/// the other way round is given as a transposed view.
inline double chain_rule(const blitz::Array<double, 2>& Jac,
                         const blitz::Array<double, 3>& Intermediate_jacobian,
                         int J)
{
  double res = 0;
  for(int l = 0; l < Intermediate_jacobian.rows(); ++l)
    for(int v = 0; v < Intermediate_jacobian.cols(); ++v)
      res += Jac(l, v) * Intermediate_jacobian(l, v, J);
  return res;
}

}

FP_EXPORT_KEY(OpticalProperties);

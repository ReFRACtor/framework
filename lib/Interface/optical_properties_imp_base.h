#ifndef OPTICAL_PROP_IMP_BASE_H
#define OPTICAL_PROP_IMP_BASE_H

#include "optical_properties.h"

#include "double_with_unit.h"
#include "array_ad.h"

#include "aerosol.h"

namespace FullPhysics {

/****************************************************************/ /**
  Helper class to return aerosol phase functions. Due to the 
  computational expense of computing these values it is a good idea
  to delay computation until the number of moments and scattering
  matrix elements is known. These classes provide wrappers for 
  encapsulating those calls.
 *******************************************************************/

class AerosolPhaseFunctionHelper
  : public Printable<AerosolPhaseFunctionHelper> {
public:
  AerosolPhaseFunctionHelper() = default;
  ~AerosolPhaseFunctionHelper() override = default;
  virtual const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int num_moments = -1,
                                      int num_scattering = -1) const = 0;
  //-----------------------------------------------------------------------
  /// Print description of object.
  //-----------------------------------------------------------------------

  virtual void print(std::ostream& Os) const
  {
    Os << "AerosolPhaseFunctionHelper";
  }
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  Pass through passed aerosol moments, in this case the number of
  moments and scattering are trimmed from the inputs
*******************************************************************/

class AerosolPhaseFunctionPassThruHelper : public AerosolPhaseFunctionHelper {
public:
  explicit AerosolPhaseFunctionPassThruHelper(
      const std::vector<ArrayAd<double, 3>>& aerosol_pf_moments);
  const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int num_moments = -1,
                                      int num_scattering = -1) const override;
  void print(std::ostream& Os) const override
  {
    Os << "AerosolPhaseFunctionPassThruHelper";
  }
private:
  std::vector<ArrayAd<double, 3>> aerosol_pf_moments_in;
  AerosolPhaseFunctionPassThruHelper() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  Compute aerosol phase functions using the Aerosol class hiearchy
*******************************************************************/

class AerosolPhaseFunctionComputeHelper : public AerosolPhaseFunctionHelper {
public:
  AerosolPhaseFunctionComputeHelper(const DoubleWithUnit spectral_point,
                                    const boost::shared_ptr<Aerosol>& aerosol);
  const std::vector<ArrayAd<double, 3>>
  phase_function_moments_per_particle(int num_moments = -1,
                                      int num_scattering = -1) const override;
  void print(std::ostream& Os) const override
  {
    Os << "AerosolPhaseFunctionComputeHelper";
  }
private:
  double wn = 0.0;
  boost::shared_ptr<Aerosol> aerosol_;
  AerosolPhaseFunctionComputeHelper() = default;
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

/****************************************************************/ /**
  Represents the optical properties for a single spectral point.
  The intention is to contain all the information calculated from
  the atmosphere needed for a radiative transfer calculation along
  with intermediate computations useful by approximation methods.
 *******************************************************************/

class OpticalPropertiesImpBase : public virtual OpticalProperties {
public:
  OpticalPropertiesImpBase()
    : initialized(false), cached_num_moments(-1), cached_num_scattering(-1),
      portion_num_moments(-1), portion_num_scattering(-1),
      total_num_moments(-1), total_num_scattering(-1)
  {
  }

  //-----------------------------------------------------------------------
  /// Deconstructor
  //-----------------------------------------------------------------------

  ~OpticalPropertiesImpBase() override = default;

  //-----------------------------------------------------------------------
  /// Sizes of types of information stored
  //-----------------------------------------------------------------------

  int number_layers() const override
  {
    assert_sizes();
    return rayleigh_optical_depth_.rows();
  }
  int number_gas_particles() const override
  {
    assert_sizes();
    return gas_optical_depth_per_particle_.cols();
  }
  int number_aerosol_particles() const override
  {
    assert_sizes();
    return aerosol_extinction_optical_depth_per_particle_.cols();
  }

  //-----------------------------------------------------------------------
  // These accessors simply return what was passed in
  //-----------------------------------------------------------------------

  //-----------------------------------------------------------------------
  /// Returns Rayleigh optical depth for each layer: \f$ \tau_{ray,l}
  /// \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> rayleigh_optical_depth() const override
  {
    assert_init();
    return rayleigh_optical_depth_;
  }

  //-----------------------------------------------------------------------
  /// Returns Gas Absorber optical depth for each layer and particle
  /// type: \f$ \tau_{gas,lp} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 2> gas_optical_depth_per_particle() const override
  {
    assert_init();
    return gas_optical_depth_per_particle_;
  }

  //-----------------------------------------------------------------------
  /// Returns Aerosol extinction optical depth for each layer and particle type: \f$ \tau_{aer\_ext,lp} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 2>
  aerosol_extinction_optical_depth_per_particle() const override
  {
    assert_init();
    return aerosol_extinction_optical_depth_per_particle_;
  }

  //-----------------------------------------------------------------------
  /// Returns Aerosol scattering optical depth for each layer and particle type: \f$ \tau_{aer\_sca,lp} \f$
  //-----------------------------------------------------------------------

  ArrayAd<double, 2>
  aerosol_scattering_optical_depth_per_particle() const override
  {
    assert_init();
    return aerosol_scattering_optical_depth_per_particle_;
  }

  //-----------------------------------------------------------------------
  /// Returns aerosol phase function moments per particle
  /// Dimensions: num_moments x num_layers x num_scattering
  //-----------------------------------------------------------------------

  const std::vector<ArrayAd<double, 3>>
  aerosol_phase_function_moments_per_particle(
      int num_moments = -1, int num_scattering = -1) const override;

  //-----------------------------------------------------------------------
  // These accessors only calculate their value if their stored value is empty
  //-----------------------------------------------------------------------

  ArrayAd<double, 1> gas_optical_depth_per_layer() const override;
  ArrayAd<double, 1>
  aerosol_extinction_optical_depth_per_layer() const override;
  ArrayAd<double, 1>
  aerosol_scattering_optical_depth_per_layer() const override;

  ArrayAd<double, 1> total_optical_depth() const override;
  ArrayAd<double, 1> total_single_scattering_albedo() const override;

  ArrayAd<double, 1> rayleigh_fraction() const override;
  ArrayAd<double, 2> aerosol_fraction() const override;

  virtual boost::shared_ptr<AerosolPhaseFunctionHelper>
  aerosol_phase_function_helper() const
  {
    return aerosol_phase_function_helper_;
  }

  ArrayAd<double, 3> rayleigh_phase_function_moments_portion(
      int num_scattering = -1) const override;
  ArrayAd<double, 3> aerosol_phase_function_moments_portion(
      int num_moments = -1, int num_scattering = -1) const override;
  ArrayAd<double, 3>
  total_phase_function_moments(int num_moments = -1,
                               int num_scattering = -1) const override;

  //-----------------------------------------------------------------------
  /// Matrix that can be multiplied by the jacobians output by this
  /// class to provide jacobians with respect to the original input
  /// variables Size is num_layers x num_intermediate_jacobians x
  /// num_input_jacobians
  //-----------------------------------------------------------------------

  blitz::Array<double, 3> intermediate_jacobian() const override
  {
    assert_init();
    return intermediate_jacobian_;
  }

protected:
  // Initialization protection
  bool initialized;
  void assert_init() const;
  void assert_sizes() const;

  //-----------------------------------------------------------------------
  /// Forget the phase function moments computed so far (the moments per
  /// particle, the Rayleigh and aerosol portions and the total), for a
  /// subclass that (re)initializes its inputs.
  //-----------------------------------------------------------------------
  void clear_phase_function_caches() const
  {
    cached_num_moments = cached_num_scattering = -1;
    portion_num_moments = portion_num_scattering = -1;
    total_num_moments = total_num_scattering = -1;
    aerosol_phase_function_moments_per_particle_.clear();
    rayleigh_phase_function_moments_portion_.resize(0, 0, 0, 0);
    aerosol_phase_function_moments_portion_.resize(0, 0, 0, 0);
    total_phase_function_moments_.resize(0, 0, 0, 0);
  }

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
  mutable int cached_num_moments;
  mutable int cached_num_scattering;
  mutable int portion_num_moments;
  mutable int portion_num_scattering;
  mutable int total_num_moments;
  mutable int total_num_scattering;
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

  // Reflective surface
  ArrayAd<double, 1> surface_reflective_parameters_;

  // Thermal surface
  ArrayAd<double, 1> atmosphere_blackbody_;
  AutoDerivative<double> surface_blackbody_;
private:
  friend class boost::serialization::access;
  template<class Archive>
  void serialize(Archive& ar, const unsigned int version);
};

}

FP_EXPORT_KEY(AerosolPhaseFunctionHelper);
FP_EXPORT_KEY(AerosolPhaseFunctionPassThruHelper);
FP_EXPORT_KEY(AerosolPhaseFunctionComputeHelper);
FP_EXPORT_KEY(OpticalPropertiesImpBase);
#endif

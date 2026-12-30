#include "optical_properties.h"

#include <algorithm>
#include "absorber.h"
#include "rayleigh.h"
#include "rayleigh_greek_moment.h"
#include "fp_serialize_support.h"

using namespace blitz;
using namespace FullPhysics;

template<class Archive>
void OpticalProperties::serialize(Archive& ar,
                                  [[maybe_unused]] const unsigned int version)
{
  FP_GENERIC_BASE(OpticalProperties);
  // Calculated again when needed: everything not here
  ar& FP_NVP(basis) & FP_NVP(initialized) &
      FP_NVP_(gas_optical_depth_per_particle) &
      FP_NVP_(rayleigh_optical_depth) &
      FP_NVP_(aerosol_extinction_optical_depth_per_particle) &
      FP_NVP_(aerosol_scattering_optical_depth_per_particle) &
      FP_NVP_(aerosol_phase_function_helper) &
      FP_NVP_(gas_optical_depth_per_layer) & FP_NVP_(intermediate_jacobian);
}

FP_IMPLEMENT(OpticalProperties);

//-----------------------------------------------------------------------
/// Initializes a aerosol free OpticalProperties object using precomputed values:
/// In the parameters \f$l\f$ stands for layer index, \f$p\f$ stands for particle index.
/// \param rayleigh_od Rayleigh optical depth for each layer (\f$\tau_{ray,l}\f$)
/// \param gas_od Gas Absorber optical depth for each layer and gas particle type (\f$\tau_{gas,lp}\f$)
//-----------------------------------------------------------------------

void OpticalProperties::initialize(const ArrayAd<double, 1>& rayleigh_od,
                                   const ArrayAd<double, 2>& gas_od,
                                   const int num_jacobians)
{
  // Empty objects, no aerosols
  ArrayAd<double, 2> aerosol_ext_od;
  ArrayAd<double, 2> aerosol_sca_od;
  boost::shared_ptr<AerosolPhaseFunctionHelper> aer_pf_helper;

  initialize_with_jacobians(rayleigh_od, gas_od, aerosol_ext_od, aerosol_sca_od,
                            aer_pf_helper, num_jacobians);

  assert_sizes();

  initialized = true;
}

//-----------------------------------------------------------------------
/// Initializes an OpticalProperties object using precomputed values:
/// In the parameters \f$l\f$ stands for layer index, \f$p\f$ stands for particle index.
/// \param rayleigh_od Rayleigh optical depth for each layer (\f$\tau_{ray,l}\f$)
/// \param gas_od Gas Absorber optical depth for each layer and gas particle type (\f$\tau_{gas,lp}\f$)
/// \param aerosol_ext_od Aerosol extinction optical depth for each layer and aerosol particle type (\f$\tau_{aer\_ext,lp}\f$)
/// \param aerosol_sca_od Aerosol scattering optical depth for each layer and aerosol particle type (\f$\tau_{aer\_sca,lp}\f$)
//-----------------------------------------------------------------------

void OpticalProperties::initialize(
    const ArrayAd<double, 1>& rayleigh_od, const ArrayAd<double, 2>& gas_od,
    const ArrayAd<double, 2>& aerosol_ext_od,
    const ArrayAd<double, 2>& aerosol_sca_od,
    const std::vector<ArrayAd<double, 3>>& aerosol_pf_moments,
    const int num_jacobians)
{
  boost::shared_ptr<AerosolPhaseFunctionHelper> aer_pf_helper(
      new AerosolPhaseFunctionPassThruHelper(aerosol_pf_moments));

  initialize_with_jacobians(rayleigh_od, gas_od, aerosol_ext_od, aerosol_sca_od,
                            aer_pf_helper, num_jacobians);

  assert_sizes();

  initialized = true;
}

//-----------------------------------------------------------------------
/// Initializes an OpticalProperties object from atmospheric objects
/// at a specific spectral point for a given instrument channel.
//-----------------------------------------------------------------------

void OpticalProperties::initialize(const DoubleWithUnit spectral_point,
                                   const int sensor_index,
                                   const boost::shared_ptr<Absorber>& absorber,
                                   const boost::shared_ptr<Rayleigh>& rayleigh,
                                   const boost::shared_ptr<Aerosol>& aerosol,
                                   const int num_jacobians)
{

  double wn = spectral_point.convert_wave(units::inv_cm).value;

  ArrayAd<double, 1> rayleigh_od(
      rayleigh->optical_depth_each_layer(wn, sensor_index));
  ArrayAd<double, 2> gas_od;
  if(absorber->number_species() > 0)
    gas_od.reference(absorber->optical_depth_each_layer(wn, sensor_index));

  ArrayAd<double, 2> aerosol_ext_od;
  ArrayAd<double, 2> aerosol_sca_od;

  boost::shared_ptr<AerosolPhaseFunctionHelper> aer_pf_helper;

  if(aerosol) {
    aerosol_ext_od.reference(aerosol->extinction_optical_depth_each_layer(wn));
    aerosol_sca_od.reference(aerosol->scattering_optical_depth_each_layer(wn));

    aer_pf_helper.reset(
        new AerosolPhaseFunctionComputeHelper(spectral_point, aerosol));
  }

  initialize_with_jacobians(rayleigh_od, gas_od, aerosol_ext_od, aerosol_sca_od,
                            aer_pf_helper, num_jacobians);

  assert_sizes();

  initialized = true;
}

void OpticalProperties::initialize_with_jacobians(
    const ArrayAd<double, 1>& rayleigh_od, const ArrayAd<double, 2>& gas_od,
    const ArrayAd<double, 2>& aerosol_ext_od,
    const ArrayAd<double, 2>& aerosol_sca_od,
    const boost::shared_ptr<AerosolPhaseFunctionHelper>& aer_pf_helper,
    int num_jacobians)
{
  clear_caches();
  int num_gas = gas_od.cols();
  int num_aer = aerosol_ext_od.cols();

  // If left unspecified try and get number of jacobians from input objects, but
  // will only work if there is pressure based quantity in the state vector
  int num_inp_jac = num_jacobians;
  if(num_inp_jac <= 0) {
    num_inp_jac = rayleigh_od.number_variable();

    if(num_gas > 0) {
      num_inp_jac = std::max(num_inp_jac, gas_od.number_variable());
    }

    if(num_aer > 0) {
      num_inp_jac = std::max(num_inp_jac, aerosol_ext_od.number_variable());
    }
  }

  if(num_inp_jac > 0 && ((!rayleigh_od.is_constant() &&
                          rayleigh_od.number_variable() != num_inp_jac) ||
                         (num_gas > 0 && !gas_od.is_constant() &&
                          gas_od.number_variable() != num_inp_jac) ||
                         (num_aer > 0 && !aerosol_ext_od.is_constant() &&
                          aerosol_ext_od.number_variable() != num_inp_jac) ||
                         (num_aer > 0 && !aerosol_sca_od.is_constant() &&
                          aerosol_sca_od.number_variable() != num_inp_jac))) {
    Exception err;
    err << "rayleigh_od (" << rayleigh_od.number_variable() << "), "
        << "gas_od(" << gas_od.number_variable() << "), "
        << "aerosol_ext_od (" << aerosol_ext_od.number_variable() << ") and "
        << "aerosol_sca_od (" << aerosol_sca_od.number_variable() << ") "
        << " all need to have the same size jacobian (" << num_inp_jac << ") "
        << "if they are not constant";
    throw err;
  }

  if(basis == WRT_RT)
    set_wrt_rt(rayleigh_od, gas_od, aerosol_ext_od, aerosol_sca_od,
               num_inp_jac);
  else
    set_wrt_input(rayleigh_od, gas_od, aerosol_ext_od, aerosol_sca_od,
                  num_inp_jac);
  aerosol_phase_function_helper_ = aer_pf_helper;
}

void OpticalProperties::clear_caches()
{
  cached_num_moments = cached_num_scattering = -1;
  portion_num_moments = portion_num_scattering = -1;
  total_num_moments = total_num_scattering = -1;
  aerosol_phase_function_moments_per_particle_.clear();
  // New arrays, the old ones may be in use by a caller
  for(ArrayAd<double, 1>* a :
      {&gas_optical_depth_per_layer_,
       &aerosol_extinction_optical_depth_per_layer_,
       &aerosol_scattering_optical_depth_per_layer_, &total_optical_depth_,
       &total_single_scattering_albedo_, &scattering_sum_, &rayleigh_fraction_})
    a->reference(ArrayAd<double, 1>());
  aerosol_fraction_.reference(ArrayAd<double, 2>());
  for(ArrayAd<double, 3>* a : {&rayleigh_phase_function_moments_portion_,
                               &aerosol_phase_function_moments_portion_,
                               &total_phase_function_moments_})
    a->reference(ArrayAd<double, 3>());
}

void OpticalProperties::set_wrt_input(const ArrayAd<double, 1>& rayleigh_od,
                                      const ArrayAd<double, 2>& gas_od,
                                      const ArrayAd<double, 2>& aerosol_ext_od,
                                      const ArrayAd<double, 2>& aerosol_sca_od,
                                      int num_inp_jac)
{
  // References for speed
  rayleigh_optical_depth_.reference(rayleigh_od);
  gas_optical_depth_per_particle_.reference(gas_od);
  aerosol_extinction_optical_depth_per_particle_.reference(aerosol_ext_od);
  aerosol_scattering_optical_depth_per_particle_.reference(aerosol_sca_od);

  intermediate_jacobian_.reference(
      Array<double, 3>(rayleigh_od.rows(), num_inp_jac, num_inp_jac));
  intermediate_jacobian_ = 0.0;
  for(int i = 0; i < num_inp_jac; ++i)
    intermediate_jacobian_(Range::all(), i, i) = 1.0;
}

// Index of parameters in jacobians for WRT_RT
// Order is due to heritage
const int gas_jac_index = 0;
const int rayleigh_jac_index = 1;
const int aerosol_0_jac_index = 2;

//-----------------------------------------------------------------------
/// Initialize internal variables along with jacobians.
///
/// Jacobians are with respect to the following parameters in this order:
///  * gas optical depth per layer (sum of all particles)
///  * rayleigh optical depth
///  * aerosol optical depth per particle
////-----------------------------------------------------------------------

void OpticalProperties::set_wrt_rt(const ArrayAd<double, 1>& rayleigh_od,
                                   const ArrayAd<double, 2>& gas_od,
                                   const ArrayAd<double, 2>& aerosol_ext_od,
                                   const ArrayAd<double, 2>& aerosol_sca_od,
                                   int num_inp_jac)
{

  Range ra = Range::all();
  firstIndex i1;
  secondIndex i2;

  // Jacobians for gas optical depth, rayleigh optical depth and aerosols
  int num_layers = rayleigh_od.rows();
  int num_aer = aerosol_ext_od.cols();

  int num_interm_jac = 2 + num_aer;

  // Create mapping of intermediate jacobians to input jacobians for
  // each layer. A new array, the old one may be in use by a caller.
  intermediate_jacobian_.reference(
      Array<double, 3>(num_layers, num_interm_jac, num_inp_jac));
  // Without gases nothing below sets the gas row
  if(num_inp_jac != 0)
    intermediate_jacobian_ = 0;

  // Gas optical depth per particle ArrayAd will be set to be a constant
  // and hence have no jacobian portion, this is due to the fact that
  // the intermediate jacobian is defined in terms of the total gas optical depth
  // There is no way to compute the actual jacobian for the per particle
  // values that can be transformed by the intermediate jacobian matrix
  //
  // The resize below is to enforce that is_const in the ArrayAd is set to True
  gas_optical_depth_per_particle_.resize(gas_od.value().shape(), 0);
  gas_optical_depth_per_particle_.value().reference(gas_od.value());

  // Go ahead and compute the total gas optical depth values per layer since
  // we will be setting the jacobian values explicitly since they do not flow
  // from the per particle jacobians since they are constant
  gas_optical_depth_per_layer_.resize(gas_od.value().rows(), num_interm_jac);

  if(gas_optical_depth_per_layer_.rows() > 0) {
    gas_optical_depth_per_layer_.value() = sum(gas_od.value()(i1, i2), i2);

    gas_optical_depth_per_layer_.jacobian() = 0.0;
    gas_optical_depth_per_layer_.jacobian()(ra, gas_jac_index) = 1.0;
  }

  // Intermediate value for the total gas optical depth is the sum
  // of the per gas jacobians,
  for(int lay_idx = 0; lay_idx < gas_od.rows(); lay_idx++) {
    if(!gas_od.is_constant()) {
      intermediate_jacobian_(lay_idx, gas_jac_index, ra) =
          sum(gas_od.jacobian()(lay_idx, ra, ra)(i2, i1), i2);
    } else {
      if(num_inp_jac != 0) {
        intermediate_jacobian_(lay_idx, gas_jac_index, ra) = 0;
      }
    }
  }

  // At rayleigh intermediate index the jacobian is the rayleigh jacobian itself
  rayleigh_optical_depth_.value().reference(rayleigh_od.value());

  Array<double, 2> ray_jac(num_layers, num_interm_jac);
  ray_jac = 0.0;
  ray_jac(ra, rayleigh_jac_index) = 1.0;
  rayleigh_optical_depth_.jacobian().reference(ray_jac);

  if(!rayleigh_od.is_constant()) {
    intermediate_jacobian_(ra, rayleigh_jac_index, ra) = rayleigh_od.jacobian();
  } else {
    if(num_inp_jac != 0) {
      intermediate_jacobian_(ra, rayleigh_jac_index, ra) = 0;
    }
  }

  // At each aerosol intermediate index the jacobian is the aerosol extinction optical depth jacobian
  // the scattering jacobian is not included to reduce the number of jacobians even if it reduces the
  // accuracy of the aerosol jacobians
  aerosol_extinction_optical_depth_per_particle_.value().reference(
      aerosol_ext_od.value());
  aerosol_scattering_optical_depth_per_particle_.value().reference(
      aerosol_sca_od.value());

  Array<double, 3> aer_ext_jac(num_layers, num_aer, num_interm_jac);
  Array<double, 3> aer_sca_jac(num_layers, num_aer, num_interm_jac);

  aer_ext_jac = 0.0;
  aer_sca_jac = 0.0;

  for(int aer_idx = 0; aer_idx < num_aer; aer_idx++) {
    aer_ext_jac(ra, aer_idx, aerosol_0_jac_index + aer_idx) = 1.0;

    // This is a consequence of the relationship between tau_ext and tau_sca:
    // tau_sca = tau_ext / ssa_aer
    // Where ssa_aer = k_sca/k_ext
    // k here stand for aerosol coefficient
    // Since tau_sca = k_sca and tau_ext = k_sca (with a wavelength interolation term not shown)
    // We can through the chain rule show that
    // tau_sca' = tau_sca / tau_ext
    // And hence we form a relationship between tau_ext and tau_sca despite tau_sca not being included in
    // the intermediate jacobian.
    if(!aerosol_ext_od.is_constant() && !aerosol_sca_od.is_constant()) {
      aer_sca_jac(ra, aer_idx, aerosol_0_jac_index + aer_idx) =
          where(aerosol_ext_od.value()(ra, aer_idx) != 0,
                aerosol_sca_od.value()(ra, aer_idx) /
                    aerosol_ext_od.value()(ra, aer_idx),
                0.0);
    } else {
      aer_sca_jac(ra, aer_idx, aerosol_0_jac_index + aer_idx) = 0.0;
    }

    if(!aerosol_ext_od.is_constant()) {
      intermediate_jacobian_(ra, aerosol_0_jac_index + aer_idx, ra) =
          aerosol_ext_od.jacobian()(ra, aer_idx, ra);
    } else {
      if(num_inp_jac != 0) {
        intermediate_jacobian_(ra, aerosol_0_jac_index + aer_idx, ra) = 0;
      }
    }
  }

  aerosol_extinction_optical_depth_per_particle_.jacobian().reference(
      aer_ext_jac);
  aerosol_scattering_optical_depth_per_particle_.jacobian().reference(
      aer_sca_jac);
}

int OpticalProperties::number_layers() const
{
  assert_sizes();
  return rayleigh_optical_depth_.rows();
}

int OpticalProperties::number_gas_particles() const
{
  assert_sizes();
  return gas_optical_depth_per_particle_.cols();
}

int OpticalProperties::number_aerosol_particles() const
{
  assert_sizes();
  return aerosol_extinction_optical_depth_per_particle_.cols();
}

ArrayAd<double, 1> OpticalProperties::rayleigh_optical_depth() const
{
  assert_init();
  return rayleigh_optical_depth_;
}

ArrayAd<double, 2> OpticalProperties::gas_optical_depth_per_particle() const
{
  assert_init();
  return gas_optical_depth_per_particle_;
}

ArrayAd<double, 2>
OpticalProperties::aerosol_extinction_optical_depth_per_particle() const
{
  assert_init();
  return aerosol_extinction_optical_depth_per_particle_;
}

ArrayAd<double, 2>
OpticalProperties::aerosol_scattering_optical_depth_per_particle() const
{
  assert_init();
  return aerosol_scattering_optical_depth_per_particle_;
}

Array<double, 3> OpticalProperties::intermediate_jacobian() const
{
  assert_init();
  return intermediate_jacobian_;
}

//-----------------------------------------------------------------------
/// Protected method that throws an exception if the class has not yet
/// been initialized. Due to the desire to allow extension by extending
/// the initialize_with_jacobians method, having a two phase initializtion
/// is necessary. This method checks that the second phase has been
/// run.
//-----------------------------------------------------------------------

void OpticalProperties::assert_init() const
{
  if(!initialized) {
    throw Exception("This optical properties instance has not yet been "
                    "initalized. Call an initialize method.");
  }
}

//-----------------------------------------------------------------------
/// Protected method that throws an exception if the size of input
/// variables are not consistent with each other.
//-----------------------------------------------------------------------

void OpticalProperties::assert_sizes() const
{
  int num_layers = rayleigh_optical_depth_.rows();

  // Allow subclasses to possibly not define gas_optical_depth_per_particle_ and instead
  // define only gas_optical_depth_per_layer_. Only fail the check for gas_optical_depth_per_particle_
  // if gas_optical_depth_per_layer_ is empty.
  if(gas_optical_depth_per_layer_.rows() == 0 &&
     gas_optical_depth_per_particle_.cols() != 0 &&
     gas_optical_depth_per_particle_.rows() != num_layers) {
    throw Exception("Gas optical depth per particle value has inconsistent "
                    "number of layers");
  } else if(gas_optical_depth_per_particle_.rows() == 0 &&
            gas_optical_depth_per_layer_.rows() != 0 &&
            gas_optical_depth_per_layer_.rows() != num_layers) {
    throw Exception(
        "Gas optical depth per layer value has inconsistent number of layers");
  }

  // If there are no aerosol types then not having the same number of layers is not an error since
  // there is effectively no aerosols
  if(aerosol_extinction_optical_depth_per_particle_.cols() > 0 &&
     aerosol_extinction_optical_depth_per_particle_.rows() != num_layers) {
    throw Exception(
        "Aerosol extinction optical depth has inconsistent number of layers");
  }

  if(aerosol_scattering_optical_depth_per_particle_.cols() > 0 &&
     aerosol_scattering_optical_depth_per_particle_.rows() != num_layers) {
    throw Exception(
        "Aerosol scattering optical depth has inconsistent number of layers");
  }

  if(aerosol_extinction_optical_depth_per_particle_.cols() !=
     aerosol_scattering_optical_depth_per_particle_.cols()) {
    throw Exception("Aerosol extinction and scattering optical depth has "
                    "inconsistent number of particles");
  }

  if(aerosol_extinction_optical_depth_per_particle_.cols() > 0 and
     !aerosol_phase_function_helper_) {
    throw Exception("Number of aerosol particles is greater than zero but "
                    "there is no aerosol phase function helper defined");
  }
}

//-----------------------------------------------------------------------
/// Gas Absorber optical depth summed over all particles:
/// \f$ \tau_{gas,l} = \sum_{p=0}^{P} \tau_{gas,lp} \f$
//-----------------------------------------------------------------------

ArrayAd<double, 1> OpticalProperties::gas_optical_depth_per_layer() const
{
  assert_init();

  // With WRT_RT it is set with the inputs, since the gases separately have
  // no derivatives.
  if(basis == WRT_RT)
    return gas_optical_depth_per_layer_;

  const ArrayAd<double, 2>& gas_od_per_p = gas_optical_depth_per_particle_;
  if(gas_optical_depth_per_layer_.rows() == 0 and gas_od_per_p.cols() > 0) {
    firstIndex i1;
    secondIndex i2;
    Range ra = Range::all();

    gas_optical_depth_per_layer_.resize(gas_od_per_p.rows(),
                                        gas_od_per_p.number_variable());

    gas_optical_depth_per_layer_.value() = sum(gas_od_per_p.value(), i2);
    if(!gas_od_per_p.is_constant()) {
      for(int lay_idx = 0; lay_idx < gas_od_per_p.value().rows(); lay_idx++) {
        gas_optical_depth_per_layer_.jacobian()(lay_idx, ra) =
            sum(gas_od_per_p.jacobian()(lay_idx, ra, ra)(i2, i1), i2);
      }
    }
  }
  return gas_optical_depth_per_layer_;
}

//-----------------------------------------------------------------------
/// Aerosol extinction optical depth summed over all particles
/// \f$ \tau_{aer\_ext,l} = \sum_{p=0}^{P} \tau_{aer\_ext,lp} \f$
//-----------------------------------------------------------------------

ArrayAd<double, 1>
OpticalProperties::aerosol_extinction_optical_depth_per_layer() const
{
  assert_init();

  // aerosol component
  ArrayAd<double, 2> aer_od_per_p(
      aerosol_extinction_optical_depth_per_particle());
  if(aerosol_extinction_optical_depth_per_layer_.rows() == 0 and
     aer_od_per_p.cols() > 0) {
    firstIndex i1;
    secondIndex i2;
    Range ra = Range::all();

    aerosol_extinction_optical_depth_per_layer_.resize(
        aer_od_per_p.rows(), aer_od_per_p.number_variable());

    aerosol_extinction_optical_depth_per_layer_.value() =
        sum(aer_od_per_p.value(), i2);
    if(!aer_od_per_p.is_constant()) {
      for(int lay_idx = 0; lay_idx < aer_od_per_p.value().rows(); lay_idx++) {
        aerosol_extinction_optical_depth_per_layer_.jacobian()(lay_idx, ra) =
            sum(aer_od_per_p.jacobian()(lay_idx, ra, ra)(i2, i1), i2);
      }
    }
  }

  return aerosol_extinction_optical_depth_per_layer_;
}

//-----------------------------------------------------------------------
/// Aerosol scattering optical depth summed over all particles
/// \f$ \tau_{aer\_sca,l} = \sum_{p=0}^{P} \tau_{aer\_sca,lp} \f$
//-----------------------------------------------------------------------

ArrayAd<double, 1>
OpticalProperties::aerosol_scattering_optical_depth_per_layer() const
{
  assert_init();

  ArrayAd<double, 2> aer_ssa_per_p(
      aerosol_scattering_optical_depth_per_particle());
  if(aerosol_scattering_optical_depth_per_layer_.rows() == 0 and
     aer_ssa_per_p.cols() > 0) {
    firstIndex i1;
    secondIndex i2;
    Range ra = Range::all();

    aerosol_scattering_optical_depth_per_layer_.resize(
        aer_ssa_per_p.rows(), aer_ssa_per_p.number_variable());

    aerosol_scattering_optical_depth_per_layer_.value() =
        sum(aer_ssa_per_p.value(), i2);
    if(!aer_ssa_per_p.is_constant()) {
      for(int lay_idx = 0; lay_idx < aer_ssa_per_p.value().rows(); lay_idx++) {
        aerosol_scattering_optical_depth_per_layer_.jacobian()(lay_idx, ra) =
            sum(aer_ssa_per_p.jacobian()(lay_idx, ra, ra)(i2, i1), i2);
      }
    }
  }

  return aerosol_scattering_optical_depth_per_layer_;
}

// An empty ArrayAd, a component that isn't there, says it has one variable
namespace {
int variables_of(const ArrayAd<double, 1>& A)
{
  return A.rows() == 0 ? 0 : A.number_variable();
}
} // namespace

//-----------------------------------------------------------------------
/// Total optical depth consisting of rayleigh + gas + aerosol
/// Gas and aerosol contributions are allowed to possibly be zero.
/// Computed as:
/// \f$ \tau_{tot,l} = \tau_{ray,l} + \tau_{gas,l}  + \tau_{aer\_ext,l} \f$
//-----------------------------------------------------------------------

ArrayAd<double, 1> OpticalProperties::total_optical_depth() const
{
  assert_init();

  if(total_optical_depth_.rows() == 0) {

    // rayleigh component
    // Use rayleigh to initalize the total_optical_depth values
    ArrayAd<double, 1> rayleigh_od(rayleigh_optical_depth());
    ArrayAd<double, 1> gas_od(gas_optical_depth_per_layer());
    ArrayAd<double, 1> aerosol_od(aerosol_extinction_optical_depth_per_layer());

    // Any of the three can be without a Jacobian
    total_optical_depth_.resize(
        rayleigh_od.rows(),
        std::max({variables_of(rayleigh_od), variables_of(gas_od),
                  variables_of(aerosol_od)}));
    total_optical_depth_.value() = rayleigh_od.value();
    if(!rayleigh_od.is_constant()) {
      total_optical_depth_.jacobian() = rayleigh_od.jacobian();
    } else {
      total_optical_depth_.jacobian() = 0;
    }

    if(gas_od.rows() > 0) {
      total_optical_depth_.value() += gas_od.value();
      if(!gas_od.is_constant()) {
        total_optical_depth_.jacobian() += gas_od.jacobian();
      }
    }

    if(aerosol_od.rows() > 0) {
      total_optical_depth_.value() += aerosol_od.value();
      if(!aerosol_od.is_constant()) {
        total_optical_depth_.jacobian() += aerosol_od.jacobian();
      }
    }
  }

  return total_optical_depth_;
}

// Private helper that just computes the sum of the rayleigh and aerosol
// optical depths, the value is used in multiple other calculations and
// computed once for speed purposes
ArrayAd<double, 1> OpticalProperties::scattering_sum() const
{
  assert_init();

  if(scattering_sum_.rows() == 0) {
    ArrayAd<double, 1> ray_od(rayleigh_optical_depth());
    ArrayAd<double, 1> aer_sca_od(aerosol_scattering_optical_depth_per_layer());

    // Either of the two can be without a Jacobian
    scattering_sum_.resize(ray_od.rows(), std::max(variables_of(ray_od),
                                                   variables_of(aer_sca_od)));

    scattering_sum_.value() = ray_od.value();
    if(!ray_od.is_constant()) {
      scattering_sum_.jacobian() = ray_od.jacobian();
    } else {
      scattering_sum_.jacobian() = 0;
    }

    if(aer_sca_od.rows() > 0) {
      scattering_sum_.value() += aer_sca_od.value();
      if(!aer_sca_od.is_constant()) {
        scattering_sum_.jacobian() += aer_sca_od.jacobian();
      }
    }
  }

  return scattering_sum_;
}

//-----------------------------------------------------------------------
/// Total single scattering albedo
/// Aerosol contribution is allowed to possibly be zero.
/// Computed as:
/// \f$ \omega_{tot,l} = \frac{ \tau_{ray,l} + \tau_{aer\_sca,l} }{ \tau_{tot,l} } \f$
//-----------------------------------------------------------------------

ArrayAd<double, 1> OpticalProperties::total_single_scattering_albedo() const
{
  assert_init();

  if(total_single_scattering_albedo_.rows() == 0) {
    firstIndex i1;

    ArrayAd<double, 1> ssa_sum(scattering_sum());
    ArrayAd<double, 1> tot_od(total_optical_depth());

    total_single_scattering_albedo_.resize(
        ssa_sum.rows(),
        std::max(ssa_sum.number_variable(), tot_od.number_variable()));

    total_single_scattering_albedo_.value() = ssa_sum.value() / tot_od.value();

    if(!total_single_scattering_albedo_.is_constant()) {
      // Jacobian computed using quotient to avoid divide by zero possible in tot_od jacobian
      total_single_scattering_albedo_.jacobian() = 0;
      if(!ssa_sum.is_constant())
        total_single_scattering_albedo_.jacobian() =
            ssa_sum.jacobian() / tot_od.value()(i1);
      if(!tot_od.is_constant())
        total_single_scattering_albedo_.jacobian() -=
            ssa_sum.value()(i1) / (tot_od.value()(i1) * tot_od.value()(i1)) *
            tot_od.jacobian();
    }
  }

  return total_single_scattering_albedo_;
}

//-----------------------------------------------------------------------
/// Fraction of the scattering attributable to rayleigh at each layer
//-----------------------------------------------------------------------

ArrayAd<double, 1> OpticalProperties::rayleigh_fraction() const
{
  assert_init();

  if(rayleigh_fraction_.rows() == 0) {
    firstIndex i1;

    ArrayAd<double, 1> ray_od(rayleigh_optical_depth());
    ArrayAd<double, 1> ssa_sum(scattering_sum());

    // The sum has the derivatives of the aerosol too
    rayleigh_fraction_.resize(
        ray_od.rows(),
        std::max(ray_od.number_variable(), ssa_sum.number_variable()));
    rayleigh_fraction_.value() = ray_od.value() / ssa_sum.value();

    if(!rayleigh_fraction_.is_constant()) {
      // Jacobian computed using quotient to avoid divide by zero possible in tot_od jacobian
      rayleigh_fraction_.jacobian() = 0;
      if(!ray_od.is_constant())
        rayleigh_fraction_.jacobian() = ray_od.jacobian() / ssa_sum.value()(i1);
      if(!ssa_sum.is_constant())
        rayleigh_fraction_.jacobian() -=
            ray_od.value()(i1) / (ssa_sum.value()(i1) * ssa_sum.value()(i1)) *
            ssa_sum.jacobian();
    }
  }

  return rayleigh_fraction_;
}

//-----------------------------------------------------------------------
/// Fraction of the scattering attributable to each aerosol particle at each layer
//-----------------------------------------------------------------------

ArrayAd<double, 2> OpticalProperties::aerosol_fraction() const
{
  assert_init();

  if(aerosol_fraction_.rows() == 0) {
    firstIndex i1;
    secondIndex i2;
    thirdIndex i3;

    ArrayAd<double, 2> aer_sca(aerosol_scattering_optical_depth_per_particle());
    ArrayAd<double, 1> ssa_sum(scattering_sum());

    aerosol_fraction_.resize(
        aer_sca.rows(), aer_sca.cols(),
        std::max(aer_sca.number_variable(), ssa_sum.number_variable()));
    aerosol_fraction_.value() = aer_sca.value() / ssa_sum.value()(i1);

    if(!aerosol_fraction_.is_constant()) {
      // Jacobian computed using quotient to avoid divide by zero possible in tot_od jacobian
      aerosol_fraction_.jacobian() = 0;
      if(!aer_sca.is_constant())
        aerosol_fraction_.jacobian() = aer_sca.jacobian() / ssa_sum.value()(i1);
      if(!ssa_sum.is_constant())
        aerosol_fraction_.jacobian() -=
            aer_sca.value()(i1, i2) /
            (ssa_sum.value()(i1) * ssa_sum.value()(i1)) *
            ssa_sum.jacobian()(i1, i3);
    }
  }

  return aerosol_fraction_;
}

//-----------------------------------------------------------------------
/// Compute the aerosol phase function per particle for the desired
/// number of moments and scattering matrix elements using a
/// AerosolPhaseFunctionHelper class.
///
/// The value will be cached so long as the number of moments and
/// scattering do not change.
//-----------------------------------------------------------------------

const std::vector<ArrayAd<double, 3>>
OpticalProperties::aerosol_phase_function_moments_per_particle(
    int num_moments, int num_scattering) const
{
  assert_init();

  if(aerosol_phase_function_helper_ &&
     (aerosol_phase_function_moments_per_particle_.empty() ||
      cached_num_moments != num_moments ||
      cached_num_scattering != num_scattering)) {
    aerosol_phase_function_moments_per_particle_.clear();
    aerosol_phase_function_moments_per_particle_ =
        aerosol_phase_function_helper_->phase_function_moments_per_particle(
            num_moments, num_scattering);

    // Double check that the sizes of the value computed is consistent with other aerosol values
    if(aerosol_extinction_optical_depth_per_particle_.cols() !=
       static_cast<int>(aerosol_phase_function_moments_per_particle_.size())) {
      throw Exception("Aerosol extinction optical depth and aerosol phase "
                      "function moments have inconsistent number of particles");
    }

    if(basis == WRT_RT)
      for(const auto& pf : aerosol_phase_function_moments_per_particle_)
        if(!pf.is_constant()) {
          aerosol_phase_function_moments_per_particle_.clear();
          throw Exception("Phase function moments with a jacobian component "
                          "are not handled at this time");
        }

    // Cache passed values here since this is the end of the chain of events where these numbers would change values
    cached_num_moments = num_moments;
    cached_num_scattering = num_scattering;
  }

  return aerosol_phase_function_moments_per_particle_;
}

//-----------------------------------------------------------------------
/// Returns the portion of the total phase function attributable to
/// aerosols. This is the summation over particles multiplied by the
/// fraction of aerosol.
///
/// Output dimensions: num_moments x num_layers x num_scattering
//-----------------------------------------------------------------------

ArrayAd<double, 3> OpticalProperties::aerosol_phase_function_moments_portion(
    int num_moments, int num_scattering) const
{
  firstIndex i1;
  secondIndex i2;
  thirdIndex i3;
  fourthIndex i4;
  Range ra = Range::all();

  if(number_aerosol_particles() > 0 &&
     (aerosol_phase_function_moments_portion_.rows() == 0 ||
      portion_num_moments != num_moments ||
      portion_num_scattering != num_scattering)) {
    std::vector<ArrayAd<double, 3>> aer_pf_per_pert =
        aerosol_phase_function_moments_per_particle(num_moments,
                                                    num_scattering);

    // Gather the maximum number of moments and scattering dimensions

    int max_num_moms = 0;
    int max_num_scatt = 0;
    int num_var = 0;
    for(const auto& part_idx : aer_pf_per_pert) {
      max_num_moms = std::max(max_num_moms, part_idx.rows());
      max_num_scatt = std::max(max_num_scatt, part_idx.depth());

      if(num_var > 0 && num_var != part_idx.number_variable()) {
        throw Exception("Phase function moments per particle have inconsistent "
                        "number of jacobians");
      }
      num_var = part_idx.number_variable();
    }

    ArrayAd<double, 2> frac_aer(aerosol_fraction());

    if(num_var == 0 && !frac_aer.is_constant()) {
      num_var = frac_aer.number_variable();
    }

    aerosol_phase_function_moments_portion_.resize(
        max_num_moms, number_layers(), max_num_scatt, num_var);
    aerosol_phase_function_moments_portion_.value() = 0;

    if(!aerosol_phase_function_moments_portion_.is_constant()) {
      aerosol_phase_function_moments_portion_.jacobian() = 0;
    }

    for(int part_idx = 0; part_idx < static_cast<int>(aer_pf_per_pert.size());
        part_idx++) {
      ArrayAd<double, 3> pf_mom_part(
          aer_pf_per_pert[static_cast<std::size_t>(part_idx)]);

      Range r_mom = Range(0, pf_mom_part.rows() - 1);
      Range r_scatt = Range(0, pf_mom_part.depth() - 1);

      Array<double, 3> pf_per_lay_val(
          aerosol_phase_function_moments_portion_.value()(r_mom, ra, r_scatt));
      Array<double, 4> pf_per_lay_jac(
          aerosol_phase_function_moments_portion_.jacobian()(r_mom, ra, r_scatt,
                                                             ra));

      Array<double, 1> fa_val(frac_aer.value()(ra, part_idx));
      Array<double, 2> fa_jac(frac_aer.jacobian()(ra, part_idx, ra));

      pf_per_lay_val += fa_val(i2) * pf_mom_part.value()(i1, i2, i3);

      if(pf_mom_part.is_constant()) {
        if(!frac_aer.is_constant()) {
          pf_per_lay_jac += fa_jac(i2, i4) * pf_mom_part.value()(i1, i2, i3);
        }
      } else {
        if(frac_aer.is_constant()) {
          pf_per_lay_jac += fa_val(i2) * pf_mom_part.jacobian()(i1, i2, i3, i4);
        } else {
          pf_per_lay_jac += fa_jac(i2, i4) * pf_mom_part.value()(i1, i2, i3) +
                            fa_val(i2) * pf_mom_part.jacobian()(i1, i2, i3, i4);
        }
      }
    }

    // Set last, so a computation that throws isn't taken as done
    portion_num_moments = num_moments;
    portion_num_scattering = num_scattering;
  }

  return aerosol_phase_function_moments_portion_;
}

//-----------------------------------------------------------------------
/// Compute the portion of the total phase function attributable to
/// rayleigh scattering. This returns the Rayleigh Greek Moments matrix
/// multiplied by the fraction of rayleigh.
///
/// Returned dimensions: num_moments x num_layers x num_scattering
//-----------------------------------------------------------------------

ArrayAd<double, 3> OpticalProperties::rayleigh_phase_function_moments_portion(
    int num_scattering) const
{
  if(rayleigh_phase_function_moments_portion_.rows() == 0 ||
     rayleigh_phase_function_moments_portion_.depth() != num_scattering) {
    firstIndex i1;
    secondIndex i2;
    thirdIndex i3;
    fourthIndex i4;

    Array<double, 2> pf_ray(RayleighGreekMoment::array().copy());
    ArrayAd<double, 1> frac_ray(rayleigh_fraction());

    int nscatt;
    if(num_scattering <= 0) {
      nscatt = pf_ray.cols();
    } else if(num_scattering <= pf_ray.cols()) {
      nscatt = num_scattering;
    } else {
      Exception err_msg;
      err_msg << "Number of scattering matrix elements requested "
              << num_scattering << " exceeds the number available "
              << pf_ray.cols() << " for Rayleigh Greek moments";
      throw err_msg;
    }

    rayleigh_phase_function_moments_portion_.resize(
        pf_ray.rows(), number_layers(), nscatt, frac_ray.number_variable());

    rayleigh_phase_function_moments_portion_.value() =
        frac_ray.value()(i2) * pf_ray(i1, i3);
    rayleigh_phase_function_moments_portion_.jacobian() =
        frac_ray.jacobian()(i2, i4) * pf_ray(i1, i3);
  }

  return rayleigh_phase_function_moments_portion_;
}

//-----------------------------------------------------------------------
/// Compute the total phase function moments which is the summation
/// of the rayleigh and aerosol portions
//-----------------------------------------------------------------------

ArrayAd<double, 3>
OpticalProperties::total_phase_function_moments(int num_moments,
                                                int num_scattering) const
{
  if(total_phase_function_moments_.rows() == 0 ||
     total_num_moments != num_moments ||
     total_num_scattering != num_scattering) {
    ArrayAd<double, 3> pf_ray(
        rayleigh_phase_function_moments_portion(num_scattering));
    ArrayAd<double, 3> pf_aer(
        aerosol_phase_function_moments_portion(num_moments, num_scattering));

    Range r_ray_moms(0, pf_ray.rows() - 1);
    Range ra = Range::all();

    int num_jac = 0;
    if(pf_aer.rows() > 0 && !pf_aer.is_constant()) {
      num_jac = pf_aer.number_variable();
    } else if(!pf_ray.is_constant()) {
      num_jac = pf_ray.number_variable();
    }

    // Set size to the number of moments for aerosols if those are defined, otherwise
    // the phase function just contains rayleigh moments
    if(pf_aer.rows() > 0) {
      total_phase_function_moments_.resize(pf_aer.shape(), num_jac);

      total_phase_function_moments_.value() = pf_aer.value();
      total_phase_function_moments_.value()(r_ray_moms, ra, ra) +=
          pf_ray.value();
    } else {
      total_phase_function_moments_.resize(pf_ray.shape(), num_jac);

      total_phase_function_moments_.value() = pf_ray.value();
    }

    total_phase_function_moments_.jacobian() = 0;
    if(pf_aer.rows() > 0 && !pf_aer.is_constant()) {
      total_phase_function_moments_.jacobian() += pf_aer.jacobian();
    }

    if(!pf_ray.is_constant()) {
      total_phase_function_moments_.jacobian()(r_ray_moms, ra, ra, ra) +=
          pf_ray.jacobian();
    }

    // Ensure that the first moment for each layer is equal to one
    // First check they are witin a tolerance equal to 1.0 and then set to 1.0 to make sure any lazy comparisons
    // of identically equal to 1.0 pass
    double pf_check_tol = 1e-6;
    if(any(abs(1.0 - total_phase_function_moments_.value()(0, ra, 0)) >
           pf_check_tol)) {
      // Find the first layer where there is a problem to report in error message
      int lay_idx;
      double fail_value = 0;
      for(lay_idx = 0; lay_idx < total_phase_function_moments_.cols();
          lay_idx++) {
        fail_value = total_phase_function_moments_.value()(0, lay_idx, 0);
        if(abs(1.0 - fail_value) > pf_check_tol) {
          break;
        }
      }
      Exception err;
      err << "The first phase function moment for all layers must be equal to "
             "1.0, "
          << "Instead the value at layer index " << lay_idx << " is "
          << fail_value;
      throw err;
    }
    total_phase_function_moments_(0, ra, 0) = 1;
    // Set last, so a computation that throws isn't taken as done
    total_num_moments = num_moments;
    total_num_scattering = num_scattering;
  }

  return total_phase_function_moments_;
}

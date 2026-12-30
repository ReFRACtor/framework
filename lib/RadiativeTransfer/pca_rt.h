#pragma once

#include "radiative_transfer_fixed_stokes_coefficient.h"

#include "atmosphere_standard.h"
#include "aerosol_optical.h"

#include "lidort_rt.h"
#include "twostream_rt.h"
#include "first_order_rt.h"

#include "pca_binning.h"
#include "optical_properties_pca.h"
#include "pca_eigensolver.h"

namespace FullPhysics {

/****************************************************************/ /**
 Simple heler container class to encapsulate the optical properties
 computed from the PCA Solver
*******************************************************************/

struct PCABinOpticalProperties {
  boost::shared_ptr<OpticalPropertiesPca> mean;
  std::vector<boost::shared_ptr<OpticalPropertiesPca>> eof_plus;
  std::vector<boost::shared_ptr<OpticalPropertiesPca>> eof_minus;
};

/****************************************************************/ /**
 Implements a radiative transfer using the PCA method where
 the requested spectral domain is broken up into bins based on
 their optical properties.
 
 Each bin has higher accuracy computations done for the mean value 
 and a certain number of EOF perturbations of the mean. A 
 correction  factor is determined how to combine the binned 
 computations with low accuracy RT computation.

 This class uses LIDORT, 2steam and First Order together to
 speed up multiple scattering RT computations.

 The Jacobian is the correction factor times the Jacobian of the low
 accuracy computations: it leaves out the derivative of the correction
 factor itself, which the PCA routines provide. This is today's
 behaviour, kept on purpose; whether to add that term is JPL issue #132.
*******************************************************************/

class PCARt : public RadiativeTransferFixedStokesCoefficient,
              public Observer<RtAtmosphere> {
public:
  PCARt(const boost::shared_ptr<AtmosphereStandard>& Atm,
        const std::string Primary_absorber, const PCABinning::Method Bin_method,
        const int Num_bins, const int Num_eofs,
        const boost::shared_ptr<StokesCoefficient>& Stokes_coef,
        const blitz::Array<double, 1>& Sza, const blitz::Array<double, 1>& Zen,
        const blitz::Array<double, 1>& Azm, int Number_streams,
        int Number_moments, bool do_solar_sources = true,
        bool do_thermal_emission = false, bool do_3M_correction = false,
        const boost::shared_ptr<RadiativeTransferSingleWn>& First_order_rt =
            nullptr);

  /// Nothing to do, a calculation starts with the atmosphere as it is
  void notify_update(const RtAtmosphere&) override {}

  virtual int number_stream() const { return lidort_rt->number_stream(); }

  int number_stokes() const override
  {
    return stokes_coef->stokes_coefficient().cols();
  }

  Unit reflectance_units() const override
  {
    return lidort_rt->reflectance_units();
  }

  blitz::Array<double, 2> stokes(const SpectralDomain& Spec_domain,
                                 int Sensor_index) const override;
  ArrayAd<double, 2> stokes_and_jacobian(const SpectralDomain& Spec_domain,
                                         int Sensor_index) const override;

  const boost::shared_ptr<AtmosphereStandard>& atmosphere() const
  {
    return atm;
  }

  const boost::shared_ptr<LidortRt> lidort() const { return lidort_rt; }
  const boost::shared_ptr<TwostreamRt> twostream() const
  {
    return twostream_rt;
  }
  const boost::shared_ptr<RadiativeTransferSingleWn> first_order() const
  {
    return first_order_rt;
  }

  // Debugging accessors
  const std::vector<boost::shared_ptr<OpticalProperties>>
  optical_properties() const
  {
    return pca_opt;
  }
  const boost::shared_ptr<PCABinning> binning() const { return pca_bin; }
  const boost::shared_ptr<PCAEigenSolver> solver(const int bin_index)
  {
    if(bin_index < 0 || bin_index >= static_cast<int>(pca_solvers.size())) {
      Exception err;
      err << "Index for binned eigen solver: " << bin_index
          << " exceeds size of solvers saved: " << pca_solvers.size();
      throw err;
    }
    return pca_solvers[static_cast<std::size_t>(bin_index)];
  }

  void print(std::ostream& Os, bool Short_form = false) const override;

private:
  // Steps of the PCA process
  void clear_pca_objects() const;
  void compute_bins(const SpectralDomain& Spec_domain, int Sensor_index) const;
  const boost::shared_ptr<PCAEigenSolver>
  compute_bin_solution(const blitz::Array<int, 1>& data_indexes) const;
  const boost::shared_ptr<PCABinOpticalProperties>
  compute_bin_optical_props(boost::shared_ptr<PCAEigenSolver> pca_solver,
                            double bin_wn) const;
  double
  bin_effective_wavenumber(const blitz::Array<double, 1>& win_wavenumbers,
                           int bin_index) const;
  blitz::Array<double, 2> compute_bin_correction_factors(
      boost::shared_ptr<PCAEigenSolver>& pca_solver,
      boost::shared_ptr<PCABinOpticalProperties>& bin_opt_props, double bin_wn,
      int sensor_index) const;

  void compute_bin_pca_stokes(const int bin_idx, const int sensor_index,
                              const blitz::Array<int, 1> bin_wn_indexes,
                              const blitz::Array<double, 1>& wavenumbers,
                              blitz::Array<double, 2>& stokes) const;
  void compute_bin_full_stokes(const int bin_idx, const int sensor_index,
                               const blitz::Array<int, 1> bin_wn_indexes,
                               const blitz::Array<double, 1>& wavenumbers,
                               blitz::Array<double, 2>& stokes) const;

  void
  compute_bin_pca_stokes_and_jac(const int bin_idx, const int sensor_index,
                                 const blitz::Array<int, 1> bin_wn_indexes,
                                 const blitz::Array<double, 1>& wavenumbers,
                                 ArrayAd<double, 2>& stokes) const;
  void
  compute_bin_full_stokes_and_jac(const int bin_idx, const int sensor_index,
                                  const blitz::Array<int, 1> bin_wn_indexes,
                                  const blitz::Array<double, 1>& wavenumbers,
                                  ArrayAd<double, 2>& stokes) const;

  boost::shared_ptr<AtmosphereStandard> atm;

  std::string primary_absorber;

  PCABinning::Method bin_method = PCABinning::UVVSWIR_V3;
  int num_bins = 0;
  int num_eofs = 0;

  // Sizes needed for allocating arrays
  void update_sizes() const;
  mutable int num_gas = 0;
  mutable int num_aerosol = 0;
  mutable int num_layer = 0;
  mutable int num_packed_var = 0;

  // Whether to use the non-standard 3M correction that also involves using FO in the correction factor.
  // Typically this should always be disabled
  bool do_3m_correction = false;

  // This more specific interface is needed vs the abstract Aerosol interface
  boost::shared_ptr<AerosolOptical> aerosol_optical;

  boost::shared_ptr<LidortRt> lidort_rt;
  boost::shared_ptr<TwostreamRt> twostream_rt;
  boost::shared_ptr<RadiativeTransferSingleWn> first_order_rt;

  // These are stored for the current stokes call for debugging purposes
  // They are empty until stokes or stokes_and_jacobian are called.
  // They are reset for each call
  mutable std::vector<boost::shared_ptr<OpticalProperties>> pca_opt;
  mutable boost::shared_ptr<PCABinning> pca_bin;
  mutable std::vector<boost::shared_ptr<PCAEigenSolver>> pca_solvers;
  PCARt() = default;
  FP_SERIALIZABLE();
};
}

FP_EXPORT_KEY(PCARt);

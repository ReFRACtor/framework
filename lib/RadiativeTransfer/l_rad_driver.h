#pragma once

#include <boost/noncopyable.hpp>
#include <blitz/array.h>

#include "linear_interpolate.h"
#include "array_ad.h"

namespace FullPhysics {
/****************************************************************/ /**
  This class drives the LRAD code, which gives a polarization
  correction to scalar intensity and jacobians.

  The correction used here is described in the paper "A fast
  linearized pseudo-spherical two orders of scattering model to
  account for polarization in vertically inhomogeneous
  scattering-absorbing media" by Vijah Natrah and Robert Spurr in
  Journal of Quantitative Spectroscopy & Radiative Transfer 107 (2007)
  263-293 (a copy of this paper can be found in the source tree at
  'doc/LRAD Paper.pdf').
*******************************************************************/

class LRadDriver : public Printable<LRadDriver>, public boost::noncopyable {

public:
  // A fixed underlying type makes any int (one from Python, say) a valid
  // value, so the check for a value that is none of these is defined.
  enum PsMode : int { REGULAR, ENHANCED, PLANE_PARALLEL, DETECT };

  /// The surface types of the l_rad Fortran code. The numbers are l_rad's own:
  /// SpurrBrdfType has other numbers for the same surfaces.
  enum class BrdfType : int {
    LAMBERTIAN = 1,
    COXMUNK = 2,
    BPDFVEGN = 3,
    BPDFSOIL = 4
  };
  using enum BrdfType;

  LRadDriver(int Number_stream, int Number_stokes, BrdfType surface_type,
             bool Tms_Correction = false, bool Pure_nadir = false,
             const PsMode ps_mode = DETECT);

  ~LRadDriver() override;
  LRadDriver(const LRadDriver&) = delete;
  LRadDriver& operator=(const LRadDriver&) = delete;

  BrdfType surface_type() const { return surface_type_; }
  void surface_type(BrdfType s);
  virtual int number_stokes() const { return nstokes; }
  virtual int number_stream() const { return nstream; }

  ArrayAd<double, 2> z_matrix(const ArrayAd<double, 3>& pf) const;

  /// Setup viewing geometry, should only be called once per instance or if
  /// the viewing geometry changes
  virtual void setup_geometry(blitz::Array<double, 1> alt, double sza,
                              double zen, double azm) const;

  /// Set up surface parameters for spectral point
  virtual void
  setup_surface_params(const blitz::Array<double, 1>& surface_param);

  /// Set up optical depth, single scattering albedo and scattering matrix
  /// Should be called per spectral point
  virtual void setup_optical_inputs(const blitz::Array<double, 1>& od,
                                    const blitz::Array<double, 1>& ssa,
                                    const blitz::Array<double, 3>& pf,
                                    const blitz::Array<double, 2>& zmat);

  /// Mark that we are not retrieving weighting functions
  virtual void clear_linear_inputs();

  /// Set up linearization, weighting functions
  virtual void setup_linear_inputs(const ArrayAd<double, 1>& od,
                                   const ArrayAd<double, 1>& ssa,
                                   const ArrayAd<double, 3>& pf,
                                   const ArrayAd<double, 2>& zmat);

  /// Perform radiative transfer calculation with the values
  /// setup by setup_optical_inputs and setup_linear_inputs
  /// for the first order of scattering
  virtual void calculate_first_order();

  /// Perform radiative transfer calculation with the values
  /// setup by setup_optical_inputs and setup_linear_inputs
  /// for the second order of scattering
  virtual void calculate_second_order();

  /// Retrieve the stokes values calculated
  virtual blitz::Array<double, 1> stokes() const;

  /// Atmospheric jacobian from last calculation
  virtual blitz::Array<double, 3> atmospheric_jacobian() const;

  /// Surface jacobian
  virtual blitz::Array<double, 2> surface_jacobian() const;

  virtual void print(std::ostream& Os, bool Short_form = false) const;

private:
  /// Set the pseudo-spherical mode used by l_rad. Normally only used to force
  /// a mode for testing
  void set_ps_mode(const PsMode& mode)
  {
    switch(mode) {
    case REGULAR:
      regular_ps = true;
      enhanced_ps = false;
      break;

    case ENHANCED:
      regular_ps = false;
      enhanced_ps = true;
      break;

    case PLANE_PARALLEL:
      regular_ps = false;
      enhanced_ps = false;
      break;

    case DETECT:
    default:

      // Determine which pseudo-spherical mode to use based on the zenith angle
      // ie, how close are we to nadir
      if(pure_nadir) {
        set_ps_mode(REGULAR);
      } else {
        set_ps_mode(ENHANCED);
      }

      break;
    }
  }

  void initialize(const PsMode ps_mode);
  void check_rt_inputs();
  void check_status() const;

  // Options configured at construction
  int nstream = 0;
  int nstokes = 0;
  BrdfType surface_type_ = BrdfType::LAMBERTIAN;
  bool use_tms_correction = false;
  bool pure_nadir = false;
  bool regular_ps = false;
  bool enhanced_ps = false;

  // Integer boolean for l_rad indicating if jacobians are needed, false until linear
  // values are initialized
  int need_jacobians_i = 0;

  // Fortran ordered Blitz arrays used when calling l_rad. They get their
  // size on first use. Made column-major here because resize() keeps the
  // order an array has.
  blitz::Array<double, 1> surface_param_f{blitz::ColumnMajorArray<1>()};
  blitz::Array<double, 1> tau_f{blitz::ColumnMajorArray<1>()};
  blitz::Array<double, 1> omega_f{blitz::ColumnMajorArray<1>()};
  blitz::Array<double, 3> pf_f{blitz::ColumnMajorArray<3>()};
  blitz::Array<double, 2> zmat_f{blitz::ColumnMajorArray<2>()};
  blitz::Array<double, 1> fscale_f{blitz::ColumnMajorArray<1>()};
  blitz::Array<double, 3> jac_atm_f{blitz::ColumnMajorArray<3>()};
  blitz::Array<double, 2> jac_surf_f{blitz::ColumnMajorArray<2>()};
  blitz::Array<double, 2> l_tau_f{blitz::ColumnMajorArray<2>()};
  blitz::Array<double, 2> l_omega_f{blitz::ColumnMajorArray<2>()};
  blitz::Array<double, 4> l_pf_f{blitz::ColumnMajorArray<4>()};
  blitz::Array<double, 3> l_zmat_f{blitz::ColumnMajorArray<3>()};
  blitz::Array<double, 2> l_fscale_f{blitz::ColumnMajorArray<2>()};
  mutable blitz::Array<double, 1> stokes_val_f{blitz::ColumnMajorArray<1>()};

  /// This points to Fortran 90 structure. We have a copy up here in
  /// C++ because we maintain the lifetime of this object here.
  mutable void* l_rad_struct = nullptr;
  LRadDriver() = default;
  FP_SERIALIZABLE_WITH_SPLIT();
};
}

FP_EXPORT_KEY(LRadDriver);
